/*
 * CUDA FP64 exact t-SNE backend for CSOmapR.
 *
 * Numerical contract (mirrors src/mytsne.cpp "general" kernel):
 *   Q(n,m)     = 1 / (1 + ||Yn-Ym||^2 / df)                   (n != m)
 *   Qpow(n,m)  = Q(n,m)^df
 *   gradient:  sum_Q = 0 + sum_{n != m} Qpow(n,m)
 *              mult(n,m) = (P(n,m) - Qpow(n,m)/sum_Q) * Q(n,m)
 *              dC(n,d)   = sum_{m != n} (Y(n,d) - Y(m,d)) * mult(n,m)
 *   cost:      sum_Q = DBL_MIN + sum_{n != m} Qpow(n,m)
 *              C = sum_{n,m} P(n,m) * log((P(n,m)+FLT_MIN) / (Qpow(n,m)/sum_Q + FLT_MIN))
 *   optimizer: gains/uY/Y updates and max_step_norm clipping identical to
 *              mytsne.cpp runExactTSNE(), including momentum switch timing.
 *
 * Determinism: fixed launch geometry (one block per row, 256 threads) and
 * fixed reduction trees; no atomics. Bit-reproducible run-to-run on the same
 * device. Not bit-identical to the CPU backend (different summation order);
 * equivalence is validated via Procrustes/kNN-overlap against golden results.
 *
 * df == 1: Qpow == Q; no N x N scratch is materialized (memory parity with
 * the CPU symmetric-df1 kernel). df != 1: one N x N scratch for Qpow.
 *
 * Compiled without fast-math and with -fmad=false (see Makevars) to keep
 * IEEE-754 double semantics.
 *
 * Modified in 2026 for CSOmapR exact CUDA optimization.
 */

#include <cuda_runtime.h>
#include <R_ext/Print.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>

namespace {

constexpr int kBlock = 256;
constexpr double kDBL_MIN = 2.2250738585072014e-308;
constexpr double kFLT_MIN = 1.1754943508222875e-38;

char g_cuda_error[512] = {0};

#define CUDA_FAIL(fmt, ...)                                                   \
    do {                                                                      \
        std::snprintf(g_cuda_error, sizeof(g_cuda_error), fmt, __VA_ARGS__);  \
        return -100;                                                          \
    } while (0)

__device__ __forceinline__ double sqdist(const double* a, const double* b,
                                         int D) {
    double s = 0.0;
    for (int d = 0; d < D; ++d) {
        const double diff = a[d] - b[d];
        s += diff * diff;
    }
    return s;
}

__device__ __forceinline__ double sign_d(double x) {
    return (x == 0.0 ? 0.0 : (x < 0.0 ? -1.0 : 1.0));
}

// Deterministic block reduction: intra-warp shuffle tree + fixed shared
// cross-warp tree. Result is independent of runtime scheduling.
__device__ __forceinline__ double block_reduce_sum(double val, double* shm) {
    const int lane = threadIdx.x & 31;
    const int wid = threadIdx.x >> 5;
    for (int off = 16; off > 0; off >>= 1) {
        val += __shfl_down_sync(0xffffffffu, val, off);
    }
    if (lane == 0) shm[wid] = val;
    __syncthreads();
    const int nwarps = (blockDim.x + 31) >> 5;
    if (wid == 0) {
        val = (lane < nwarps) ? shm[lane] : 0.0;
        for (int off = 16; off > 0; off >>= 1) {
            val += __shfl_down_sync(0xffffffffu, val, off);
        }
        if (lane == 0) shm[0] = val;
    }
    __syncthreads();
    return shm[0];
}

// Per-row partial sums of Qpow; optionally stores Qpow for reuse.
// Threads stride m ascending; fixed reduction tree afterwards.
__global__ void qpow_partial_kernel(const double* __restrict__ Y,
                                    double* __restrict__ qpow_scratch,
                                    double* __restrict__ row_partials, int N,
                                    int D, double df) {
    const int n = blockIdx.x;
    if (n >= N) return;
    const double* Yn = Y + (size_t)n * D;
    double local = 0.0;
    for (int m = threadIdx.x; m < N; m += blockDim.x) {
        if (m == n) continue;
        const double q = 1.0 / (1.0 + sqdist(Yn, Y + (size_t)m * D, D) / df);
        const double qpow = pow(q, df);
        if (qpow_scratch != nullptr) {
            qpow_scratch[(size_t)n * N + m] = qpow;
        }
        local += qpow;
    }
    __shared__ double shm[kBlock / 32];
    const double total = block_reduce_sum(local, shm);
    if (threadIdx.x == 0) row_partials[n] = total;
}

// Serial ordered sum of the per-row partials (fully deterministic).
__global__ void ordered_total_kernel(const double* __restrict__ row_partials,
                                     double* __restrict__ out, int N,
                                     double base) {
    if (threadIdx.x == 0 && blockIdx.x == 0) {
        double s = base;
        for (int n = 0; n < N; ++n) s += row_partials[n];
        *out = s;
    }
}

// Row-parallel exact gradient; one block per row n.
__global__ void exact_gradient_kernel(const double* __restrict__ P,
                                      const double* __restrict__ Y,
                                      double* __restrict__ dC,
                                      const double* __restrict__ qpow_scratch,
                                      int N, int D, double df, double sum_Q) {
    const int n = blockIdx.x;
    if (n >= N) return;
    const double* Pn = P + (size_t)n * N;
    const double* Yn = Y + (size_t)n * D;

    double acc[3] = {0.0, 0.0, 0.0};
    for (int m = threadIdx.x; m < N; m += blockDim.x) {
        if (m == n) continue;
        const double* Ym = Y + (size_t)m * D;
        const double q = 1.0 / (1.0 + sqdist(Yn, Ym, D) / df);
        const double qpow =
            (qpow_scratch != nullptr) ? qpow_scratch[(size_t)n * N + m] : q;
        const double mult = (Pn[m] - qpow / sum_Q) * q;
        if (D == 3) {
            acc[0] += (Yn[0] - Ym[0]) * mult;
            acc[1] += (Yn[1] - Ym[1]) * mult;
            acc[2] += (Yn[2] - Ym[2]) * mult;
        } else {
            for (int d = 0; d < D; ++d) acc[d] += (Yn[d] - Ym[d]) * mult;
        }
    }

    __shared__ double shm[kBlock / 32];
    __shared__ double dim_totals[3];
    if (threadIdx.x == 0) {
        dim_totals[0] = 0.0;
        dim_totals[1] = 0.0;
        dim_totals[2] = 0.0;
    }
    __syncthreads();
    for (int d = 0; d < D; ++d) {
        const double total = block_reduce_sum(acc[d], shm);
        if (threadIdx.x == 0) dim_totals[d] = total;
        __syncthreads();
    }
    if (threadIdx.x < D) {
        dC[(size_t)n * D + threadIdx.x] = dim_totals[threadIdx.x];
    }
}

// KL divergence cost; one block per row. Diagonal uses qpow = DBL_MIN.
__global__ void cost_partial_kernel(const double* __restrict__ P,
                                    const double* __restrict__ Y,
                                    const double* __restrict__ qpow_scratch,
                                    double* __restrict__ row_partials, int N,
                                    int D, double df, double sum_Q) {
    const int n = blockIdx.x;
    if (n >= N) return;
    const double* Pn = P + (size_t)n * N;
    const double* Yn = Y + (size_t)n * D;
    double local = 0.0;
    for (int m = threadIdx.x; m < N; m += blockDim.x) {
        double qpow;
        if (m == n) {
            qpow = kDBL_MIN;
        } else if (qpow_scratch != nullptr) {
            qpow = qpow_scratch[(size_t)n * N + m];
        } else {
            const double q =
                1.0 / (1.0 + sqdist(Yn, Y + (size_t)m * D, D) / df);
            qpow = pow(q, df);
        }
        const double prob = qpow / sum_Q;
        local += Pn[m] * log((Pn[m] + kFLT_MIN) / (prob + kFLT_MIN));
    }
    __shared__ double shm[kBlock / 32];
    const double total = block_reduce_sum(local, shm);
    if (threadIdx.x == 0) row_partials[n] = total;
}

__global__ void fill_ones_kernel(double* __restrict__ gains, int ND) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= ND) return;
    gains[i] = 1.0;
}

__global__ void gains_update_kernel(double* __restrict__ gains,
                                    const double* __restrict__ dY,
                                    const double* __restrict__ uY, int ND) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= ND) return;
    gains[i] = (sign_d(dY[i]) != sign_d(uY[i])) ? (gains[i] + 0.2)
                                                : (gains[i] * 0.8);
    if (gains[i] < 0.01) gains[i] = 0.01;
}

__global__ void momentum_update_kernel(double* __restrict__ uY,
                                       const double* __restrict__ dY,
                                       const double* __restrict__ gains,
                                       int ND, double mom) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= ND) return;
    uY[i] = mom * uY[i] - gains[i] * dY[i];
}

__global__ void step_clip_kernel(double* __restrict__ uY, int N, int D,
                                 double max_step_norm) {
    const int n = blockIdx.x;
    if (n >= N) return;
    double step = 0.0;
    for (int d = 0; d < D; ++d) {
        const double v = uY[(size_t)n * D + d];
        step += v * v;
    }
    step = sqrt(step);
    if (step > max_step_norm) {
        const double scale = max_step_norm / step;
        for (int d = 0; d < D; ++d) uY[(size_t)n * D + d] *= scale;
    }
}

__global__ void y_update_kernel(double* __restrict__ Y,
                                const double* __restrict__ uY, int ND) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= ND) return;
    Y[i] = Y[i] + uY[i];
}

__global__ void col_means_kernel(const double* __restrict__ Y,
                                 double* __restrict__ mean, int N, int D) {
    double acc[3] = {0.0, 0.0, 0.0};
    for (int n = threadIdx.x; n < N; n += blockDim.x) {
        const double* Yn = Y + (size_t)n * D;
        for (int d = 0; d < D; ++d) acc[d] += Yn[d];
    }
    __shared__ double shm[kBlock / 32];
    __shared__ double dim_totals[3];
    if (threadIdx.x == 0) {
        dim_totals[0] = 0.0;
        dim_totals[1] = 0.0;
        dim_totals[2] = 0.0;
    }
    __syncthreads();
    for (int d = 0; d < D; ++d) {
        const double total = block_reduce_sum(acc[d], shm);
        if (threadIdx.x == 0) dim_totals[d] = total;
        __syncthreads();
    }
    if (threadIdx.x < D) mean[threadIdx.x] = dim_totals[threadIdx.x] / (double)N;
}

__global__ void zero_mean_kernel(double* __restrict__ Y,
                                 const double* __restrict__ mean, int N,
                                 int D) {
    const int n = blockIdx.x;
    if (n >= N) return;
    double* Yn = Y + (size_t)n * D;
    for (int d = 0; d < D; ++d) Yn[d] -= mean[d];
}

// Host-side randn identical to mytsne.cpp (libc rand based) so that the same
// rand_seed yields the same initialization sequence as the CPU backend.
double host_randn() {
    double x, y, radius;
    do {
        x = 2 * (rand() / ((double)RAND_MAX + 1)) - 1;
        y = 2 * (rand() / ((double)RAND_MAX + 1)) - 1;
        radius = (x * x) + (y * y);
    } while ((radius >= 1.0) || (radius == 0.0));
    radius = sqrt(-2 * log(radius) / radius);
    x *= radius;
    return x;
}

struct CudaBuffers {
    double *d_P = nullptr, *d_Y = nullptr, *d_dC = nullptr, *d_uY = nullptr,
           *d_gains = nullptr, *d_qpow = nullptr, *d_rowpartials = nullptr,
           *d_scalar = nullptr, *d_mean = nullptr;
    ~CudaBuffers() {
        cudaFree(d_P); cudaFree(d_Y); cudaFree(d_dC); cudaFree(d_uY);
        cudaFree(d_gains); cudaFree(d_qpow); cudaFree(d_rowpartials);
        cudaFree(d_scalar); cudaFree(d_mean);
    }
};

#define CU(expr)                                                              \
    do {                                                                      \
        cudaError_t err_ = (expr);                                            \
        if (err_ != cudaSuccess) {                                            \
            CUDA_FAIL("CUDA error at %s:%d: %s", __FILE__, __LINE__,          \
                      cudaGetErrorString(err_));                              \
        }                                                                     \
    } while (0)

}  // namespace

// ---------------------------------------------------------------------------
// Public C interface (consumed by Rmytsne.cpp; also declared in gpustub.cpp
// for CUDA-less builds).
// ---------------------------------------------------------------------------

extern "C" int csomap_cuda_available() { return 1; }

extern "C" const char* csomap_cuda_last_error() { return g_cuda_error; }

extern "C" int csomap_cuda_device_info(char* name, int name_len, int* cc_major,
                                       int* cc_minor, long long* total_mem) {
    int device = -1;
    if (cudaGetDevice(&device) != cudaSuccess) return 1;
    cudaDeviceProp prop{};
    if (cudaGetDeviceProperties(&prop, device) != cudaSuccess) return 2;
    if (name != nullptr && name_len > 0) {
        std::snprintf(name, (size_t)name_len, "%s", prop.name);
    }
    if (cc_major != nullptr) *cc_major = prop.major;
    if (cc_minor != nullptr) *cc_minor = prop.minor;
    if (total_mem != nullptr) *total_mem = (long long)prop.totalGlobalMem;
    return 0;
}

extern "C" int runExactTSNE_cuda(
    const double* P, int N, int D, double* Y, int no_dims, int rand_seed,
    int skip_random_init, int max_iter, int mom_switch_iter, double momentum,
    double final_momentum, double* costs, double df, double max_step_norm,
    int verbose, double* uY_inout, double* gains_inout, int start_iter) {
    CudaBuffers buf;
    const int ND = N * no_dims;
    const size_t NN = (size_t)N * (size_t)N;
    const bool need_scratch = (df != 1.0);
    double* qpow_ptr = nullptr;

    CU(cudaMalloc(&buf.d_P, NN * sizeof(double)));
    CU(cudaMalloc(&buf.d_Y, (size_t)ND * sizeof(double)));
    CU(cudaMalloc(&buf.d_dC, (size_t)ND * sizeof(double)));
    CU(cudaMalloc(&buf.d_uY, (size_t)ND * sizeof(double)));
    CU(cudaMalloc(&buf.d_gains, (size_t)ND * sizeof(double)));
    CU(cudaMalloc(&buf.d_rowpartials, (size_t)N * sizeof(double)));
    CU(cudaMalloc(&buf.d_scalar, sizeof(double)));
    CU(cudaMalloc(&buf.d_mean, sizeof(double) * 3));
    if (need_scratch) {
        CU(cudaMalloc(&buf.d_qpow, NN * sizeof(double)));
        qpow_ptr = buf.d_qpow;
    }

    CU(cudaMemcpy(buf.d_P, P, NN * sizeof(double), cudaMemcpyHostToDevice));

    if (!skip_random_init) {
        if (rand_seed >= 0) {
            srand((unsigned int)rand_seed);
        } else {
            srand((unsigned int)time(nullptr));
        }
        for (int i = 0; i < ND; i++) Y[i] = host_randn() * .0001;
    }
    CU(cudaMemcpy(buf.d_Y, Y, (size_t)ND * sizeof(double),
                  cudaMemcpyHostToDevice));

    const int grid_nd = (ND + kBlock - 1) / kBlock;
    CU(cudaMemset(buf.d_uY, 0, (size_t)ND * sizeof(double)));
    fill_ones_kernel<<<grid_nd, kBlock>>>(buf.d_gains, ND);
    if (uY_inout != nullptr) {
        CU(cudaMemcpy(buf.d_uY, uY_inout, (size_t)ND * sizeof(double),
                      cudaMemcpyHostToDevice));
    }
    if (gains_inout != nullptr) {
        CU(cudaMemcpy(buf.d_gains, gains_inout, (size_t)ND * sizeof(double),
                      cudaMemcpyHostToDevice));
    }

    double mom = momentum;
    if (start_iter > mom_switch_iter) mom = final_momentum;

    double h_sum_Q = 0.0;
    std::clock_t t0 = std::clock();

    for (int iter = start_iter; iter < max_iter; ++iter) {
        // Phase A: Qpow partials + ordered total. Gradient sum_Q base = 0.
        qpow_partial_kernel<<<N, kBlock>>>(buf.d_Y, qpow_ptr,
                                           buf.d_rowpartials, N, no_dims, df);
        ordered_total_kernel<<<1, 1>>>(buf.d_rowpartials, buf.d_scalar, N, 0.0);
        CU(cudaGetLastError());
        CU(cudaMemcpy(&h_sum_Q, buf.d_scalar, sizeof(double),
                      cudaMemcpyDeviceToHost));

        // Phase B: gradient.
        exact_gradient_kernel<<<N, kBlock>>>(buf.d_P, buf.d_Y, buf.d_dC,
                                             qpow_ptr, N, no_dims, df,
                                             h_sum_Q);
        CU(cudaGetLastError());

        gains_update_kernel<<<grid_nd, kBlock>>>(buf.d_gains, buf.d_dC,
                                                 buf.d_uY, ND);
        momentum_update_kernel<<<grid_nd, kBlock>>>(buf.d_uY, buf.d_dC,
                                                    buf.d_gains, ND, mom);
        CU(cudaGetLastError());
        if (max_step_norm > 0) {
            step_clip_kernel<<<N, kBlock>>>(buf.d_uY, N, no_dims,
                                            max_step_norm);
        }
        y_update_kernel<<<grid_nd, kBlock>>>(buf.d_Y, buf.d_uY, ND);
        col_means_kernel<<<1, kBlock>>>(buf.d_Y, buf.d_mean, N, no_dims);
        zero_mean_kernel<<<N, kBlock>>>(buf.d_Y, buf.d_mean, N, no_dims);
        CU(cudaGetLastError());

        if (iter == mom_switch_iter) mom = final_momentum;

        if ((iter + 1) % 50 == 0 || iter == max_iter - 1) {
            // Cost is evaluated on the UPDATED Y (CPU does the same), so
            // sum_Q must be recomputed from the new coordinates.
            qpow_partial_kernel<<<N, kBlock>>>(buf.d_Y, qpow_ptr,
                                               buf.d_rowpartials, N, no_dims,
                                               df);
            ordered_total_kernel<<<1, 1>>>(buf.d_rowpartials, buf.d_scalar, N,
                                           kDBL_MIN);
            CU(cudaMemcpy(&h_sum_Q, buf.d_scalar, sizeof(double),
                          cudaMemcpyDeviceToHost));
            cost_partial_kernel<<<N, kBlock>>>(buf.d_P, buf.d_Y, qpow_ptr,
                                               buf.d_rowpartials, N, no_dims,
                                               df, h_sum_Q);
            ordered_total_kernel<<<1, 1>>>(buf.d_rowpartials, buf.d_scalar, N,
                                           0.0);
            double C = 0.0;
            CU(cudaMemcpy(&C, buf.d_scalar, sizeof(double),
                          cudaMemcpyDeviceToHost));
            costs[iter] = C;
            if (verbose) {
                double secs = (double)(std::clock() - t0) / CLOCKS_PER_SEC;
                Rprintf("Iteration %d (50 iterations in %.2f seconds), cost %f\n",
                        iter + 1, secs, C);
                t0 = std::clock();
            }
        }
    }

    CU(cudaMemcpy(Y, buf.d_Y, (size_t)ND * sizeof(double),
                  cudaMemcpyDeviceToHost));
    if (uY_inout != nullptr) {
        CU(cudaMemcpy(uY_inout, buf.d_uY, (size_t)ND * sizeof(double),
                      cudaMemcpyDeviceToHost));
    }
    if (gains_inout != nullptr) {
        CU(cudaMemcpy(gains_inout, buf.d_gains, (size_t)ND * sizeof(double),
                      cudaMemcpyDeviceToHost));
    }
    return 0;
}
