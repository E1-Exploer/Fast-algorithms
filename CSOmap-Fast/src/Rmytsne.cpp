#include <Rcpp.h>
#include "mytsne.h"
#include <vector>
#include <cstring>
#include <cmath>
#include <algorithm>
#include <functional>
#include <string>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

// CUDA backend (gpukernel.cu) or CPU stub (gpustub.cpp)
extern "C" {
int csomap_cuda_available();
const char* csomap_cuda_last_error();
int csomap_cuda_device_info(char* name, int name_len, int* cc_major,
                            int* cc_minor, long long* total_mem);
int runExactTSNE_cuda(const double* P, int N, int D, double* Y, int no_dims,
                      int rand_seed, int skip_random_init, int max_iter,
                      int mom_switch_iter, double momentum,
                      double final_momentum, double* costs, double df,
                      double max_step_norm, int verbose, double* uY_inout,
                      double* gains_inout, int start_iter);
}

static void assert_square_affinity(NumericMatrix X, bool verbose) {
    if (X.nrow() != X.ncol()) {
        stop("Affinity matrix must be square; got %d x %d", X.nrow(), X.ncol());
    }
    // Light symmetry check on a few off-diagonal entries (tolerance for float noise).
    const int N = X.nrow();
    if (N < 2) return;
    const int probes[] = {0, N / 2, N - 1};
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            int i = probes[a];
            int j = probes[b];
            if (i == j) continue;
            if (i >= N || j >= N) continue;
            double vij = X(i, j);
            double vji = X(j, i);
            if (std::fabs(vij - vji) > 1e-8 * (1.0 + std::fabs(vij))) {
                if (verbose) {
                    Rprintf("Warning: affinity asymmetry at (%d,%d): %g vs %g\n", i, j, vij, vji);
                }
                return;
            }
        }
    }
}

// Backend selector: "auto" uses CUDA when compiled in and a device is
// present; explicit "cpu"/"gpu" override (gpu fails loudly if unavailable).
static int pick_backend(const std::string& backend) {
    const bool have_cuda = csomap_cuda_available() == 1;
    if (backend == "gpu") {
        if (!have_cuda) {
            stop("backend='gpu' requested but this build has no CUDA support "
                 "(install with a CUDA toolkit and rebuild, or use backend='cpu')");
        }
        return 1;
    }
    if (backend == "cpu") return 0;
    // auto
    return have_cuda ? 1 : 0;
}

// Function that runs the exact t-SNE
// [[Rcpp::export]]
Rcpp::List runExactTSNE_wrapper(
    NumericMatrix X, int no_dims,
    bool verbose, int max_iter,
    NumericMatrix Y_in, bool init,
    int rand_seed, bool skip_random_init, double max_step_norm,
    int mom_switch_iter, double momentum, double final_momentum, double df,
    Nullable<NumericMatrix> uY_in = R_NilValue,
    Nullable<NumericMatrix> gains_in = R_NilValue,
    int start_iter = 0,
    bool return_optimizer_state = false,
    bool write_progress_files = false,
    std::string backend = "auto") {

    if (verbose) Rprintf("Wrapper started\n");
    assert_square_affinity(X, verbose);

    // X is N x N; Rcpp column-major. Historical CSOmapR used N=ncol, D=nrow.
    int N = X.ncol(), D = X.nrow();
    if (N != D) stop("Internal: affinity ncol/nrow mismatch");
    double * P = X.begin();

    if (verbose) Rprintf("Read the %i x %i data matrix successfully!\n", N, D);

    std::vector<double> Y(static_cast<size_t>(N) * static_cast<size_t>(no_dims), 0.0);
    std::vector<double> costs(static_cast<size_t>(max_iter) + 1, 0.0);
    std::vector<double> uY(static_cast<size_t>(N) * static_cast<size_t>(no_dims), 0.0);
    std::vector<double> gains(static_cast<size_t>(N) * static_cast<size_t>(no_dims), 1.0);

    if (init) {
        // Accept either no_dims x N (C layout / wrapper return) or N x no_dims (R convention after t()).
        if (Y_in.nrow() == no_dims && Y_in.ncol() == N) {
            std::memcpy(Y.data(), Y_in.begin(), sizeof(double) * Y.size());
        } else if (Y_in.nrow() == N && Y_in.ncol() == no_dims) {
            for (int n = 0; n < N; ++n) {
                for (int d = 0; d < no_dims; ++d) {
                    Y[static_cast<size_t>(n) * no_dims + d] = Y_in(n, d);
                }
            }
        } else {
            stop("Y_in dims must be (%d x %d) or (%d x %d); got (%d x %d)",
                 no_dims, N, N, no_dims, Y_in.nrow(), Y_in.ncol());
        }
        if (verbose) Rprintf("Using user supplied starting positions\n");
    }

    if (uY_in.isNotNull()) {
        NumericMatrix uY_mt = uY_in.get();
        if (uY_mt.nrow() == no_dims && uY_mt.ncol() == N) {
            std::memcpy(uY.data(), uY_mt.begin(), sizeof(double) * uY.size());
        } else if (uY_mt.nrow() == N && uY_mt.ncol() == no_dims) {
            for (int n = 0; n < N; ++n)
                for (int d = 0; d < no_dims; ++d)
                    uY[static_cast<size_t>(n) * no_dims + d] = uY_mt(n, d);
        } else {
            stop("uY_in has incompatible dimensions");
        }
    }
    if (gains_in.isNotNull()) {
        NumericMatrix g_mt = gains_in.get();
        if (g_mt.nrow() == no_dims && g_mt.ncol() == N) {
            std::memcpy(gains.data(), g_mt.begin(), sizeof(double) * gains.size());
        } else if (g_mt.nrow() == N && g_mt.ncol() == no_dims) {
            for (int n = 0; n < N; ++n)
                for (int d = 0; d < no_dims; ++d)
                    gains[static_cast<size_t>(n) * no_dims + d] = g_mt(n, d);
        } else {
            stop("gains_in has incompatible dimensions");
        }
    }

    if (start_iter < 0) start_iter = 0;
    if (start_iter > max_iter) start_iter = max_iter;

    const int use_gpu = pick_backend(backend);

    int exit_code = -9999;
    if (use_gpu) {
        if (verbose) {
            char dev[256];
            int mj = 0, mn = 0;
            long long mm = 0;
            if (csomap_cuda_device_info(dev, sizeof(dev), &mj, &mn, &mm) == 0) {
                Rprintf("CUDA backend on %s (sm_%d%d, %.1f GiB)\n", dev, mj, mn,
                        (double)mm / (1024.0 * 1024.0 * 1024.0));
            }
        }
        exit_code = runExactTSNE_cuda(
            P, N, D, Y.data(), no_dims, rand_seed, skip_random_init, max_iter,
            mom_switch_iter, momentum, final_momentum, costs.data(), df,
            max_step_norm, verbose ? 1 : 0, uY.data(), gains.data(),
            start_iter);
        if (exit_code != 0) {
            stop("CUDA exact t-SNE failed: %s", csomap_cuda_last_error());
        }
    } else {
        exit_code = runExactTSNE(
            P, N, D, Y.data(), no_dims, rand_seed, skip_random_init, max_iter,
            mom_switch_iter, momentum, final_momentum, costs.data(), df,
            max_step_norm, verbose, uY.data(), gains.data(), start_iter,
            write_progress_files);
    }

    if (verbose) {
      if (exit_code < 0) {
        Rprintf("Error occured, exit_code = %i\n", exit_code);
      } else {
        Rprintf("Run successful! Returning values now.\n");
      }
    }

    Rcpp::List out = Rcpp::List::create(
        Rcpp::_["Y"] = Rcpp::NumericMatrix(no_dims, N, Y.data()),
        Rcpp::_["costs"] = Rcpp::NumericVector(costs.begin(), costs.end()),
        Rcpp::_["N"] = N,
        Rcpp::_["D"] = D,
        Rcpp::_["start_iter"] = start_iter,
        Rcpp::_["max_iter"] = max_iter
    );
    if (return_optimizer_state) {
        out["uY"] = Rcpp::NumericMatrix(no_dims, N, uY.data());
        out["gains"] = Rcpp::NumericMatrix(no_dims, N, gains.data());
        out["current_iter"] = max_iter;
        out["momentum"] = (max_iter > mom_switch_iter) ? final_momentum : momentum;
        out["final_momentum"] = final_momentum;
        out["mom_switch_iter"] = mom_switch_iter;
        out["df"] = df;
        out["max_step_norm"] = max_step_norm;
        out["rand_seed"] = rand_seed;
    }
    return out;
}


static void denoise_affinity_inplace(NumericMatrix& out, int denoise) {
    const int N = out.nrow();
    const int M = out.ncol();
    if (denoise < 1) stop("denoise must be >= 1");
    if (denoise > M) stop("denoise (%d) exceeds ncol (%d)", denoise, M);

#ifdef _OPENMP
#pragma omp parallel
    {
        std::vector<double> buf(static_cast<size_t>(M));
#pragma omp for schedule(static)
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < M; ++j) buf[static_cast<size_t>(j)] = out(i, j);
            // nth_element for (denoise-1)-th largest <=> element at index denoise-1 after descending partial sort
            std::nth_element(buf.begin(), buf.begin() + (denoise - 1), buf.end(), std::greater<double>());
            const double cutoff = buf[static_cast<size_t>(denoise - 1)];
            for (int j = 0; j < M; ++j) {
                if (out(i, j) <= cutoff) out(i, j) = 0.0;
            }
        }
    }
#else
    std::vector<double> buf(static_cast<size_t>(M));
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < M; ++j) buf[static_cast<size_t>(j)] = out(i, j);
        std::nth_element(buf.begin(), buf.begin() + (denoise - 1), buf.end(), std::greater<double>());
        const double cutoff = buf[static_cast<size_t>(denoise - 1)];
        for (int j = 0; j < M; ++j) {
            if (out(i, j) <= cutoff) out(i, j) = 0.0;
        }
    }
#endif
}

//' Row-wise top-k denoise for affinity matrix (exact ties semantics).
//' For each row, cutoff = k-th largest value; entries <= cutoff are set to 0.
//'
//' @param A numeric matrix
//' @param denoise integer k (1-based like R sort index)
//' @export
// [[Rcpp::export]]
NumericMatrix denoise_affinity_rows(NumericMatrix A, int denoise) {
    NumericMatrix out = clone(A);
    denoise_affinity_inplace(out, denoise);
    return out;
}

// Internal ownership-taking continuation. getAffinityMat calls this only on
// its newly allocated matrix product, never on the user's expression/prior.
// Keep the public denoising function above non-mutating.
// [[Rcpp::export]]
NumericMatrix finish_affinity_owned(NumericMatrix A, int denoise, double eps) {
    const int n = A.nrow();
    if (n != A.ncol()) stop("affinity must be square");
    denoise_affinity_inplace(A, denoise);
    // Read both directed entries before replacing either. The arithmetic
    // order is the original R 0.5 * (A + t(A)), including the diagonal.
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i <= j; ++i) {
            double value = 0.5 * (A(i, j) + A(j, i));
            if (value < eps) value = eps;
            A(i, j) = value;
            A(j, i) = value;
        }
    }
    // Use R's exact accumulation convention, rather than replacing sum(P)
    // with a differently ordered or differently extended C++ reduction.
    Function base_sum = Environment::base_env()["sum"];
    const double total = as<double>(base_sum(A));
    for (R_xlen_t index = 0; index < A.size(); ++index) A[index] /= total;
    return A;
}
