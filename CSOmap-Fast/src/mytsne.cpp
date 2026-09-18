/*
 * Copyright (c) 2014, Laurens van der Maaten (Delft University of Technology)
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 * 1. Redistributions of source code must retain the above copyright notice,
 *    this list of conditions and the following disclaimer.
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 *    this list of conditions and the following disclaimer in the documentation
 *    and/or other materials provided with the distribution.
 * 3. All advertising materials mentioning features or use of this software
 *    must display the following acknowledgement:
 *    This product includes software developed by the Delft University of Technology.
 * 4. Neither the name of the Delft University of Technology nor the names of
 *    its contributors may be used to endorse or promote products derived from
 *    this software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY LAURENS VAN DER MAATEN ''AS IS'' AND ANY EXPRESS
 * OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES
 * OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO
 * EVENT SHALL LAURENS VAN DER MAATEN BE LIABLE FOR ANY DIRECT, INDIRECT,
 * INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
 * LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
 * PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
 * LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
 * NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE,
 * EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 *
 * Modified in 2026 for CSOmapR exact CPU/OpenMP optimization.
 */

#ifdef _WIN32
#define _CRT_SECURE_NO_DEPRECATE
#endif

#include <Rcpp.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>
#include <thread>
#include <float.h>
#include <cstring>
#include <vector>
#include <cstdlib>
#ifndef _WIN32
#include <unistd.h>
#endif
#include <functional>
#include <chrono>
#include <algorithm>

#include "kissrandom.h"
#include "mytsne.h"
#include "time_code.h"

#ifdef _OPENMP
#include <omp.h>
#endif

#define _CRT_SECURE_NO_WARNINGS

int itTest = 0;

using namespace std;
using namespace std::chrono;

ExactTSNEWorkspace::ExactTSNEWorkspace()
    : DD(nullptr), Q(nullptr), Qpow(nullptr), nn(0), use_symmetric_kernel(false) {}

ExactTSNEWorkspace::ExactTSNEWorkspace(int N)
    : DD(nullptr), Q(nullptr), Qpow(nullptr), nn(0), use_symmetric_kernel(false) {
    ensure(N);
}

ExactTSNEWorkspace::~ExactTSNEWorkspace() {
    free(DD); DD = nullptr;
    free(Q); Q = nullptr;
    free(Qpow); Qpow = nullptr;
    nn = 0;
}

void ExactTSNEWorkspace::ensure(int N, bool compact) {
    std::size_t need = static_cast<std::size_t>(N) * static_cast<std::size_t>(N);
    if (need == 0) return;
    if (nn < need || DD == nullptr) {
        free(DD); free(Q); free(Qpow);
        DD = static_cast<double*>(malloc(need * sizeof(double)));
        Q = nullptr;
        Qpow = nullptr;
        if (!DD) throw std::bad_alloc();
        nn = need;
    }
    if (!compact && (Q == nullptr || Qpow == nullptr)) {
        free(Q); free(Qpow);
        Q = static_cast<double*>(malloc(need * sizeof(double)));
        Qpow = static_cast<double*>(malloc(need * sizeof(double)));
        if (!Q || !Qpow) throw std::bad_alloc();
    }
}

int csomap_omp_threads() {
#ifdef _OPENMP
    int nth = omp_get_max_threads();
    const char *env = std::getenv("OMP_NUM_THREADS");
    if (env != nullptr && env[0] != '\0') {
        int requested = std::atoi(env);
        if (requested > 0) nth = requested;
    }
    omp_set_dynamic(0);
    omp_set_num_threads(nth);
    return nth;
#else
    return 1;
#endif
}

int csomap_reduction_mode() {
    // 0 = fast, 1 = reproducible
    const char *env = std::getenv("CSOMAP_OMP_MODE");
    if (env != nullptr && (std::strcmp(env, "reproducible") == 0 || std::strcmp(env, "repro") == 0)) {
        return 1;
    }
    return 0;
}

static void print_progress(int iter, double *Y, int N, int no_dims) {
    ofstream myfile;
    std::ostringstream stringStream;
    stringStream << "dat/intermediate" << iter << ".txt";
    myfile.open(stringStream.str().c_str());
    for (int j = 0; j < N; j++) {
        for (int i = 0; i < no_dims; i++) {
            myfile << Y[j * no_dims + i] << " ";
        }
        myfile << "\n";
    }
    myfile.close();
}

static double ordered_chunk_sum(const std::vector<double>& partial) {
    double s = 0.0;
    for (std::size_t i = 0; i < partial.size(); ++i) s += partial[i];
    return s;
}

static bool affinity_is_symmetric(const double *P, int N) {
    int asymmetric = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(|:asymmetric) schedule(static)
#endif
    for (int i = 0; i < N; ++i) {
        const int iN = i * N;
        for (int j = i + 1; j < N; ++j) {
            const double a = P[iN + j];
            const double b = P[j * N + i];
            // Require bitwise-numeric equality: the pair kernel must never
            // silently symmetrize an approximately symmetric input.
            if (!(a == b)) {
                asymmetric = 1;
                break;
            }
        }
    }
    return asymmetric == 0;
}

static inline double pair_q_df1(const double *Y, int i, int j, int D) {
    const double *yi = Y + static_cast<std::size_t>(i) * D;
    const double *yj = Y + static_cast<std::size_t>(j) * D;
    double dist = 0.0;
    for (int d = 0; d < D; ++d) {
        const double diff = yi[d] - yj[d];
        dist += diff * diff;
    }
    return 1.0 / (1.0 + dist);
}

static bool fused_symmetric_enabled() {
    const char *env = std::getenv("CSOMAP_FUSED_KERNEL");
    return env == nullptr || std::strcmp(env, "0") != 0;
}

// Perform t-SNE
int runExactTSNE(double* P, int N, int D, double* Y, int no_dims, int rand_seed,
              bool skip_random_init, int max_iter, int mom_switch_iter,
              double momentum, double final_momentum,
              double* costs, double df, double max_step_norm, bool verbose,
              double* uY_inout, double* gains_inout,
              int start_iter, bool write_progress_files) {

  auto *dY = (double *) malloc(N * no_dims * sizeof(double));
  auto *uY = (double *) malloc(N * no_dims * sizeof(double));
  auto *gains = (double *) malloc(N * no_dims * sizeof(double));
  if (dY == nullptr || uY == nullptr || gains == nullptr) throw std::bad_alloc();

  ExactTSNEWorkspace ws;

  const int ND = N * no_dims;
  if (uY_inout != nullptr) {
    std::memcpy(uY, uY_inout, sizeof(double) * ND);
  } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < ND; i++) uY[i] = .0;
  }
  if (gains_inout != nullptr) {
    std::memcpy(gains, gains_inout, sizeof(double) * ND);
  } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < ND; i++) gains[i] = 1.0;
  }

  if (skip_random_init != true) {
    if (rand_seed >= 0) {
      if (verbose) { Rprintf("Using random seed: %d\n", rand_seed); }
      srand((unsigned int) rand_seed);
    } else {
      if (verbose) { Rprintf("Using current time as random seed...\n"); }
      srand(time(NULL));
    }
  }

  if (skip_random_init != true) {
    if (verbose) { Rprintf("Randomly initializing the solution.\n"); }
    for (int i = 0; i < ND; i++) Y[i] = randn() * .0001;
    if (verbose) { Rprintf("Y[0] = %lf\n", Y[0]); }
  } else {
    if (verbose) { Rprintf("Using the given initialization.\n"); }
  }

  if (write_progress_files) { print_progress(0, Y, N, no_dims); }

  if (verbose) { Rprintf("Similarities loaded \nLearning embedding...\n"); }

  std::chrono::steady_clock::time_point start_time = std::chrono::steady_clock::now();

  int nth = csomap_omp_threads();
  int rmode = csomap_reduction_mode();
  const char *symmetric_env = std::getenv("CSOMAP_SYMMETRIC_KERNEL");
  const bool symmetric_enabled =
      symmetric_env == nullptr || std::strcmp(symmetric_env, "0") != 0;
  ws.use_symmetric_kernel =
      symmetric_enabled && df == 1.0 && affinity_is_symmetric(P, N);
#ifdef _OPENMP
  if (verbose) {
    Rprintf("OpenMP enabled, using %d threads (mode=%s, kernel=%s)\n",
            nth, rmode == 1 ? "reproducible" : "fast",
            ws.use_symmetric_kernel ? "symmetric-df1" : "general");
  }
#else
  (void)nth; (void)rmode;
  if (verbose) { Rprintf("OpenMP disabled; running single-threaded\n"); }
#endif
  if (verbose) { Rprintf("Running iterations: %d (start_iter=%d)\n", max_iter, start_iter); }

  // Apply momentum switch if we resume past the switch point
  double mom = momentum;
  if (start_iter > mom_switch_iter) mom = final_momentum;

  for (int iter = start_iter; iter < max_iter; iter++) {
    itTest = iter;
    computeExactGradient(P, Y, N, no_dims, dY, df, ws);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < ND; i++)
      gains[i] = (sign(dY[i]) != sign(uY[i])) ? (gains[i] + .2) : (gains[i] * .8);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < ND; i++) if (gains[i] < .01) gains[i] = .01;

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < ND; i++) uY[i] = mom * uY[i] - gains[i] * dY[i];

    if (max_step_norm > 0) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
      for (int i = 0; i < N; i++) {
        double step = 0;
        for (int j = 0; j < no_dims; j++) {
          step += uY[i * no_dims + j] * uY[i * no_dims + j];
        }
        step = sqrt(step);
        if (step > max_step_norm) {
          for (int j = 0; j < no_dims; j++) {
            uY[i * no_dims + j] *= (max_step_norm / step);
          }
        }
      }
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < ND; i++) Y[i] = Y[i] + uY[i];

    zeroMean(Y, N, no_dims);

    if (iter == mom_switch_iter) mom = final_momentum;

    if ((iter + 1) % 50 == 0 || iter == max_iter - 1) {
      INITIALIZE_TIME;
      START_TIME;
      double C = evaluateError(P, Y, N, no_dims, df, false, ws);
      costs[iter] = C;
      END_TIME("Computing Error");

      std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now();
      if (verbose) {
        Rprintf("Iteration %d (50 iterations in %.2f seconds), cost %f\n",
                iter + 1,
                std::chrono::duration_cast<std::chrono::milliseconds>(now - start_time).count() / (float)1000.0,
                C);
      }
      start_time = std::chrono::steady_clock::now();
      if (write_progress_files) { print_progress(iter + 1, Y, N, no_dims); }
    }
  }

  if (verbose) { Rprintf("All iterations done, cleaning now ...\n"); }

  if (uY_inout != nullptr) std::memcpy(uY_inout, uY, sizeof(double) * ND);
  if (gains_inout != nullptr) std::memcpy(gains_inout, gains, sizeof(double) * ND);

  free(dY);
  free(uY);
  free(gains);
  if (verbose) { Rprintf("Cleanup done ...\n"); }
  return 0;
}

void computeExactGradient(double* P, double* Y, int N, int D, double* dC, double df,
                          ExactTSNEWorkspace& ws) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < N * D; i++) dC[i] = 0.0;

    if (ws.use_symmetric_kernel) {
      if (fused_symmetric_enabled()) {
        // Two streaming pair passes avoid the N x N distance/Q buffer.
        // The first computes the exact normalizer; the second recomputes the
        // same q values and immediately fuses them into gradient updates.
        const int mode = csomap_reduction_mode();
        const int ROW_CHUNK = 64;
        const int nchunks = (N + ROW_CHUNK - 1) / ROW_CHUNK;
        double sum_Q = 0.0;
        if (mode == 1) {
          std::vector<double> partial(static_cast<std::size_t>(nchunks), 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1)
#endif
          for (int c = 0; c < nchunks; ++c) {
            const int i0 = c * ROW_CHUNK;
            const int i1 = std::min(i0 + ROW_CHUNK, N);
            double local_sum = 0.0;
            for (int i = i0; i < i1; ++i)
              for (int j = i + 1; j < N; ++j)
                local_sum += 2.0 * pair_q_df1(Y, i, j, D);
            partial[static_cast<std::size_t>(c)] = local_sum;
          }
          sum_Q = ordered_chunk_sum(partial);
        } else {
#ifdef _OPENMP
#pragma omp parallel for reduction(+:sum_Q) schedule(static)
#endif
          for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j)
              sum_Q += 2.0 * pair_q_df1(Y, i, j, D);
        }

        const int ND = N * D;
        const int slots = mode == 1 ? std::min(nchunks, 4 * csomap_omp_threads())
                                    : csomap_omp_threads();
        ws.gradient_partials.assign(
            static_cast<std::size_t>(slots) * static_cast<std::size_t>(ND), 0.0);
        if (mode == 1) {
          // Merge the original fixed chunks in order, but retain only a wave
          // of chunks. Peak scratch is O(threads * N * D), not O(N^2 * D/64).
          // Wave size changes with threads; the order of every sum does not.
          for (int first = 0; first < nchunks; first += slots) {
            const int count = std::min(slots, nchunks - first);
            std::fill(ws.gradient_partials.begin(), ws.gradient_partials.end(), 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1)
#endif
          for (int slot = 0; slot < count; ++slot) {
            const int c = first + slot;
            double *local = ws.gradient_partials.data() +
                            static_cast<std::size_t>(slot) * ND;
            const int i0 = c * ROW_CHUNK;
            const int i1 = std::min(i0 + ROW_CHUNK, N);
            for (int i = i0; i < i1; ++i) {
              const int iN = i * N;
              const int iD = i * D;
              for (int j = i + 1; j < N; ++j) {
                const int jD = j * D;
                const double q = pair_q_df1(Y, i, j, D);
                const double mult = (P[iN + j] - q / sum_Q) * q;
                for (int d = 0; d < D; ++d) {
                  const double g = (Y[iD + d] - Y[jD + d]) * mult;
                  local[iD + d] += g;
                  local[jD + d] -= g;
                }
              }
            }
          }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for (int idx = 0; idx < ND; ++idx) {
              double value = dC[idx];
              for (int slot = 0; slot < count; ++slot)
                value += ws.gradient_partials[static_cast<std::size_t>(slot) * ND + idx];
              dC[idx] = value;
            }
          }
          return;
        } else {
#ifdef _OPENMP
#pragma omp parallel
          {
            const int tid = omp_get_thread_num();
            double *local = ws.gradient_partials.data() +
                            static_cast<std::size_t>(tid) * ND;
#pragma omp for schedule(static)
            for (int i = 0; i < N; ++i) {
              const int iN = i * N;
              const int iD = i * D;
              for (int j = i + 1; j < N; ++j) {
                const int jD = j * D;
                const double q = pair_q_df1(Y, i, j, D);
                const double mult = (P[iN + j] - q / sum_Q) * q;
                for (int d = 0; d < D; ++d) {
                  const double g = (Y[iD + d] - Y[jD + d]) * mult;
                  local[iD + d] += g;
                  local[jD + d] -= g;
                }
              }
            }
          }
#else
          double *local = ws.gradient_partials.data();
          for (int i = 0; i < N; ++i) {
            const int iN = i * N;
            const int iD = i * D;
            for (int j = i + 1; j < N; ++j) {
              const int jD = j * D;
              const double q = pair_q_df1(Y, i, j, D);
              const double mult = (P[iN + j] - q / sum_Q) * q;
              for (int d = 0; d < D; ++d) {
                const double g = (Y[iD + d] - Y[jD + d]) * mult;
                local[iD + d] += g;
                local[jD + d] -= g;
              }
            }
          }
#endif
        }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int idx = 0; idx < ND; ++idx) {
          double value = 0.0;
          for (int s = 0; s < slots; ++s)
            value += ws.gradient_partials[
                static_cast<std::size_t>(s) * ND + idx];
          dC[idx] = value;
        }
        return;
      }

      // For df=1, Qpow == Q. Store Q in DD in place and evaluate each
      // unordered pair once. This preserves the exact objective while reducing
      // N^2 workspace from three matrices to one.
      ws.ensure(N, true);
      double *Q = ws.DD;
      computeSquaredEuclideanDistance(Y, N, D, Q);

      const int mode = csomap_reduction_mode();
      const int ROW_CHUNK = 64;
      const int nchunks = (N + ROW_CHUNK - 1) / ROW_CHUNK;
      double sum_Q = 0.0;

      if (mode == 1) {
        std::vector<double> partial(static_cast<std::size_t>(nchunks), 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int c = 0; c < nchunks; ++c) {
          const int i0 = c * ROW_CHUNK;
          const int i1 = std::min(i0 + ROW_CHUNK, N);
          double local = 0.0;
          for (int i = i0; i < i1; ++i) {
            const int iN = i * N;
            for (int j = i + 1; j < N; ++j) {
              const double q = 1.0 / (1.0 + Q[iN + j]);
              Q[iN + j] = q;
              Q[j * N + i] = q;
              local += 2.0 * q;
            }
          }
          partial[static_cast<std::size_t>(c)] = local;
        }
        sum_Q = ordered_chunk_sum(partial);
      } else {
#ifdef _OPENMP
#pragma omp parallel for reduction(+:sum_Q) schedule(static)
#endif
        for (int i = 0; i < N; ++i) {
          const int iN = i * N;
          for (int j = i + 1; j < N; ++j) {
            const double q = 1.0 / (1.0 + Q[iN + j]);
            Q[iN + j] = q;
            Q[j * N + i] = q;
            sum_Q += 2.0 * q;
          }
        }
      }

      const int ND = N * D;
      const int slots = mode == 1 ? nchunks : csomap_omp_threads();
      ws.gradient_partials.assign(
          static_cast<std::size_t>(slots) * static_cast<std::size_t>(ND), 0.0);

      if (mode == 1) {
        // Fixed row chunks and ordered merge make the result independent of
        // the OpenMP thread count.
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int c = 0; c < nchunks; ++c) {
          double *local = ws.gradient_partials.data() +
                          static_cast<std::size_t>(c) * ND;
          const int i0 = c * ROW_CHUNK;
          const int i1 = std::min(i0 + ROW_CHUNK, N);
          for (int i = i0; i < i1; ++i) {
            const int iN = i * N;
            const int iD = i * D;
            for (int j = i + 1; j < N; ++j) {
              const int jD = j * D;
              const double q = Q[iN + j];
              const double mult = (P[iN + j] - q / sum_Q) * q;
              if (D == 3) {
                const double g0 = (Y[iD] - Y[jD]) * mult;
                const double g1 = (Y[iD + 1] - Y[jD + 1]) * mult;
                const double g2 = (Y[iD + 2] - Y[jD + 2]) * mult;
                local[iD] += g0; local[jD] -= g0;
                local[iD + 1] += g1; local[jD + 1] -= g1;
                local[iD + 2] += g2; local[jD + 2] -= g2;
              } else {
                for (int d = 0; d < D; ++d) {
                  const double g = (Y[iD + d] - Y[jD + d]) * mult;
                  local[iD + d] += g;
                  local[jD + d] -= g;
                }
              }
            }
          }
        }
      } else {
#ifdef _OPENMP
#pragma omp parallel
        {
          const int tid = omp_get_thread_num();
          double *local = ws.gradient_partials.data() +
                          static_cast<std::size_t>(tid) * ND;
#pragma omp for schedule(static)
          for (int i = 0; i < N; ++i) {
            const int iN = i * N;
            const int iD = i * D;
            for (int j = i + 1; j < N; ++j) {
              const int jD = j * D;
              const double q = Q[iN + j];
              const double mult = (P[iN + j] - q / sum_Q) * q;
              if (D == 3) {
                const double g0 = (Y[iD] - Y[jD]) * mult;
                const double g1 = (Y[iD + 1] - Y[jD + 1]) * mult;
                const double g2 = (Y[iD + 2] - Y[jD + 2]) * mult;
                local[iD] += g0; local[jD] -= g0;
                local[iD + 1] += g1; local[jD + 1] -= g1;
                local[iD + 2] += g2; local[jD + 2] -= g2;
              } else {
                for (int d = 0; d < D; ++d) {
                  const double g = (Y[iD + d] - Y[jD + d]) * mult;
                  local[iD + d] += g;
                  local[jD + d] -= g;
                }
              }
            }
          }
        }
#else
        double *local = ws.gradient_partials.data();
        for (int i = 0; i < N; ++i) {
          const int iN = i * N;
          const int iD = i * D;
          for (int j = i + 1; j < N; ++j) {
            const int jD = j * D;
            const double q = Q[iN + j];
            const double mult = (P[iN + j] - q / sum_Q) * q;
            for (int d = 0; d < D; ++d) {
              const double g = (Y[iD + d] - Y[jD + d]) * mult;
              local[iD + d] += g;
              local[jD + d] -= g;
            }
          }
        }
#endif
      }

      // Merge fixed slots in a deterministic order for each coordinate.
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
      for (int idx = 0; idx < ND; ++idx) {
        double value = 0.0;
        for (int s = 0; s < slots; ++s) {
          value += ws.gradient_partials[
              static_cast<std::size_t>(s) * ND + idx];
        }
        dC[idx] = value;
      }
      return;
    }

    ws.ensure(N, false);
    double *DD = ws.DD;
    double *Q = ws.Q;
    double *Qpow = ws.Qpow;

    computeSquaredEuclideanDistance(Y, N, D, DD);

    const int mode = csomap_reduction_mode();
    double sum_Q = .0;

    if (mode == 1) {
      // Reproducible: fixed-size chunks, ordered merge (independent of thread count).
      const int CHUNK = 64;
      const int nchunks = (N + CHUNK - 1) / CHUNK;
      std::vector<double> partial(static_cast<std::size_t>(nchunks), 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
      for (int c = 0; c < nchunks; ++c) {
        const int n0 = c * CHUNK;
        const int n1 = (n0 + CHUNK < N) ? (n0 + CHUNK) : N;
        double local = 0.0;
        for (int n = n0; n < n1; ++n) {
          int nN = n * N;
          for (int m = 0; m < N; ++m) {
            if (n != m) {
              Q[nN + m] = 1.0 / (1.0 + DD[nN + m] / (double)df);
              Qpow[nN + m] = pow(Q[nN + m], df);
              local += Qpow[nN + m];
            }
          }
        }
        partial[static_cast<std::size_t>(c)] = local;
      }
      sum_Q = ordered_chunk_sum(partial);
    } else {
#ifdef _OPENMP
#pragma omp parallel for reduction(+:sum_Q) schedule(static)
#endif
      for (int n = 0; n < N; n++) {
        int nN = n * N;
        for (int m = 0; m < N; m++) {
          if (n != m) {
            Q[nN + m] = 1.0 / (1.0 + DD[nN + m] / (double)df);
            Qpow[nN + m] = pow(Q[nN + m], df);
            sum_Q += Qpow[nN + m];
          }
        }
      }
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int n = 0; n < N; n++) {
        int nN = n * N;
        int nD = n * D;
        for (int m = 0; m < N; m++) {
            if (n != m) {
                int mD = m * D;
                double mult = (P[nN + m] - (Qpow[nN + m] / sum_Q)) * (Q[nN + m]);
                for (int d = 0; d < D; d++) {
                    dC[nD + d] += (Y[nD + d] - Y[mD + d]) * mult;
                }
            }
        }
    }
}


double evaluateError(double* P, double* Y, int N, int D, double df, bool verbose,
                     ExactTSNEWorkspace& ws) {
    if (ws.use_symmetric_kernel) {
      if (fused_symmetric_enabled()) {
        const int mode = csomap_reduction_mode();
        const int ROW_CHUNK = 64;
        const int nchunks = (N + ROW_CHUNK - 1) / ROW_CHUNK;
        double sum_Q = DBL_MIN;
        if (mode == 1) {
          std::vector<double> partial(static_cast<std::size_t>(nchunks), 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1)
#endif
          for (int c = 0; c < nchunks; ++c) {
            const int i0 = c * ROW_CHUNK;
            const int i1 = std::min(i0 + ROW_CHUNK, N);
            double local_sum = 0.0;
            for (int i = i0; i < i1; ++i)
              for (int j = i + 1; j < N; ++j)
                local_sum += 2.0 * pair_q_df1(Y, i, j, D);
            partial[static_cast<std::size_t>(c)] = local_sum;
          }
          sum_Q += ordered_chunk_sum(partial);
        } else {
#ifdef _OPENMP
#pragma omp parallel for reduction(+:sum_Q) schedule(static)
#endif
          for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j)
              sum_Q += 2.0 * pair_q_df1(Y, i, j, D);
        }

        double C = 0.0;
        if (mode == 1) {
          std::vector<double> partial(static_cast<std::size_t>(nchunks), 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1)
#endif
          for (int c = 0; c < nchunks; ++c) {
            const int i0 = c * ROW_CHUNK;
            const int i1 = std::min(i0 + ROW_CHUNK, N);
            double local_cost = 0.0;
            for (int i = i0; i < i1; ++i) {
              const int iN = i * N;
              const double qdiag = DBL_MIN / sum_Q;
              local_cost += P[iN + i] *
                  log((P[iN + i] + FLT_MIN) / (qdiag + FLT_MIN));
              for (int j = i + 1; j < N; ++j) {
                const double q = pair_q_df1(Y, i, j, D) / sum_Q;
                local_cost += 2.0 * P[iN + j] *
                    log((P[iN + j] + FLT_MIN) / (q + FLT_MIN));
              }
            }
            partial[static_cast<std::size_t>(c)] = local_cost;
          }
          C = ordered_chunk_sum(partial);
        } else {
#ifdef _OPENMP
#pragma omp parallel for reduction(+:C) schedule(static)
#endif
          for (int i = 0; i < N; ++i) {
            const int iN = i * N;
            const double qdiag = DBL_MIN / sum_Q;
            C += P[iN + i] *
                log((P[iN + i] + FLT_MIN) / (qdiag + FLT_MIN));
            for (int j = i + 1; j < N; ++j) {
              const double q = pair_q_df1(Y, i, j, D) / sum_Q;
              C += 2.0 * P[iN + j] *
                  log((P[iN + j] + FLT_MIN) / (q + FLT_MIN));
            }
          }
        }
        return C;
      }

      ws.ensure(N, true);
      double *Q = ws.DD;
      computeSquaredEuclideanDistance(Y, N, D, Q);

      const int mode = csomap_reduction_mode();
      const int ROW_CHUNK = 64;
      const int nchunks = (N + ROW_CHUNK - 1) / ROW_CHUNK;
      double sum_Q = DBL_MIN;

      if (mode == 1) {
        std::vector<double> partial(static_cast<std::size_t>(nchunks), 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int c = 0; c < nchunks; ++c) {
          const int i0 = c * ROW_CHUNK;
          const int i1 = std::min(i0 + ROW_CHUNK, N);
          double local = 0.0;
          for (int i = i0; i < i1; ++i) {
            const int iN = i * N;
            for (int j = i + 1; j < N; ++j) {
              const double q = 1.0 / (1.0 + Q[iN + j]);
              Q[iN + j] = q;
              Q[j * N + i] = q;
              local += 2.0 * q;
            }
          }
          partial[static_cast<std::size_t>(c)] = local;
        }
        sum_Q += ordered_chunk_sum(partial);
      } else {
#ifdef _OPENMP
#pragma omp parallel for reduction(+:sum_Q) schedule(static)
#endif
        for (int i = 0; i < N; ++i) {
          const int iN = i * N;
          for (int j = i + 1; j < N; ++j) {
            const double q = 1.0 / (1.0 + Q[iN + j]);
            Q[iN + j] = q;
            Q[j * N + i] = q;
            sum_Q += 2.0 * q;
          }
        }
      }

      double C = 0.0;
      if (mode == 1) {
        std::vector<double> partial(static_cast<std::size_t>(nchunks), 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int c = 0; c < nchunks; ++c) {
          const int i0 = c * ROW_CHUNK;
          const int i1 = std::min(i0 + ROW_CHUNK, N);
          double local = 0.0;
          for (int i = i0; i < i1; ++i) {
            const int iN = i * N;
            const double qdiag = DBL_MIN / sum_Q;
            local += P[iN + i] *
                     log((P[iN + i] + FLT_MIN) / (qdiag + FLT_MIN));
            for (int j = i + 1; j < N; ++j) {
              const double q = Q[iN + j] / sum_Q;
              const double term =
                  P[iN + j] * log((P[iN + j] + FLT_MIN) / (q + FLT_MIN));
              local += 2.0 * term;
            }
          }
          partial[static_cast<std::size_t>(c)] = local;
        }
        C = ordered_chunk_sum(partial);
      } else {
#ifdef _OPENMP
#pragma omp parallel for reduction(+:C) schedule(static)
#endif
        for (int i = 0; i < N; ++i) {
          const int iN = i * N;
          const double qdiag = DBL_MIN / sum_Q;
          C += P[iN + i] *
               log((P[iN + i] + FLT_MIN) / (qdiag + FLT_MIN));
          for (int j = i + 1; j < N; ++j) {
            const double q = Q[iN + j] / sum_Q;
            C += 2.0 * P[iN + j] *
                 log((P[iN + j] + FLT_MIN) / (q + FLT_MIN));
          }
        }
      }
      return C;
    }

    ws.ensure(N, false);
    double *DD = ws.DD;
    double *Q = ws.Q;

    if (verbose) { Rprintf("computeSquared\n"); }
    computeSquaredEuclideanDistance(Y, N, D, DD);

    if (verbose) { Rprintf("calculate Q-matrix\n"); }
    const int mode = csomap_reduction_mode();
    double sum_Q = DBL_MIN;

    if (mode == 1) {
      const int CHUNK = 64;
      const int nchunks = (N + CHUNK - 1) / CHUNK;
      std::vector<double> partial(static_cast<std::size_t>(nchunks), 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
      for (int c = 0; c < nchunks; ++c) {
        const int n0 = c * CHUNK;
        const int n1 = (n0 + CHUNK < N) ? (n0 + CHUNK) : N;
        double local = 0.0;
        for (int n = n0; n < n1; ++n) {
          int nN = n * N;
          for (int m = 0; m < N; ++m) {
            if (n != m) {
              Q[nN + m] = 1.0 / (1.0 + DD[nN + m] / (double)df);
              Q[nN + m] = pow(Q[nN + m], df);
              local += Q[nN + m];
            } else {
              Q[nN + m] = DBL_MIN;
            }
          }
        }
        partial[static_cast<std::size_t>(c)] = local;
      }
      sum_Q += ordered_chunk_sum(partial);
    } else {
#ifdef _OPENMP
#pragma omp parallel for reduction(+:sum_Q) schedule(static)
#endif
      for (int n = 0; n < N; n++) {
        int nN = n * N;
        for (int m = 0; m < N; m++) {
          if (n != m) {
            Q[nN + m] = 1.0 / (1.0 + DD[nN + m] / (double)df);
            Q[nN + m] = pow(Q[nN + m], df);
            sum_Q += Q[nN + m];
          } else Q[nN + m] = DBL_MIN;
        }
      }
    }

    if (verbose) { Rprintf("normalize Q-matrix\n"); }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < N * N; i++) Q[i] /= sum_Q;

    if (verbose) { Rprintf("sum error, to %i\n", N * N); }
    double C = .0;
    if (mode == 1) {
      const int CHUNK = 4096;
      const int nchunks = (N * N + CHUNK - 1) / CHUNK;
      std::vector<double> partial(static_cast<std::size_t>(nchunks), 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
      for (int c = 0; c < nchunks; ++c) {
        const int i0 = c * CHUNK;
        const int i1 = (i0 + CHUNK < N * N) ? (i0 + CHUNK) : (N * N);
        double local = 0.0;
        for (int n = i0; n < i1; ++n) {
          local += P[n] * log((P[n] + FLT_MIN) / (Q[n] + FLT_MIN));
        }
        partial[static_cast<std::size_t>(c)] = local;
      }
      C = ordered_chunk_sum(partial);
    } else {
#ifdef _OPENMP
#pragma omp parallel for reduction(+:C) schedule(static)
#endif
      for (int n = 0; n < N * N; n++) {
        C += P[n] * log((P[n] + FLT_MIN) / (Q[n] + FLT_MIN));
      }
    }
    return C;
}


void computeSquaredEuclideanDistance(double* X, int N, int D, double* DD) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int n = 0; n < N; ++n) {
        const double *XnD = X + n * D;
        DD[n * N + n] = 0.0;
        for (int m = n + 1; m < N; ++m) {
            const double *XmD = X + m * D;
            double dist = 0.0;
            for (int d = 0; d < D; ++d) {
                double diff = XnD[d] - XmD[d];
                dist += diff * diff;
            }
            DD[n * N + m] = dist;
            DD[m * N + n] = dist;
        }
    }
}


void zeroMean(double* X, int N, int D) {
    // Fixed small-dimension stack buffer (exact t-SNE uses no_dims=2/3 typically).
    double mean_stack[16];
    double *mean = mean_stack;
    std::vector<double> mean_heap;
    if (D > 16) {
      mean_heap.assign(static_cast<std::size_t>(D), 0.0);
      mean = mean_heap.data();
    } else {
      for (int d = 0; d < D; d++) mean[d] = 0.0;
    }

    for (int n = 0; n < N; n++) {
        int nD = n * D;
        for (int d = 0; d < D; d++) {
            mean[d] += X[nD + d];
        }
    }
    for (int d = 0; d < D; d++) {
        mean[d] /= (double) N;
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int n = 0; n < N; n++) {
        int nD = n * D;
        for (int d = 0; d < D; d++) {
            X[nD + d] -= mean[d];
        }
    }
}


double randn() {
    double x, y, radius;
    do {
        x = 2 * (rand() / ((double) RAND_MAX + 1)) - 1;
        y = 2 * (rand() / ((double) RAND_MAX + 1)) - 1;
        radius = (x * x) + (y * y);
    } while ((radius >= 1.0) || (radius == 0.0));
    radius = sqrt(-2 * log(radius) / radius);
    x *= radius;
    return x;
}
