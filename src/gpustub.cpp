/*
 * Stub used when CUDA support is not compiled in (no nvcc / no GPU toolkit).
 * Provides the same C symbols as gpukernel.cu so Rmytsne.cpp builds and runs
 * unchanged; the GPU path simply reports unavailable and the exact CPU
 * (OpenMP) backend is used. In CUDA builds (CSOMAP_HAVE_CUDA) this unit is
 * empty because gpukernel.cu provides the real symbols.
 */

#include <cstring>

#ifndef CSOMAP_HAVE_CUDA

extern "C" int csomap_cuda_available() { return 0; }

extern "C" const char* csomap_cuda_last_error() {
    return "CUDA support not compiled into this build";
}

extern "C" int csomap_cuda_device_info(char* /*name*/, int /*name_len*/,
                                       int* /*cc_major*/, int* /*cc_minor*/,
                                       long long* /*total_mem*/) {
    return 1;
}

extern "C" int runExactTSNE_cuda(const double* /*P*/, int /*N*/, int /*D*/,
                                 double* /*Y*/, int /*no_dims*/,
                                 int /*rand_seed*/, int /*skip_random_init*/,
                                 int /*max_iter*/, int /*mom_switch_iter*/,
                                 double /*momentum*/, double /*final_momentum*/,
                                 double* /*costs*/, double /*df*/,
                                 double /*max_step_norm*/, int /*verbose*/,
                                 double* /*uY_inout*/, double* /*gains_inout*/,
                                 int /*start_iter*/) {
    return -1000;  // signal "unavailable"; caller falls back to CPU backend
}

#endif  // !CSOMAP_HAVE_CUDA
