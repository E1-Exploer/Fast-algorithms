// Bridge between Rcpp and the CUDA backend (gpukernel.cu) or its stub
// (gpustub.cpp). Kept in a separate translation unit so that .cu files are
// never parsed by the host-only Rcpp compiler driver.
//
// Modified in 2026 for CSOmapR exact CUDA optimization.

#include <Rcpp.h>
#include <cstring>

extern "C" {
int csomap_cuda_available();
const char* csomap_cuda_last_error();
int csomap_cuda_device_info(char* name, int name_len, int* cc_major,
                            int* cc_minor, long long* total_mem);
int runExactTSNE_cuda(const double* P, int N, int D, double* Y, int no_dims,
                      int rand_seed, int skip_random_init, int max_iter,
                      int mom_switch_iter, double momentum, double final_momentum,
                      double* costs, double df, double max_step_norm,
                      int verbose, double* uY_inout, double* gains_inout,
                      int start_iter);
}

//' Report whether a CUDA exact t-SNE backend is compiled and usable.
//'
//' @return logical scalar.
//' @export
// [[Rcpp::export]]
bool cuda_available() { return csomap_cuda_available() == 1; }

//' Describe the active CUDA device (name, compute capability, memory).
//'
//' @return character scalar; NA when CUDA is unavailable.
//' @export
// [[Rcpp::export]]
Rcpp::CharacterVector cuda_device_info() {
    if (csomap_cuda_available() != 1) {
        return Rcpp::CharacterVector::create(NA_STRING);
    }
    char name[256];
    int major = 0, minor = 0;
    long long mem = 0;
    if (csomap_cuda_device_info(name, sizeof(name), &major, &minor, &mem) != 0) {
        return Rcpp::CharacterVector::create(NA_STRING);
    }
    char out[512];
    std::snprintf(out, sizeof(out), "%s (sm_%d%d, %.1f GiB)", name, major,
                  minor, (double)mem / (1024.0 * 1024.0 * 1024.0));
    return Rcpp::CharacterVector::create(out);
}
