/*
 * Copyright (c) 2014, Laurens van der Maaten (Delft University of Technology)
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the conditions in mytsne.cpp are
 * met. See mytsne.cpp for the complete license notice and disclaimer.
 *
 * Modified in 2026 for CSOmapR exact CPU/OpenMP optimization.
 */
#ifndef TSNE_H
#define TSNE_H

#include <cstddef>
#include <vector>

static inline double sign(double x) { return (x == .0 ? .0 : (x < .0 ? -1.0 : 1.0)); }

struct ExactTSNEWorkspace {
    double *DD;
    double *Q;
    double *Qpow;
    std::size_t nn;
    bool use_symmetric_kernel;
    std::vector<double> gradient_partials;
    ExactTSNEWorkspace();
    explicit ExactTSNEWorkspace(int N);
    ~ExactTSNEWorkspace();
    ExactTSNEWorkspace(const ExactTSNEWorkspace&) = delete;
    ExactTSNEWorkspace& operator=(const ExactTSNEWorkspace&) = delete;
    // compact=true allocates one N x N buffer (df=1 symmetric kernel);
    // compact=false allocates DD/Q/Qpow for the general-df fallback.
    void ensure(int N, bool compact = false);
};

// Reduction mode: 0 = fast OpenMP reduction, 1 = reproducible fixed-chunk ordered merge
int csomap_reduction_mode();
int csomap_omp_threads();

int runExactTSNE(double* P, int N, int D, double* Y, int no_dims, int rand_seed,
            bool skip_random_init, int max_iter, int mom_switch_iter,
            double momentum, double final_momentum,
            double* costs, double df, double max_step_norm, bool verbose,
            double* uY_inout = nullptr, double* gains_inout = nullptr,
            int start_iter = 0, bool write_progress_files = false);

void computeExactGradient(double* P, double* Y, int N, int D, double* dC, double df,
                          ExactTSNEWorkspace& ws);
double evaluateError(double* P, double* Y, int N, int D, double df, bool verbose,
                     ExactTSNEWorkspace& ws);
void zeroMean(double* X, int N, int D);
void computeSquaredEuclideanDistance(double* X, int N, int D, double *DD);

double randn();

#endif
