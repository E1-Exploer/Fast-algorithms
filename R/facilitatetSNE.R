
load_FItSNE = function(path2fast_tsneR = NULL){
  source(path2fast_tsneR)
}

#' Wrapper function for FItSNE: fast_tsne.R 
#' 
#' @param path2fast_tsneR a string specify the fast_tsne.R from FIt-SNE
#' @param fast_tsne_path a string specify the path of executable binary fast_tsne
#' @param ... arguments passed to the sourced FIt-SNE wrapper
#' @param verbose Print running infos for debugging.                                                                                                                        
#' @export
#' 
run_tSNE = function(path2fast_tsneR = NULL,
                    fast_tsne_path = NULL,
                    verbose = T, ...) {
  load_FItSNE(path2fast_tsneR)
  args = list(...)
  
  args$dims = ifelse(is.null(args$dims), 2, args$dims)
  args$perplexity = ifelse(is.null(args$perplexity), 30, args$perplexity)
  args$theta = ifelse(is.null(args$theta), 0.5, args$theta)
  args$max_iter = ifelse(is.null(args$max_iter), 1000, args$max_iter)
  args$fft_not_bh = ifelse(is.null(args$fft_not_bh), FALSE, args$fft_not_bh)
  args$ann_not_vptree = ifelse(is.null(args$ann_not_vptree), TRUE, args$ann_not_vptree)
  args$stop_early_exag_iter = ifelse(is.null(args$stop_early_exag_iter),
                                     250,
                                     args$stop_early_exag_iter)
  args$exaggeration_factor = ifelse(is.null(args$exaggeration_factor),
                                    1,
                                    args$exaggeration_factor)
  args$no_momentum_during_exag = ifelse(is.null(args$no_momentum_during_exag),
                                        FALSE,
                                        args$no_momentum_during_exag)
  args$start_late_exag_iter = ifelse(is.null(args$start_late_exag_iter),
                                     -1 ,
                                     args$start_late_exag_iter)
  args$late_exag_coeff = ifelse(is.null(args$late_exag_coeff), -1, args$late_exag_coeff)
  args$mom_switch_iter = ifelse(is.null(args$mom_switch_iter), 250 , args$mom_switch_iter)
  args$momentum = ifelse(is.null(args$momentum), 0.5 , args$momentum)
  args$final_momentum = ifelse(is.null(args$final_momentum), 0.8 , args$final_momentum)
  args$learning_rate = ifelse(is.null(args$learning_rate), 'auto', args$learning_rate)
  args$n_trees = ifelse(is.null(args$n_trees), 50 , args$n_trees)
  args$search_k = ifelse(is.null(args$search_k),-1 , args$search_k)
  args$rand_seed = ifelse(is.null(args$rand_seed),-1, args$rand_seed)
  args$nterms = ifelse(is.null(args$nterms), 3 , args$nterms)
  args$intervals_per_integer = ifelse(is.null(args$intervals_per_integer),
                                      1 ,
                                      args$intervals_per_integer)
  args$min_num_intervals = ifelse(is.null(args$min_num_intervals), 50 , args$min_num_intervals)
  args$K = ifelse(is.null(args$K),-1 , args$K)
  args$sigma = ifelse(is.null(args$sigma),-30 , args$sigma)
  args$initialization = ifelse(is.null(args$initialization), 'random', args$initialization)
  args$max_step_norm = ifelse(is.null(args$max_step_norm), 5, args$max_step_norm)
  # args$data_path = ifelse(is.null(args$data_path), NULL , args$data_path)
  # args$result_path = ifelse(is.null(args$result_path), NULL, args$result_path)
  # args$load_affinities = ifelse(is.null(args$load_affinities), NULL, args$load_affinities)
  # args$fast_tsne_path = ifelse(is.null(args$fast_tsne_path), NULL , args$fast_tsne_path)
  args$nthreads = ifelse(is.null(args$nthreads), 0 , args$nthreads)
  # args$perplexity_list = ifelse(is.null(args$perplexity_list), NULL , args$perplexity_list)
  args$get_costs = ifelse(is.null(args$get_costs), FALSE , args$get_costs)
  args$df = ifelse(is.null(args$df), 1.0, args$df)
  
  if (!is.null(args$load_affinities)) {
    # regarded input X as precomputed affinity matrix and output as the fast_tsne requested
    if (args$load_affinities == "precomputed") {
      if (is.null(args$X)) {
        stop("Empty data slot.")
      }
      if (args$theta == 0) {
        # only support exact tSNE
        if (verbose) {
          message(paste0("Saving affinity matrix to:", "P.dat"))
        }
        f <- file("P.dat", "wb")
        writeBin(as.numeric(args$X), f)
        close(f)
        args$load_affinities = "load" # rewrite for passing to fast_tsne
      } else {
       
        # row_P = ones([size(P,1)+1,1],'uint32');
        # col_P = ones([1,1],'uint32');
        # val_P = zeros([1,1], 'double');
        # k = 0;
        # for i = 1:size(P,1)
        #   row_P(i, 1) = k;
        #   for j = 1:size(P,1)
        #     if P(i,j) ~= 0 
        #       col_P(k+1, 1) = j;
        #       val_P(k+1, 1) = P(i, j);
        #       k = k+1;
        #     end
        #   end
        # end
        # row_P(size(P,1)+1,1) = k;
        
        if (verbose) {
          message(paste0("Saving affinity matrix to:", "val/row/col_P.dat"))
        }
        P = args$X
        
        min_P = min(P) # min_P can be specified in the future, to be modified
        num_notZero = sum(P > min_P) # the minimum values were ignored and recognized as zero
        row_P = rep(0L, nrow(P) + 1)
        col_P = rep(0L, num_notZero)
        val_P = rep(0, num_notZero)
        
        k = 0
        for(i in 1:nrow(P)){
          row_P[i] = k
          for(j in 1:ncol(P)){
            if(P[i,j] != min_P){
              col_P[k] = j
              val_P[k] = P[i, j]
              k = k+1
            }
          }
        }
        row_P[i+1] = k
        
        row_P = as.integer(row_P)
        col_P = as.integer(col_P)
        
        # write .dat
        f <- file("P_row.dat", "wb")
        writeBin(row_P, f)
        close(f)
        
        f <- file("P_col.dat", "wb")
        writeBin(col_P, f)
        close(f)
        
        f <- file("P_val.dat", "wb")
        writeBin(val_P, f)
        close(f)
        
        args$load_affinities = "load"
      }
    }
  }
  args$fast_tsne_path = fast_tsne_path
  
  out = do.call(get("fftRtsne", mode = "function"), args)
}


#' Run exact tsne, wrapper for integrated Exact TSNE calculation cpp
#' 
#' @param X affinity matrix to input
#' @param no_dims integer; Output dimensionality; Default = 3
#' @param verbose logical; Whether to print out debug information; Default = TRUE
#' @param max_iter integer; maximum iteration; Default = 1000
#' @param Y_in optional user-defined initial coordinates
#' @param rand_seed integer; random seed default = -1, set by time.
#' @param max_step_norm Maximum distance that a point is allowed to move on one iteration. Larger steps are clipped to this value. 
#' This prevents possible instabilities during gradient descent. Set to -1 to switch it off. (Default: 5) #' 
#' @param mom_switch_iter Numeric; (Default: 250)
#' @param momentum numeric; (Default 0.5)
#' @param final_momentum numeric; (Default 0.8)
#' @param df Degree of freedom of t-distribution, must be greater than 0. Values smaller than 1 correspond to heavier tails, 
#' which can often resolve substructure in the embedding. See Kobak et al. (2019) for details. Default is 1.0
#' @param uY_in optional optimizer velocity state for checkpoint resume
#' @param gains_in optional optimizer gain state for checkpoint resume
#' @param start_iter completed iteration count for checkpoint resume
#' @param return_optimizer_state return velocity and gain matrices
#' @param write_progress_files write legacy intermediate coordinate files
#' @param backend character; "auto" (default: CUDA if available, else OpenMP
#'   CPU), "cpu" (force OpenMP CPU), or "gpu" (error if CUDA unavailable)
#' @useDynLib CSOmapR
#' @import Rcpp
#' @export
#' 
runExactTSNE_R = function(
    X, no_dims = 3L, verbose = TRUE, max_iter = 1000L, Y_in = NULL,
    rand_seed = -1L, max_step_norm = 5, mom_switch_iter = 250L,
    momentum = 0.5, final_momentum = 0.8, df = 1,
    uY_in = NULL, gains_in = NULL, start_iter = 0L,
    return_optimizer_state = FALSE, write_progress_files = FALSE,
    backend = "auto") {
  init <- !is.null(Y_in)
  if (!init) Y_in <- matrix(0, 1, 1)
  if (verbose) loginfo("Now calculating exact TSNE")
  out <- runExactTSNE_wrapper(
    X = X, no_dims = as.integer(no_dims), verbose = isTRUE(verbose),
    max_iter = as.integer(max_iter), Y_in = Y_in, init = init,
    rand_seed = as.integer(rand_seed), skip_random_init = init,
    max_step_norm = max_step_norm,
    mom_switch_iter = as.integer(mom_switch_iter), momentum = momentum,
    final_momentum = final_momentum, df = df, uY_in = uY_in,
    gains_in = gains_in, start_iter = as.integer(start_iter),
    return_optimizer_state = isTRUE(return_optimizer_state),
    write_progress_files = isTRUE(write_progress_files),
    backend = backend
  )
  if (verbose) loginfo("Calculation done!")
  out$Y = t(out$Y)
  if (!is.null(out$uY)) out$uY = t(out$uY)
  if (!is.null(out$gains)) out$gains = t(out$gains)
  return(out)
}
