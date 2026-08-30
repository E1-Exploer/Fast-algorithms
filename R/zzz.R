.py_state <- new.env(parent = emptyenv())
.py_state$mod <- NULL

.nichenetfast_python <- function() {
  env <- Sys.getenv("NICHENETFAST_PYTHON", unset = "")
  if (nzchar(env) && file.exists(env)) {
    return(env)
  }
  env <- Sys.getenv("RETICULATE_PYTHON", unset = "")
  if (nzchar(env) && file.exists(env)) {
    return(env)
  }
  cmds <- if (.Platform$OS.type == "windows") {
    c("python", "python3")
  } else {
    c("python3", "python")
  }
  w <- Sys.which(cmds)
  w <- unname(w[nzchar(w)])
  if (length(w)) {
    return(w[[1]])
  }
  ""
}

.onLoad <- function(libname, pkgname) {
  py <- .nichenetfast_python()
  if (nzchar(py) && file.exists(py)) {
    try(reticulate::use_python(py, required = FALSE), silent = TRUE)
  }
}

.py <- function() {
  if (!is.null(.py_state$mod)) {
    return(.py_state$mod)
  }
  pkg <- system.file("python", package = "nichenetfast")
  if (!nzchar(pkg) || !dir.exists(pkg)) {
    stop(
      "Could not find inst/python for nichenetfast. ",
      "Reinstall from source (devtools::install_github('E1-Exploer/NicheNet-Fast'))."
    )
  }
  .py_state$mod <- reticulate::import_from_path(
    "nichenetfast",
    path = pkg,
    convert = TRUE
  )
  .py_state$mod
}

#' Report whether a PyTorch CUDA backend is importable and usable.
#'
#' @return Logical scalar.
#' @export
cuda_available <- function() {
  isTRUE(.py()$activity$gpu_available())
}

#' CUDA device information.
#'
#' @return Named list with `available`, and when true `name`, `total_memory`,
#'   `index`, `torch`.
#' @export
cuda_device_info <- function() {
  .py()$activity$gpu_device_info()
}

.resolve_backend <- function(backend, n_elem) {
  backend <- match.arg(backend, c("auto", "cpu", "gpu"))
  if (backend == "auto") {
    if (isTRUE(tryCatch(cuda_available(), error = function(e) FALSE)) &&
        n_elem >= 5e6) {
      return("gpu")
    }
    return("cpu")
  }
  if (backend == "gpu" && !isTRUE(tryCatch(cuda_available(), error = function(e) FALSE))) {
    stop("backend='gpu' requested but CUDA is not available")
  }
  backend
}
