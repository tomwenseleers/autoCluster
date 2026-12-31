#' @keywords internal
#' @useDynLib autoCluster, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom stats gaussian poisson binomial Gamma inverse.gaussian quasipoisson quasibinomial
#' @importFrom Matrix Matrix sparseMatrix
#' @example examples/autoCluster-package.R
"_PACKAGE"

.check_ncores <- function(ncores = NULL) {
  if (is.null(ncores)) {
    n <- suppressWarnings(tryCatch(parallel::detectCores(logical = FALSE), error = function(e) 1L))
    if (is.na(n) || n < 1L) n <- 1L
    if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))) n <- min(n, 2L)
    return(as.integer(n))
  }
  max(1L, as.integer(ncores))
}
