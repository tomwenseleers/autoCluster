#' @keywords internal
#' @useDynLib autoCluster, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom stats gaussian poisson binomial Gamma inverse.gaussian quasipoisson quasibinomial
#' @importFrom Matrix Matrix sparseMatrix
#' @example examples/autoCluster-package.R
"_PACKAGE"

.check_ncores <- function(ncores = NULL) {
  if (is.null(ncores)) return(.hpc_available_cores())
  max(1L, as.integer(ncores))
}
