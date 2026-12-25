# Internal multiplicity adjustment for universal e-values (FWER e-Bonferroni / FDR weighted e-BH)
.adjust_evalues <- function(labels, log_e, control = c("FWER", "FDR"), alpha = 0.05,
                            method = "universal-LRT", weights = NULL) {
  control <- match.arg(control)
  m <- length(labels)
  if (m == 0L) {
    return(data.frame(feature = character(0), log_e = numeric(0), p_value = numeric(0),
                      adjusted = numeric(0), confirmed = logical(0),
                      method = character(0), control = character(0), stringsAsFactors = FALSE))
  }
  w <- if (is.null(weights)) rep(1 / m, m) else as.numeric(weights) / sum(weights)
  if (control == "FWER") {
    adj <- exp(pmin(0, -log_e - log(pmax(1e-300, w))))
    adj_name <- "weighted e-Bonferroni"
  } else {
    le_w <- log(m) + log(pmax(1e-300, w)) + log_e
    ord <- order(le_w, decreasing = TRUE)
    raw_adj <- log(m) - log(seq_len(m)) - le_w[ord]
    adj <- numeric(m)
    adj[ord] <- exp(pmin(0, rev(cummin(rev(raw_adj)))))
    adj_name <- "weighted e-BH"
  }
  data.frame(
    feature = as.character(labels),
    log_e = as.numeric(log_e),
    p_value = exp(pmin(0, -log_e)),
    adjusted = as.numeric(adj),
    confirmed = as.logical(adj <= alpha),
    method = rep(method, m),
    control = rep(paste0(control, " (", adj_name, ")"), m),
    stringsAsFactors = FALSE
  )
}

# Helper to evaluate frozen autoCluster fit on a validation dataset (sparse CSR or dense)
.eval_fit_val <- function(fit, Y_val, offset_val = NULL, weights_val = NULL, ncores = 1L) {
  if (inherits(Y_val, "sparseMatrix") && is.null(weights_val) &&
      length(unique(fit$fid_vec)) == 1L &&
      fit$fid_vec[1L] %in% c(0L, 1L, 2L, 5L, 7L, 8L, 9L)) {
    if (!inherits(Y_val, "dgCMatrix")) Y_val <- methods::as(Y_val, "dgCMatrix")
    n <- nrow(Y_val); p <- ncol(Y_val)
    off_vec <- if (is.null(offset_val)) 0.0 else as.numeric(offset_val)
    cov_id <- match(fit$cov_type, c("diagonal", "shared", "spherical")) - 1L
    return(sparse_eval_loglik_cpp(
      sp_p = Y_val@p, sp_i = Y_val@i, sp_x = Y_val@x,
      n = n, p = p, off_vec = off_vec, fid = fit$fid_vec[1L],
      cov_type = cov_id, param2 = fit$param2_vec[1L],
      pi_k = fit$pi, mu = fit$mu,
      disp = if (is.null(fit$disp)) matrix(1.0, p, fit$K) else fit$disp,
      pi0 = if (is.null(fit$pi0)) matrix(0.0, p, fit$K) else fit$pi0,
      ncores = ncores
    ))
  }
  prep <- .prepare_cluster_input(Y_val, lapply(fit$fspecs, `[[`, "f"))
  Yv <- prep$Y
  n <- nrow(Yv); p <- ncol(Yv)
  Ov <- if (is.null(offset_val)) matrix(0.0, 1L, 1L) else if (is.matrix(offset_val)) offset_val else
    if (length(offset_val) == 1L) matrix(as.numeric(offset_val), 1L, 1L) else matrix(as.numeric(offset_val), n, 1L)
  Wv <- if (is.null(weights_val)) matrix(1.0, 1L, 1L) else if (is.matrix(weights_val)) weights_val else
    if (length(weights_val) == 1L) matrix(as.numeric(weights_val), 1L, 1L) else matrix(as.numeric(weights_val), n, 1L)
  storage.mode(Ov) <- "double"; storage.mode(Wv) <- "double"
  # Harmonise diploid/multi-trial binomial counts {0..trials} with cell_loglik (y in [0,1], wt = trials)
  if (length(unique(fit$fid_vec)) == 1L && fit$fid_vec[1L] == 2L && fit$param2_vec[1L] > 1.0 + 1e-8) {
    tr <- fit$param2_vec[1L]
    ymx <- suppressWarnings(max(Yv, na.rm = TRUE))
    if (is.finite(ymx) && ymx > 1.0 + 1e-8) Yv <- Yv / tr
    Wv <- Wv * tr
  }
  eval_mixture_loglik_cpp(
    Y = Yv, O = Ov, W = Wv, fid_vec = fit$fid_vec, pi_k = fit$pi,
    mu = fit$mu,
    disp = if (is.null(fit$disp)) matrix(1.0, p, fit$K) else fit$disp,
    pi0 = if (is.null(fit$pi0)) matrix(0.0, p, fit$K) else fit$pi0,
    alpha_dm = if (is.null(fit$alpha_dm)) matrix(1.0, p, fit$K) else fit$alpha_dm,
    param2_vec = fit$param2_vec,
    cat_p_list = if (is.null(fit$cat_p)) vector("list", p) else fit$cat_p,
    cuts_list = fit$cuts_list, ncores = ncores
  )
}

#' Exact Finite-Sample Universal Inference Test for the Number of Clusters K
#'
#' Tests the composite null hypothesis \eqn{H_0: K \le K_0} against the
#' alternative \eqn{K_1 > K_0} using split-sample Universal Likelihood Ratio
#' Inference (Wasserman, Ramdas & Balakrishnan 2020):
#' \deqn{E = \frac{L_{\mathrm{val}}(\widehat\theta_{K_1,\mathrm{tr}})}{\sup_{\theta \in \mathcal{M}_{K_0}} L_{\mathrm{val}}(\theta)}.}
#' Because mixture models violate classical likelihood-ratio regularity
#' conditions (boundary singularities and label switching), classical chi-square
#' tests fail; the universal e-value satisfies \eqn{\mathbb{E}_{H_0}[E] \le 1}
#' in \emph{exact finite samples} for every family supported by
#' \code{\link{gcluster}} (Gaussian, Student-t, Poisson, NB2, ZIP, ZINB,
#' Dirichlet-Multinomial, and mixed-type tables with \code{NA}s).
#'
#' @param fit_tr A fitted \code{"autoCluster"} object trained on independent
#'   training data with \eqn{K_1} clusters.
#' @param Y_val Independent validation data matrix or data frame.
#' @param K0 Null number of clusters to test against (default \code{1L}, testing
#'   homogeneity vs. \code{fit_tr$K} clusters; or pass \code{fit_tr$K - 1L}).
#' @param offset_val Optional validation offset.
#' @param weights_val Optional validation weights.
#' @param alpha Nominal Type I error level in \code{(0, 1)} (default \code{0.05}).
#' @param nstart Number of EM starts for the null MLE on validation data.
#' @param ncores Number of OpenMP threads.
#' @return A list of class \code{"autoCluster_Ktest"} with \code{K0}, \code{K1},
#'   \code{ll_alt}, \code{ll_null}, \code{log_e}, \code{p_value}
#'   (\eqn{\min(1, 1/E)}), and \code{rejected}.
#' @examples
#' sim <- sim_cluster(n = 160, p = 12, K = 3, s = 6, family = "gaussian", sep = 2.5, seed = 1)
#' fit_tr <- gcluster(sim$Y[1:80, ], K = 3, sparse = TRUE, ncores = 1)
#' validate_K(fit_tr, sim$Y[81:160, ], K0 = 1L, ncores = 1)
#' validate_cluster_features(fit_tr, sim$Y[81:160, ], control = "FWER", ncores = 1)
#' @export
validate_K <- function(fit_tr, Y_val, K0 = 1L, offset_val = NULL,
                       weights_val = NULL, alpha = 0.05, nstart = 5L,
                       ncores = NULL) {
  stopifnot(inherits(fit_tr, "autoCluster"))
  K0 <- as.integer(K0)
  K1 <- fit_tr$K
  ncores <- .check_ncores(ncores)
  if (K1 <= K0) {
    return(structure(list(K0 = K0, K1 = K1, ll_alt = NA_real_, ll_null = NA_real_,
                          log_e = 0.0, p_value = 1.0, rejected = FALSE, alpha = alpha),
                     class = "autoCluster_Ktest"))
  }
  ev_alt <- .eval_fit_val(fit_tr, Y_val, offset_val, weights_val, ncores)
  fam_null <- if (length(unique(fit_tr$fid_vec)) == 1L) fit_tr$fspecs[[1L]]$f else lapply(fit_tr$fspecs, `[[`, "f")
  tr_null <- if (length(unique(fit_tr$fid_vec)) == 1L && fit_tr$fid_vec[1L] == 2L) {
    max(1L, as.integer(round(fit_tr$param2_vec[1L])))
  } else 1L
  fit_null <- gcluster(Y_val, K = K0, family = fam_null,
                       mode = "mixture", sparse = FALSE, cov_type = fit_tr$cov_type,
                       engine = if (!is.null(fit_tr$engine)) fit_tr$engine else "auto",
                       trials = tr_null,
                       offset = offset_val, weights = weights_val,
                       nstart = nstart, ncores = ncores, keep_data = FALSE)
  log_e <- ev_alt$loglik - fit_null$loglik
  pval <- exp(min(0, -log_e))
  structure(list(
    K0 = K0, K1 = K1, ll_alt = ev_alt$loglik, ll_null = fit_null$loglik,
    log_e = log_e, p_value = pval, rejected = (pval <= alpha), alpha = alpha
  ), class = "autoCluster_Ktest")
}

#' Split-Sample Universal Inference for Cluster-Differentiating Features
#'
#' Tests for each feature \eqn{j} whether its distribution genuinely differs
#' across the clusters discovered in \code{fit_tr} using exact finite-sample
#' universal e-values on independent validation data \code{Y_val}, controlling
#' FWER (weighted e-Bonferroni) or FDR (weighted e-BH; Wang & Ramdas 2022)
#' without post-clustering double-dipping.
#'
#' @param fit_tr A fitted \code{"autoCluster"} object from independent training data.
#' @param Y_val Independent validation dataset.
#' @param offset_val Optional validation offset.
#' @param weights_val Optional validation weights.
#' @param features Optional subset of feature names or indices to test (defaults
#'   to \code{fit_tr$selected_features} if sparse, else all features).
#' @param control \code{"FWER"} or \code{"FDR"}.
#' @param alpha Nominal error level in \code{(0, 1)}.
#' @param ncores Number of OpenMP threads.
#' @return A data frame of per-feature universal e-values, adjusted values, and
#'   confirmation flags.
#' @export
validate_cluster_features <- function(fit_tr, Y_val, offset_val = NULL,
                                      weights_val = NULL, features = NULL,
                                      control = c("FWER", "FDR"), alpha = 0.05,
                                      ncores = NULL) {
  stopifnot(inherits(fit_tr, "autoCluster"))
  control <- match.arg(control)
  ncores <- .check_ncores(ncores)
  if (all(fit_tr$fid_vec == 9L)) {
    stop("Per-feature column tests do not apply directly to row-coupled Dirichlet-Multinomial; use validate_K().")
  }
  prep <- .prepare_cluster_input(Y_val, lapply(fit_tr$fspecs, `[[`, "f"))
  Yv <- prep$Y; n <- nrow(Yv); p <- ncol(Yv)
  Ov <- if (is.null(offset_val)) matrix(0.0, 1L, 1L) else if (is.matrix(offset_val)) offset_val else
    if (length(offset_val) == 1L) matrix(as.numeric(offset_val), 1L, 1L) else matrix(as.numeric(offset_val), n, 1L)
  Wv <- if (is.null(weights_val)) matrix(1.0, 1L, 1L) else if (is.matrix(weights_val)) weights_val else
    if (length(weights_val) == 1L) matrix(as.numeric(weights_val), 1L, 1L) else matrix(as.numeric(weights_val), n, 1L)
  storage.mode(Ov) <- "double"; storage.mode(Wv) <- "double"

  ev_full <- .eval_fit_val(fit_tr, Yv, Ov, Wv, ncores)
  ll_full <- ev_full$loglik
  # Fit exact K=1 null MLE on validation data for every feature (fast closed-form!)
  null_val <- gcluster(Yv, K = 1L, family = lapply(fit_tr$fspecs, `[[`, "f"),
                       cov_type = fit_tr$cov_type, offset = Ov, weights = Wv,
                       nstart = 1L, ncores = ncores, keep_data = FALSE)

  test_idx <- if (is.null(features)) {
    if (fit_tr$sparse) which(fit_tr$active_features) else seq_len(p)
  } else if (is.character(features)) match(features, colnames(Yv)) else as.integer(features)
  test_idx <- test_idx[!is.na(test_idx) & test_idx >= 1L & test_idx <= p]

  # For each tested feature j, replace ONLY feature j in frozen fit_tr with its validation K=1 MLE
  # Because all other features remain frozen, this yields an exact composite-null e-value for H0,j!
  log_e <- numeric(length(test_idx))
  for (ii in seq_along(test_idx)) {
    j <- test_idx[ii]
    mu_d <- fit_tr$mu; disp_d <- fit_tr$disp; pi0_d <- fit_tr$pi0; cat_d <- fit_tr$cat_p
    mu_d[j, ] <- null_val$mu[j, 1L]
    if (!is.null(disp_d)) disp_d[j, ] <- null_val$disp[j, 1L]
    if (!is.null(pi0_d))  pi0_d[j, ]  <- null_val$pi0[j, 1L]
    if (!is.null(cat_d) && fit_tr$fid_vec[j] == 10L) {
      cp0 <- null_val$cat_p[[j]][, 1L]
      cat_d[[j]] <- matrix(cp0, length(cp0), fit_tr$K)
    }
    ev_j <- eval_mixture_loglik_cpp(
      Y = Yv, O = Ov, W = Wv, fid_vec = fit_tr$fid_vec, pi_k = fit_tr$pi,
      mu = mu_d,
      disp = if (is.null(disp_d)) matrix(1.0, p, fit_tr$K) else disp_d,
      pi0 = if (is.null(pi0_d)) matrix(0.0, p, fit_tr$K) else pi0_d,
      alpha_dm = matrix(1.0, p, fit_tr$K),
      param2_vec = fit_tr$param2_vec,
      cat_p_list = if (is.null(cat_d)) vector("list", p) else cat_d,
      cuts_list = fit_tr$cuts_list, ncores = ncores
    )
    log_e[ii] <- ll_full - ev_j$loglik
  }
  .adjust_evalues(colnames(Yv)[test_idx], log_e, control = control, alpha = alpha,
                  method = "split-universal-LRT")
}

#' Exact Poisson Count-Thinning Post-Clustering Inference (No Double-Dipping)
#'
#' Solves the post-clustering differential-expression double-dipping problem
#' (Gao, Bien & Witten 2024; Neufeld et al. 2024) on a \emph{single} Poisson
#' count matrix (e.g., single-cell RNA-seq counts) by binomial count thinning:
#' \eqn{Y_{\mathrm{tr}} \sim \mathrm{Binomial}(Y, \rho)} and independent
#' \eqn{Y_{\mathrm{val}} = Y - Y_{\mathrm{tr}}}. Clusters observations on
#' \eqn{Y_{\mathrm{tr}}}, then tests both cluster existence (\eqn{K} vs 1) and
#' cluster-differentiating genes on \eqn{Y_{\mathrm{val}}} via exact universal
#' e-values with FWER or FDR control.
#'
#' @param Y Nonnegative integer count matrix (\code{n x p}).
#' @param train_frac Thinning fraction \eqn{\rho \in (0, 1)} (default \code{0.5}).
#' @param offset Optional log exposure / library-size offset.
#' @param control \code{"FWER"} or \code{"FDR"} for per-feature confirmation.
#' @param alpha Nominal error level in \code{(0, 1)}.
#' @param seed Random seed.
#' @param ... Additional arguments passed to \code{\link{gcluster}} (e.g.,
#'   \code{K}, \code{K_max}, \code{sparse = TRUE}, \code{ncores}).
#' @return A list with \code{fit} (clustering on \eqn{Y_{\mathrm{tr}}}),
#'   \code{K_test} (universal test of \eqn{K} vs 1), \code{feature_tests},
#'   and \code{confirmed_features}.
#' @examples
#' sim <- sim_cluster(n = 140, p = 12, K = 3, s = 6, family = "poisson", sep = 2.0, seed = 2)
#' res <- confirm_thinning_clusters(sim$Y, train_frac = 0.5, K = 3, sparse = TRUE,
#'                                  control = "FWER", ncores = 1)
#' res$confirmed_features
#' @export
confirm_thinning_clusters <- function(Y, train_frac = 0.5, offset = NULL,
                                      control = c("FWER", "FDR"), alpha = 0.05,
                                      seed = 1L, ...) {
  control <- match.arg(control)
  Ym <- as.matrix(Y)
  if (any(Ym < 0, na.rm = TRUE) || any(Ym != floor(Ym), na.rm = TRUE)) {
    stop("confirm_thinning_clusters() requires nonnegative integer counts.")
  }
  stopifnot(train_frac > 0, train_frac < 1)
  n <- nrow(Ym); p <- ncol(Ym)
  set.seed(seed)
  Y_tr <- matrix(NA_real_, n, p, dimnames = dimnames(Ym))
  fin <- is.finite(Ym)
  Y_tr[fin] <- stats::rbinom(sum(fin), as.integer(Ym[fin]), train_frac)
  Y_val <- Ym - Y_tr
  ratio <- (1.0 - train_frac) / train_frac

  off_tr <- if (is.null(offset)) NULL else offset + log(train_frac)
  off_val <- if (is.null(offset)) matrix(log(ratio), 1L, 1L) else offset + log(1.0 - train_frac)

  fit_tr <- gcluster(Y_tr, family = stats::poisson(), offset = off_tr, ...)
  # Rescale frozen Poisson intensities to validation count scale
  fit_val_proxy <- fit_tr
  if (is.null(offset)) {
    # off_val already carries log((1-rho)/rho), so mu stays on Y_tr scale!
    off_use <- matrix(log(ratio), 1L, 1L)
  } else {
    off_use <- off_val
  }
  k_test <- validate_K(fit_val_proxy, Y_val, K0 = 1L, offset_val = off_use, alpha = alpha)
  f_tests <- if (fit_tr$K > 1L) {
    validate_cluster_features(fit_val_proxy, Y_val, offset_val = off_use,
                              control = control, alpha = alpha)
  } else {
    .adjust_evalues(character(0), numeric(0), control = control, alpha = alpha)
  }
  f_tests$method <- "poisson-thinning-universal"
  list(fit = fit_tr, K_test = k_test, feature_tests = f_tests,
       confirmed_features = f_tests$feature[f_tests$confirmed],
       train_frac = train_frac)
}

#' Exact Gaussian Data-Fission Post-Clustering Inference
#'
#' Splits a single continuous Gaussian matrix \eqn{Y} with known variance
#' \code{dispersion} into two strictly independent copies
#' \eqn{Y_{\mathrm{tr}} = Y + \gamma Z} and
#' \eqn{Y_{\mathrm{val}} = Y - \gamma^{-1} Z} (Leiner et al. 2023; Neufeld
#' et al. 2024), clusters \eqn{Y_{\mathrm{tr}}}, and runs exact universal
#' validation for \eqn{K} and differentiating features on \eqn{Y_{\mathrm{val}}}.
#'
#' @param Y Numeric matrix (\code{n x p}).
#' @param dispersion Known positive noise variance (scalar or length-\code{p}).
#' @param gamma Fission parameter (\code{1} = 50/50 Fisher information split).
#' @param control \code{"FWER"} or \code{"FDR"}.
#' @param alpha Nominal error level in \code{(0, 1)}.
#' @param seed Random seed.
#' @param ... Additional arguments passed to \code{\link{gcluster}}.
#' @return A list with \code{fit}, \code{K_test}, \code{feature_tests}, and
#'   \code{confirmed_features}.
#' @examples
#' sim <- sim_cluster(n = 140, p = 12, K = 3, s = 6, family = "gaussian", sep = 2.5, seed = 3)
#' res <- cluster_fission(sim$Y, dispersion = 1.0, K = 3, sparse = TRUE,
#'                        control = "FWER", ncores = 1)
#' res$confirmed_features
#' @export
cluster_fission <- function(Y, dispersion, gamma = 1.0,
                            control = c("FWER", "FDR"), alpha = 0.05,
                            seed = 1L, ...) {
  control <- match.arg(control)
  Ym <- as.matrix(Y); n <- nrow(Ym); p <- ncol(Ym)
  phi <- rep_len(as.numeric(dispersion), p)
  stopifnot(all(phi > 0), gamma > 0)
  set.seed(seed)
  Z <- sweep(matrix(stats::rnorm(n * p), n, p), 2L, sqrt(phi), "*")
  Y_tr <- Ym + gamma * Z
  Y_val <- Ym - (1.0 / gamma) * Z
  phi_val <- phi * (1.0 + 1.0 / gamma^2)

  fit_tr <- gcluster(Y_tr, family = stats::gaussian(), ...)
  fit_proxy <- fit_tr
  fit_proxy$disp <- matrix(phi_val, p, fit_tr$K)
  k_test <- validate_K(fit_proxy, Y_val, K0 = 1L, alpha = alpha)
  f_tests <- if (fit_tr$K > 1L) {
    validate_cluster_features(fit_proxy, Y_val, control = control, alpha = alpha)
  } else {
    .adjust_evalues(character(0), numeric(0), control = control, alpha = alpha)
  }
  f_tests$method <- "gaussian-fission-universal"
  list(fit = fit_tr, K_test = k_test, feature_tests = f_tests,
       confirmed_features = f_tests$feature[f_tests$confirmed], gamma = gamma)
}
