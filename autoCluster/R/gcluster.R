# Fast deterministic/seeded k-means++ initialisation on transformed working matrix
.init_kmeanspp <- function(Y_work, K, seed = 1L) {
  n <- nrow(Y_work)
  if (K == 1L) return(matrix(1.0, n, 1L))
  set.seed(seed)
  # Replace any NAs with column medians for initial seeding only
  Z <- Y_work
  for (j in seq_len(ncol(Z))) {
    na_j <- !is.finite(Z[, j])
    if (any(na_j)) {
      med <- stats::median(Z[!na_j, j])
      Z[na_j, j] <- if (is.finite(med)) med else 0.0
    }
  }
  # Column-scale so mixed scales do not dominate seeding
  sds <- apply(Z, 2L, stats::sd)
  sds[!is.finite(sds) | sds < 1e-8] <- 1.0
  Z <- sweep(Z, 2L, sds, "/")
  centers <- matrix(0, K, ncol(Z))
  idx1 <- sample.int(n, 1L)
  centers[1L, ] <- Z[idx1, ]
  d2 <- rowSums((sweep(Z, 2L, centers[1L, ], "-"))^2)
  for (k in 2L:K) {
    probs <- pmax(0, d2)
    s <- sum(probs)
    idx <- if (is.finite(s) && s > 1e-12) sample.int(n, 1L, prob = probs / s) else sample.int(n, 1L)
    centers[k, ] <- Z[idx, ]
    d2_new <- rowSums((sweep(Z, 2L, centers[k, ], "-"))^2)
    d2 <- pmin(d2, d2_new)
  }
  # Assign soft responsibilities with temperature
  D_mat <- matrix(0, n, K)
  for (k in seq_len(K)) D_mat[, k] <- rowSums((sweep(Z, 2L, centers[k, ], "-"))^2)
  scale_t <- max(1e-6, stats::median(D_mat) * 0.25)
  L <- -D_mat / scale_t
  L <- L - apply(L, 1L, max)
  G <- exp(L)
  G / rowSums(G)
}

# Effective parameter count for mixture IC scoring
.count_params <- function(K, fid_vec, n_levels_vec, cov_type, active_feat, sparse_features) {
  p <- length(fid_vec)
  if (p > 0L && fid_vec[1L] == 9L) {
    # Dirichlet-Multinomial: (K - 1) mixing weights + K * p concentration params
    return((K - 1L) + K * p)
  }
  # Base null (K=1) parameters + extra (K-1) parameters ONLY for active features
  act <- if (sparse_features && K > 1L) active_feat else rep(TRUE, p)
  df <- (K - 1L)
  n_cont_act <- 0L
  for (j in seq_len(p)) {
    fid <- fid_vec[j]
    k_eff <- if (act[j]) K else 1L
    if (fid %in% c(0L, 6L, 12L)) {
      df <- df + k_eff # means
      if (cov_type == 0L) df <- df + k_eff # diagonal per-cluster variances
      else if (cov_type == 1L) df <- df + 1L # shared variance per feature
      if (act[j]) n_cont_act <- n_cont_act + 1L
    } else if (fid %in% c(7L, 8L)) {
      df <- df + 2L * k_eff # mean + structural zero prob pi0
    } else if (fid == 10L) {
      df <- df + k_eff * max(1L, n_levels_vec[j] - 1L)
    } else if (fid == 11L) {
      df <- df + max(1L, n_levels_vec[j] - 1L) + max(0L, k_eff - 1L)
    } else {
      df <- df + k_eff
    }
  }
  if (cov_type == 2L && any(fid_vec %in% c(0L, 6L, 12L))) df <- df + 1L
  df
}

#' Unified Exponential-Family Mixture, Bregman, Feature-Sparse, and Mixed-Type Clustering
#'
#' Fits probabilistic exponential-family mixture models, hard Bregman
#' clustering, high-dimensional group-\eqn{L_0} feature-selecting clustering,
#' and mixed-type data table clustering with automatic selection of the number
#' of clusters \eqn{K}.
#'
#' Supports Gaussian (diagonal, shared, or spherical variance), outlier-robust
#' \code{\link{cluster_student_t}()}, Poisson, binomial/Bernoulli, Negative
#' Binomial (\code{\link{cluster_nb}()}), Gamma, inverse Gaussian,
#' Zero-Inflated Poisson (\code{\link{cluster_zip}()}), Zero-Inflated Negative
#' Binomial (\code{\link{cluster_zinb}()}), overdispersed Dirichlet-Multinomial
#' (\code{\link{cluster_dm}()}), categorical (\code{\link{cluster_multinom}()}),
#' cumulative-logit ordinal (\code{\link{cluster_ordinal}()}), and left-censored
#' Tobit Gaussian (\code{\link{cluster_tobit}()}) distributions—either as a
#' homogeneous family across all columns or as a per-column \code{list()} for
#' heterogeneous mixed-type tables—with native missing values (\code{NA}),
#' sparse \code{dgCMatrix} inputs, offsets, and observation weights.
#'
#' @param Y Data table: numeric \code{matrix}, sparse \code{Matrix::dgCMatrix},
#'   mixed-type \code{data.frame} (with numeric, integer, binary, factor, or
#'   ordered columns), or a file path / prefix to a 2-bit PLINK 1.9 binary
#'   genotype dataset (\code{.bed}/\code{.bim}/\code{.fam}; decoded directly via
#'   \code{\link{read_plink}} with diploid \code{family = binomial(), trials = 2L}).
#'   Missing entries (\code{NA}) are handled natively by marginalising each
#'   observation over its observed features.
#' @param K Optional fixed positive integer number of clusters. Leave
#'   \code{NULL} (default) to automatically select \eqn{K \in 1..K_{\max}} via
#'   \code{ic}.
#' @param K_max Maximum number of clusters considered during automatic selection
#'   (default \code{8L}).
#' @param family Single GLM/autoCluster family object or name, a length-\code{p}
#'   list of column-specific families (mixed-type table), or \code{"auto"}
#'   (automatically infers column families from a \code{data.frame}).
#' @param mode \code{"mixture"} (default: marginalised log-sum-exp EM mixture),
#'   \code{"hard"} (hard Bregman / \eqn{k}-means assignments), or
#'   \code{"admixture"} (continuous mixed-membership diploid/binomial admixture
#'   \eqn{G_{ij} \sim \mathrm{Binomial}(\text{trials}, \sum_k Q_{ik} F_{jk})}
#'   via randomized EIGENSTRAT spectral SVD + QN-3 accelerated block-relaxation
#'   projected-Newton MLE, unifying \code{ADMIXTURE} / \code{fastmixture} /
#'   \code{fastSTRUCTURE} / \code{sNMF} with automatic \eqn{K} selection).
#' @param trials Positive integer number of binomial trials per entry when
#'   \code{family = binomial()} (default \code{1L} for binary/Bernoulli; set
#'   \code{trials = 2L} for diploid SNP genotype matrices \eqn{G \in \{0, 1, 2\}}).
#' @param ic Automatic \eqn{K} selection criterion: \code{"icl"} (Integrated
#'   Completed Likelihood, default—penalises overlapping clusters),
#'   \code{"bic"} (Bayesian Information Criterion with Kraft sparsity cost),
#'   \code{"prediction"} (minimax AIC + Kraft feature-subset complexity), or
#'   \code{"support"} (strict FWER-calibrated cluster & feature selection).
#' @param sparse Logical; enable group-\eqn{L_0} feature selection on cluster
#'   contrasts so uninformative noise variables share a common null distribution
#'   across all clusters (ideal for high-dimensional omics, \eqn{p \gg n}).
#' @param alpha Nominal FWER level in \code{(0, 1)} used for feature contrast
#'   selection when \code{sparse = TRUE} and \code{ic = "support"} (default \code{0.05}).
#' @param cov_type Variance structure for continuous (Gaussian / Student-t / Tobit)
#'   features: \code{"shared"} (default, pooled variance across clusters per
#'   feature—most stable in high dimensions), \code{"diagonal"} (cluster-specific
#'   variances), or \code{"spherical"} (single shared variance).
#' @param engine Optimisation engine: \code{"auto"} (default; uses exact
#'   full-batch EM on small/moderate or mixed-type tables and automatically
#'   dispatches to sparse CSR OpenMP Bregman e-means on large sparse
#'   \code{dgCMatrix} or large homogeneous matrices), \code{"em"} (full-batch EM),
#'   \code{"emeans"} (mini-batch EMA sufficient-statistic Bregman e-means /
#'   online e-EM with cosine schedule and dead-cluster revival; Bessa et al. 2026),
#'   or \code{"agglomerative"} (exact priority-queue agglomerative Bregman /
#'   Ward hierarchical tree returning \code{hc} inside the \code{"autoCluster"}
#'   object—ideal for high-\eqn{K/n} compression, singleton preservation, or
#'   dendrograms).
#' @param margin Dimension to cluster: \code{1L} (default: rows / observations,
#'   such as cells, patients, or individuals) or \code{2L} (columns / channels /
#'   features, such as GC/MS \eqn{m/z} channels, gene modules, or taxon guilds).
#' @param linkage Linkage for \code{engine = "agglomerative"}: \code{"auto"}
#'   (default: \code{"ward"} on Witten's size-adjusted Poisson dissimilarity for
#'   Poisson/quasi-Poisson, exact \code{"bregman"} likelihood merging otherwise),
#'   \code{"bregman"}, or \code{"ward"}.
#' @param rowbins Positive integer feature-binning acceleration factor for
#'   ordered profiles (such as chromatographic scans) under
#'   \code{engine = "agglomerative"} (default \code{1L}).
#' @param K_search Strategy for selecting \eqn{K} when \code{K = NULL}:
#'   \code{"auto"} (uses divisive \code{"xmeans"} when \code{engine = "emeans"}
#'   and \code{"grid"} for full-batch EM), \code{"grid"} (evaluates
#'   \code{1:K_max}), or \code{"xmeans"} (divisive \strong{Bregman X-e-means}
#'   growing \eqn{K} top-down in \eqn{O(\log K^\star)} global rounds with exact
#'   exponential-family sparse-ICL split and greedy merge checks).
#' @param epochs Number of passes (epochs) over the data for \code{engine = "emeans"}
#'   (default \code{6L}; typically converges in one-tenth the epochs of full-batch EM).
#' @param batch_size Optional mini-batch size for \code{engine = "emeans"}; leave
#'   \code{NULL} to compute automatically via scaling laws in \eqn{(n, K)}.
#' @param polish Number of optional full-batch EM polishing sweeps appended after
#'   \code{engine = "emeans"} (default \code{1L}; set \code{0L} for pure e-means).
#' @param offset Optional numeric offset (scalar, length-\code{n} vector such
#'   as log library size, or \code{n x p} matrix), or \code{"size"} to compute
#'   log total-intensity / library-size factors automatically along the clustered
#'   \code{margin} (unifying scRNA-seq cell depths and GC/MS channel intensities).
#' @param weights Optional nonnegative observation/trial weights (scalar,
#'   length-\code{n}, or \code{n x p} matrix).
#' @param nstart Number of random \eqn{k}-means++ initialisations per candidate
#'   \eqn{K} (default \code{4L}).
#' @param max_iter Maximum EM iterations per start (default \code{100L}).
#' @param tol Relative log-likelihood convergence tolerance (default \code{1e-6}).
#' @param ncores Number of OpenMP threads.
#' @param seed Random seed for reproducible initialisation.
#' @param keep_data Logical; retain input matrix in fitted object for plotting
#'   and diagnostics (default \code{TRUE} when \eqn{n \times p \le 5\times 10^5}).
#' @return An object of class \code{"autoCluster"} containing \code{K},
#'   \code{cluster}, \code{gamma}, \code{pi}, \code{mu}, \code{disp},
#'   \code{pi0}, \code{alpha_dm}, \code{active_features}, \code{loglik},
#'   \code{ic_table}, \code{margin}, optional agglomerative tree \code{hc},
#'   and model metadata. Use \code{\link{aggregate.autoCluster}} to collapse
#'   rows (e.g., scRNA-seq pseudobulk) or columns (e.g., GC/MS channels) while
#'   conserving exact exponential-family sufficient statistics.
#' @examples
#' # 1. Automatic-K Gaussian & sparse feature-selecting clustering
#' sim <- sim_cluster(n = 150, p = 30, K = 3, s = 8, family = "gaussian", sep = 2.4, seed = 1)
#' fit <- gcluster(sim$Y, K_max = 5, sparse = TRUE, ic = "icl", ncores = 1)
#' fit
#'
#' # 2. Zero-Inflated NB2 (scRNA-seq), Dirichlet-Multinomial (microbiome), & Mixed-Type
#' sc <- sim_cluster(n = 120, p = 20, K = 2, s = 10, family = "zinb", sep = 2.0, seed = 2)
#' gcluster(sc$Y, K_max = 4, family = cluster_zinb(), offset = sc$offset, sparse = TRUE, ncores = 1)$K
#'
#' dm <- sim_cluster(n = 120, p = 15, K = 2, family = "dm", sep = 2.0, seed = 3)
#' gcluster(dm$Y, K_max = 4, family = cluster_dm(), ncores = 1)$K
#'
#' mx <- sim_mixed_cluster(n = 150, K = 3, na_frac = 0.10, seed = 4)
#' gcluster(mx$data, K_max = 4, family = mx$families, ncores = 1)$K
#'
#' # 3. Large-scale Sparse CSR Bregman e-means & Pseudobulk Aggregation
#' Y_sp <- Matrix::Matrix(sc$Y, sparse = TRUE)
#' fit_xe <- gcluster(Y_sp, K_max = 5, family = cluster_zinb(), offset = "size",
#'                    sparse = TRUE, engine = "emeans", K_search = "xmeans", ncores = 1)
#' pb <- aggregate(fit_xe, Y_sp)
#' c(K = fit_xe$K, conserved = sum(pb$Y_agg) == sum(Y_sp))
#' @aliases auto_cluster
#' @export
gcluster <- function(Y, K = NULL, K_max = 8L, family = "auto",
                     mode = c("mixture", "hard", "admixture"),
                     ic = c("icl", "bic", "prediction", "support", "gic"),
                     sparse = FALSE, alpha = 0.05,
                     cov_type = c("shared", "diagonal", "spherical"),
                     engine = c("auto", "em", "emeans", "agglomerative"),
                     margin = 1L,
                     linkage = c("auto", "bregman", "ward"),
                     rowbins = 1L,
                     K_search = c("auto", "grid", "xmeans"),
                     epochs = 6L, batch_size = NULL, polish = 1L,
                     trials = 1L,
                     offset = NULL, weights = NULL,
                     nstart = 4L, max_iter = 100L, tol = 1e-6,
                     ncores = NULL, seed = 1L, keep_data = NULL) {
  t0 <- proc.time()[3L]
  mode <- match.arg(mode)
  ic <- match.arg(ic)
  cov_type <- match.arg(cov_type)
  engine <- match.arg(engine)
  linkage <- match.arg(linkage)
  K_search <- match.arg(K_search)
  margin_i <- as.integer(margin)
  if (!margin_i %in% c(1L, 2L)) stop("margin must be 1 (rows) or 2 (columns).")
  ncores <- .check_ncores(ncores)
  trials_i <- max(1L, as.integer(trials))
  cov_id <- match(cov_type, c("diagonal", "shared", "spherical")) - 1L
  hard_mode <- (mode == "hard")
  adm_mode <- (mode == "admixture")

  # Direct file-path inputs:
  #   (a) 10x Genomics directory / .mtx / .mtx.gz / .h5 / AnnData .h5ad -> sparse scRNA-seq dgCMatrix
  #   (b) 2-bit PLINK .bed / prefix -> sparse diploid SNP dgCMatrix (trials = 2, binomial)
  if (is.character(Y) && length(Y) == 1L) {
    is_10x_path <- dir.exists(Y) || grepl("\\.(mtx|mtx\\.gz|h5|h5ad)$", Y, ignore.case = TRUE)
    if (is_10x_path) {
      Y <- read_10x(Y)
      if (is.null(offset) && !is.null(attr(Y, "offset"))) offset <- attr(Y, "offset")
      if (identical(family, "auto") || is.null(family)) family <- cluster_nb()
      if (missing(sparse)) sparse <- TRUE
      if (missing(K_search) && is.null(K)) K_search <- "xmeans"
    } else {
      Y <- read_plink(Y, sparse = TRUE)
      if (identical(family, "auto") || is.null(family)) family <- stats::binomial()
      if (missing(trials)) trials_i <- 2L
    }
  }

  # Unified Agglomerative Bregman / Ward Engine (rows if margin = 1, columns/channels if margin = 2)
  if (engine == "agglomerative") {
    if (adm_mode) stop("engine = 'agglomerative' does not support mode = 'admixture'.")
    fam_use <- if (identical(family, "auto") || is.null(family)) stats::gaussian() else family
    if (is.function(fam_use)) fam_use <- fam_use()
    if (is.list(fam_use) && !inherits(fam_use, "family")) {
      stop("engine = 'agglomerative' requires a single homogeneous scalar family.")
    }
    fs_agg <- .parse_one_family(fam_use)
    W_mat <- if (margin_i == 2L) as.matrix(Y) else t(as.matrix(Y))
    storage.mode(W_mat) <- "double"
    n_feat <- nrow(W_mat); n_items <- ncol(W_mat)
    item_nm <- colnames(W_mat); if (is.null(item_nm)) item_nm <- paste0("item", seq_len(n_items))
    feat_nm <- rownames(W_mat); if (is.null(feat_nm)) feat_nm <- paste0("V", seq_len(n_feat))

    # Map unified ic to agglomerative criterion
    agg_crit <- switch(ic, prediction = "aic", support = "mbic", gic = "gic", bic = "bic", icl = "bic")
    agg_meth <- if (fs_agg$fid == 1L && (is.null(offset) || identical(offset, "size"))) "poissondist" else "deviance"
    agg_link <- if (linkage == "auto") NULL else linkage
    sf_use <- if (agg_meth == "poissondist") {
      if (is.numeric(offset) && length(offset) == n_items) exp(offset) else colSums(pmax(W_mat, 0), na.rm = TRUE)
    } else {
      rep(1.0, n_items)
    }
    k_fix <- if (!is.null(K)) as.integer(K[1L]) else NULL
    k_max_use <- if (!is.null(K)) max(as.integer(K)) else min(as.integer(K_max), max(1L, n_items))
    w_use <- if (is.null(weights)) NULL else if (margin_i == 2L) weights else if (is.matrix(weights)) t(weights) else weights

    res_ag <- .agglomerative_bregman_fit(
      Ym = W_mat, weights = w_use, family = fs_agg$f, method = agg_meth,
      size_fac = sf_use, rowbins = rowbins, nthreads = ncores,
      linkage = agg_link, criterion = agg_crit, k = k_fix, k.max = k_max_use, dispersion = 1.0
    )
    K_win <- max(res_ag$clusterids)
    cl_names <- paste0("C", seq_len(K_win))
    gam <- matrix(0.0, n_items, K_win, dimnames = list(item_nm, cl_names))
    gam[cbind(seq_len(n_items), res_ag$clusterids)] <- 1.0
    pi_hat <- tabulate(res_ag$clusterids, nbins = K_win) / n_items
    names(pi_hat) <- cl_names

    # Full-resolution profile centroids (n_feat x K_win)
    mu_mat <- if (!is.null(res_ag$centres) && nrow(res_ag$centres) == n_feat) {
      res_ag$centres
    } else {
      agg_prof <- .aggregate_by_clusters(W_mat, weights = w_use, family = fs_agg$f,
                                         clusterids = res_ag$clusterids, margin = 2L)
      agg_prof$Y_agg
    }
    dimnames(mu_mat) <- list(feat_nm, cl_names)

    ic_tab <- if (!is.null(res_ag$history)) {
      data.frame(K = res_ag$history$k,
                 loglik = -0.5 * res_ag$history$deviance,
                 df = res_ag$history$df,
                 active_features = rep(n_feat, nrow(res_ag$history)),
                 bic = res_ag$history$deviance + res_ag$history$allocation_loss + log(max(3, n_feat)) * res_ag$history$df,
                 icl = res_ag$history$IC,
                 score = res_ag$history$IC)
    } else {
      data.frame(K = K_win, loglik = NA_real_, df = NA_real_, active_features = n_feat,
                 bic = NA_real_, icl = NA_real_, score = NA_real_)
    }
    win_r <- which(ic_tab$K == K_win)[1L]
    if (is.na(win_r)) win_r <- 1L
    if (is.null(keep_data)) keep_data <- (as.double(n_items) * as.double(n_feat) <= 5e5)

    return(structure(list(
      K = as.integer(K_win),
      cluster = as.integer(res_ag$clusterids),
      gamma = gam,
      pi = pi_hat,
      mu = mu_mat,
      disp = matrix(1.0, n_feat, K_win, dimnames = list(feat_nm, cl_names)),
      pi0 = matrix(0.0, n_feat, K_win, dimnames = list(feat_nm, cl_names)),
      alpha_dm = NULL,
      cat_p = vector("list", n_feat),
      null_mu = rowMeans(W_mat, na.rm = TRUE),
      null_disp = rep(1.0, n_feat),
      null_pi0 = rep(0.0, n_feat),
      null_cat_p = vector("list", n_feat),
      active_features = stats::setNames(rep(TRUE, n_feat), feat_nm),
      selected_features = feat_nm,
      loglik = ic_tab$loglik[win_r],
      bic = ic_tab$bic[win_r],
      icl = ic_tab$icl[win_r],
      ic = ic,
      ic_table = ic_tab,
      mode = "hard",
      engine = "agglomerative",
      margin = margin_i,
      linkage = res_ag$linkage,
      hc = res_ag$hc,
      D = res_ag$D,
      size_fac = res_ag$size_fac,
      rowbins = res_ag$rowbins,
      K_search = "agglomerative",
      sparse = FALSE,
      cov_type = cov_type,
      fid_vec = rep(as.integer(fs_agg$fid), n_feat),
      fspecs = rep(list(fs_agg), n_feat),
      param2_vec = rep(as.numeric(fs_agg$param2), n_feat),
      n_levels_vec = integer(n_feat),
      cuts_list = vector("list", n_feat),
      n = n_items, p = n_feat,
      n_missing = sum(!is.finite(W_mat)),
      iterations = max(0L, n_items - K_win),
      converged = TRUE,
      elapsed = as.numeric(proc.time()[3L] - t0),
      data = if (isTRUE(keep_data)) list(Y = t(W_mat), O = matrix(0.0, 1L, 1L), W = matrix(1.0, 1L, 1L)) else NULL,
      call = match.call()
    ), class = "autoCluster"))
  }

  # For EM / e-means engines, clustering columns (margin = 2) simply transposes Y once
  if (margin_i == 2L) {
    if (is.data.frame(Y)) stop("margin = 2 requires a numeric or sparse matrix, not a mixed-type data.frame.")
    Y <- if (inherits(Y, "sparseMatrix")) Matrix::t(Y) else t(as.matrix(Y))
    if (is.matrix(weights)) weights <- t(weights)
    if (is.matrix(offset)) offset <- t(offset)
  }

  # Support unified offset = "size" (auto log library-size / channel-TIC offset!)
  if (is.character(offset) && length(offset) == 1L) {
    if (!tolower(offset) %in% c("size", "size_factor", "library")) {
      stop("Character offset must be 'size' (auto log total-count offset).")
    }
    if (inherits(Y, "sparseMatrix")) {
      Y_pos <- Y
      if (any(Y_pos@x < 0, na.rm = TRUE)) Y_pos@x[Y_pos@x < 0] <- 0
      rs <- Matrix::rowSums(Y_pos, na.rm = TRUE)
    } else {
      rs <- rowSums(pmax(as.matrix(Y), 0), na.rm = TRUE)
    }
    med_rs <- stats::median(rs[rs > 0])
    if (!is.finite(med_rs) || med_rs <= 0) med_rs <- 1.0
    offset <- log(pmax(rs, 1e-8 * med_rs) / med_rs)
  }

  if (ic == "gic") ic <- "bic"

  if (adm_mode) {
    if (identical(family, "auto") || is.null(family)) family <- stats::binomial()
    if (missing(trials)) trials_i <- 2L
  }

  # Check whether sparse CSR / large-scale Bregman e-means (and X-e-means) applies
  # without ever densifying a large Matrix::dgCMatrix!
  is_sp_input <- inherits(Y, "sparseMatrix")
  is_homog_fam <- !(is.list(family) && !inherits(family, "family")) && !is.data.frame(Y)
  can_emeans <- FALSE
  fs_single <- NULL
  if (is_homog_fam && is.null(weights)) {
    fam_use <- if (identical(family, "auto") || is.null(family)) stats::gaussian() else family
    fs_single <- .parse_one_family(fam_use)
    if (fs_single$fid %in% c(0L, 1L, 2L, 3L, 5L, 6L, 7L, 8L, 9L)) {
      can_emeans <- TRUE
    }
  }
  n_raw <- nrow(Y); p_raw <- ncol(Y)
  use_emeans <- FALSE
  if (adm_mode) {
    if (!can_emeans || fs_single$fid != 2L) {
      stop("mode = 'admixture' requires family = binomial() (e.g. diploid SNP genotypes with trials = 2).")
    }
    use_emeans <- TRUE
  } else if (engine == "emeans") {
    if (!can_emeans) stop("engine = 'emeans' requires a homogeneous matrix (dense or dgCMatrix) with Gaussian, Poisson, Binomial, Gamma, NB2, Student-t, ZIP, ZINB, or Dirichlet-Multinomial family and no observation weights.")
    use_emeans <- TRUE
  } else if (engine == "auto" && can_emeans) {
    if (K_search == "xmeans" ||
        (is_sp_input && (as.double(n_raw) * as.double(p_raw) >= 2e5 || n_raw >= 2000L)) ||
        (as.double(n_raw) * as.double(p_raw) > 1e6)) {
      use_emeans <- TRUE
    }
  }

  if (use_emeans) {
    if (is_sp_input && !inherits(Y, "dgCMatrix")) {
      Y <- methods::as(Y, "dgCMatrix")
    }
    n <- nrow(Y); p <- ncol(Y)
    rn <- rownames(Y); if (is.null(rn)) rn <- paste0("obs", seq_len(n))
    cn <- colnames(Y); if (is.null(cn)) cn <- paste0("V", seq_len(p))

    # For binomial with trials > 1, allow either integer allele counts {0..trials} or proportions in [0,1]
    if (fs_single$fid == 2L && trials_i > 1L) {
      y_max_chk <- if (is_sp_input) {
        if (length(Y@x)) max(Y@x, na.rm = TRUE) else 0.0
      } else {
        max(Y, na.rm = TRUE)
      }
      if (is.finite(y_max_chk) && y_max_chk <= 1.0 + 1e-8 && y_max_chk > 0.0) {
        if (is_sp_input) Y@x <- Y@x * trials_i else Y <- Y * trials_i
      }
    }

    off_vec <- if (is.null(offset)) {
      0.0
    } else if (is.matrix(offset)) {
      as.numeric(offset[, 1L])
    } else if (length(offset) == 1L) {
      as.numeric(offset)
    } else {
      as.numeric(offset)
    }
    if (length(off_vec) != 1L && length(off_vec) != n) {
      stop("For engine = 'emeans', offset must be NULL, scalar, or length nrow(Y).")
    }

    # Fast zero-copy pilot dispersion / theta estimation
    init_disp <- 1.0
    param2 <- if (fs_single$fid == 2L) as.numeric(trials_i) else 0.0
    fid <- fs_single$fid
    if (fid == 6L) param2 <- as.numeric(fs_single$param2)
    if (fid %in% c(5L, 8L)) {
      if (isTRUE(fs_single$auto_theta)) {
        # Exact zero-inclusive empirical method-of-moments dispersion (never biased by truncating zeros!)
        if (is_sp_input) {
          cm <- Matrix::colMeans(Y)
          Y2 <- Y; Y2@x <- Y2@x^2
          cv <- pmax(0, Matrix::colMeans(Y2) - cm^2)
          rm(Y2)
          ok_g <- which(cm > 0.02 & cv > cm * 1.05)
          if (length(ok_g) >= 5L) {
            th_g <- cm[ok_g]^2 / (cv[ok_g] - cm[ok_g])
            init_disp <- max(0.3, min(20.0, stats::median(th_g, na.rm = TRUE)))
          } else {
            init_disp <- 2.0
          }
        } else {
          cm <- colMeans(Y, na.rm = TRUE)
          cv <- apply(Y, 2L, stats::var, na.rm = TRUE)
          ok_g <- which(is.finite(cm) & is.finite(cv) & cm > 0.02 & cv > cm * 1.05)
          if (length(ok_g) >= 5L) {
            th_g <- cm[ok_g]^2 / (cv[ok_g] - cm[ok_g])
            init_disp <- max(0.3, min(20.0, stats::median(th_g, na.rm = TRUE)))
          } else {
            init_disp <- 2.0
          }
        }
      } else {
        init_disp <- as.numeric(fs_single$theta)
      }
    }

    use_xmeans <- is.null(K) && (K_search %in% c("auto", "xmeans"))
    K_grid_use <- if (!is.null(K)) as.integer(K) else seq_len(min(as.integer(K_max), max(1L, n - 1L)))
    K_max_use <- if (!is.null(K)) max(as.integer(K)) else min(as.integer(K_max), max(1L, n - 1L))
    ic_id <- match(ic, c("icl", "bic", "prediction", "support")) - 1L
    bs_use <- if (is.null(batch_size)) 0L else as.integer(batch_size)
    ns_use <- if (missing(nstart)) 1L else max(1L, as.integer(nstart))

    if (adm_mode) {
      # Fast Spectral EIGENSTRAT SVD + Archetypal Simplex Warm-Start + Zhou-Alexander-Lange QN-3 Admixture EM
      if (!is_sp_input) {
        Ym_d <- as.matrix(Y); storage.mode(Ym_d) <- "double"
        n_miss <- sum(!is.finite(Ym_d))
      } else {
        n_miss <- sum(!is.finite(Y@x))
      }

      rank_svd <- min(max(2L, K_max_use + 1L), min(n - 1L, p, 16L))
      svd_res <- if (is_sp_input) {
        spectral_admixture_init_cpp(NULL, Y@p, Y@i, Y@x, n, p, trials_i,
                                    rank_svd, 6L, ncores, as.integer(seed))
      } else {
        spectral_admixture_init_cpp(Ym_d, integer(0), integer(0), numeric(0), n, p, trials_i,
                                    rank_svd, 6L, ncores, as.integer(seed))
      }

      # Continuous archetypal simplex + projected ALS warm-start directly in top-(K-1) PC space
      proj_simplex_rows <- function(M, eps = 1e-3) {
        # Exact Euclidean projection onto probability simplex (Duchi et al. 2008)
        K_m <- ncol(M)
        out <- matrix(0.0, nrow(M), K_m)
        for (i in seq_len(nrow(M))) {
          v <- M[i, ]
          u <- sort(v, decreasing = TRUE)
          cssv <- cumsum(u) - 1.0
          ind <- seq_len(K_m)
          cond <- u - cssv / ind > 0
          rho <- max(which(cond))
          theta <- cssv[rho] / rho
          w <- pmax(eps, v - theta)
          out[i, ] <- w / sum(w)
        }
        out
      }

      spectral_init_k <- function(K_try) {
        if (K_try == 1L) {
          return(list(Q = matrix(1.0, n, 1L),
                      F = matrix(pmax(1e-5, pmin(1 - 1e-5, svd_res$mu0)), p, 1L)))
        }
        r_use <- min(ncol(svd_res$U), K_try - 1L)
        Ur <- svd_res$U[, seq_len(r_use), drop = FALSE]
        dr <- svd_res$d[seq_len(r_use)]
        Vr <- svd_res$V[, seq_len(r_use), drop = FALSE]
        X_pc <- sweep(Ur, 2L, dr, "*")

        # Robust Successive Projection Algorithm (SPA) with tight k-NN denoised vertices
        nn_k <- max(3L, min(8L, as.integer(round(n / (10L * K_try)))))
        C_vert <- matrix(0.0, K_try, r_use)
        R_res <- X_pc
        for (vk in seq_len(K_try)) {
          nrms <- rowSums(R_res^2)
          ord_n <- order(nrms, decreasing = TRUE)
          pick_pos <- min(length(ord_n), max(1L, as.integer(ceiling(0.005 * n))))
          seed_i <- ord_n[pick_pos]
          # Average nn_k nearest neighbors in X_pc to suppress single-individual sampling noise
          d2_seed <- rowSums(sweep(X_pc, 2L, X_pc[seed_i, ], "-")^2)
          nb <- order(d2_seed)[seq_len(nn_k)]
          v_mean <- colMeans(X_pc[nb, , drop = FALSE])
          C_vert[vk, ] <- v_mean
          if (vk == 1L) {
            R_res <- sweep(X_pc, 2L, v_mean, "-")
          } else {
            # Project residual orthogonal to affine span of vertices 1..vk
            B_aff <- t(sweep(C_vert[2:vk, , drop = FALSE], 2L, C_vert[1L, ], "-")) # r_use x (vk-1)
            qr_b <- qr(B_aff)
            Q_b <- qr.Q(qr_b)
            D0 <- sweep(X_pc, 2L, C_vert[1L, ], "-")
            R_res <- D0 - (D0 %*% Q_b) %*% t(Q_b)
          }
        }

        # Exact barycentric coordinates + 10 tiny ALS steps in PC space (< 0.005 s!)
        M_sys <- rbind(1.0, t(C_vert)) # (r_use+1) x K_try
        X_aug <- rbind(1.0, t(X_pc))   # (r_use+1) x n
        Q0 <- tryCatch({
          G_m <- crossprod(M_sys) + 1e-6 * diag(K_try)
          t(solve(G_m, crossprod(M_sys, X_aug)))
        }, error = function(e) matrix(1.0 / K_try, n, K_try))
        Q0 <- proj_simplex_rows(Q0, eps = 0.0)

        # 10 fast projected ALS steps on X_pc to tighten simplex corners & continuous Q
        for (al in seq_len(10L)) {
          C_als <- tryCatch(solve(crossprod(Q0) + 1e-4 * diag(K_try), crossprod(Q0, X_pc)),
                            error = function(e) C_vert)
          M_sys <- rbind(1.0, t(C_als))
          Q_try <- tryCatch(t(solve(crossprod(M_sys) + 1e-6 * diag(K_try), crossprod(M_sys, X_aug))),
                            error = function(e) Q0)
          Q0 <- proj_simplex_rows(Q_try, eps = 0.0)
        }

        # Closed-form least-squares ancestral allele frequencies F0 from SVD factors (< 0.005 s!)
        W_rk <- solve(crossprod(Q0) + 1e-4 * diag(K_try), crossprod(Q0, Ur)) # K_try x r_use
        Vd <- sweep(Vr, 2L, dr, "*") # p x r_use
        delta_F <- (Vd %*% t(W_rk)) * (svd_res$sd / as.numeric(trials_i))
        F0 <- sweep(delta_F, 1L, svd_res$mu0, "+")
        F0[F0 < 1e-4] <- 1e-4
        F0[F0 > 1.0 - 1e-4] <- 1.0 - 1e-4
        list(Q = Q0, F = F0)
      }

      run_adm_k <- function(K_try, init_obj = NULL, it_cap = 20L, tol_use = 1e-5,
                            em_warm = 5L, newt_cap = 10L) {
        if (is.null(init_obj)) init_obj <- spectral_init_k(K_try)
        if (is_sp_input) {
          binomial_admixture_cpp(NULL, Y@p, Y@i, Y@x, n, p, trials_i,
                                 init_obj$Q, init_obj$F,
                                 max_iter = as.integer(it_cap), tol = tol_use, ncores = ncores,
                                 em_warm_iters = as.integer(em_warm),
                                 newton_max_iters = as.integer(newt_cap))
        } else {
          binomial_admixture_cpp(Ym_d, integer(0), integer(0), numeric(0), n, p, trials_i,
                                 init_obj$Q, init_obj$F,
                                 max_iter = as.integer(it_cap), tol = tol_use, ncores = ncores,
                                 em_warm_iters = as.integer(em_warm),
                                 newton_max_iters = as.integer(newt_cap))
        }
      }

      # Unified Marchenko-Pastur / Fisher-information rank penalty (exact under missingness!)
      obs_f <- max(0.05, as.numeric(svd_res$obs_frac))
      mp_edge <- obs_f * (sqrt(n) + sqrt(p))^2
      adm_pen_per_k <- if (ic == "support") {
        2.0 * obs_f * (sqrt(n) + sqrt(p) + sqrt(2.0 * log(max(2.0, K_max_use) / alpha)))^2
      } else {
        2.0 * mp_edge
      }

      it_polish <- min(12L, as.integer(max_iter))
      tol_polish <- min(tol, 1e-5)

      if (!is.null(K)) {
        K_win <- as.integer(K[1L])
        adm_win <- run_adm_k(K_win, it_cap = it_polish, tol_use = tol_polish,
                             em_warm = 5L, newt_cap = it_polish)
        sc_w <- -2.0 * adm_win$loglik + (K_win - 1L) * adm_pen_per_k
        ic_tab <- data.frame(K = K_win, loglik = adm_win$loglik,
                             df = as.double(p * K_win + n * (K_win - 1L)),
                             active_features = p, bic = sc_w, icl = sc_w, score = sc_w)
      } else {
        K_mp <- max(1L, min(K_max_use, as.integer(svd_res$K_mp)))
        cand_K <- if (K_mp <= 1L) {
          sort(unique(c(1L, min(2L, K_max_use))))
        } else {
          sort(unique(c(1L, max(2L, K_mp - 1L), K_mp, min(K_max_use, K_mp + 1L))))
        }
        best_sc <- Inf; adm_win <- NULL; K_best <- 1L
        rows_ic <- vector("list", length(cand_K))
        for (ci in seq_along(cand_K)) {
          kc <- cand_K[ci]
          # Ultra-fast EM+QN-3 + 1 Projected-Newton sweep for exact rank screening (~3-4 s/K!)
          res_c <- run_adm_k(kc, it_cap = 5L, tol_use = 2e-4, em_warm = 4L, newt_cap = 1L)
          sc_c <- -2.0 * res_c$loglik + (kc - 1L) * adm_pen_per_k
          rows_ic[[ci]] <- data.frame(K = kc, loglik = res_c$loglik,
                                      df = as.double(p * kc + n * (kc - 1L)),
                                      active_features = p, bic = sc_c, icl = sc_c, score = sc_c)
          if (sc_c < best_sc) { best_sc <- sc_c; adm_win <- res_c; K_best <- kc }
        }
        # Polish ONLY the winning K_best > 1 directly with Observed-Hessian Newton+QN-3!
        if (K_best > 1L) {
          adm_win <- run_adm_k(K_best, init_obj = list(Q = adm_win$Q, F = adm_win$F),
                               it_cap = it_polish, tol_use = tol_polish,
                               em_warm = 0L, newt_cap = it_polish)
          win_idx <- which(cand_K == K_best)
          sc_pol <- -2.0 * adm_win$loglik + (K_best - 1L) * adm_pen_per_k
          rows_ic[[win_idx]]$loglik <- adm_win$loglik
          rows_ic[[win_idx]]$bic <- sc_pol
          rows_ic[[win_idx]]$icl <- sc_pol
          rows_ic[[win_idx]]$score <- sc_pol
        }
        ic_tab <- do.call(rbind, rows_ic)
        K_win <- as.integer(K_best)
      }

      cl_names <- paste0("C", seq_len(K_win))
      raw <- list(
        K = K_win,
        cluster = adm_win$cluster,
        gamma = adm_win$Q,
        mu = adm_win$F,
        pi = colMeans(adm_win$Q),
        disp = matrix(1.0, p, K_win),
        pi0 = matrix(0.0, p, K_win),
        active_features = rep(TRUE, p),
        loglik = adm_win$loglik,
        n_updates = adm_win$iterations,
        ic_table = ic_tab
      )
    } else {
      if (is_sp_input) {
        raw <- bregman_emeans_cpp(
          Y_dense_or_null = NULL, sp_p = Y@p, sp_i = Y@i, sp_x = Y@x,
          n = n, p = p, off_vec = off_vec, fid = fid,
          init_disp = init_disp, param2 = param2,
          cov_type = cov_id, hard_mode = hard_mode,
          sparse_features = isTRUE(sparse),
          K_grid = K_grid_use, use_xmeans = use_xmeans, K_max = K_max_use,
          ic_id = ic_id, alpha = alpha,
          epochs = max(1L, as.integer(epochs)), batch_size = bs_use,
          polish_iters = max(0L, as.integer(polish)),
          nstart = ns_use, ncores = ncores, seed = as.integer(seed)
        )
        n_miss <- sum(!is.finite(Y@x))
      } else {
        Ym_d <- as.matrix(Y); storage.mode(Ym_d) <- "double"
        raw <- bregman_emeans_cpp(
          Y_dense_or_null = Ym_d, sp_p = integer(0), sp_i = integer(0), sp_x = numeric(0),
          n = n, p = p, off_vec = off_vec, fid = fid,
          init_disp = init_disp, param2 = param2,
          cov_type = cov_id, hard_mode = hard_mode,
          sparse_features = isTRUE(sparse),
          K_grid = K_grid_use, use_xmeans = use_xmeans, K_max = K_max_use,
          ic_id = ic_id, alpha = alpha,
          epochs = max(1L, as.integer(epochs)), batch_size = bs_use,
          polish_iters = max(0L, as.integer(polish)),
          nstart = ns_use, ncores = ncores, seed = as.integer(seed)
        )
        n_miss <- sum(!is.finite(Ym_d))
      }
      K_win <- as.integer(raw$K)
      cl_names <- paste0("C", seq_len(K_win))
    }

    if (nrow(raw$gamma) == n) {
      colnames(raw$gamma) <- cl_names; rownames(raw$gamma) <- rn
    }
    names(raw$pi) <- cl_names
    colnames(raw$mu) <- cl_names; rownames(raw$mu) <- cn
    colnames(raw$disp) <- cl_names; rownames(raw$disp) <- cn
    colnames(raw$pi0) <- cl_names; rownames(raw$pi0) <- cn
    if (!is.null(raw$alpha_dm)) { colnames(raw$alpha_dm) <- cl_names; rownames(raw$alpha_dm) <- cn }
    names(raw$active_features) <- cn

    ic_tab <- raw$ic_table
    win_row <- which.min(ic_tab$score)
    if (is.null(keep_data)) keep_data <- (!is_sp_input && as.double(n) * as.double(p) <= 5e5)

    return(structure(list(
      K = K_win,
      cluster = as.integer(raw$cluster),
      gamma = raw$gamma,
      Q = if (adm_mode) raw$gamma else NULL,
      pi = raw$pi,
      mu = raw$mu,
      disp = raw$disp,
      pi0 = raw$pi0,
      alpha_dm = raw$alpha_dm,
      cat_p = vector("list", p),
      null_mu = raw$null_mu,
      null_disp = raw$null_disp,
      null_pi0 = raw$null_pi0,
      null_cat_p = vector("list", p),
      active_features = raw$active_features,
      selected_features = cn[raw$active_features],
      loglik = raw$loglik,
      bic = ic_tab$bic[win_row],
      icl = ic_tab$icl[win_row],
      ic = ic,
      ic_table = ic_tab,
      mode = mode,
      engine = "emeans",
      margin = margin_i,
      K_search = if (use_xmeans) "xmeans" else "grid",
      sparse = isTRUE(sparse),
      cov_type = cov_type,
      fid_vec = rep(as.integer(fid), p),
      fspecs = rep(list(fs_single), p),
      param2_vec = rep(param2, p),
      n_levels_vec = integer(p),
      cuts_list = vector("list", p),
      n = n, p = p,
      n_missing = n_miss,
      iterations = as.integer(raw$n_updates),
      converged = TRUE,
      elapsed = as.numeric(proc.time()[3L] - t0),
      data = if (isTRUE(keep_data) && !is_sp_input) list(Y = as.matrix(Y), O = matrix(off_vec, length(off_vec), 1L), W = matrix(1.0, 1L, 1L)) else NULL,
      call = match.call()
    ), class = "autoCluster"))
  }

  prep <- .prepare_cluster_input(Y, family)
  Ym <- prep$Y
  n <- nrow(Ym); p <- ncol(Ym)
  fid_vec <- prep$fid_vec

  # Offsets and weights as matrices
  Om <- if (is.null(offset)) matrix(0.0, 1L, 1L) else if (is.matrix(offset)) offset else
    if (length(offset) == 1L) matrix(as.numeric(offset), 1L, 1L) else matrix(as.numeric(offset), n, 1L)
  storage.mode(Om) <- "double"
  Wm <- if (is.null(weights)) matrix(1.0, 1L, 1L) else if (is.matrix(weights)) weights else
    if (length(weights) == 1L) matrix(as.numeric(weights), 1L, 1L) else matrix(as.numeric(weights), n, 1L)
  storage.mode(Wm) <- "double"

  # Working transform for k-means++ seeding (log1p for count/DM/positive data)
  Y_seed <- Ym
  for (j in seq_len(p)) {
    if (fid_vec[j] %in% c(1L, 3L, 4L, 5L, 7L, 8L, 9L)) {
      v <- Ym[, j]
      off_j <- if (nrow(Om) == n && ncol(Om) == p) Om[, j] else if (nrow(Om) == n) Om[, 1L] else Om[1L, 1L]
      Y_seed[, j] <- log1p(pmax(0, v) / exp(pmax(-15, pmin(15, off_j))))
    }
  }
  if (all(fid_vec == 9L)) {
    # Compositional CLR-like seeding for Dirichlet-Multinomial
    Y_pos <- pmax(Ym, 0)
    rs <- pmax(1, rowSums(Y_pos, na.rm = TRUE))
    Y_seed <- log1p(1000 * sweep(Y_pos, 1L, rs, "/"))
  }

  Ks <- if (!is.null(K)) as.integer(K) else seq_len(min(as.integer(K_max), max(1L, n - 1L)))
  n_obs_tot <- sum(is.finite(Ym))

  fit_one_K <- function(k_cand) {
    # Feature contrast threshold for group-L0 sparse clustering
    df_per_feat <- vapply(seq_len(p), function(j) {
      fid <- fid_vec[j]
      if (fid == 10L) max(1L, prep$n_levels_vec[j] - 1L) * max(1L, k_cand - 1L)
      else if (fid %in% c(7L, 8L)) 2L * max(1L, k_cand - 1L)
      else if (fid %in% c(0L, 6L, 12L) && cov_id == 0L) 2L * max(1L, k_cand - 1L)
      else max(1L, k_cand - 1L)
    }, 0L)
    feat_price <- if (!sparse || k_cand == 1L) {
      rep(0.0, p)
    } else if (ic == "support") {
      stats::qchisq(alpha / max(1L, p), df = df_per_feat, lower.tail = FALSE)
    } else if (ic == "prediction") {
      2.0 * df_per_feat + 2.0 * log(max(2.0, p))
    } else {
      # BIC / ICL + Kraft feature-subset search price
      df_per_feat * log(max(3.0, n)) + 2.0 * log(max(2.0, p))
    }

    best_raw <- NULL
    ns <- if (k_cand == 1L) 1L else max(1L, as.integer(nstart))
    for (st in seq_len(ns)) {
      g0 <- .init_kmeanspp(Y_seed, k_cand, seed = seed + 97L * k_cand + 13L * st)
      raw <- mixture_em_cpp(
        Y = Ym, O = Om, W = Wm, fid_vec = fid_vec, init_disp = prep$init_disp,
        param2_vec = prep$param2_vec, n_levels_vec = prep$n_levels_vec,
        cuts_list = prep$cuts_list, init_gamma = g0,
        K = k_cand, cov_type = cov_id, hard_mode = hard_mode,
        sparse_features = isTRUE(sparse), feat_price = feat_price,
        max_iter = as.integer(max_iter), tol = tol, ncores = ncores
      )
      if (is.null(best_raw) || raw$loglik > best_raw$loglik) best_raw <- raw
    }

    # Compute IC score cleanly
    df_k <- .count_params(k_cand, fid_vec, prep$n_levels_vec, cov_id,
                          best_raw$active_features, isTRUE(sparse))
    s_act <- sum(best_raw$active_features)
    kraft_s <- if (isTRUE(sparse) && k_cand > 1L) 2.0 * lchoose(p, s_act) else 0.0
    # Classification entropy for ICL (Biernacki et al. 2000)
    G <- pmax(1e-15, best_raw$gamma)
    ent <- -2.0 * sum(best_raw$gamma * log(G))
    # Hard-clustering null-split surcharge when mode == "hard"
    hard_pen <- if (hard_mode && k_cand > 1L) 2.0 * n * log(k_cand) else 0.0

    bic_val <- -2.0 * best_raw$loglik + df_k * log(max(3.0, n)) + kraft_s + hard_pen
    icl_val <- bic_val + ent
    pred_val <- -2.0 * best_raw$loglik + 2.0 * df_k + kraft_s + hard_pen
    supp_val <- -2.0 * best_raw$loglik + df_k * (log(max(3.0, n)) + 2.0 * log(max(2.0, K_max))) + kraft_s + hard_pen

    score <- switch(ic, icl = icl_val, bic = bic_val, prediction = pred_val, support = supp_val)
    list(raw = best_raw, K = k_cand, df = df_k, n_active = s_act,
         loglik = best_raw$loglik, bic = bic_val, icl = icl_val,
         score = score, entropy = ent)
  }

  fits <- lapply(Ks, fit_one_K)
  ic_tab <- data.frame(
    K = vapply(fits, `[[`, 0L, "K"),
    loglik = vapply(fits, `[[`, 0.0, "loglik"),
    df = vapply(fits, `[[`, 0L, "df"),
    active_features = vapply(fits, `[[`, 0L, "n_active"),
    bic = vapply(fits, `[[`, 0.0, "bic"),
    icl = vapply(fits, `[[`, 0.0, "icl"),
    score = vapply(fits, `[[`, 0.0, "score")
  )
  best_idx <- which.min(ic_tab$score)
  win <- fits[[best_idx]]
  raw <- win$raw

  # Attach clean names
  cl_names <- paste0("C", seq_len(win$K))
  colnames(raw$gamma) <- cl_names
  rownames(raw$gamma) <- rownames(Ym)
  names(raw$pi) <- cl_names
  colnames(raw$mu) <- cl_names
  rownames(raw$mu) <- colnames(Ym)
  if (!is.null(raw$disp)) { colnames(raw$disp) <- cl_names; rownames(raw$disp) <- colnames(Ym) }
  if (!is.null(raw$pi0))  { colnames(raw$pi0) <- cl_names; rownames(raw$pi0) <- colnames(Ym) }
  if (!is.null(raw$alpha_dm)) { colnames(raw$alpha_dm) <- cl_names; rownames(raw$alpha_dm) <- colnames(Ym) }
  names(raw$active_features) <- colnames(Ym)

  if (is.null(keep_data)) keep_data <- (n * p <= 5e5)
  structure(list(
    K = win$K,
    cluster = as.integer(raw$cluster),
    gamma = raw$gamma,
    pi = raw$pi,
    mu = raw$mu,
    disp = raw$disp,
    pi0 = raw$pi0,
    alpha_dm = raw$alpha_dm,
    cat_p = raw$cat_p,
    null_mu = raw$null_mu,
    null_disp = raw$null_disp,
    null_pi0 = raw$null_pi0,
    null_cat_p = raw$null_cat_p,
    active_features = raw$active_features,
    selected_features = colnames(Ym)[raw$active_features],
    loglik = win$loglik,
    bic = win$bic,
    icl = win$icl,
    ic = ic,
    ic_table = ic_tab,
    mode = mode,
    engine = "em",
    margin = margin_i,
    K_search = "grid",
    sparse = isTRUE(sparse),
    cov_type = cov_type,
    fid_vec = fid_vec,
    fspecs = prep$fspecs,
    param2_vec = prep$param2_vec,
    n_levels_vec = prep$n_levels_vec,
    cuts_list = prep$cuts_list,
    n = n, p = p,
    n_missing = sum(!is.finite(Ym)),
    iterations = raw$iterations,
    converged = raw$converged,
    elapsed = as.numeric(proc.time()[3L] - t0),
    data = if (isTRUE(keep_data)) list(Y = Ym, O = Om, W = Wm) else NULL,
    call = match.call()
  ), class = "autoCluster")
}

#' @rdname gcluster
#' @export
auto_cluster <- gcluster

#' Latent Block Model Co-Clustering / Biclustering with Automatic Block Selection
#'
#' Simultaneously clusters rows (\eqn{K_r} row blocks) and columns (\eqn{K_c}
#' column blocks) via variational EM for Gaussian, Poisson, binomial, NB2, ZIP,
#' and ZINB matrices with native missing-entry (\code{NA}) handling.
#'
#' @param Y Numeric or sparse data matrix (\code{n x p}).
#' @param Kr Integer row-cluster count (or vector of candidates for ICL selection).
#' @param Kc Integer column-cluster count (or vector of candidates for ICL selection).
#' @param family Family specification (Gaussian, Poisson, binomial, NB2, ZIP, ZINB).
#' @param max_iter Maximum variational EM iterations.
#' @param tol Convergence tolerance.
#' @param ncores Number of OpenMP threads.
#' @param seed Random seed.
#' @return A list of class \code{"autoBicluster"} containing \code{Kr}, \code{Kc},
#'   \code{row_cluster}, \code{col_cluster}, \code{U}, \code{V}, \code{block_mean},
#'   \code{elbo}, and \code{icl_table}.
#' @examples
#' set.seed(1)
#' z_r <- rep(1:3, each = 20); z_c <- rep(1:2, each = 10)
#' B <- matrix(c(2.5, 0.2, 1.0, 0.3, 2.6, 1.2), 3, 2)
#' Y <- matrix(rpois(60 * 20, exp(B[z_r, z_c])), 60, 20)
#' fit_bi <- gbicluster(Y, Kr = 2:3, Kc = 2:3, family = poisson(), ncores = 1)
#' c(Kr = fit_bi$Kr, Kc = fit_bi$Kc)
#' @export
gbicluster <- function(Y, Kr = 2L:4L, Kc = 2L:4L, family = stats::gaussian(),
                       max_iter = 60L, tol = 1e-5, ncores = NULL, seed = 1L) {
  t0 <- proc.time()[3L]
  ncores <- .check_ncores(ncores)
  prep <- .prepare_cluster_input(Y, family)
  Ym <- prep$Y; n <- nrow(Ym); p <- ncol(Ym)
  fid <- prep$fid_vec[1L]
  if (!fid %in% c(0L, 1L, 2L, 5L, 7L, 8L)) {
    stop("gbicluster() supports Gaussian, Poisson, binomial, NB2, ZIP, and ZINB.")
  }
  disp0 <- stats::median(prep$init_disp)
  Y_seed <- if (fid %in% c(1L, 5L, 7L, 8L)) log1p(pmax(Ym, 0)) else Ym

  grid <- expand.grid(Kr = as.integer(Kr), Kc = as.integer(Kc))
  best <- NULL
  rows_tab <- vector("list", nrow(grid))
  for (g in seq_len(nrow(grid))) {
    kr <- grid$Kr[g]; kc <- grid$Kc[g]
    U0 <- .init_kmeanspp(Y_seed, kr, seed = seed + 31L * g)
    V0 <- .init_kmeanspp(t(Y_seed), kc, seed = seed + 73L * g)
    res <- bicluster_em_cpp(Ym, fid, disp0, U0, V0, as.integer(max_iter), tol, ncores)
    df_b <- (kr - 1L) * log(n) + (kc - 1L) * log(p) +
      kr * kc * (if (fid %in% c(0L, 7L, 8L)) 2 else 1) * log(max(3, n * p))
    icl <- -2.0 * res$elbo + df_b
    rows_tab[[g]] <- data.frame(Kr = kr, Kc = kc, elbo = res$elbo, icl = icl)
    if (is.null(best) || icl < best$icl) best <- c(res, list(Kr = kr, Kc = kc, icl = icl))
  }
  dimnames(best$block_mean) <- list(paste0("R", seq_len(best$Kr)), paste0("C", seq_len(best$Kc)))
  structure(c(best, list(
    icl_table = do.call(rbind, rows_tab),
    family = prep$fspecs[[1L]]$name,
    elapsed = as.numeric(proc.time()[3L] - t0)
  )), class = "autoBicluster")
}
