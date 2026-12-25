#' Simulate Exponential-Family, Zero-Inflated, Compositional, and Feature-Sparse Clusters
#'
#' @param n Observations.
#' @param p Features.
#' @param K True number of clusters.
#' @param s Number of genuinely differentiating features (rest are noise; default \code{p}).
#' @param family One of \code{"gaussian"}, \code{"student_t"}, \code{"poisson"},
#'   \code{"binomial"}, \code{"nb"}, \code{"zip"}, \code{"zinb"}, or \code{"dm"}.
#' @param sep Signal separation scale across clusters.
#' @param theta NB2/ZINB dispersion size parameter (default \code{2}).
#' @param dropout Structural zero probability for ZIP/ZINB (default \code{0.35}).
#' @param outlier_frac Fraction of heavy outliers for \code{"student_t"} (default \code{0.05}).
#' @param na_frac Fraction of random missing entries \code{NA} (default \code{0}).
#' @param seed Random seed.
#' @return A list with \code{Y}, \code{cluster}, \code{active_features},
#'   \code{offset}, and true parameters.
#' @export
sim_cluster <- function(n = 300L, p = 30L, K = 3L, s = p,
                        family = c("gaussian", "student_t", "poisson", "binomial",
                                   "nb", "zip", "zinb", "dm"),
                        sep = 1.8, theta = 2.0, dropout = 0.35,
                        outlier_frac = 0.05, na_frac = 0.0, seed = 1L) {
  family <- match.arg(family)
  set.seed(seed)
  s <- min(as.integer(s), as.integer(p))
  cl <- sample(seq_len(K), n, replace = TRUE)
  act <- seq_len(s)
  Y <- matrix(0, n, p, dimnames = list(paste0("obs", seq_len(n)), paste0("F", seq_len(p))))
  off <- rep(0.0, n)

  if (family == "gaussian" || family == "student_t") {
    M <- matrix(0, p, K)
    M[act, ] <- matrix(stats::rnorm(s * K, sd = sep), s, K)
    for (i in seq_len(n)) Y[i, ] <- M[, cl[i]] + stats::rnorm(p)
    if (family == "student_t" && outlier_frac > 0) {
      out_idx <- sample.int(n * p, round(outlier_frac * n * p))
      Y[out_idx] <- Y[out_idx] + sample(c(-1, 1), length(out_idx), replace = TRUE) * stats::runif(length(out_idx), 8, 16)
    }
  } else if (family == "binomial") {
    P_mat <- matrix(0.5, p, K)
    P_mat[act, ] <- stats::plogis(matrix(stats::rnorm(s * K, sd = sep), s, K))
    for (i in seq_len(n)) Y[i, ] <- stats::rbinom(p, 1L, P_mat[, cl[i]])
  } else if (family %in% c("poisson", "nb", "zip", "zinb")) {
    off <- stats::rnorm(n, 0, 0.35) # varying library sizes
    base_log <- stats::runif(p, 0.2, 1.4)
    L <- matrix(base_log, p, K)
    L[act, ] <- L[act, ] + matrix(stats::rnorm(s * K, sd = sep * 0.55), s, K)
    for (i in seq_len(n)) {
      mu_i <- exp(L[, cl[i]] + off[i])
      cnt <- if (family %in% c("poisson", "zip")) {
        stats::rpois(p, mu_i)
      } else {
        stats::rnbinom(p, mu = mu_i, size = theta)
      }
      if (family %in% c("zip", "zinb")) {
        drop <- stats::runif(p) < dropout
        cnt[drop] <- 0L
      }
      Y[i, ] <- cnt
    }
  } else if (family == "dm") {
    # Overdispersed Dirichlet-Multinomial microbiome clusters
    A_mat <- matrix(0.2, p, K)
    for (k in seq_len(K)) {
      base <- stats::rgamma(p, shape = 0.6, rate = 1)
      # Cluster-specific enriched taxa
      hi <- seq(1L + ((k - 1L) * (s %/% K)), min(s, k * (s %/% K)))
      base[hi] <- base[hi] * exp(sep)
      A_mat[, k] <- 18.0 * base / sum(base) # strong compositional overdispersion (total precision = 18)
    }
    depths <- round(stats::runif(n, 500, 2000))
    for (i in seq_len(n)) {
      ak <- A_mat[, cl[i]]
      g <- stats::rgamma(p, shape = ak, rate = 1)
      pr <- g / sum(g)
      Y[i, ] <- as.numeric(stats::rmultinom(1L, depths[i], pr))
    }
  }

  if (na_frac > 0) {
    na_idx <- sample.int(n * p, round(na_frac * n * p))
    Y[na_idx] <- NA_real_
  }
  list(Y = Y, cluster = cl, active_features = colnames(Y)[act],
       offset = off, family = family)
}

#' Simulate a Mixed-Type Medical Patient Phenotyping Cohort (with NAs & Censoring)
#'
#' Generates a heterogeneous multi-modal patient cohort combining continuous
#' Gaussian biomarkers, left-censored Tobit assays (below limit of detection),
#' binary comorbidities, ordinal severity scores, Poisson hospital visits,
#' and random missing values (\code{NA}).
#'
#' @param n Patients.
#' @param K True patient endotypes (default \code{3L}).
#' @param na_frac Random missing-entry rate (default \code{0.12}).
#' @param seed Random seed.
#' @return A list with \code{data} (mixed-type data frame), \code{families}
#'   (matching per-column family list), and \code{cluster} (true endotypes).
#' @export
sim_mixed_cluster <- function(n = 360L, K = 3L, na_frac = 0.12, seed = 1L) {
  set.seed(seed)
  cl <- sample(seq_len(K), n, replace = TRUE)
  # 4 continuous Gaussian markers, 2 left-censored Tobit assays (LOD=0), 3 binary, 2 ordinal (1..4), 3 Poisson counts
  df <- data.frame(
    CRP       = c(-1.2, 0.2, 1.5)[cl] + stats::rnorm(n, sd = 0.8),
    BMI       = c(0.8, -1.0, 0.4)[cl] + stats::rnorm(n, sd = 0.8),
    Albumin   = c(1.1, 0.1, -1.3)[cl] + stats::rnorm(n, sd = 0.8),
    HbA1c     = c(-0.6, 1.3, -0.5)[cl] + stats::rnorm(n, sd = 0.8),
    IL6_lod   = pmax(0, c(-0.8, 0.6, 1.8)[cl] + stats::rnorm(n, sd = 0.9)),
    TNF_lod   = pmax(0, c(1.5, -0.7, 0.3)[cl] + stats::rnorm(n, sd = 0.9)),
    Hypertens = stats::rbinom(n, 1L, c(0.15, 0.75, 0.45)[cl]),
    Diabetes  = stats::rbinom(n, 1L, c(0.10, 0.80, 0.20)[cl]),
    Asthma    = stats::rbinom(n, 1L, c(0.70, 0.15, 0.25)[cl]),
    Severity  = ordered(cut(c(-1.5, 0.1, 1.6)[cl] + stats::rlogis(n),
                            breaks = c(-Inf, -0.8, 0.2, 1.2, Inf), labels = 1:4)),
    PainScore = ordered(cut(c(1.3, -0.2, -1.4)[cl] + stats::rlogis(n),
                            breaks = c(-Inf, -0.8, 0.2, 1.2, Inf), labels = 1:4)),
    ER_Visits = stats::rpois(n, c(0.6, 2.2, 5.5)[cl]),
    Rx_Count  = stats::rpois(n, c(1.5, 6.0, 3.0)[cl]),
    Infections = stats::rpois(n, c(0.4, 1.0, 4.2)[cl])
  )
  if (na_frac > 0) {
    for (j in seq_len(ncol(df))) {
      idx <- which(stats::runif(n) < na_frac)
      df[[j]][idx] <- NA
    }
  }
  fams <- list(
    stats::gaussian(), stats::gaussian(), stats::gaussian(), stats::gaussian(),
    cluster_tobit(lod = 0), cluster_tobit(lod = 0),
    stats::binomial(), stats::binomial(), stats::binomial(),
    cluster_ordinal(4L), cluster_ordinal(4L),
    stats::poisson(), stats::poisson(), stats::poisson()
  )
  list(data = df, families = fams, cluster = cl)
}


#' Simulate Large Sparse Single-Cell RNA-seq UMI Count Matrices (\code{dgCMatrix})
#'
#' Generates realistic high-dimensional droplet single-cell RNA-seq UMI count
#' matrices directly in compressed sparse column (\code{Matrix::dgCMatrix})
#' format without ever allocating a dense \eqn{n \times p} matrix—enabling
#' direct benchmarking at \eqn{20{,}000 \times 20{,}000} scale (~90--95\% zeros)
#' with varying cell sequencing depths, marker genes, overdispersion (NB2), and
#' technical dropout (ZINB).
#'
#' @param n Number of cells (default \code{2000L}).
#' @param p Number of genes (default \code{2000L}).
#' @param K True number of cell types (default \code{6L}).
#' @param n_markers Number of cluster-specific marker genes (default \code{min(p, 200L)}).
#' @param family One of \code{"zinb"}, \code{"nb"}, or \code{"poisson"}.
#' @param mean_bg Mean baseline expression of non-marker background genes (default \code{0.06}).
#' @param marker_fold Fold enrichment of marker genes in their target cell type(s) (default \code{12}).
#' @param theta NB2/ZINB dispersion size parameter (default \code{2.5}).
#' @param dropout Technical dropout probability for \code{"zinb"} (default \code{0.30}).
#' @param seed Random seed.
#' @return A list with \code{Y} (\code{Matrix::dgCMatrix}), \code{cluster}
#'   (true cell types), \code{offset} (log cell library size factors),
#'   \code{markers} (marker gene names), and \code{sparsity} (fraction of zeros).
#' @examples
#' sc <- sim_sparse_scrna(n = 300, p = 400, K = 3, n_markers = 60, seed = 1)
#' fit <- gcluster(sc$Y, K_max = 6, family = cluster_zinb(), offset = sc$offset,
#'                 sparse = TRUE, engine = "emeans", K_search = "xmeans", ncores = 1)
#' fit$K
#' @export
sim_sparse_scrna <- function(n = 2000L, p = 2000L, K = 6L,
                             n_markers = min(as.integer(p), 200L),
                             family = c("zinb", "nb", "poisson"),
                             mean_bg = 0.06, marker_fold = 12.0,
                             theta = 2.5, dropout = 0.30, seed = 1L) {
  family <- match.arg(family)
  set.seed(seed)
  n <- as.integer(n); p <- as.integer(p); K <- as.integer(K)
  n_markers <- min(p, max(K, as.integer(n_markers)))
  cl <- sample.int(K, n, replace = TRUE)
  off <- stats::rnorm(n, 0, 0.35)
  sf <- exp(off)

  # Background sparse counts across all n x p (drawn directly in sparse triplet form!)
  # Probability of nonzero under Poisson(mean_bg) is 1 - exp(-mean_bg)
  p_nz_bg <- min(0.25, 1.0 - exp(-mean_bg))
  if (family == "zinb") p_nz_bg <- p_nz_bg * (1.0 - dropout)
  nnz_bg <- stats::rbinom(1L, as.double(n) * as.double(p), p_nz_bg)
  if (!is.finite(nnz_bg)) nnz_bg <- round(as.double(n) * as.double(p) * p_nz_bg)
  nnz_bg <- as.integer(min(nnz_bg, 6e7))

  i_bg <- sample.int(n, nnz_bg, replace = TRUE)
  j_bg <- sample.int(p, nnz_bg, replace = TRUE)
  # Zero-truncated positive counts matching family tail
  lam_bg <- pmax(0.05, mean_bg * sf[i_bg])
  x_bg <- if (family == "poisson") {
    1L + stats::rpois(nnz_bg, lam_bg * 0.6)
  } else {
    1L + stats::rnbinom(nnz_bg, mu = lam_bg * 0.8, size = theta)
  }

  # Marker genes: assign each marker gene 1..n_markers to 1 primary cell type
  mk_cluster <- rep(seq_len(K), length.out = n_markers)
  i_mk_list <- vector("list", K)
  j_mk_list <- vector("list", K)
  x_mk_list <- vector("list", K)
  for (k in seq_len(K)) {
    cells_k <- which(cl == k)
    genes_k <- which(mk_cluster == k)
    if (!length(cells_k) || !length(genes_k)) next
    nc <- length(cells_k); ng <- length(genes_k)
    mu_mk <- mean_bg * marker_fold * rep(sf[cells_k], times = ng)
    cnt <- if (family == "poisson") {
      stats::rpois(nc * ng, mu_mk)
    } else {
      stats::rnbinom(nc * ng, mu = mu_mk, size = theta)
    }
    if (family == "zinb") cnt[stats::runif(length(cnt)) < dropout] <- 0L
    nz <- which(cnt > 0L)
    if (length(nz)) {
      i_mk_list[[k]] <- cells_k[((nz - 1L) %% nc) + 1L]
      j_mk_list[[k]] <- genes_k[((nz - 1L) %/% nc) + 1L]
      x_mk_list[[k]] <- as.double(cnt[nz])
    }
  }

  i_all <- c(i_bg, unlist(i_mk_list, use.names = FALSE))
  j_all <- c(j_bg, unlist(j_mk_list, use.names = FALSE))
  x_all <- c(as.double(x_bg), unlist(x_mk_list, use.names = FALSE))

  Y <- Matrix::sparseMatrix(i = i_all, j = j_all, x = x_all, dims = c(n, p),
                            dimnames = list(paste0("cell", seq_len(n)), paste0("G", seq_len(p))))
  Y <- methods::as(Y, "dgCMatrix")
  # Compute empirical log library size factor centered at 0
  lib <- Matrix::rowSums(Y)
  off_emp <- log(pmax(1.0, lib) / stats::median(pmax(1.0, lib)))

  list(Y = Y, cluster = cl, offset = off_emp, true_offset = off,
       markers = paste0("G", seq_len(n_markers)),
       sparsity = 1.0 - Matrix::nnzero(Y) / (as.double(n) * as.double(p)),
       family = family)
}
