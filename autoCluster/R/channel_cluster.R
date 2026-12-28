# Helper to map family to scalar channel-clustering family ID (0=gauss, 1=pois, 2=binom, 3=Gamma, 4=IG, 5=NB2)
.channel_family_info <- function(family) {
  if (is.function(family)) family <- family()
  if (!inherits(family, "family")) stop("family must be a GLM family object.")
  nm <- tolower(family$family)
  if (grepl("cox|multinom", nm)) stop("Channel clustering requires independent scalar families.")
  theta <- 1.0
  if (grepl("^negative binomial", nm)) {
    theta <- if (!is.null(attr(family, "ac_theta"))) as.numeric(attr(family, "ac_theta"))
      else if (is.function(family$getTheta)) as.numeric(family$getTheta(TRUE))
      else get0(".Theta", envir = environment(family$variance), inherits = FALSE, ifnotfound = 2.0)
    return(list(fid = 5L, theta = theta, likelihood = TRUE, count = TRUE, name = "nb"))
  }
  fid <- match(nm, c("gaussian", "poisson", "binomial", "gamma", "inverse.gaussian"), nomatch = -1L) - 1L
  if (nm %in% c("quasipoisson", "zip")) fid <- 1L
  if (nm == "quasibinomial") fid <- 2L
  if (nm == "zinb") {
    theta <- if (!is.null(attr(family, "ac_theta"))) as.numeric(attr(family, "ac_theta")) else 2.0
    return(list(fid = 5L, theta = theta, likelihood = TRUE, count = TRUE, name = "zinb"))
  }
  count <- nm %in% c("poisson", "quasipoisson", "zip", "zinb", "nb1", "gamma_scale")
  list(fid = as.integer(fid), theta = theta,
       likelihood = (fid >= 0L && nm != "quasibinomial"), count = count, name = nm)
}

.channel_weights <- function(weights, n, m) {
  if (is.null(weights)) return(1.0)
  w <- as.numeric(weights)
  if (!length(w) %in% c(1L, n, n * m) || any(!is.finite(w) | w < 0)) {
    stop("weights must be finite, nonnegative, and match Y dimensions.")
  }
  w
}

#' Likelihood-Based Dissimilarities Between GLM Response Channels
#'
#' OpenMP-parallelised channel dissimilarity calculator for multichannel GLM
#' response matrices (such as gas-chromatography/mass-spectrometry [GC/MS]
#' chromatograms and multichannel spectroscopy). Supports Witten's (2011)
#' size-adjusted Gamma(1,1)-smoothed Poisson likelihood-gain dissimilarity
#' (\code{method = "poissondist"}) and pooled-deviance Bregman dissimilarity
#' (\code{method = "deviance"}) across Gaussian, Poisson, binomial, Gamma,
#' inverse Gaussian, and NB2 families, with native missing-entry (\code{NA})
#' handling. For complete data with unit weights, the Poisson distance
#' computation can evaluate multiple rows at once on compatible CPUs.
#' The scalar implementation handles other inputs and processors.
#'
#' @param Y Numeric or sparse matrix (\code{n} observations by \code{m} channels).
#' @param weights Optional nonnegative weights (scalar, length-\code{n}, or
#'   \code{n x m} matrix).
#' @param family Scalar GLM family object (default \code{poisson("identity")}).
#' @param method \code{"deviance"} or \code{"poissondist"}.
#' @param size_fac Nonnegative channel size factors for \code{"poissondist"}
#'   (default \code{colSums(Y, na.rm = TRUE)}).
#' @param nthreads Number of OpenMP worker threads (default physical cores).
#' @return A labelled \code{"dist"} object.
#' @aliases glmDist
#' @export
cluster_dist <- function(Y, weights = NULL, family = stats::poisson("identity"),
                         method = c("deviance", "poissondist"),
                         size_fac = colSums(Y, na.rm = TRUE), nthreads = NULL) {
  method <- match.arg(method)
  Ym <- as.matrix(Y); storage.mode(Ym) <- "double"
  n <- nrow(Ym); m <- ncol(Ym)
  w <- .channel_weights(weights, n, m)
  threads <- .check_ncores(nthreads)
  if (method == "poissondist") {
    s <- as.numeric(size_fac)
    if (length(s) != m || any(!is.finite(s) | s < 0)) stop("size_fac must be length ncol(Y) and nonnegative.")
    vals <- poissondist_cpp(Ym, w, s, threads)
    return(structure(vals, Size = m, Labels = colnames(Ym), Diag = FALSE,
                     Upper = FALSE, method = "poissondist", class = "dist"))
  }
  info <- .channel_family_info(family)
  if (info$fid >= 0L) {
    vals <- deviance_dist_cpp(Ym, w, info$fid, info$theta, threads)
    return(structure(vals, Size = m, Labels = colnames(Ym), Diag = FALSE,
                     Upper = FALSE, method = "deviance", class = "dist"))
  }
  # Fallback for custom R family$dev.resids
  Wmat <- matrix(w, n, m)
  D <- matrix(0, m, m, dimnames = list(colnames(Ym), colnames(Ym)))
  if (m > 1L) {
    for (b in 2L:m) for (a in seq_len(b - 1L)) {
      ok <- is.finite(Ym[, a]) & is.finite(Ym[, b]) & ((Wmat[, a] + Wmat[, b]) > 0)
      if (!any(ok)) next
      mu <- (Wmat[ok, a] * Ym[ok, a] + Wmat[ok, b] * Ym[ok, b]) / (Wmat[ok, a] + Wmat[ok, b])
      D[a, b] <- D[b, a] <- max(0, sum(family$dev.resids(Ym[ok, a], mu, Wmat[ok, a]) +
                                       family$dev.resids(Ym[ok, b], mu, Wmat[ok, b])))
    }
  }
  stats::as.dist(D)
}

#' @rdname cluster_dist
#' @export
glmDist <- cluster_dist

# Internal core sufficient-statistic aggregation along margin = 1 (rows) or margin = 2 (columns)
.aggregate_by_clusters <- function(Y, weights = NULL, family = stats::poisson("identity"),
                                   clusterids, margin = 2L) {
  is_sp <- inherits(Y, "sparseMatrix")
  n <- nrow(Y); m <- ncol(Y)
  n_items <- if (margin == 1L) n else m
  if (is.function(family)) family <- family()
  if (!is.numeric(clusterids) || length(clusterids) != n_items ||
      any(!is.finite(clusterids) | clusterids < 1)) {
    stop("clusterids must have one positive integer per clustered item.")
  }
  group <- match(clusterids, sort(unique(clusterids)))
  k <- max(group)
  P <- Matrix::sparseMatrix(i = seq_len(n_items), j = group, x = 1, dims = c(n_items, k))
  info <- if (inherits(family, "family")) {
    .channel_family_info(family)
  } else {
    list(fid = 0L, theta = 1.0, likelihood = TRUE, count = FALSE, name = "gaussian")
  }
  if (info$name %in% c("dm", "dirichlet-multinomial")) info$count <- TRUE

  if (is_sp && info$count && is.null(weights)) {
    Y_clean <- Y
    if (any(!is.finite(Y_clean@x))) Y_clean@x[!is.finite(Y_clean@x)] <- 0.0
    Y_agg <- if (margin == 1L) as.matrix(Matrix::t(P) %*% Y_clean) else as.matrix(Y_clean %*% P)
    weights_agg <- NULL
  } else {
    Ym <- as.matrix(Y); storage.mode(Ym) <- "double"
    if (margin == 1L) {
      Ym <- t(Ym)
      if (is.matrix(weights)) weights <- t(weights)
    }
    n_f <- nrow(Ym); m_i <- ncol(Ym)
    w <- .channel_weights(weights, n_f, m_i)
    Y_clean <- ifelse(is.finite(Ym), Ym, 0.0)
    if (info$count) {
      Y_agg <- as.matrix(Y_clean %*% P)
      weights_agg <- NULL
      if (!is.null(weights)) {
        Wmat <- matrix(w, n_f, m_i)
        weights_agg <- matrix(0, n_f, k)
        for (g in seq_len(k)) {
          js <- which(group == g)
          wg <- Wmat[, js[1L]]
          if (any(Wmat[, js, drop = FALSE] != wg)) {
            stop("Count aggregation requires shared feature weights within each group.")
          }
          weights_agg[, g] <- wg
        }
      }
    } else {
      Wmat <- matrix(w, n_f, m_i) * is.finite(Ym)
      den <- as.matrix(Wmat %*% P)
      Y_agg <- as.matrix((Y_clean * Wmat) %*% P) / pmax(den, .Machine$double.xmin)
      Y_agg[den == 0] <- 0.0
      weights_agg <- den
    }
    if (margin == 1L) {
      Y_agg <- t(Y_agg)
      if (!is.null(weights_agg)) weights_agg <- t(weights_agg)
    }
  }

  cl_lbl <- paste0("C", seq_len(k))
  if (margin == 1L) {
    rownames(Y_agg) <- cl_lbl
    if (!is.null(colnames(Y))) colnames(Y_agg) <- colnames(Y)
  } else {
    colnames(Y_agg) <- cl_lbl
    if (!is.null(rownames(Y))) rownames(Y_agg) <- rownames(Y)
  }
  if (!is.null(weights_agg)) dimnames(weights_agg) <- dimnames(Y_agg)
  list(Y_agg = Y_agg, weights_agg = weights_agg, sizes = tabulate(group, nbins = k),
       cluster = as.integer(group), margin = as.integer(margin))
}

# Internal agglomerative Bregman / Ward engine shared by gcluster(engine = "agglomerative")
# and legacy cluster_channels() / glmCluster()
.agglomerative_bregman_fit <- function(Ym, weights = NULL, family = stats::poisson("identity"),
                                       method = "deviance", size_fac = colSums(Ym, na.rm = TRUE),
                                       rowbins = 1L, nthreads = 1L, linkage = NULL,
                                       criterion = NULL, k = NULL, k.max = 32L, dispersion = 1) {
  n <- nrow(Ym); m <- ncol(Ym)
  if (is.function(family)) family <- family()
  method <- match.arg(method, c("deviance", "poissondist"))
  info <- .channel_family_info(family)
  if (is.null(linkage)) {
    linkage <- if (method == "poissondist" || !info$likelihood || grepl("^quasi", info$name)) "ward" else "bregman"
  }
  linkage <- match.arg(linkage, c("ward", "bregman"))
  if (is.null(criterion)) criterion <- if (info$likelihood) "gic" else "dynamic"
  criterion <- match.arg(tolower(criterion), c("gic", "bic", "aic", "ebic", "mbic", "dynamic"))

  w <- .channel_weights(weights, n, m)
  sizes <- if (method == "poissondist") as.numeric(size_fac) else rep(1.0, m)
  if (length(dispersion) == 1L) {
    prec <- w / dispersion
  } else {
    prec <- as.numeric(sweep(matrix(w, n, m), 2L, dispersion, "/"))
  }

  work <- Ym
  rowbins <- max(1L, as.integer(rowbins))
  if (rowbins > 1L) {
    bins <- rep(seq_len(ceiling(n / rowbins)), each = rowbins, length.out = n)
    work <- rowsum(ifelse(is.finite(Ym), Ym, 0), bins, reorder = FALSE)
    prec <- 1.0 / dispersion[1L]
  }

  D <- hc <- NULL
  if (m > 1L) {
    if (linkage == "ward") {
      D <- cluster_dist(work, weights = prec, family = family, method = method,
                        size_fac = sizes, nthreads = nthreads)
      hc <- if (requireNamespace("fastcluster", quietly = TRUE)) {
        fastcluster::hclust(D, method = "ward.D")
      } else {
        stats::hclust(D, method = "ward.D")
      }
    } else {
      tree <- bregman_tree_cpp(work, prec, sizes, info$fid, info$theta, nthreads)
      hc <- structure(c(tree, list(labels = colnames(Ym),
                                   method = "Bregman likelihood merge",
                                   call = match.call(), dist.method = method)),
                      class = "hclust")
    }
  }

  history <- NULL; centres <- NULL
  if (criterion == "dynamic" && is.null(k) && m > 1L) {
    if (linkage == "ward" && requireNamespace("dynamicTreeCut", quietly = TRUE)) {
      group <- dynamicTreeCut::cutreeDynamic(hc, distM = as.matrix(D),
                                             deepSplit = 2, minClusterSize = 1, verbose = 0)
      miss <- which(group == 0L)
      if (length(miss)) group[miss] <- max(group) + seq_along(miss)
      group <- match(group, sort(unique(group)))
    } else {
      group <- stats::cutree(hc, k = min(m, max(1L, as.integer(k.max))))
    }
  } else {
    ks <- if (m == 1L) 1L else if (!is.null(k)) as.integer(min(k, m)) else seq_len(min(as.integer(k.max), m))
    labels <- if (m == 1L) matrix(1L, 1L, 1L) else matrix(stats::cutree(hc, k = ks), m, length(ks))
    if (info$fid >= 0L) {
      prof <- cluster_profile_cpp(work, prec, sizes, labels, info$fid, info$theta, nthreads)
      mixing <- vapply(seq_along(ks), function(idx) {
        z <- tabulate(labels[, idx]); z <- z[z > 0]; -2.0 * sum(z * log(z / m))
      }, 0.0)
      df_v <- prof$df + ks - 1L
      n_eff <- max(3.0, nrow(work))
      mult <- switch(criterion,
        aic = 2.0,
        bic = log(n_eff),
        gic = log(n_eff) * log(log(n_eff)),
        ebic = log(n_eff) + log(max(2.0, m)),
        mbic = log(n_eff) + 2.0 * log(max(2.0, m)),
        log(n_eff) * log(log(n_eff))
      )
      score <- prof$deviance + mixing + mult * df_v
      history <- data.frame(k = ks, deviance = prof$deviance,
                            allocation_loss = mixing, df = df_v, IC = score)
      best <- which.min(score)
    } else {
      best <- 1L
    }
    group <- labels[, best]
  }
  if (info$fid >= 0L) {
    centres <- cluster_profile_cpp(work, prec, sizes, matrix(as.integer(group), m, 1L),
                                   info$fid, info$theta, nthreads)$centres
  }
  list(D = D, hc = hc, clusterids = as.integer(group), history = history,
       centres = centres, size_fac = if (method == "poissondist") sizes else NULL,
       linkage = linkage, criterion = if (!is.null(k)) "fixed" else criterion,
       rowbins = rowbins, prec = prec, info = info)
}

#' Agglomerative Bregman / Ward Clustering and Aggregation of GLM Response Channels
#'
#' Compatibility wrapper around \code{\link{gcluster}(..., margin = 2, engine = "agglomerative")}
#' and \code{\link{aggregate.autoCluster}} for multichannel GLM deconvolution and
#' chromatographic compression (such as GC/MS mass-channel pre-clustering).
#' Performs exact priority-queue agglomerative Bregman merging (Banerjee et al.
#' 2005; Telgarsky & Dasgupta 2012) or Ward clustering on \code{\link{cluster_dist}},
#' selects optimal cut \eqn{k} by GIC/BIC/AIC/EBIC/MBIC/dynamicTreeCut or fixed
#' \code{k}, and aggregates channels preserving exact GLM sufficient statistics.
#'
#' @inheritParams cluster_dist
#' @param rowbins Positive integer row-binning acceleration factor for ordered
#'   Poisson scans (default \code{1L}). Returned aggregates keep all original rows.
#' @param linkage \code{"ward"} or \code{"bregman"}.
#' @param criterion \code{"gic"}, \code{"bic"}, \code{"aic"}, \code{"ebic"},
#'   \code{"mbic"}, or \code{"dynamic"}.
#' @param k Optional fixed positive integer number of channel groups.
#' @param k.max Maximum number of groups considered during IC selection (default \code{32L}).
#' @param dispersion Positive scalar or per-channel dispersion (default \code{1}).
#' @param clusterids Positive integer cluster label vector of length \code{ncol(Y)}.
#' @return \code{cluster_channels()} / \code{glmCluster()} returns a list with
#'   \code{D}, \code{hc}, \code{clusterids}, \code{history}, \code{centres},
#'   \code{size_fac}, \code{linkage}, \code{criterion}, \code{rowbins},
#'   \code{Y_agg}, and \code{weights_agg}. \code{cluster_aggregate()} /
#'   \code{glmAggregate()} returns \code{list(Y_agg, weights_agg)}.
#' @examples
#' set.seed(1)
#' # 300-scan x 24-channel GC/MS-style matrix from 4 pure chromatographic peaks
#' x <- seq_len(300)
#' peaks <- cbind(dnorm(x, 60, 6), dnorm(x, 120, 7), dnorm(x, 190, 6), dnorm(x, 250, 8))
#' spectra <- matrix(0, 4, 24)
#' for (g in 1:4) spectra[g, ((g - 1) * 6 + 1):(g * 6)] <- runif(6, 50, 150)
#' Y <- matrix(rpois(300 * 24, 0.5 + peaks %*% spectra), 300, 24)
#' # Unified gcluster() + aggregate() workflow:
#' fit <- gcluster(Y, margin = 2L, family = poisson(), engine = "agglomerative",
#'                 rowbins = 5L, K_max = 10L, ncores = 1L)
#' agg <- aggregate(fit, Y)
#' c(orig_total = sum(Y), agg_total = sum(agg$Y_agg), n_groups = ncol(agg$Y_agg))
#' @aliases glmCluster glmAggregate cluster_aggregate
#' @export
cluster_channels <- function(Y, weights = NULL, family = stats::poisson("identity"),
                             method = if (inherits(family, "family") && family$family == "poisson") "poissondist" else "deviance",
                             size_fac = colSums(Y, na.rm = TRUE), rowbins = 1L,
                             nthreads = NULL, linkage = NULL, criterion = NULL,
                             k = NULL, k.max = 32L, dispersion = 1) {
  Ym <- as.matrix(Y); storage.mode(Ym) <- "double"
  n <- nrow(Ym); m <- ncol(Ym)
  if (is.function(family)) family <- family()
  threads <- .check_ncores(nthreads)
  res <- .agglomerative_bregman_fit(
    Ym = Ym, weights = weights, family = family, method = method,
    size_fac = size_fac, rowbins = rowbins, nthreads = threads,
    linkage = linkage, criterion = criterion, k = k, k.max = k.max,
    dispersion = dispersion
  )
  w <- .channel_weights(weights, n, m)
  compat <- TRUE
  if (res$info$count && length(w) > n) {
    Wmat <- matrix(w, n, m)
    compat <- all(vapply(split(seq_len(m), res$clusterids),
                         function(js) all(Wmat[, js, drop = FALSE] == Wmat[, js[1L]]), logical(1)))
  }
  agg <- if (compat) {
    cluster_aggregate(Ym, if (res$info$fid == 0L) res$prec else weights, family, res$clusterids)
  } else {
    list(Y_agg = NULL, weights_agg = NULL,
         aggregation_note = "Count weights differ within groups; use clusterids directly.")
  }
  c(list(D = res$D, hc = res$hc, clusterids = res$clusterids, history = res$history,
         centres = res$centres, size_fac = res$size_fac, linkage = res$linkage,
         criterion = res$criterion, rowbins = res$rowbins), agg)
}

#' @rdname cluster_channels
#' @export
glmCluster <- cluster_channels

#' @rdname cluster_channels
#' @export
cluster_aggregate <- function(Y, weights = NULL, family = stats::poisson("identity"), clusterids) {
  ag <- .aggregate_by_clusters(Y, weights = weights, family = family,
                               clusterids = clusterids, margin = 2L)
  colnames(ag$Y_agg) <- paste0("cluster_", seq_len(ncol(ag$Y_agg)))
  if (!is.null(ag$weights_agg)) colnames(ag$weights_agg) <- colnames(ag$Y_agg)
  list(Y_agg = ag$Y_agg, weights_agg = ag$weights_agg)
}

#' @rdname cluster_channels
#' @export
glmAggregate <- cluster_aggregate
