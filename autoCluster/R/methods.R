#' S3 Methods for autoCluster Objects
#'
#' Print, summarise, extract cluster centroids, predict cluster memberships on
#' new observations, and visualise fitted \code{"autoCluster"} models.
#'
#' @param x,object A fitted \code{"autoCluster"} object.
#' @param newdata Optional new data matrix or data frame for \code{predict()}.
#' @param offset Optional offset for \code{newdata}.
#' @param weights Optional weights for \code{newdata}.
#' @param type For \code{predict()}: \code{"cluster"} (MAP labels),
#'   \code{"posterior"} (\eqn{n \times K} responsibility matrix), or
#'   \code{"loglik"}. For \code{plot()}: \code{"clusters"} (PCA scatter),
#'   \code{"umap"} (UMAP 2-D embedding via \pkg{uwot}),
#'   \code{"tsne"} (Barnes-Hut t-SNE 2-D embedding via \pkg{Rtsne}),
#'   \code{"admixture"} (STRUCTURE / ADMIXTURE stacked ancestry barplot of
#'   posterior/admixture proportions \code{gamma}),
#'   \code{"ic"} (selection curve across \eqn{K}), or \code{"centroids"}
#'   (heatmap of top differentiating features).
#' @param top Maximum number of differentiating features in centroid heatmap.
#' @param max_points Maximum observations to embed in \code{"clusters"},
#'   \code{"umap"}, or \code{"tsne"} (stratified subsampling when \code{n > max_points},
#'   default \code{5000L}).
#' @param n_pcs Number of leading principal components passed to UMAP / t-SNE
#'   (default \code{30L}).
#' @param seed Random seed for reproducible UMAP / t-SNE embeddings (default \code{1L}).
#' @param ... Additional arguments passed to \code{uwot::umap()} or
#'   \code{Rtsne::Rtsne()} when \code{type} is \code{"umap"} or \code{"tsne"}.
#' @rdname methods.autoCluster
#' @export
print.autoCluster <- function(x, ...) {
  fams <- unique(vapply(x$fspecs, `[[`, "", "name"))
  fam_lbl <- if (length(fams) == 1L) fams else paste0("mixed (", paste(fams, collapse = ", "), ")")
  eng_lbl <- if (!is.null(x$engine) && identical(x$engine, "emeans")) {
    paste0(" | engine = emeans (", x$K_search, ")")
  } else ""
  cat("autoCluster fit (", fam_lbl, " | mode = ", x$mode, eng_lbl, ")\n", sep = "")
  cat(sprintf("  Dimensions : n = %d, p = %d%s\n", x$n, x$p,
              if (x$n_missing > 0L) sprintf(" (%d NAs)", x$n_missing) else ""))
  cat(sprintf("  Selected K : %d (ic = '%s', loglik = %.2f, ICL = %.2f, time = %.2fs)\n",
              x$K, x$ic, x$loglik, x$icl, x$elapsed))
  cat("  Sizes      :", paste(sprintf("C%d=%d (%.1f%%)", seq_len(x$K),
                                    tabulate(x$cluster, nbins = x$K), 100 * x$pi), collapse = ", "), "\n")
  if (isTRUE(x$sparse)) {
    cat(sprintf("  Active feat: %d / %d differentiating features\n",
                sum(x$active_features), x$p))
  }
  invisible(x)
}

#' @rdname methods.autoCluster
#' @export
summary.autoCluster <- function(object, ...) {
  print(object, ...)
  if (nrow(object$ic_table) > 1L) {
    cat("\nModel selection table across K:\n")
    print(object$ic_table, row.names = FALSE, digits = 4)
  }
  invisible(object)
}

#' @rdname methods.autoCluster
#' @export
coef.autoCluster <- function(object, ...) object$mu

#' @rdname methods.autoCluster
#' @export
predict.autoCluster <- function(object, newdata = NULL, offset = NULL,
                                weights = NULL,
                                type = c("cluster", "posterior", "loglik"), ...) {
  type <- match.arg(type)
  if (is.null(newdata)) {
    return(switch(type, cluster = object$cluster, posterior = object$gamma, loglik = object$loglik))
  }
  ev <- .eval_fit_val(object, newdata, offset_val = offset, weights_val = weights, ncores = 1L)
  colnames(ev$gamma) <- paste0("C", seq_len(object$K))
  switch(type, cluster = ev$cluster, posterior = ev$gamma, loglik = ev$loglik)
}

#' @rdname methods.autoCluster
#' @export
plot.autoCluster <- function(x, type = c("clusters", "umap", "tsne", "admixture", "ic", "centroids"),
                             newdata = NULL, top = 25L, max_points = 5000L,
                             n_pcs = 30L, seed = 1L, ...) {
  type <- match.arg(type)
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")
  .data <- ggplot2::.data
  pal <- c("#00798c", "#d1495b", "#e88d14", "#15803d", "#3730a3",
           "#0f766e", "#b45309", "#7c3aed", "#be123c", "#475569")

  if (type == "admixture") {
    Q <- if (!is.null(x$Q)) x$Q else x$gamma
    if (is.null(Q) || nrow(Q) == 0L) stop("No posterior/admixture matrix stored in fitted object.")
    n_q <- nrow(Q); K_q <- ncol(Q)
    dom <- max.col(Q, ties.method = "first")
    dom_val <- Q[cbind(seq_len(n_q), dom)]
    ord <- order(dom, -dom_val)
    if (n_q > as.integer(max_points)) {
      ord <- ord[round(seq.int(1, n_q, length.out = as.integer(max_points)))]
    }
    Qo <- Q[ord, , drop = FALSE]
    n_p <- nrow(Qo)
    df <- data.frame(
      idx = rep(seq_len(n_p), times = K_q),
      ancestry = factor(rep(paste0("K", seq_len(K_q)), each = n_p), levels = paste0("K", seq_len(K_q))),
      prop = as.numeric(Qo)
    )
    return(
      ggplot2::ggplot(df, ggplot2::aes(x = .data$idx, y = .data$prop, fill = .data$ancestry)) +
        ggplot2::geom_col(width = 1.0) +
        ggplot2::scale_x_continuous(expand = c(0, 0)) +
        ggplot2::scale_y_continuous(expand = c(0, 0), limits = c(0, 1.001)) +
        ggplot2::scale_fill_manual(values = rep_len(pal, K_q)) +
        ggplot2::labs(title = sprintf("Ancestry Proportions (K = %d, mode = '%s')", K_q, x$mode),
                      x = "Individuals (sorted by primary ancestry)",
                      y = "Ancestry Proportion (Q)", fill = "Population") +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(panel.grid = ggplot2::element_blank(),
                       axis.text.x = ggplot2::element_blank(),
                       axis.ticks.x = ggplot2::element_blank())
    )
  }

  if (type == "ic") {
    df <- x$ic_table
    return(
      ggplot2::ggplot(df, ggplot2::aes(x = .data$K, y = .data$score)) +
        ggplot2::geom_line(colour = "#00798c", linewidth = 1.0) +
        ggplot2::geom_point(size = 3, colour = "#1b2a4a") +
        ggplot2::geom_point(data = df[df$K == x$K, , drop = FALSE],
                            colour = "#d1495b", size = 4.5) +
        ggplot2::scale_x_continuous(breaks = df$K) +
        ggplot2::labs(title = sprintf("autoCluster K Selection (Selected K = %d, ic = '%s')", x$K, x$ic),
                      x = "Number of Clusters (K)", y = toupper(x$ic)) +
        ggplot2::theme_minimal(base_size = 11)
    )
  }

  if (type == "centroids") {
    M <- x$mu
    spread <- apply(M, 1L, stats::sd)
    ord <- utils::head(order(spread, decreasing = TRUE), as.integer(top))
    Ms <- M[ord, , drop = FALSE]
    Ms <- t(scale(t(Ms)))
    Ms[!is.finite(Ms)] <- 0
    df <- expand.grid(feature = factor(rownames(Ms), levels = rev(rownames(Ms))),
                      cluster = factor(colnames(Ms), levels = colnames(Ms)))
    df$value <- as.numeric(Ms)
    return(
      ggplot2::ggplot(df, ggplot2::aes(x = .data$cluster, y = .data$feature, fill = .data$value)) +
        ggplot2::geom_tile() +
        ggplot2::scale_fill_gradient2(low = "#00798c", mid = "#f8fafc", high = "#d1495b", midpoint = 0) +
        ggplot2::labs(title = sprintf("Top %d Differentiating Cluster Centroids (row z-score)", length(ord)),
                      x = "Cluster", y = NULL, fill = "z") +
        ggplot2::theme_minimal(base_size = 10)
    )
  }

  # Obtain embedding coordinates from x$data$Y or user-supplied newdata (supports sparse dgCMatrix!)
  Y_src <- if (!is.null(newdata)) newdata else if (!is.null(x$data)) x$data$Y else NULL
  if (is.null(Y_src)) {
    stop("Pass `newdata = Y` (for large/sparse fits with keep_data = FALSE) or refit with `keep_data = TRUE`.")
  }
  cl_all <- x$cluster
  n_tot <- nrow(Y_src)
  if (length(cl_all) != n_tot) {
    stop("nrow(newdata) must match the number of clustered observations in `x`.")
  }

  # Stratified subsampling when n > max_points so even 20k+ cell atlases plot in ~1-2 s
  idx_keep <- seq_len(n_tot)
  max_pts <- as.integer(max_points)
  if (n_tot > max_pts && max_pts >= x$K * 5L) {
    set.seed(seed)
    idx_keep <- sort(unlist(lapply(seq_len(x$K), function(k) {
      ik <- which(cl_all == k)
      take <- max(1L, min(length(ik), round(max_pts * length(ik) / n_tot)))
      if (length(ik) <= take) ik else sample(ik, take)
    }), use.names = FALSE))
  }
  cl_sub <- cl_all[idx_keep]

  # Select informative columns (active group-L0 markers when available!)
  p_tot <- ncol(Y_src)
  use_cols <- seq_len(p_tot)
  if (isTRUE(x$sparse) && !is.null(x$active_features) && sum(x$active_features) >= 5L) {
    use_cols <- which(x$active_features)
  }

  # Build PCA coordinate matrix (sparse-safe for Matrix::dgCMatrix!)
  is_sp <- inherits(Y_src, "sparseMatrix")
  var_exp <- NULL
  if (is_sp) {
    Ys <- methods::as(Y_src[idx_keep, use_cols, drop = FALSE], "dgCMatrix")
    # Library-size log1p transform strictly on nonzeros for count families
    if (all(x$fid_vec[use_cols] %in% c(1L, 3L, 4L, 5L, 7L, 8L, 9L))) {
      lib <- pmax(1.0, Matrix::rowSums(Y_src[idx_keep, , drop = FALSE]))
      Ys@x <- log1p(pmax(0, Ys@x) * (1e4 / lib[Ys@i + 1L]))
    }
    if (ncol(Ys) > 2000L) {
      cm <- Matrix::colMeans(Ys)
      Ysq <- Ys; Ysq@x <- Ysq@x^2
      cv <- pmax(0, Matrix::colMeans(Ysq) - cm^2)
      top_c <- order(cv, decreasing = TRUE)[seq_len(2000L)]
      Ys <- Ys[, top_c, drop = FALSE]
    }
    npc <- min(as.integer(n_pcs), nrow(Ys) - 2L, ncol(Ys) - 1L)
    if (npc >= 2L && requireNamespace("irlba", quietly = TRUE) && ncol(Ys) > max(40L, 2L * npc + 2L)) {
      set.seed(seed)
      sv <- irlba::irlba(Ys, nv = npc, center = Matrix::colMeans(Ys))
      emb_in <- sv$u %*% diag(sv$d, nrow = length(sv$d))
      tot_ss <- sum(Ys@x^2) - nrow(Ys) * sum(Matrix::colMeans(Ys)^2)
      var_exp <- if (is.finite(tot_ss) && tot_ss > 0) 100 * sv$d^2 / tot_ss else NULL
    } else {
      Zd <- as.matrix(Ys)
      keep_col <- which(apply(Zd, 2L, stats::sd) > 1e-8)
      if (length(keep_col) < 2L) keep_col <- seq_len(min(2L, ncol(Zd)))
      pc <- stats::prcomp(Zd[, keep_col, drop = FALSE], center = TRUE, scale. = TRUE)
      emb_in <- pc$x[, seq_len(min(as.integer(n_pcs), ncol(pc$x))), drop = FALSE]
      var_exp <- 100 * pc$sdev^2 / sum(pc$sdev^2)
    }
  } else {
    if (is.data.frame(Y_src)) {
      Z <- sapply(Y_src[idx_keep, use_cols, drop = FALSE], as.numeric)
    } else {
      Z <- as.matrix(Y_src[idx_keep, use_cols, drop = FALSE])
    }
    storage.mode(Z) <- "double"
    for (j in seq_len(ncol(Z))) {
      orig_j <- use_cols[j]
      if (x$fid_vec[orig_j] %in% c(1L, 3L, 4L, 5L, 7L, 8L, 9L)) Z[, j] <- log1p(pmax(0, Z[, j]))
      na_j <- !is.finite(Z[, j])
      if (any(na_j)) {
        med <- stats::median(Z[!na_j, j])
        Z[na_j, j] <- if (is.finite(med)) med else 0.0
      }
    }
    keep_col <- which(apply(Z, 2L, stats::sd) > 1e-8)
    if (length(keep_col) < 2L) keep_col <- seq_len(min(2L, ncol(Z)))
    pc <- stats::prcomp(Z[, keep_col, drop = FALSE], center = TRUE, scale. = TRUE)
    emb_in <- pc$x[, seq_len(min(as.integer(n_pcs), ncol(pc$x))), drop = FALSE]
    var_exp <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  }

  # Compute 2-D coordinates (PCA, UMAP, or t-SNE)
  if (type == "umap") {
    if (!requireNamespace("uwot", quietly = TRUE)) {
      stop("Package 'uwot' is required for type = 'umap'. Install it via install.packages('uwot').")
    }
    set.seed(seed)
    n_nb <- min(15L, max(5L, floor(nrow(emb_in) / 10L)))
    xy <- uwot::umap(emb_in, n_neighbors = n_nb, verbose = FALSE, ...)
    x_lab <- "UMAP 1"; y_lab <- "UMAP 2"
    ttl <- sprintf("autoCluster UMAP (K = %d, ic = '%s')", x$K, x$ic)
  } else if (type == "tsne") {
    if (!requireNamespace("Rtsne", quietly = TRUE)) {
      stop("Package 'Rtsne' is required for type = 'tsne'. Install it via install.packages('Rtsne').")
    }
    set.seed(seed)
    perp <- min(30, max(5, floor((nrow(emb_in) - 1) / 4)))
    ts <- Rtsne::Rtsne(emb_in, dims = 2L, perplexity = perp, pca = FALSE,
                       check_duplicates = FALSE, verbose = FALSE, ...)
    xy <- ts$Y
    x_lab <- "t-SNE 1"; y_lab <- "t-SNE 2"
    ttl <- sprintf("autoCluster t-SNE (K = %d, ic = '%s')", x$K, x$ic)
  } else {
    xy <- emb_in[, 1:2, drop = FALSE]
    x_lab <- if (!is.null(var_exp)) sprintf("PC1 (%.1f%%)", var_exp[1L]) else "PC1"
    y_lab <- if (!is.null(var_exp) && length(var_exp) >= 2L) sprintf("PC2 (%.1f%%)", var_exp[2L]) else "PC2"
    ttl <- sprintf("autoCluster PCA (K = %d, ic = '%s')", x$K, x$ic)
  }

  df <- data.frame(Dim1 = xy[, 1L], Dim2 = xy[, 2L],
                   cluster = factor(paste0("C", cl_sub), levels = paste0("C", seq_len(x$K))))
  centers <- stats::aggregate(cbind(Dim1, Dim2) ~ cluster, data = df, FUN = stats::median)
  pt_sz <- if (nrow(df) > 2000L) 0.9 else if (nrow(df) > 600L) 1.4 else 2.0

  ggplot2::ggplot(df, ggplot2::aes(x = .data$Dim1, y = .data$Dim2, colour = .data$cluster)) +
    ggplot2::geom_point(alpha = 0.78, size = pt_sz) +
    ggplot2::geom_label(data = centers, ggplot2::aes(label = .data$cluster),
                        colour = "#0f172a", fill = "#ffffffcc",
                        fontface = "bold", size = 3.0, linewidth = 0.2,
                        show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = rep_len(pal, x$K)) +
    ggplot2::labs(title = ttl, x = x_lab, y = y_lab, colour = "Cluster") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "right")
}
