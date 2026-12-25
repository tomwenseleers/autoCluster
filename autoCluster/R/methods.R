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
#'   \code{"ic"} (selection curve across \eqn{K}), or \code{"centroids"}
#'   (heatmap of top differentiating features).
#' @param top Maximum number of differentiating features in centroid heatmap.
#' @param ... Unused.
#' @rdname methods.autoCluster
#' @export
print.autoCluster <- function(x, ...) {
  fams <- unique(vapply(x$fspecs, `[[`, "", "name"))
  fam_lbl <- if (length(fams) == 1L) fams else paste0("mixed (", paste(fams, collapse = ", "), ")")
  cat("autoCluster fit (", fam_lbl, " | mode = ", x$mode, ")\n", sep = "")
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
plot.autoCluster <- function(x, type = c("clusters", "ic", "centroids"), top = 25L, ...) {
  type <- match.arg(type)
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")
  .data <- ggplot2::.data
  pal <- c("#00798c", "#d1495b", "#e88d14", "#15803d", "#3730a3", "#0f766e", "#b45309", "#475569")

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
    # Rank features by across-cluster spread
    spread <- apply(M, 1L, stats::sd)
    ord <- utils::head(order(spread, decreasing = TRUE), as.integer(top))
    Ms <- M[ord, , drop = FALSE]
    # Row-scale for visual clarity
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

  if (is.null(x$data)) stop("Refit with keep_data = TRUE to plot observation embeddings.")
  Z <- x$data$Y
  for (j in seq_len(ncol(Z))) {
    if (x$fid_vec[j] %in% c(1L, 3L, 4L, 5L, 7L, 8L, 9L)) Z[, j] <- log1p(pmax(0, Z[, j]))
    na_j <- !is.finite(Z[, j])
    if (any(na_j)) Z[na_j, j] <- stats::median(Z[!na_j, j])
  }
  keep_col <- which(apply(Z, 2L, stats::sd) > 1e-8)
  if (length(keep_col) < 2L) keep_col <- seq_len(min(2L, ncol(Z)))
  pc <- stats::prcomp(Z[, keep_col, drop = FALSE], center = TRUE, scale. = TRUE)
  var_exp <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  df <- data.frame(PC1 = pc$x[, 1L], PC2 = pc$x[, 2L],
                   cluster = factor(paste0("C", x$cluster), levels = paste0("C", seq_len(x$K))))
  ggplot2::ggplot(df, ggplot2::aes(x = .data$PC1, y = .data$PC2, colour = .data$cluster)) +
    ggplot2::geom_point(alpha = 0.82, size = 2.0) +
    ggplot2::scale_colour_manual(values = rep_len(pal, x$K)) +
    ggplot2::labs(title = sprintf("autoCluster (K = %d, ic = '%s')", x$K, x$ic),
                  x = sprintf("PC1 (%.1f%%)", var_exp[1L]),
                  y = sprintf("PC2 (%.1f%%)", var_exp[2L]), colour = "Cluster") +
    ggplot2::theme_minimal(base_size = 11)
}
