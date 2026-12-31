#' Negative Binomial (NB2) Family for autoCluster
#' @param theta Positive NB2 size parameter, or \code{NULL} to estimate automatically.
#' @return A tagged family object for \code{\link{gcluster}}.
#' @example examples/cluster_nb.R
#' @export
cluster_nb <- function(theta = NULL) {
  if (!is.null(theta)) stopifnot(is.numeric(theta), length(theta) == 1L, is.finite(theta), theta > 0)
  f <- MASS::negative.binomial(if (is.null(theta)) 2 else theta, link = "log")
  attr(f, "ac_fid") <- 5L
  attr(f, "ac_auto_theta") <- is.null(theta)
  attr(f, "ac_theta") <- if (is.null(theta)) 2 else as.numeric(theta)
  f
}

#' Outlier-Robust Student-t Family for autoCluster
#' @param df Degrees of freedom \eqn{\nu > 1.5} (default \code{4}, heavy-tailed outlier resistance).
#' @return A tagged family object for \code{\link{gcluster}}.
#' @example examples/cluster_student_t.R
#' @export
cluster_student_t <- function(df = 4) {
  stopifnot(is.numeric(df), length(df) == 1L, is.finite(df), df > 1.5)
  structure(list(family = "student_t", link = "identity", df = as.numeric(df)),
            class = c("cluster_student_t", "family"), ac_fid = 6L, ac_param2 = as.numeric(df))
}

#' Zero-Inflated Poisson (ZIP) Family for autoCluster
#' @return A tagged family object for \code{\link{gcluster}}.
#' @example examples/cluster_zip.R
#' @export
cluster_zip <- function() {
  structure(list(family = "zip", link = "log"),
            class = c("cluster_zip", "family"), ac_fid = 7L)
}

#' Zero-Inflated Negative Binomial (ZINB) Family for autoCluster
#' @param theta Positive NB2 dispersion size parameter, or \code{NULL} to estimate automatically.
#' @return A tagged family object for \code{\link{gcluster}}.
#' @example examples/cluster_zinb.R
#' @export
cluster_zinb <- function(theta = NULL) {
  if (!is.null(theta)) stopifnot(is.numeric(theta), length(theta) == 1L, is.finite(theta), theta > 0)
  structure(list(family = "zinb", link = "log", theta = theta),
            class = c("cluster_zinb", "family"), ac_fid = 8L,
            ac_auto_theta = is.null(theta),
            ac_theta = if (is.null(theta)) 2 else as.numeric(theta))
}

#' Overdispersed Dirichlet-Multinomial (DM) Compositional Family for autoCluster
#'
#' Models row-level compositional count vectors (e.g., microbiome taxa or topic
#' counts) via exact Dirichlet-Multinomial mixtures without pseudocounts,
#' optimised via Minka's monotone fixed-point EM updates.
#' @return A tagged family object for \code{\link{gcluster}}.
#' @example examples/cluster_dm.R
#' @export
cluster_dm <- function() {
  structure(list(family = "dirichlet_multinomial", link = "simplex"),
            class = c("cluster_dm", "family"), ac_fid = 9L)
}

#' Categorical / Multinomial Column Family for Mixed-Type Clustering
#' @param levels Optional integer number of categories.
#' @return A tagged family object for \code{\link{gcluster}}.
#' @example examples/cluster_multinom.R
#' @export
cluster_multinom <- function(levels = NULL) {
  structure(list(family = "categorical", link = "logit", levels = levels),
            class = c("cluster_multinom", "family"), ac_fid = 10L)
}

#' Ordinal Cumulative-Logit Column Family for Mixed-Type Clustering
#' @param levels Optional integer number of ordered levels.
#' @return A tagged family object for \code{\link{gcluster}}.
#' @example examples/cluster_ordinal.R
#' @export
cluster_ordinal <- function(levels = NULL) {
  structure(list(family = "ordinal", link = "cumlogit", levels = levels),
            class = c("cluster_ordinal", "family"), ac_fid = 11L)
}

#' Left-Censored Tobit Gaussian Family (Limit of Detection) for autoCluster
#' @param lod Numeric censoring limit of detection; \code{NULL} uses the
#'   observed column minimum.
#' @return A tagged family object for \code{\link{gcluster}}.
#' @example examples/cluster_tobit.R
#' @export
cluster_tobit <- function(lod = NULL) {
  if (!is.null(lod)) stopifnot(is.numeric(lod), length(lod) == 1L, is.finite(lod))
  structure(list(family = "tobit", link = "identity", lod = lod),
            class = c("cluster_tobit", "family"), ac_fid = 12L, ac_param2 = lod)
}

# Parse a single family specification to integer fid and metadata
.parse_one_family <- function(f) {
  if (is.function(f)) f <- f()
  if (is.character(f) && length(f) == 1L) {
    f <- switch(tolower(f),
      gaussian = stats::gaussian(),
      poisson = stats::poisson(),
      binomial = stats::binomial(),
      gamma = stats::Gamma("log"),
      inverse.gaussian = stats::inverse.gaussian(),
      nb = cluster_nb(),
      student_t = , t = cluster_student_t(),
      zip = cluster_zip(),
      zinb = cluster_zinb(),
      dm = , dirichlet_multinomial = cluster_dm(),
      categorical = , multinomial = cluster_multinom(),
      ordinal = cluster_ordinal(),
      tobit = cluster_tobit(),
      stop("Unknown family: ", f)
    )
  }
  if (!is.null(attr(f, "ac_fid"))) {
    fid <- as.integer(attr(f, "ac_fid"))
    return(list(
      fid = fid, name = f$family, f = f,
      auto_theta = isTRUE(attr(f, "ac_auto_theta")),
      theta = if (!is.null(attr(f, "ac_theta"))) as.numeric(attr(f, "ac_theta")) else 1.0,
      param2 = attr(f, "ac_param2")
    ))
  }
  if (!inherits(f, "family")) stop("Invalid family specification.")
  nm <- tolower(f$family)
  if (grepl("^negative binomial", nm)) {
    th <- if (is.function(f$getTheta)) f$getTheta(TRUE) else
      get0(".Theta", envir = environment(f$variance), inherits = FALSE, ifnotfound = 2.0)
    return(list(fid = 5L, name = "nb", f = f, auto_theta = FALSE, theta = as.numeric(th), param2 = NULL))
  }
  fid <- match(nm, c("gaussian", "poisson", "binomial", "gamma", "inverse.gaussian"), nomatch = -1L) - 1L
  if (nm == "quasipoisson") fid <- 1L
  if (nm == "quasibinomial") fid <- 2L
  if (fid < 0L) stop("Unsupported family: ", f$family)
  list(fid = as.integer(fid), name = nm, f = f, auto_theta = FALSE, theta = 1.0, param2 = NULL)
}

# Prepare numeric matrix Y + per-column family metadata from matrix, dgCMatrix, or data.frame
.prepare_cluster_input <- function(Y, family) {
  is_df <- is.data.frame(Y)
  if (inherits(Y, "sparseMatrix")) {
    Y_mat <- as.matrix(Y)
  } else if (is_df) {
    p <- ncol(Y)
    n <- nrow(Y)
    Y_mat <- matrix(NA_real_, n, p, dimnames = list(rownames(Y), colnames(Y)))
    auto_fams <- vector("list", p)
    col_levels <- vector("list", p)
    for (j in seq_len(p)) {
      v <- Y[[j]]
      if (is.ordered(v)) {
        auto_fams[[j]] <- cluster_ordinal(nlevels(v))
        col_levels[[j]] <- levels(v)
        Y_mat[, j] <- as.numeric(v)
      } else if (is.factor(v) || is.character(v)) {
        vf <- as.factor(v)
        col_levels[[j]] <- levels(vf)
        if (nlevels(vf) == 2L) {
          auto_fams[[j]] <- stats::binomial()
          Y_mat[, j] <- as.numeric(vf) - 1.0
        } else {
          auto_fams[[j]] <- cluster_multinom(nlevels(vf))
          Y_mat[, j] <- as.numeric(vf)
        }
      } else if (is.logical(v)) {
        auto_fams[[j]] <- stats::binomial()
        Y_mat[, j] <- as.numeric(v)
      } else {
        vn <- as.numeric(v)
        Y_mat[, j] <- vn
        fin <- vn[is.finite(vn)]
        if (length(fin) > 0L && all(fin %in% c(0, 1))) {
          auto_fams[[j]] <- stats::binomial()
        } else if (is.integer(v) && length(fin) > 0L && all(fin >= 0)) {
          auto_fams[[j]] <- stats::poisson()
        } else {
          auto_fams[[j]] <- stats::gaussian()
        }
      }
    }
    if (identical(family, "auto") || is.null(family)) {
      family <- auto_fams
    }
  } else {
    Y_mat <- as.matrix(Y)
    storage.mode(Y_mat) <- "double"
    col_levels <- vector("list", ncol(Y_mat))
  }
  n <- nrow(Y_mat); p <- ncol(Y_mat)
  if (is.null(colnames(Y_mat))) colnames(Y_mat) <- paste0("V", seq_len(p))
  if (is.null(rownames(Y_mat))) rownames(Y_mat) <- paste0("obs", seq_len(n))

  if (identical(family, "auto") || is.null(family)) family <- stats::gaussian()
  if (is.list(family) && !inherits(family, "family") && length(family) == p) {
    fspecs <- lapply(family, .parse_one_family)
  } else {
    fs1 <- .parse_one_family(family)
    fspecs <- rep(list(fs1), p)
  }
  fid_vec <- vapply(fspecs, `[[`, 0L, "fid")
  if (any(fid_vec == 9L) && !all(fid_vec == 9L)) {
    stop("cluster_dm() is a row-level compositional family and must apply to all columns of Y.")
  }

  # Estimate pilot column dispersions, NB/ZINB theta, Tobit LODs, ordinal cutpoints
  init_disp <- rep(1.0, p)
  param2_vec <- rep(0.0, p)
  n_levels_vec <- integer(p)
  cuts_list <- vector("list", p)

  for (j in seq_len(p)) {
    fid <- fid_vec[j]
    yj <- Y_mat[, j]
    fin <- yj[is.finite(yj)]
    if (fid == 0L || fid == 6L || fid == 12L) {
      v <- if (length(fin) > 1L) stats::var(fin) else 1.0
      init_disp[j] <- if (is.finite(v) && v > 1e-6) v else 1.0
      if (fid == 6L) param2_vec[j] <- as.numeric(fspecs[[j]]$param2)
      if (fid == 12L) {
        lod <- fspecs[[j]]$param2
        param2_vec[j] <- if (is.null(lod)) min(fin) else as.numeric(lod)
      }
    } else if (fid == 3L || fid == 4L) {
      m <- mean(pmax(1e-6, fin)); v <- stats::var(pmax(1e-6, fin))
      phi <- if (fid == 3L) v / max(1e-6, m^2) else v / max(1e-6, m^3)
      init_disp[j] <- if (is.finite(phi) && phi > 1e-4) min(10.0, phi) else 0.5
    } else if (fid == 5L || fid == 8L) {
      if (fspecs[[j]]$auto_theta && length(fin) > 4L) {
        pos <- if (fid == 8L) fin[fin > 0] else fin
        if (length(pos) > 3L) {
          m <- mean(pos); v <- stats::var(pos)
          th <- if (is.finite(v) && v > m * 1.05) m^2 / (v - m) else 5.0
          init_disp[j] <- max(0.2, min(50.0, th))
        } else init_disp[j] <- 2.0
      } else {
        init_disp[j] <- fspecs[[j]]$theta
      }
    } else if (fid == 10L) {
      L <- max(2L, as.integer(max(fin, na.rm = TRUE)))
      n_levels_vec[j] <- L
    } else if (fid == 11L) {
      L <- max(3L, as.integer(max(fin, na.rm = TRUE)))
      n_levels_vec[j] <- L
      tab <- tabulate(as.integer(round(fin)), nbins = L)
      cp <- cumsum(tab[-L] + 0.5) / (sum(tab) + 0.5 * L)
      cp <- pmax(1e-4, pmin(1 - 1e-4, cp))
      cuts_list[[j]] <- stats::qlogis(cp)
    }
  }

  list(Y = Y_mat, fid_vec = as.integer(fid_vec), fspecs = fspecs,
       init_disp = init_disp, param2_vec = param2_vec,
       n_levels_vec = n_levels_vec, cuts_list = cuts_list,
       col_levels = if (is_df) col_levels else vector("list", p))
}
