#' Read and Write Sparse Single-Cell RNA-seq Count Matrices (10x .mtx/.mtx.gz, 10x .h5, AnnData .h5ad)
#'
#' Fast zero-copy reader and writer for standard single-cell transcriptomics
#' sparse count formats:
#' \itemize{
#'   \item \strong{10x Genomics Matrix Market directories} containing
#'     \code{matrix.mtx[.gz]}, \code{features.tsv[.gz]} (or \code{genes.tsv[.gz]}),
#'     and \code{barcodes.tsv[.gz]} (zero extra dependencies beyond \pkg{Matrix}).
#'   \item \strong{Standalone Matrix Market files} (\code{.mtx} or \code{.mtx.gz}).
#'   \item \strong{10x Cell Ranger HDF5 files} (\code{.h5}, v2 and v3
#'     \code{filtered_feature_bc_matrix.h5}; requires optional Bioconductor
#'     \pkg{rhdf5}).
#'   \item \strong{AnnData HDF5 files} (\code{.h5ad}, CSR or CSC sparse \code{X};
#'     requires optional \pkg{rhdf5}).
#' }
#'
#' By default (\code{transpose = "auto"}), 10x matrices (stored as
#' \code{genes x cells}) are transposed to \code{cells x genes}
#' \code{Matrix::dgCMatrix} while AnnData \code{.h5ad} files (already
#' \code{cells x genes}) keep their orientation. Library-size log-offsets
#' \eqn{\log(\text{lib}_i / \operatorname{median}(\text{lib}))} are attached as
#' \code{attr(Y, "offset")} so you can also pass a 10x directory, \code{.mtx.gz},
#' \code{.h5}, or \code{.h5ad} path directly to \code{\link{gcluster}()}.
#'
#' @param path Path to a 10x directory, a \code{.mtx}/\code{.mtx.gz} file, a
#'   10x \code{.h5} file, or an AnnData \code{.h5ad} file.
#' @param transpose Logical or \code{"auto"} (default): transpose 10x
#'   \code{genes x cells} matrices to \code{cells x genes} while leaving
#'   \code{.h5ad} in \code{cells x genes}.
#' @param unique_features Logical; deduplicate feature/gene names with
#'   \code{make.unique()} (default \code{TRUE}).
#' @param min_cells Minimum number of cells expressing a gene to retain it
#'   (default \code{0L}, no filtering).
#' @param min_features Minimum number of detected genes per cell to retain a
#'   cell (default \code{0L}, no filtering).
#' @param compute_offset Logical; attach log library-size offsets as
#'   \code{attr(Y, "offset")} (default \code{TRUE}).
#' @param Y Sparse \code{Matrix::dgCMatrix} (or numeric matrix) to write with
#'   \code{write_10x()}.
#' @param format Output format for \code{write_10x()}: \code{"auto"} (infers
#'   from \code{path} extension), \code{"mtx"} (10x directory with
#'   \code{matrix.mtx[.gz]}, \code{features.tsv[.gz]}, \code{barcodes.tsv[.gz]}),
#'   or \code{"h5"} (10x Cell Ranger v3 HDF5).
#' @param gzip Logical; gzip-compress \code{.mtx}/\code{.tsv} files when
#'   writing Matrix Market output (default \code{TRUE}).
#' @param transposed Logical; if \code{TRUE} (default), assumes \code{Y} is
#'   oriented as \code{cells x genes} and transposes to standard 10x
#'   \code{genes x cells} on disk.
#' @return \code{read_10x()} returns a sparse \code{Matrix::dgCMatrix}
#'   (\code{cells x genes} by default) with \code{attr(Y, "offset")} and
#'   optional \code{attr(Y, "features")}. \code{write_10x()} invisibly returns
#'   \code{path}.
#' @examples
#' set.seed(1)
#' Y <- Matrix::Matrix(matrix(rpois(30 * 40, 0.3), 30, 40), sparse = TRUE)
#' rownames(Y) <- paste0("Cell", seq_len(30))
#' colnames(Y) <- paste0("Gene", seq_len(40))
#' d10x <- tempfile("demo_10x_")
#' write_10x(Y, d10x, format = "mtx")
#' Y2 <- read_10x(d10x)
#' all(as.matrix(Y2) == as.matrix(Y))
#' unlink(d10x, recursive = TRUE)
#' @export
read_10x <- function(path, transpose = "auto", unique_features = TRUE,
                     min_cells = 0L, min_features = 0L, compute_offset = TRUE) {
  if (!is.character(path) || length(path) != 1L) stop("path must be a single file or directory path.")
  if (!file.exists(path) && !dir.exists(path)) stop("10x / single-cell path not found: ", path)

  is_h5ad <- grepl("\\.h5ad$", path, ignore.case = TRUE)
  is_h5   <- !is_h5ad && grepl("\\.h5$", path, ignore.case = TRUE)
  do_t <- if (identical(transpose, "auto")) !is_h5ad else isTRUE(transpose)

  read_tsv_flex <- function(f) {
    con <- if (grepl("\\.gz$", f, ignore.case = TRUE)) gzfile(f, "rt") else file(f, "rt")
    on.exit(close(con), add = TRUE)
    utils::read.delim(con, header = FALSE, stringsAsFactors = FALSE, quote = "", comment.char = "")
  }

  features_df <- NULL

  if (is_h5 || is_h5ad) {
    if (!requireNamespace("rhdf5", quietly = TRUE)) {
      stop("Reading .h5 / .h5ad single-cell files requires Bioconductor package 'rhdf5'.\n",
           "Install via BiocManager::install('rhdf5'), or pass a 10x .mtx/.mtx.gz directory (zero extra dependencies).")
    }
    ls_df <- rhdf5::h5ls(path)
    if (is_h5) {
      # Cell Ranger v3 ('/matrix') or v2 ('/<genome>')
      top_grps <- unique(ls_df$name[ls_df$group == "/"])
      grp <- if ("matrix" %in% top_grps) "matrix" else top_grps[1L]
      h5_data <- as.numeric(rhdf5::h5read(path, paste0(grp, "/data")))
      h5_idx  <- as.integer(rhdf5::h5read(path, paste0(grp, "/indices")))
      h5_ptr  <- as.integer(rhdf5::h5read(path, paste0(grp, "/indptr")))
      h5_shp  <- as.integer(rhdf5::h5read(path, paste0(grp, "/shape")))
      bc <- as.character(rhdf5::h5read(path, paste0(grp, "/barcodes")))
      all_paths <- paste0(ls_df$group, "/", ls_df$name)
      all_paths <- sub("^//", "/", all_paths)
      feat_name_p <- paste0("/", grp, "/features/name")
      gene_name_p <- paste0("/", grp, "/gene_names")
      feats <- if (feat_name_p %in% all_paths) {
        as.character(rhdf5::h5read(path, paste0(grp, "/features/name")))
      } else if (gene_name_p %in% all_paths) {
        as.character(rhdf5::h5read(path, paste0(grp, "/gene_names")))
      } else {
        paste0("Gene", seq_len(h5_shp[1L]))
      }
      if (isTRUE(unique_features)) feats <- make.unique(feats)
      M <- methods::new("dgCMatrix", Dim = h5_shp, i = h5_idx, p = h5_ptr, x = h5_data,
                        Dimnames = list(feats, bc))
      if (do_t) M <- Matrix::t(M)
    } else {
      # AnnData .h5ad: X stored as CSR or CSC (cells x genes)
      x_attrs <- tryCatch(rhdf5::h5readAttributes(path, "X"), error = function(e) list())
      enc <- as.character(x_attrs[["encoding-type"]])
      x_shp <- as.integer(x_attrs[["shape"]])
      h5_data <- as.numeric(rhdf5::h5read(path, "X/data"))
      h5_idx  <- as.integer(rhdf5::h5read(path, "X/indices"))
      h5_ptr  <- as.integer(rhdf5::h5read(path, "X/indptr"))
      all_paths <- sub("^//", "/", paste0(ls_df$group, "/", ls_df$name))
      obs_p <- intersect(c("/obs/_index", "/obs/index"), all_paths)
      var_p <- intersect(c("/var/_index", "/var/index"), all_paths)
      bc <- if (length(obs_p)) as.character(rhdf5::h5read(path, sub("^/", "", obs_p[1L]))) else NULL
      feats <- if (length(var_p)) as.character(rhdf5::h5read(path, sub("^/", "", var_p[1L]))) else NULL
      if (length(x_shp) != 2L) {
        x_shp <- c(if (!is.null(bc)) length(bc) else (length(h5_ptr) - 1L),
                   if (!is.null(feats)) length(feats) else (max(h5_idx) + 1L))
      }
      if (is.null(bc)) bc <- paste0("Cell", seq_len(x_shp[1L]))
      if (is.null(feats)) feats <- paste0("Gene", seq_len(x_shp[2L]))
      if (isTRUE(unique_features)) feats <- make.unique(feats)
      if (length(enc) && grepl("csr", enc[1L], ignore.case = TRUE)) {
        # CSR (cells x genes) is identical to CSC of transpose (genes x cells)!
        Mt <- methods::new("dgCMatrix", Dim = c(x_shp[2L], x_shp[1L]),
                           i = h5_idx, p = h5_ptr, x = h5_data,
                           Dimnames = list(feats, bc))
        M <- Matrix::t(Mt)
      } else {
        M <- methods::new("dgCMatrix", Dim = x_shp, i = h5_idx, p = h5_ptr, x = h5_data,
                          Dimnames = list(bc, feats))
      }
      if (do_t) M <- Matrix::t(M)
    }
  } else {
    # 10x directory or standalone .mtx / .mtx.gz
    if (dir.exists(path)) {
      d <- path
      mtx_cand <- file.path(d, c("matrix.mtx.gz", "matrix.mtx"))
      mtx_f <- mtx_cand[file.exists(mtx_cand)][1L]
      if (is.na(mtx_f)) stop("No matrix.mtx or matrix.mtx.gz found in directory: ", d)
    } else {
      mtx_f <- path
      d <- dirname(path)
    }
    M <- Matrix::readMM(mtx_f)
    if (!inherits(M, "dgCMatrix")) M <- methods::as(M, "CsparseMatrix")

    feat_cand <- file.path(d, c("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"))
    bc_cand   <- file.path(d, c("barcodes.tsv.gz", "barcodes.tsv"))
    feat_f <- feat_cand[file.exists(feat_cand)][1L]
    bc_f   <- bc_cand[file.exists(bc_cand)][1L]

    rn <- paste0("Feature", seq_len(nrow(M)))
    cn <- paste0("Cell", seq_len(ncol(M)))
    if (!is.na(feat_f)) {
      features_df <- read_tsv_flex(feat_f)
      if (nrow(features_df) == nrow(M)) {
        rn <- as.character(if (ncol(features_df) >= 2L) features_df[[2L]] else features_df[[1L]])
        if (isTRUE(unique_features)) rn <- make.unique(rn)
      }
    }
    if (!is.na(bc_f)) {
      bc_df <- read_tsv_flex(bc_f)
      if (nrow(bc_df) == ncol(M)) cn <- as.character(bc_df[[1L]])
    }
    dimnames(M) <- list(rn, cn)
    if (do_t) M <- Matrix::t(M)
  }

  if (!inherits(M, "dgCMatrix")) M <- methods::as(M, "dgCMatrix")

  # Optional QC filtering (assuming rows = cells, cols = features when transposed)
  if (min_features > 0L) {
    keep_r <- Matrix::rowSums(M > 0) >= as.integer(min_features)
    M <- M[keep_r, , drop = FALSE]
  }
  if (min_cells > 0L) {
    keep_c <- Matrix::colSums(M > 0) >= as.integer(min_cells)
    M <- M[, keep_c, drop = FALSE]
  }

  if (isTRUE(compute_offset)) {
    lib <- as.numeric(Matrix::rowSums(M))
    med_lib <- stats::median(lib[lib > 0])
    if (!is.finite(med_lib) || med_lib <= 0) med_lib <- 1.0
    attr(M, "offset") <- log(pmax(1.0, lib) / med_lib)
  }
  if (!is.null(features_df)) attr(M, "features") <- features_df
  M
}

#' @rdname read_10x
#' @export
write_10x <- function(Y, path, format = c("auto", "mtx", "h5"),
                      gzip = TRUE, transposed = TRUE) {
  format <- match.arg(format)
  if (format == "auto") {
    format <- if (grepl("\\.h5$", path, ignore.case = TRUE)) "h5" else "mtx"
  }
  M <- if (inherits(Y, "dgCMatrix")) Y else methods::as(Matrix::Matrix(Y, sparse = TRUE), "dgCMatrix")
  if (isTRUE(transposed)) M <- Matrix::t(M) # standard 10x on disk: genes x cells

  feats <- rownames(M); if (is.null(feats)) feats <- paste0("Gene", seq_len(nrow(M)))
  bcs   <- colnames(M); if (is.null(bcs))   bcs   <- paste0("Cell", seq_len(ncol(M)))

  if (format == "h5") {
    if (!requireNamespace("rhdf5", quietly = TRUE)) {
      stop("Writing 10x .h5 files requires Bioconductor package 'rhdf5'.")
    }
    if (file.exists(path)) unlink(path)
    rhdf5::h5createFile(path)
    rhdf5::h5createGroup(path, "matrix")
    rhdf5::h5createGroup(path, "matrix/features")
    rhdf5::h5write(as.numeric(M@x), path, "matrix/data")
    rhdf5::h5write(as.integer(M@i), path, "matrix/indices")
    rhdf5::h5write(as.integer(M@p), path, "matrix/indptr")
    rhdf5::h5write(as.integer(dim(M)), path, "matrix/shape")
    rhdf5::h5write(as.character(bcs), path, "matrix/barcodes")
    rhdf5::h5write(as.character(feats), path, "matrix/features/id")
    rhdf5::h5write(as.character(feats), path, "matrix/features/name")
    rhdf5::h5write(rep("Gene Expression", length(feats)), path, "matrix/features/feature_type")
    return(invisible(path))
  }

  # Matrix Market 10x directory (or standalone .mtx/.mtx.gz if path ends with .mtx[.gz])
  if (grepl("\\.mtx(\\.gz)?$", path, ignore.case = TRUE)) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    is_gz <- grepl("\\.gz$", path, ignore.case = TRUE)
    raw_mtx <- if (is_gz) sub("\\.gz$", "", path, ignore.case = TRUE) else path
    Matrix::writeMM(M, raw_mtx)
    if (is_gz) {
      con_in <- file(raw_mtx, "rb")
      con_out <- gzfile(path, "wb")
      writeBin(readBin(con_in, "raw", file.info(raw_mtx)$size), con_out)
      close(con_in); close(con_out)
      unlink(raw_mtx)
    }
    return(invisible(path))
  }

  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  mtx_raw <- file.path(path, "matrix.mtx")
  Matrix::writeMM(M, mtx_raw)
  feat_df <- data.frame(id = feats, name = feats, type = "Gene Expression", stringsAsFactors = FALSE)
  if (isTRUE(gzip)) {
    con_in <- file(mtx_raw, "rb")
    con_out <- gzfile(file.path(path, "matrix.mtx.gz"), "wb")
    writeBin(readBin(con_in, "raw", file.info(mtx_raw)$size), con_out)
    close(con_in); close(con_out)
    unlink(mtx_raw)
    fc <- gzfile(file.path(path, "features.tsv.gz"), "wt")
    utils::write.table(feat_df, fc, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
    close(fc)
    bc <- gzfile(file.path(path, "barcodes.tsv.gz"), "wt")
    writeLines(bcs, bc)
    close(bc)
  } else {
    utils::write.table(feat_df, file.path(path, "features.tsv"), sep = "\t",
                       row.names = FALSE, col.names = FALSE, quote = FALSE, eol = "\n")
    writeLines(bcs, file.path(path, "barcodes.tsv"))
  }
  invisible(path)
}
