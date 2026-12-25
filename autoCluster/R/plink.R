#' Read and Write 2-Bit PLINK 1.9 Binary Genotype Files (.bed/.bim/.fam)
#'
#' Fast, zero-dependency C++17 reader and writer for standard SNP-major 2-bit
#' PLINK binary files (\code{.bed}, \code{.bim}, \code{.fam}), 100\% compatible
#' with PLINK 1.9, \code{ADMIXTURE}, \code{fastmixture}, and
#' \code{Neural ADMIXTURE}. Minor-allele homozygotes (\code{00}) decode to
#' \code{2}, heterozygotes (\code{10}) to \code{1}, major-allele homozygotes
#' (\code{11}) to \code{0} (preserving ~75--85\% sparsity in
#' \code{Matrix::dgCMatrix}), and missing calls (\code{01}) to \code{NA}.
#'
#' You can also pass a \code{.bed} path or PLINK prefix directly to
#' \code{\link{gcluster}("cohort.bed", mode = "admixture")} to cluster or infer
#' continuous ancestry proportions directly from 2-bit PLINK files.
#'
#' @param prefix File path prefix (with or without the \code{.bed} extension).
#' @param sparse Logical; return a sparse \code{Matrix::dgCMatrix} (default
#'   \code{TRUE}; automatically uses dense storage if \code{sparse = FALSE}).
#' @param G Numeric matrix or sparse \code{dgCMatrix} of diploid genotypes in
#'   \code{\{0, 1, 2\}} (with optional \code{NA}s).
#' @param fam Optional 6-column \code{.fam} data frame; auto-generated if \code{NULL}.
#' @param bim Optional 6-column \code{.bim} data frame; auto-generated if \code{NULL}.
#' @return \code{read_plink()} returns a labelled \code{dgCMatrix} (or dense
#'   \code{matrix}) with attributes \code{fam}, \code{bim}, and \code{n_missing}.
#'   \code{write_plink()} invisibly returns the output prefix.
#' @examples
#' set.seed(1)
#' G <- Matrix::Matrix(matrix(rbinom(20 * 30, 2, 0.2), 20, 30), sparse = TRUE)
#' pref <- tempfile("plink_demo_")
#' write_plink(G, pref)
#' G2 <- read_plink(pref)
#' all(as.matrix(G2) == as.matrix(G))
#' unlink(paste0(pref, c(".bed", ".bim", ".fam")))
#' @export
read_plink <- function(prefix, sparse = TRUE) {
  pref <- sub("\\.bed$", "", prefix, ignore.case = TRUE)
  bed_f <- paste0(pref, ".bed")
  bim_f <- paste0(pref, ".bim")
  fam_f <- paste0(pref, ".fam")
  if (!file.exists(bed_f)) stop("PLINK .bed file not found: ", bed_f)
  if (!file.exists(bim_f)) stop("PLINK .bim file not found: ", bim_f)
  if (!file.exists(fam_f)) stop("PLINK .fam file not found: ", fam_f)

  fam <- utils::read.table(fam_f, header = FALSE, stringsAsFactors = FALSE, comment.char = "")
  bim <- utils::read.table(bim_f, header = FALSE, stringsAsFactors = FALSE, comment.char = "")
  n <- nrow(fam); p <- nrow(bim)
  rn <- as.character(fam[[2L]])
  cn <- as.character(bim[[2L]])

  raw <- read_plink_bed_cpp(bed_f, n, p, isTRUE(sparse))
  if (isTRUE(sparse)) {
    G <- methods::new("dgCMatrix",
                      Dim = c(as.integer(n), as.integer(p)),
                      p = raw$p, i = raw$i, x = raw$x,
                      Dimnames = list(rn, cn))
  } else {
    G <- raw$dense
    dimnames(G) <- list(rn, cn)
  }
  attr(G, "fam") <- fam
  attr(G, "bim") <- bim
  attr(G, "n_missing") <- raw$n_missing
  G
}

#' @rdname read_plink
#' @export
write_plink <- function(G, prefix, fam = NULL, bim = NULL) {
  pref <- sub("\\.bed$", "", prefix, ignore.case = TRUE)
  n <- nrow(G); p <- ncol(G)
  rn <- rownames(G); if (is.null(rn)) rn <- paste0("Ind", seq_len(n))
  cn <- colnames(G); if (is.null(cn)) cn <- paste0("SNP", seq_len(p))

  if (inherits(G, "sparseMatrix")) {
    Gsp <- if (inherits(G, "dgCMatrix")) G else methods::as(G, "dgCMatrix")
    write_plink_bed_cpp(paste0(pref, ".bed"), NULL, Gsp@p, Gsp@i, Gsp@x, n, p)
  } else {
    Gd <- as.matrix(G); storage.mode(Gd) <- "double"
    write_plink_bed_cpp(paste0(pref, ".bed"), Gd, integer(0), integer(0), numeric(0), n, p)
  }

  if (is.null(fam)) {
    fam <- data.frame(FID = rn, IID = rn, PID = 0L, MID = 0L, SEX = 0L, PHENO = -9L)
  }
  if (is.null(bim)) {
    bim <- data.frame(CHR = 1L, SNP = cn, CM = 0L, BP = seq_len(p) * 100L, A1 = "A", A2 = "G")
  }
  utils::write.table(fam, paste0(pref, ".fam"), row.names = FALSE, col.names = FALSE, quote = FALSE, sep = " ", eol = "\n")
  utils::write.table(bim, paste0(pref, ".bim"), row.names = FALSE, col.names = FALSE, quote = FALSE, sep = "\t", eol = "\n")
  invisible(pref)
}
