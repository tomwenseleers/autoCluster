# Round-trip 10x Genomics scRNA-seq I/O (.mtx.gz directory & optional .h5) + direct clustering
sc <- sim_sparse_scrna(
  n = 90L, p = 120L, K = 3L, n_markers = 45L,
  family = "nb", mean_bg = 0.10, marker_fold = 18.0, seed = 1L
)

# 1. Write standard gzipped 10x Matrix Market directory (genes x cells on disk)
d10x <- tempfile("demo_10x_")
write_10x(sc$Y, d10x, format = "mtx", gzip = TRUE)
list.files(d10x)

# 2. Read back as sparse dgCMatrix (cells x genes) with attached library-size offset
Y_in <- read_10x(d10x, compute_offset = TRUE)
c(
  dims_match = identical(dim(Y_in), dim(sc$Y)),
  exact_counts = all(as.matrix(Y_in) == as.matrix(sc$Y)),
  has_offset = !is.null(attr(Y_in, "offset"))
)

# Optional QC filtering on minimum expressing cells / detected genes
Y_qc <- read_10x(d10x, min_cells = 3L, min_features = 5L)
dim(Y_qc)

# 3. Pass the 10x directory path directly to gcluster() for one-step clustering
fit_10x <- gcluster(d10x, K = 3L, ncores = 1L, seed = 1L)
table(inferred = fit_10x$cluster, truth = sc$cluster)

# 4. Optional 10x Cell Ranger v3 HDF5 (.h5) round-trip if Bioconductor 'rhdf5' is installed
if (requireNamespace("rhdf5", quietly = TRUE)) {
  f_h5 <- tempfile(fileext = ".h5")
  write_10x(sc$Y, f_h5, format = "h5")
  Y_h5 <- read_10x(f_h5)
  print(c(h5_exact_match = all(as.matrix(Y_h5) == as.matrix(sc$Y))))
  unlink(f_h5)
}

# Clean up temporary 10x directory
unlink(d10x, recursive = TRUE)
