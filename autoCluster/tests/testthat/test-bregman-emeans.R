ari_simple <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  c2 <- function(x) sum(x * (x - 1) / 2)
  idx <- c2(tab); r <- c2(rowSums(tab)); cc <- c2(colSums(tab)); tot <- n * (n - 1) / 2
  exp_i <- r * cc / tot
  (idx - exp_i) / max(1e-12, 0.5 * (r + cc) - exp_i)
}

test_that("Sparse CSR Bregman e-means & divisive Bregman X-e-means work across exponential families", {
  # 1. Sparse Poisson with varying library-size offsets (K = 3, non-power-of-2 merge test!)
  sc_p <- sim_sparse_scrna(n = 450, p = 300, K = 3, n_markers = 60,
                           family = "poisson", mean_bg = 0.08, marker_fold = 15, seed = 10)
  fit_p <- gcluster(sc_p$Y, K_max = 6, family = poisson(), offset = sc_p$offset,
                    sparse = TRUE, engine = "emeans", K_search = "xmeans",
                    epochs = 6, ncores = 2, seed = 1)
  expect_s3_class(fit_p, "autoCluster")
  expect_equal(fit_p$engine, "emeans")
  expect_equal(fit_p$K_search, "xmeans")
  expect_equal(fit_p$K, 3L)
  expect_gt(ari_simple(fit_p$cluster, sc_p$cluster), 0.90)

  # 2. Sparse ZINB scRNA-seq (K = 4, 30% dropout, feature-sparse X-e-means)
  sc_z <- sim_sparse_scrna(n = 600, p = 400, K = 4, n_markers = 80,
                           family = "zinb", mean_bg = 0.08, marker_fold = 16,
                           theta = 2.5, dropout = 0.30, seed = 11)
  fit_z <- gcluster(sc_z$Y, K_max = 7, family = cluster_zinb(), offset = sc_z$offset,
                    sparse = TRUE, engine = "emeans", K_search = "xmeans",
                    epochs = 6, ncores = 2, seed = 2)
  expect_equal(fit_z$K, 4L)
  expect_gt(ari_simple(fit_z$cluster, sc_z$cluster), 0.88)

  # 3. Sparse NB2 hard Bregman e-means (fixed K = 3)
  sc_nb <- sim_sparse_scrna(n = 360, p = 250, K = 3, n_markers = 60,
                            family = "nb", mean_bg = 0.08, marker_fold = 15, seed = 12)
  fit_nb <- gcluster(sc_nb$Y, K = 3, family = cluster_nb(), offset = sc_nb$offset,
                     mode = "hard", engine = "emeans", epochs = 6, ncores = 2, seed = 3)
  expect_equal(fit_nb$K, 3L)
  expect_gt(ari_simple(fit_nb$cluster, sc_nb$cluster), 0.90)

  # 4. Sparse Dirichlet-Multinomial (exact O(nnz * K) CRT EMA!)
  dm <- sim_cluster(n = 300, p = 60, K = 3, family = "dm", sep = 2.0, seed = 13)
  Y_dm_sp <- Matrix::Matrix(dm$Y, sparse = TRUE)
  fit_dm <- gcluster(Y_dm_sp, K_max = 6, family = cluster_dm(),
                     engine = "emeans", K_search = "xmeans", epochs = 8, ncores = 2, seed = 4)
  expect_equal(fit_dm$K, 3L)
  expect_gt(ari_simple(fit_dm$cluster, dm$cluster), 0.95)

  # 5. Dense Gaussian & Student-t Bregman X-e-means
  sg <- sim_cluster(n = 360, p = 40, K = 3, s = 15, family = "gaussian", sep = 2.4, seed = 14)
  fit_g <- gcluster(sg$Y, K_max = 6, family = gaussian(), sparse = TRUE,
                    engine = "emeans", K_search = "xmeans", epochs = 6, ncores = 2, seed = 5)
  expect_equal(fit_g$K, 3L)
  expect_gt(ari_simple(fit_g$cluster, sg$cluster), 0.95)

  # 6. Zero-copy sparse predict() and validate_K()
  tr <- 1:300; va <- 301:450
  fit_tr <- gcluster(sc_p$Y[tr, ], K = 3, family = poisson(), offset = sc_p$offset[tr],
                     engine = "emeans", epochs = 6, ncores = 2, seed = 6)
  pred_va <- predict(fit_tr, newdata = sc_p$Y[va, ], offset = sc_p$offset[va], type = "cluster")
  expect_equal(length(pred_va), length(va))
  expect_gt(ari_simple(pred_va, sc_p$cluster[va]), 0.90)

  kt <- validate_K(fit_tr, sc_p$Y[va, ], K0 = 1L, offset_val = sc_p$offset[va], ncores = 2)
  expect_true(kt$rejected)
  expect_lt(kt$p_value, 1e-5)

  # 7. Pure-null K* = 1 sparse ZINB X-e-means must not over-split
  sc_null <- sim_sparse_scrna(n = 300, p = 200, K = 1, n_markers = 0,
                              family = "zinb", mean_bg = 0.08, theta = 2.5,
                              dropout = 0.30, seed = 15)
  fit_null <- gcluster(sc_null$Y, K_max = 5, family = cluster_zinb(), offset = sc_null$offset,
                       sparse = TRUE, K_search = "xmeans", epochs = 5, ncores = 2, seed = 7)
  expect_equal(fit_null$K, 1L)

  # 8. Built-in UMAP and t-SNE visualisations (including sparse dgCMatrix via newdata)
  if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("uwot", quietly = TRUE)) {
    p_u <- plot(fit_p, type = "umap", newdata = sc_p$Y)
    expect_s3_class(p_u, "ggplot")
  }
  if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("Rtsne", quietly = TRUE)) {
    p_t <- plot(fit_g, type = "tsne")
    expect_s3_class(p_t, "ggplot")
  }

  # 9. Diploid SNP population structure (trials = 2) & continuous Binomial Admixture EM
  set.seed(16)
  n_pop <- 180L; p_snp <- 400L; K_pop <- 3L
  p0 <- stats::runif(p_snp, 0.1, 0.45)
  fst <- 0.10; s_bn <- (1 - fst) / fst
  F_true <- matrix(0, p_snp, K_pop)
  for (k in seq_len(K_pop)) F_true[, k] <- stats::rbeta(p_snp, p0 * s_bn, (1 - p0) * s_bn)
  Q_true <- matrix(0, n_pop, K_pop)
  # 120 unadmixed + 60 admixed individuals
  Q_true[cbind(1:120, rep(1:3, each = 40))] <- 1.0
  for (i in 121:180) { g <- stats::rgamma(3, 0.4); Q_true[i, ] <- g / sum(g) }
  P_ij <- Q_true %*% t(F_true)
  G_mat <- matrix(stats::rbinom(n_pop * p_snp, 2L, as.numeric(P_ij)), n_pop, p_snp)
  G_sp <- Matrix::Matrix(G_mat, sparse = TRUE)

  fit_adm <- gcluster(G_sp, K_max = 5L, family = binomial(), trials = 2L,
                      mode = "admixture", ncores = 2L, seed = 1L)
  expect_equal(fit_adm$K, 3L)
  expect_equal(dim(fit_adm$Q), c(n_pop, 3L))
  expect_true(all(abs(rowSums(fit_adm$Q) - 1) < 1e-6))
  # Check Q correlation against true Q after column matching
  cors <- abs(stats::cor(fit_adm$Q, Q_true))
  best_r <- mean(apply(cors, 1L, max))
  expect_gt(best_r, 0.94)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    p_adm <- plot(fit_adm, type = "admixture")
    expect_s3_class(p_adm, "ggplot")
  }

  # 10. Direct 2-bit PLINK .bed/.bim/.fam round-trip (with NAs) + direct gcluster("*.bed")
  G_na <- G_mat
  G_na[sample.int(length(G_na), 100L)] <- NA_real_
  pref <- tempfile("ac_plink_test_")
  on.exit(unlink(paste0(pref, c(".bed", ".bim", ".fam"))), add = TRUE)
  write_plink(G_na, pref)
  G_rt <- read_plink(pref, sparse = FALSE)
  expect_equal(dim(G_rt), dim(G_na))
  expect_true(all(is.na(G_rt) == is.na(G_na)))
  expect_true(all(G_rt[!is.na(G_na)] == G_na[!is.na(G_na)]))
  G_sp_rt <- read_plink(pref, sparse = TRUE)
  expect_s4_class(G_sp_rt, "dgCMatrix")
  expect_equal(as.integer(attr(G_sp_rt, "n_missing")), sum(is.na(G_na)))

  fit_bed <- gcluster(paste0(pref, ".bed"), K_max = 5L, mode = "admixture",
                      ncores = 2L, seed = 1L)
  expect_equal(fit_bed$K, 3L)
  expect_gt(mean(apply(abs(stats::cor(fit_bed$Q, Q_true)), 1L, max)), 0.93)

  # 11. Direct 10x Genomics .mtx.gz directory & 10x .h5 round-trip + direct gcluster(path)
  d10x <- tempfile("ac_10x_dir_")
  on.exit(unlink(d10x, recursive = TRUE), add = TRUE)
  write_10x(sc_p$Y, d10x, format = "mtx", gzip = TRUE)
  Y_10x <- read_10x(d10x)
  expect_s4_class(Y_10x, "dgCMatrix")
  expect_equal(dim(Y_10x), dim(sc_p$Y))
  expect_equal(Matrix::nnzero(Y_10x), Matrix::nnzero(sc_p$Y))
  expect_equal(length(attr(Y_10x, "offset")), nrow(sc_p$Y))
  fit_10x <- gcluster(d10x, K_max = 6L, family = poisson(), epochs = 5L, ncores = 2L, seed = 1L)
  expect_equal(fit_10x$K, 3L)
  expect_gt(ari_simple(fit_10x$cluster, sc_p$cluster), 0.88)
  if (requireNamespace("rhdf5", quietly = TRUE)) {
    h5_f <- tempfile("ac_10x_", fileext = ".h5")
    on.exit(unlink(h5_f), add = TRUE)
    write_10x(sc_p$Y, h5_f, format = "h5")
    Y_h5 <- read_10x(h5_f)
    expect_s4_class(Y_h5, "dgCMatrix")
    expect_equal(dim(Y_h5), dim(sc_p$Y))
    expect_equal(sum(abs(Y_h5 - sc_p$Y)), 0)
  }
})
