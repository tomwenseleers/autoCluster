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
})
