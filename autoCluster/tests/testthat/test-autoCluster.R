ari <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  s_ij <- sum(choose(tab, 2))
  s_i <- sum(choose(rowSums(tab), 2))
  s_j <- sum(choose(colSums(tab), 2))
  exp_i <- s_i * s_j / choose(n, 2)
  (s_ij - exp_i) / (0.5 * (s_i + s_j) - exp_i)
}

test_that("Gaussian automatic K selection, prediction, and NA handling work accurately", {
  sim <- sim_cluster(n = 240, p = 15, K = 3, family = "gaussian", sep = 2.0, na_frac = 0.1, seed = 1)
  fit <- gcluster(sim$Y, K_max = 5, family = gaussian(), ic = "icl", nstart = 3, ncores = 2)
  expect_s3_class(fit, "autoCluster")
  expect_equal(fit$K, 3L)
  expect_gt(ari(fit$cluster, sim$cluster), 0.92)
  pr <- predict(fit, sim$Y[1:20, ], type = "posterior")
  expect_equal(dim(pr), c(20L, 3L))
  expect_true(all(abs(rowSums(pr) - 1) < 1e-8))
})

test_that("Student-t resists heavy outliers cleanly", {
  sim <- sim_cluster(n = 240, p = 12, K = 3, family = "student_t", sep = 2.0, outlier_frac = 0.08, seed = 2)
  fit_t <- gcluster(sim$Y, K_max = 5, family = cluster_student_t(df = 4), ic = "icl", nstart = 3, ncores = 2)
  expect_equal(fit_t$K, 3L)
  expect_gt(ari(fit_t$cluster, sim$cluster), 0.90)
})

test_that("Poisson, NB2, ZIP, and ZINB recover clusters with offsets and dropout", {
  for (fam_nm in c("poisson", "nb", "zip", "zinb")) {
    fam_obj <- switch(fam_nm, poisson = poisson(), nb = cluster_nb(), zip = cluster_zip(), zinb = cluster_zinb())
    sim <- sim_cluster(n = 240, p = 25, K = 3, family = fam_nm, sep = 1.9, dropout = 0.35, seed = 10)
    fit <- gcluster(sim$Y, K_max = 5, family = fam_obj, offset = sim$offset, ic = "icl", nstart = 3, ncores = 2)
    expect_equal(fit$K, 3L, info = fam_nm)
    expect_gt(ari(fit$cluster, sim$cluster), 0.85, label = fam_nm)
  }
})

test_that("Overdispersed Dirichlet-Multinomial clusters compositional counts without pseudocounts", {
  sim <- sim_cluster(n = 210, p = 30, K = 3, family = "dm", sep = 1.8, seed = 4)
  fit <- gcluster(sim$Y, K_max = 5, family = cluster_dm(), ic = "icl", nstart = 3, ncores = 2)
  expect_equal(fit$K, 3L)
  expect_gt(ari(fit$cluster, sim$cluster), 0.90)
  expect_true(!is.null(fit$alpha_dm))
})

test_that("Mixed-type data table with Tobit censoring, Ordinal, Binary, Poisson, and NAs works", {
  mx <- sim_mixed_cluster(n = 300, K = 3, na_frac = 0.12, seed = 5)
  fit <- gcluster(mx$data, K_max = 5, family = mx$families, ic = "icl", nstart = 3, ncores = 2)
  expect_equal(fit$K, 3L)
  expect_gt(ari(fit$cluster, mx$cluster), 0.88)
  # Auto-detected data.frame families also run cleanly
  fit_auto <- gcluster(mx$data, K = 3, family = "auto", nstart = 2, ncores = 2)
  expect_gt(ari(fit_auto$cluster, mx$cluster), 0.85)
})

test_that("High-dimensional group-L0 feature-sparse clustering recovers signal features", {
  sim <- sim_cluster(n = 210, p = 200, K = 3, s = 12, family = "gaussian", sep = 2.0, seed = 6)
  fit <- gcluster(sim$Y, K_max = 5, family = gaussian(), sparse = TRUE, ic = "icl", nstart = 3, ncores = 2)
  expect_equal(fit$K, 3L)
  expect_gt(ari(fit$cluster, sim$cluster), 0.90)
  tp <- sum(sim$active_features %in% fit$selected_features)
  fp <- sum(!fit$selected_features %in% sim$active_features)
  expect_gte(tp, 10L)
  expect_lte(fp, 5L)
})

test_that("Latent Block Model co-clustering (gbicluster) recovers row and column blocks", {
  set.seed(7)
  r_true <- rep(1:3, each = 25); c_true <- rep(1:3, each = 10)
  C_blk <- matrix(c(8, 1, 2, 1, 9, 1, 2, 1, 10), 3, 3)
  Y_bc <- matrix(rpois(75 * 30, C_blk[r_true, c_true]), 75, 30)
  Y_bc[sample.int(length(Y_bc), 50)] <- NA
  fb <- gbicluster(Y_bc, Kr = 2:4, Kc = 2:4, family = poisson(), ncores = 2)
  expect_equal(fb$Kr, 3L)
  expect_equal(fb$Kc, 3L)
  expect_gt(ari(fb$row_cluster, r_true), 0.95)
  expect_gt(ari(fb$col_cluster, c_true), 0.95)
})

test_that("Channel clustering glmDist / glmCluster / glmAggregate conserve sufficient statistics", {
  set.seed(8)
  # 3 distinct temporal peak shapes across 18 channels
  t_g <- seq_len(120)
  shapes <- cbind(dnorm(t_g, 30, 5), dnorm(t_g, 65, 5), dnorm(t_g, 95, 5))
  ch_grp <- rep(1:3, each = 6)
  scales <- runif(18, 200, 1200)
  Y_ch <- matrix(rpois(120 * 18, shapes[, ch_grp] %*% diag(scales)), 120, 18)
  colnames(Y_ch) <- paste0("mz", 1:18)

  D <- glmDist(Y_ch, family = poisson("identity"), method = "poissondist", nthreads = 2)
  expect_s3_class(D, "dist")
  cl_w <- glmCluster(Y_ch, family = poisson("identity"), method = "poissondist",
                     rowbins = 2L, k = 3L, linkage = "ward", nthreads = 2)
  expect_equal(ari(cl_w$clusterids, ch_grp), 1.0)
  expect_equal(dim(cl_w$Y_agg), c(120L, 3L))
  expect_equal(sum(cl_w$Y_agg), sum(Y_ch))

  cl_b <- glmCluster(Y_ch, family = poisson("identity"), method = "poissondist",
                     k = 3L, linkage = "bregman", nthreads = 2)
  expect_equal(ari(cl_b$clusterids, ch_grp), 1.0)

  ag <- glmAggregate(Y_ch, family = poisson("identity"), clusterids = cl_w$clusterids)
  expect_equal(ag$Y_agg, cl_w$Y_agg)

  # Unified gcluster(margin = 2) API works with BOTH engine = "agglomerative" AND engine = "emeans" + aggregate()!
  fit_ag <- gcluster(Y_ch, margin = 2L, K = 3L, family = poisson(),
                     engine = "agglomerative", rowbins = 2L, ncores = 2)
  expect_s3_class(fit_ag, "autoCluster")
  expect_equal(fit_ag$margin, 2L)
  expect_equal(ari(fit_ag$cluster, ch_grp), 1.0)
  expect_s3_class(fit_ag$hc, "hclust")
  ag_u <- aggregate(fit_ag, Y_ch)
  expect_equal(dim(ag_u$Y_agg), c(120L, 3L))
  expect_equal(sum(ag_u$Y_agg), sum(Y_ch))

  fit_em2 <- gcluster(Y_ch, margin = 2L, K = 3L, family = poisson(), offset = "size",
                      engine = "emeans", ncores = 2, seed = 1L)
  expect_s3_class(fit_em2, "autoCluster")
  expect_equal(fit_em2$margin, 2L)
  expect_equal(ari(fit_em2$cluster, ch_grp), 1.0)
  ag_em2 <- aggregate(fit_em2, Y_ch)
  expect_equal(sum(ag_em2$Y_agg), sum(Y_ch))

  # Row aggregation (margin = 1): sparse scRNA-seq pseudobulking conserves total counts!
  sim_sc <- sim_cluster(n = 90, p = 20, K = 3, s = 10, family = "poisson", sep = 2.0, seed = 12)
  Y_sp <- Matrix::Matrix(sim_sc$Y, sparse = TRUE)
  fit_pb <- gcluster(Y_sp, K = 3L, family = poisson(), offset = "size",
                     engine = "emeans", ncores = 2, seed = 1L)
  pb <- aggregate(fit_pb, Y_sp)
  expect_equal(dim(pb$Y_agg), c(3L, 20L))
  expect_equal(sum(pb$Y_agg), sum(Y_sp))

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    p_d <- plot(fit_ag, type = "dendrogram")
    expect_s3_class(p_d, "ggplot")
  }
})

test_that("Universal inference validate_K, feature tests, count thinning, and fission work", {
  # Signal case: K = 3 -> validate_K rejects K0 = 1, confirms signal features
  sim <- sim_cluster(n = 300, p = 20, K = 3, s = 8, family = "poisson", sep = 2.0, seed = 9)
  tr <- 1:150; va <- 151:300
  f_tr <- gcluster(sim$Y[tr, ], K = 3, family = poisson(), offset = sim$offset[tr],
                   sparse = TRUE, nstart = 3, ncores = 2)
  kt <- validate_K(f_tr, sim$Y[va, ], K0 = 1L, offset_val = sim$offset[va], ncores = 2)
  expect_true(kt$rejected)
  ft <- validate_cluster_features(f_tr, sim$Y[va, ], offset_val = sim$offset[va],
                                  control = "FWER", alpha = 0.05, ncores = 2)
  expect_gte(sum(ft$confirmed & ft$feature %in% sim$active_features), 6L)
  expect_equal(sum(ft$confirmed & !ft$feature %in% sim$active_features), 0L)

  # Single-matrix Poisson count thinning (no double-dipping!)
  ct <- confirm_thinning_clusters(sim$Y, train_frac = 0.5, offset = sim$offset,
                                  K = 3, sparse = TRUE, control = "FWER", nstart = 2, ncores = 2)
  expect_true(ct$K_test$rejected)
  expect_gte(sum(ct$confirmed_features %in% sim$active_features), 6L)
  expect_equal(sum(!ct$confirmed_features %in% sim$active_features), 0L)

  # Single-matrix Gaussian data fission
  sg <- sim_cluster(n = 240, p = 15, K = 3, s = 6, family = "gaussian", sep = 2.2, seed = 11)
  cf <- cluster_fission(sg$Y, dispersion = 1.0, gamma = 1.0, K = 3, sparse = TRUE,
                        control = "FWER", nstart = 2, ncores = 2)
  expect_true(cf$K_test$rejected)
  expect_equal(sum(!cf$confirmed_features %in% sg$active_features), 0L)
})
