# Single-matrix Poisson count thinning: cluster + confirm DE markers without double-dipping
sc <- sim_cluster(
  n = 160L, p = 20L, K = 3L, s = 6L,
  family = "poisson", sep = 2.2, seed = 2L
)
colnames(sc$Y) <- c(paste0("Marker_", 1:6), paste0("Noise_", 1:14))
true_markers <- colnames(sc$Y)[1:6]

# Binomial thinning splits a single count matrix into independent training/validation halves
res <- confirm_thinning_clusters(
  sc$Y, train_frac = 0.5, offset = sc$offset,
  K = 3L, sparse = TRUE, control = "FWER", alpha = 0.05,
  nstart = 3L, ncores = 1L, seed = 2L
)

# 1. Universal test of cluster existence (H0: K <= 1)
c(
  K_discovered = res$fit$K,
  K_test_p     = signif(res$K_test$p_value, 3),
  K_rejected   = res$K_test$rejected
)

# 2. FWER-controlled marker confirmation (zero double-dipping false positives)
res$feature_tests[order(res$feature_tests$adjusted), ]
c(
  true_markers_confirmed  = sum(res$confirmed_features %in% true_markers),
  false_markers_confirmed = sum(!res$confirmed_features %in% true_markers)
)
