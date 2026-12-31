# Quickstart: Automatic-K feature-selecting clustering + valid post-clustering inference
# Simulated multi-subtype gene expression cohort (150 samples x 30 genes; 8 true markers)
sim <- sim_cluster(
  n = 150L, p = 30L, K = 3L, s = 8L,
  family = "gaussian", sep = 2.4, na_frac = 0.05, seed = 42L
)
rownames(sim$Y) <- paste0("Sample_", seq_len(nrow(sim$Y)))
colnames(sim$Y) <- c(paste0("Marker_", 1:8), paste0("Noise_", 1:22))

# Split into discovery (training) and independent validation cohorts
tr <- seq_len(90L)
va <- 91L:150L

# 1. Fit sparse mixture model with automatic K selection via ICL
fit <- gcluster(
  sim$Y[tr, ], K_max = 5L, family = gaussian(),
  sparse = TRUE, ic = "icl", nstart = 3L, ncores = 1L, seed = 1L
)
fit

# 2. Out-of-sample cluster prediction on validation cohort
pred_va <- predict(fit, newdata = sim$Y[va, ], type = "cluster")
table(inferred = pred_va, truth = sim$cluster[va])

# 3. Exact finite-sample Universal Inference testing H0: K <= 1 (no double-dipping)
k_test <- validate_K(fit, sim$Y[va, ], K0 = 1L, nstart = 3L, ncores = 1L)
c(K0 = k_test$K0, K1 = k_test$K1, p_value = signif(k_test$p_value, 3), rejected = k_test$rejected)
