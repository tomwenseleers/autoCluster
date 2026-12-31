# Split-sample Universal Likelihood Ratio Inference for K (exact finite-sample validity)
# Part 1: Structured biomarker cohort (true K = 3)
sig <- sim_cluster(
  n = 160L, p = 14L, K = 3L, s = 6L,
  family = "gaussian", sep = 2.5, seed = 1L
)
tr <- seq_len(80L)
va <- 81L:160L

fit_sig <- gcluster(
  sig$Y[tr, ], K = 3L, family = gaussian(),
  sparse = TRUE, nstart = 3L, ncores = 1L, seed = 1L
)

# Test H0: K <= 1 (homogeneity) and H0: K <= 2 on held-out validation cohort
test_k1 <- validate_K(fit_sig, sig$Y[va, ], K0 = 1L, nstart = 3L, ncores = 1L)
test_k2 <- validate_K(fit_sig, sig$Y[va, ], K0 = 2L, nstart = 3L, ncores = 1L)
data.frame(
  scenario = c("Signal (K0=1 vs 3)", "Signal (K0=2 vs 3)"),
  log_e    = round(c(test_k1$log_e, test_k2$log_e), 2),
  p_value  = signif(c(test_k1$p_value, test_k2$p_value), 3),
  rejected = c(test_k1$rejected, test_k2$rejected)
)

# Part 2: Homogeneous null cohort (true K = 1, forcibly over-clustered into K = 3)
set.seed(99L)
Y_null <- matrix(rnorm(160L * 14L), nrow = 160L, ncol = 14L)
fit_null <- gcluster(Y_null[tr, ], K = 3L, family = gaussian(), nstart = 2L, ncores = 1L, seed = 1L)
test_null <- validate_K(fit_null, Y_null[va, ], K0 = 1L, nstart = 2L, ncores = 1L)
c(null_log_e = round(test_null$log_e, 2),
  null_p_value = round(test_null$p_value, 3),
  null_rejected = test_null$rejected)
