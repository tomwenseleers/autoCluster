# Single-matrix Gaussian data fission for valid post-clustering proteomics inference
prot <- sim_cluster(
  n = 160L, p = 20L, K = 3L, s = 6L,
  family = "gaussian", sep = 2.5, seed = 3L
)
colnames(prot$Y) <- c(paste0("Biomarker_", 1:6), paste0("NullProt_", 1:14))
true_markers <- colnames(prot$Y)[1:6]

# Split single standardised cohort (known assay variance = 1.0) into independent copies
res <- cluster_fission(
  prot$Y, dispersion = 1.0, gamma = 1.0,
  K = 3L, sparse = TRUE, control = "FWER", alpha = 0.05,
  nstart = 3L, ncores = 1L, seed = 3L
)

# Inspect cluster existence test and confirmed differentially expressed proteins
c(
  K_test_log_e = round(res$K_test$log_e, 2),
  K_rejected   = res$K_test$rejected,
  true_pos     = sum(res$confirmed_features %in% true_markers),
  false_pos    = sum(!res$confirmed_features %in% true_markers)
)
res$feature_tests[order(res$feature_tests$adjusted), ]
