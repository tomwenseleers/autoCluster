# Split-sample Universal Inference for post-clustering marker gene confirmation
rna <- sim_cluster(
  n = 200L, p = 20L, K = 3L, s = 8L,
  family = "nb", sep = 2.8, theta = 3.0, seed = 9L
)
colnames(rna$Y) <- c(paste0("TrueMarker_", 1:8), paste0("NoiseGene_", 1:12))
true_markers <- colnames(rna$Y)[1:8]

tr <- seq_len(100L)
va <- 101L:200L

# 1. Discover clusters and candidate markers on training cells only
fit_tr <- gcluster(
  rna$Y[tr, ], K = 3L, family = cluster_nb(), offset = rna$offset[tr],
  sparse = TRUE, nstart = 3L, ncores = 1L, seed = 9L
)

# 2. Confirm cluster-differentiating genes on independent validation cells (FWER control)
res_fwer <- validate_cluster_features(
  fit_tr, rna$Y[va, ], offset_val = rna$offset[va],
  control = "FWER", alpha = 0.05, ncores = 1L
)
head(res_fwer[order(res_fwer$adjusted), ], 10)

# 3. Evaluate all genes under FDR (weighted e-BH) control
res_fdr <- validate_cluster_features(
  fit_tr, rna$Y[va, ], offset_val = rna$offset[va],
  features = colnames(rna$Y), control = "FDR", alpha = 0.05, ncores = 1L
)
c(
  FWER_true_pos  = sum(res_fwer$confirmed & res_fwer$feature %in% true_markers),
  FWER_false_pos = sum(res_fwer$confirmed & !res_fwer$feature %in% true_markers),
  FDR_true_pos   = sum(res_fdr$confirmed  & res_fdr$feature %in% true_markers),
  FDR_false_pos  = sum(res_fdr$confirmed  & !res_fdr$feature %in% true_markers)
)
