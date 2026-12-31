# Outlier-robust clinical metabolomics clustering under severe analytical spikes
met <- sim_cluster(
  n = 150L, p = 12L, K = 3L,
  family = "student_t", sep = 2.2, outlier_frac = 0.08, seed = 2L
)
colnames(met$Y) <- paste0("Metabolite_", seq_len(ncol(met$Y)))

# Heavy-tailed Student-t mixture (df = 4) downweights extreme spikes automatically
fit_t <- gcluster(
  met$Y, K_max = 5L, family = cluster_student_t(df = 4),
  ic = "icl", nstart = 3L, ncores = 1L, seed = 2L
)
fit_t
table(student_t = fit_t$cluster, truth = met$cluster)

# Contrast with standard Gaussian clustering on the same outlier-contaminated data
fit_g <- gcluster(
  met$Y, K_max = 5L, family = gaussian(),
  ic = "icl", nstart = 3L, ncores = 1L, seed = 2L
)
c(K_student_t = fit_t$K, K_gaussian = fit_g$K, true_K = 3L)
