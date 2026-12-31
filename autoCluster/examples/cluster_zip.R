# Ecological community clustering with excess non-detection zeros (Zero-Inflated Poisson)
eco <- sim_cluster(
  n = 150L, p = 18L, K = 3L, s = 12L,
  family = "zip", sep = 2.4, dropout = 0.30, seed = 5L
)
rownames(eco$Y) <- paste0("Plot_", seq_len(nrow(eco$Y)))
colnames(eco$Y) <- c(paste0("IndicatorSp_", 1:12), paste0("CosmopolitanSp_", 1:6))

# Model site sampling effort via offset and structural absences via cluster_zip()
fit_zip <- gcluster(
  eco$Y, K_max = 4L, family = cluster_zip(), offset = eco$offset,
  sparse = TRUE, ic = "icl", nstart = 2L, ncores = 1L, seed = 5L
)
fit_zip
table(inferred = fit_zip$cluster, truth = eco$cluster)

# Inspect estimated Poisson intensities (mu) and structural-zero dropout rates (pi0)
round(head(fit_zip$mu, 5), 2)
round(head(fit_zip$pi0, 5), 2)
