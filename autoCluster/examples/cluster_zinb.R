# Droplet single-cell RNA-seq clustering with Zero-Inflated Negative Binomial (ZINB)
sc <- sim_cluster(
  n = 150L, p = 16L, K = 3L, s = 12L,
  family = "zinb", sep = 2.8, theta = 2.5, dropout = 0.25, seed = 2L
)
rownames(sc$Y) <- paste0("Cell_", seq_len(nrow(sc$Y)))
colnames(sc$Y) <- c(paste0("MarkerGene_", 1:12), paste0("NoiseGene_", 1:4))
true_markers <- colnames(sc$Y)[seq_len(12L)]

# Jointly account for sequencing depth (offset), NB2 overdispersion, and technical dropout
fit_zinb <- gcluster(
  sc$Y, K_max = 4L, family = cluster_zinb(), offset = sc$offset,
  sparse = TRUE, ic = "icl", nstart = 2L, max_iter = 50L, ncores = 1L, seed = 2L
)
fit_zinb
table(inferred = fit_zinb$cluster, truth = sc$cluster)

# Inspect active marker recovery, cluster expression rates, and estimated dropout (pi0)
c(
  markers_found = sum(true_markers %in% fit_zinb$selected_features),
  false_positives = sum(!fit_zinb$selected_features %in% true_markers),
  median_dropout = round(median(fit_zinb$pi0), 2)
)
round(head(fit_zinb$mu, 5), 2)
