# Bulk RNA-seq overdispersed gene-count clustering with Negative Binomial (NB2)
rna <- sim_cluster(
  n = 180L, p = 24L, K = 3L, s = 12L,
  family = "nb", sep = 2.6, theta = 2.5, seed = 10L
)
rownames(rna$Y) <- paste0("Sample_", seq_len(nrow(rna$Y)))
colnames(rna$Y) <- c(paste0("DEGene_", 1:12), paste0("Housekeeping_", 1:12))
true_markers <- colnames(rna$Y)[seq_len(12L)]

# Automatic NB2 dispersion estimation (theta = NULL) with library-size offsets & sparsity
fit_nb <- gcluster(
  rna$Y, K_max = 4L, family = cluster_nb(), offset = rna$offset,
  sparse = TRUE, ic = "icl", nstart = 2L, ncores = 1L, seed = 10L
)
fit_nb
table(inferred = fit_nb$cluster, truth = rna$cluster)

# Compare estimated cluster expression rates on top differentially expressed genes
round(head(fit_nb$mu, 6), 2)
c(
  true_markers_recovered = sum(true_markers %in% fit_nb$selected_features),
  median_estimated_theta = round(median(fit_nb$disp), 2)
)

# Fixed-dispersion NB2 specification
fit_nb_fix <- gcluster(
  rna$Y, K = 3L, family = cluster_nb(theta = 2.5), offset = rna$offset,
  nstart = 2L, ncores = 1L, seed = 10L
)
round(fit_nb_fix$loglik, 2)
