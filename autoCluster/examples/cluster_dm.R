# Gut microbiome enterotype clustering via Dirichlet-Multinomial (no pseudocounts)
gut <- sim_cluster(n = 150L, p = 24L, K = 3L, family = "dm", sep = 2.0, seed = 4L)
taxa <- c(
  "Bacteroides", "Prevotella", "Ruminococcus", "Faecalibacterium",
  "Roseburia", "Akkermansia", "Bifidobacterium", "Blautia",
  "Alistipes", "Parabacteroides", "Coprococcus", "Dorea",
  "Lachnospira", "Oscillibacter", "Subdoligranulum", "Eubacterium",
  "Dialister", "Veillonella", "Streptococcus", "Lactobacillus",
  "Clostridium", "Escherichia", "Desulfovibrio", "Methanobrevibacter"
)
rownames(gut$Y) <- paste0("Subject_", seq_len(nrow(gut$Y)))
colnames(gut$Y) <- taxa

# Fit exact Dirichlet-Multinomial mixture directly on raw sequencing counts
fit_dm <- gcluster(
  gut$Y, K_max = 5L, family = cluster_dm(),
  ic = "icl", nstart = 3L, ncores = 1L, seed = 4L
)
fit_dm
table(enterotype = fit_dm$cluster, truth = gut$cluster)

# Inspect Dirichlet precision (sum of alpha_k) and top enriched taxa per enterotype
round(colSums(fit_dm$alpha_dm), 1)
rel_abund <- sweep(fit_dm$alpha_dm, 2L, colSums(fit_dm$alpha_dm), "/")
apply(rel_abund, 2L, function(v) names(sort(v, decreasing = TRUE))[1:3])

# Optional community dissimilarity summary using vegan (if installed)
if (requireNamespace("vegan", quietly = TRUE)) {
  bc <- as.matrix(vegan::vegdist(gut$Y, method = "bray"))
  same <- outer(fit_dm$cluster, fit_dm$cluster, "==")
  ut <- upper.tri(bc)
  c(
    within_enterotype_BC  = round(mean(bc[ut & same]), 3),
    between_enterotype_BC = round(mean(bc[ut & !same]), 3)
  )
}
