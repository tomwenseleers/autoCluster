# GC/MS chromatogram m/z channel dissimilarities across 3 co-eluting chemical compounds
set.seed(8L)
scans <- seq_len(160L)
# 3 distinct chromatographic elution peaks across retention time
elution <- cbind(
  CompoundA = dnorm(scans, mean = 40, sd = 6),
  CompoundB = dnorm(scans, mean = 82, sd = 7),
  CompoundC = dnorm(scans, mean = 125, sd = 6)
)
compound_id <- rep(1:3, each = 6L)
ion_scale <- runif(18L, min = 300, max = 3000)  # 10x variation in m/z sensitivity
Y_gcms <- matrix(
  rpois(160L * 18L, lambda = 0.5 + elution[, compound_id] %*% diag(ion_scale)),
  nrow = 160L, ncol = 18L,
  dimnames = list(paste0("Scan_", scans), paste0("mz_", 50 + seq_len(18L) * 5L))
)

# 1. Size-adjusted Witten Poisson dissimilarity (invariant to m/z scaling)
D_pois <- cluster_dist(
  Y_gcms, family = poisson("identity"), method = "poissondist", nthreads = 1L
)

# 2. Pooled-deviance dissimilarity via glmDist() compatibility alias
D_dev <- glmDist(
  Y_gcms, family = poisson("identity"), method = "deviance", nthreads = 1L
)

# Verify sharp separation between same-compound vs different-compound m/z channels
M_pois <- as.matrix(D_pois)
same <- outer(compound_id, compound_id, "==")
ut <- upper.tri(M_pois)
c(
  within_compound_dist  = round(mean(M_pois[ut & same]), 2),
  between_compound_dist = round(mean(M_pois[ut & !same]), 2),
  n_pairs = length(D_dev)
)

# 3. Native missing-entry (NA) support
Y_na <- Y_gcms
Y_na[sample.int(length(Y_na), 40L)] <- NA_real_
D_na <- cluster_dist(Y_na, family = poisson("identity"), method = "poissondist", nthreads = 1L)
anyNA(D_na)

# 4. Hierarchical grouping on D_pois (using optional fastcluster / ape if installed)
hc <- if (requireNamespace("fastcluster", quietly = TRUE)) {
  fastcluster::hclust(D_pois, method = "ward.D")
} else {
  stats::hclust(D_pois, method = "ward.D")
}
table(cluster = cutree(hc, k = 3L), true_compound = compound_id)
if (requireNamespace("ape", quietly = TRUE)) {
  phy <- ape::as.phylo(hc)
  c(n_tips = length(phy$tip.label), n_nodes = phy$Nnode)
}
