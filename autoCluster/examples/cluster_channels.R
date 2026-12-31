# GC/MS chromatographic m/z channel pre-clustering & count-conserving aggregation
set.seed(1L)
scans <- seq_len(300L)
# 4 pure chromatographic elution peaks across 24 m/z ion channels
peaks <- cbind(
  dnorm(scans, 55, 6), dnorm(scans, 115, 7),
  dnorm(scans, 185, 6), dnorm(scans, 245, 8)
)
true_compound <- rep(1:4, each = 6L)
spectra <- matrix(0, nrow = 4L, ncol = 24L)
for (g in 1:4) spectra[g, true_compound == g] <- runif(6L, 600, 1800)
Y <- matrix(
  rpois(300L * 24L, lambda = 0.5 + peaks %*% spectra),
  nrow = 300L, ncol = 24L,
  dimnames = list(paste0("Scan_", scans), paste0("mz_", 40 + seq_len(24L) * 4L))
)

# 1. Agglomerative Ward clustering on Witten Poisson dissimilarity with row binning
res_w <- cluster_channels(
  Y, family = poisson("identity"), method = "poissondist",
  rowbins = 5L, k.max = 8L, nthreads = 1L
)
table(inferred = res_w$clusterids, true_compound = true_compound)
c(orig_TIC = sum(Y), aggregated_TIC = sum(res_w$Y_agg), n_groups = ncol(res_w$Y_agg))

# 2. Exact Bregman likelihood merging via glmCluster() & glmAggregate() aliases
res_b <- glmCluster(
  Y, family = poisson("identity"), method = "poissondist",
  linkage = "bregman", k = 4L, nthreads = 1L
)
agg_b <- glmAggregate(Y, family = poisson("identity"), clusterids = res_b$clusterids)
c(bregman_TIC_exact = sum(agg_b$Y_agg) == sum(Y), dim_agg = ncol(agg_b$Y_agg))

# 3. Unified modern gcluster(margin = 2, engine = "agglomerative") + aggregate() API
fit_ch <- gcluster(
  Y, margin = 2L, family = poisson(), engine = "agglomerative",
  rowbins = 5L, K_max = 8L, ncores = 1L
)
agg_u <- aggregate(fit_ch, Y)
c(K_unified = fit_ch$K, conserved = sum(agg_u$Y_agg) == sum(Y))
