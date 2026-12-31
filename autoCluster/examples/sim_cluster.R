# Multi-family synthetic clustering benchmarks generated via sim_cluster()
# 1. Sparse high-dimensional Gaussian expression with 10% missing values (NA)
sim_g <- sim_cluster(
  n = 120L, p = 30L, K = 3L, s = 8L,
  family = "gaussian", sep = 2.3, na_frac = 0.10, seed = 1L
)
fit_g <- gcluster(sim_g$Y, K_max = 4L, sparse = TRUE, nstart = 2L, ncores = 1L, seed = 1L)

# 2. Zero-inflated Negative Binomial (scRNA-seq) counts with sequencing-depth offsets
sim_z <- sim_cluster(
  n = 150L, p = 16L, K = 3L, s = 12L,
  family = "zinb", sep = 2.8, theta = 2.5, dropout = 0.25, seed = 2L
)
fit_z <- gcluster(
  sim_z$Y, K_max = 4L, family = cluster_zinb(), offset = sim_z$offset,
  sparse = TRUE, nstart = 1L, max_iter = 45L, ncores = 1L, seed = 2L
)

# 3. Overdispersed Dirichlet-Multinomial microbiome compositions
sim_d <- sim_cluster(
  n = 120L, p = 18L, K = 3L, family = "dm", sep = 2.0, seed = 3L
)
fit_d <- gcluster(sim_d$Y, K_max = 4L, family = cluster_dm(), nstart = 2L, ncores = 1L, seed = 3L)

# Summary of generated datasets and recovered cluster counts
data.frame(
  family     = c("gaussian", "zinb", "dm"),
  na_frac    = round(c(mean(is.na(sim_g$Y)), mean(is.na(sim_z$Y)), mean(is.na(sim_d$Y))), 2),
  zero_frac  = round(c(mean(sim_g$Y == 0, na.rm = TRUE), mean(sim_z$Y == 0), mean(sim_d$Y == 0)), 2),
  true_K     = c(3L, 3L, 3L),
  inferred_K = c(fit_g$K, fit_z$K, fit_d$K)
)
