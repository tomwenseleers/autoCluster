# 1. High-dimensional expression subtyping with group-L0 sparsity & missing values
expr <- sim_cluster(
  n = 150L, p = 40L, K = 3L, s = 8L,
  family = "gaussian", sep = 2.4, na_frac = 0.05, seed = 1L
)
fit_expr <- gcluster(
  expr$Y, K_max = 5L, family = gaussian(),
  sparse = TRUE, ic = "icl", nstart = 3L, ncores = 1L, seed = 1L
)
fit_expr
table(inferred = fit_expr$cluster, truth = expr$cluster)

# 2. Sparse scRNA-seq clustering via zero-copy CSR Bregman e-means & divisive X-e-means
sc <- sim_sparse_scrna(
  n = 240L, p = 240L, K = 3L, n_markers = 60L,
  family = "zinb", mean_bg = 0.10, marker_fold = 20.0, dropout = 0.25, seed = 2L
)
fit_sc <- gcluster(
  sc$Y, K_max = 5L, family = cluster_zinb(), offset = "size",
  sparse = TRUE, engine = "emeans", K_search = "xmeans",
  ncores = 1L, seed = 2L
)
# Collapse cells into cluster-level pseudobulk counts (exact UMI conservation)
pb <- aggregate(fit_sc, sc$Y)
c(K = fit_sc$K, orig_umi = sum(sc$Y), pseudobulk_umi = sum(pb$Y_agg))

# 3. Continuous diploid SNP ancestry admixture (mode = "admixture", trials = 2)
set.seed(3L)
n_ind <- 90L; n_snp <- 200L
Q_true <- rbind(
  matrix(c(0.96, 0.02, 0.02), 25L, 3L, byrow = TRUE),
  matrix(c(0.02, 0.96, 0.02), 25L, 3L, byrow = TRUE),
  matrix(c(0.02, 0.02, 0.96), 25L, 3L, byrow = TRUE),
  matrix(c(0.50, 0.50, 0.00), 15L, 3L, byrow = TRUE)
)
F_anc <- matrix(rbeta(n_snp * 3L, 0.5, 0.5), n_snp, 3L)
P_ind <- Q_true %*% t(F_anc)
G <- matrix(rbinom(n_ind * n_snp, size = 2L, prob = as.numeric(P_ind)), n_ind, n_snp)
fit_adm <- gcluster(
  G, K = 3L, family = binomial(), mode = "admixture",
  trials = 2L, ncores = 1L, seed = 3L
)
round(fit_adm$Q[c(1, 26, 51, 80), ], 2)

# 4. Heterogeneous mixed-type patient phenotyping via auto_cluster() alias
mx <- sim_mixed_cluster(n = 150L, K = 3L, na_frac = 0.10, seed = 4L)
fit_mx <- auto_cluster(
  mx$data, K_max = 4L, family = mx$families,
  ic = "icl", nstart = 2L, ncores = 1L, seed = 4L
)
c(K_mixed = fit_mx$K, missing_entries = fit_mx$n_missing)
