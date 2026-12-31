# Sparse droplet scRNA-seq UMI matrix simulation & divisive Bregman X-e-means clustering
sc <- sim_sparse_scrna(
  n = 360L, p = 300L, K = 4L, n_markers = 80L,
  family = "zinb", mean_bg = 0.10, marker_fold = 22.0, dropout = 0.25, seed = 1L
)

# Verify sparse dgCMatrix structure and high biological + technical zero fraction
c(
  class    = class(sc$Y)[1L],
  cells    = nrow(sc$Y),
  genes    = ncol(sc$Y),
  sparsity = round(sc$sparsity, 3)
)

# Cluster directly on the sparse dgCMatrix without densification
fit_sc <- gcluster(
  sc$Y, K_max = 6L, family = cluster_zinb(), offset = sc$offset,
  sparse = TRUE, engine = "emeans", K_search = "xmeans",
  ncores = 1L, seed = 1L
)
fit_sc
table(inferred = fit_sc$cluster, truth = sc$cluster)
c(
  markers_recovered = sum(sc$markers %in% fit_sc$selected_features),
  total_markers     = length(sc$markers)
)
