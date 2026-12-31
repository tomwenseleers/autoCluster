# Downstream S3 workflow on a single-cell Poisson count cohort
sim <- sim_cluster(
  n = 120L, p = 24L, K = 3L, s = 10L,
  family = "poisson", sep = 2.4, seed = 11L
)
rownames(sim$Y) <- paste0("Cell_", seq_len(nrow(sim$Y)))
colnames(sim$Y) <- c(paste0("Marker_", 1:10), paste0("Bg_", 1:14))

tr <- seq_len(90L)
te <- 91L:120L

fit <- gcluster(
  sim$Y[tr, ], K_max = 4L, family = poisson(), offset = sim$offset[tr],
  sparse = TRUE, ic = "icl", nstart = 2L, ncores = 1L, seed = 11L
)

# Print, summary (with K selection table), and centroid extraction via coef()
print(fit)
summary(fit)
round(head(coef(fit), 6), 2)

# Out-of-sample prediction: MAP cluster labels, posterior probabilities, and log-likelihood
pred_cl   <- predict(fit, newdata = sim$Y[te, ], offset = sim$offset[te], type = "cluster")
pred_post <- predict(fit, newdata = sim$Y[te, ], offset = sim$offset[te], type = "posterior")
pred_ll   <- predict(fit, newdata = sim$Y[te, ], offset = sim$offset[te], type = "loglik")
table(predicted = pred_cl, truth = sim$cluster[te])
round(head(pred_post, 4), 3)
round(pred_ll, 2)

# Exact sufficient-statistic pseudobulk aggregation along rows (margin = 1)
pb <- aggregate(fit, sim$Y[tr, ])
c(orig_counts = sum(sim$Y[tr, ]), pseudobulk_counts = sum(pb$Y_agg))

# Agglomerative channel fit for dendrogram visualisation
fit_hc <- gcluster(
  sim$Y[tr, 1:10], margin = 2L, K = 3L, family = poisson(),
  engine = "agglomerative", ncores = 1L
)

# Visualisation methods (guarded for optional Suggests packages)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  print(plot(fit, type = "ic"))
  print(plot(fit, type = "clusters"))
  print(plot(fit, type = "centroids", top = 10L))
  print(plot(fit, type = "admixture"))
  print(plot(fit_hc, type = "dendrogram"))

  if (requireNamespace("uwot", quietly = TRUE)) {
    print(plot(fit, type = "umap", n_pcs = 10L, n_epochs = 60L, seed = 1L))
  }
  if (requireNamespace("Rtsne", quietly = TRUE)) {
    print(plot(fit, type = "tsne", n_pcs = 10L, max_iter = 250L, seed = 1L))
  }
}
