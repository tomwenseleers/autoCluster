# Heterogeneous clinical patient phenotyping benchmark (mixed types, censoring & NAs)
mx <- sim_mixed_cluster(n = 210L, K = 3L, na_frac = 0.10, seed = 5L)

# Inspect column modalities, missingness, and Tobit left-censoring at LOD = 0
str(mx$data, vec.len = 2L)
c(
  overall_na_frac  = round(mean(is.na(as.matrix(mx$data))), 3),
  IL6_censored_pct = round(100 * mean(mx$data$IL6_lod == 0, na.rm = TRUE), 1)
)

# 1. Fit with explicit per-column families (Gaussian, Tobit, Binomial, Ordinal, Poisson)
fit_exp <- gcluster(
  mx$data, K_max = 5L, family = mx$families,
  ic = "icl", nstart = 3L, ncores = 1L, seed = 5L
)
fit_exp
table(inferred = fit_exp$cluster, true_endotype = mx$cluster)

# 2. Automatic family detection directly from data.frame column types
fit_auto <- gcluster(
  mx$data, K = 3L, family = "auto",
  nstart = 2L, ncores = 1L, seed = 5L
)
table(auto_detected = fit_auto$cluster, true_endotype = mx$cluster)
