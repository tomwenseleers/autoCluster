# Targeted mass-spectrometry proteomics with Limit-of-Detection (LOD) left-censoring
set.seed(18L)
n <- 150L; p <- 10L
endotype <- rep(1:3, each = 50L)

# Latent uncensored log-abundance profiles (many true means fall below LOD = 0)
mu_true <- matrix(
  c(-0.8,  0.5,  2.2,
     2.1, -0.7,  0.3,
     0.2,  2.0, -0.9,
    -0.5,  1.8,  0.1,
     1.9,  0.2, -0.8,
    -0.6, -0.4,  2.0,
     1.6, -0.6,  0.4,
     0.1,  1.9, -0.7,
    -0.9,  0.4,  1.8,
     1.7,  0.1, -0.6),
  nrow = p, ncol = 3L, byrow = TRUE
)
Y_latent <- t(mu_true[, endotype]) + matrix(rnorm(n * p, sd = 0.85), n, p)
# Apply assay Limit of Detection at LOD = 0 (preserve matrix dimensions)
Y_obs <- matrix(pmax(0.0, Y_latent), nrow = n, ncol = p)
colnames(Y_obs) <- paste0("Cytokine_", seq_len(p))
rownames(Y_obs) <- paste0("Patient_", seq_len(n))

c(censored_fraction = round(mean(Y_obs == 0), 3))

# Fit left-censored Tobit Gaussian mixture (explicit LOD = 0)
fit_tob <- gcluster(
  Y_obs, K_max = 5L, family = cluster_tobit(lod = 0),
  ic = "icl", nstart = 3L, ncores = 1L, seed = 18L
)
fit_tob
table(inferred = fit_tob$cluster, truth = endotype)

# Estimated latent uncensored cluster means accurately recover sub-LOD values (< 0)
round(head(fit_tob$mu, 5), 2)

# Auto-LOD mode (lod = NULL uses each column's observed minimum)
fit_auto_lod <- gcluster(
  Y_obs, K = 3L, family = cluster_tobit(), nstart = 2L, ncores = 1L, seed = 18L
)
round(fit_auto_lod$loglik, 2)
