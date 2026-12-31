# Oncology histopathology grading cohort with ordered severity scales & missing scores
set.seed(15L)
n <- 150L
phenotype <- rep(1:3, each = 50L)  # Low-grade, Fibrotic-immune, Aggressive-necrotic
grade_labels <- c("None", "Mild", "Moderate", "Severe")
cuts_true <- c(-Inf, -1.1, 0.0, 1.1, Inf)
shifts <- matrix(
  c(-2.0, -2.0, -1.8, -1.8,  1.8,  1.8,
     1.8,  2.0, -1.8, -1.8, -1.8,  1.8,
    -1.8,  1.8,  2.0,  2.0, -1.8, -2.0),
  nrow = 3L, ncol = 6L, byrow = TRUE
)

patho_names <- c("TumorGrade", "Fibrosis", "Inflammation",
                 "Necrosis", "Differentiation", "ImmuneInfilt")
patho <- as.data.frame(lapply(seq_len(6L), function(j) {
  eta <- shifts[phenotype, j] + rlogis(n)
  g <- ordered(cut(eta, breaks = cuts_true, labels = grade_labels))
  g[runif(n) < 0.06] <- NA  # 6% ungraded biopsy fields
  g
}))
colnames(patho) <- patho_names
rownames(patho) <- paste0("Patient_", seq_len(n))

# Fit cumulative-logit ordinal mixture with automatic K selection
fams <- rep(list(cluster_ordinal(levels = 4L)), ncol(patho))
fit_ord <- gcluster(
  patho, K_max = 4L, family = fams,
  ic = "icl", nstart = 2L, ncores = 1L, seed = 15L
)
fit_ord
table(inferred = fit_ord$cluster, truth = phenotype)

# Inspect estimated latent location shifts across pathology axes and cutpoints
round(fit_ord$mu, 2)
round(fit_ord$cuts_list[[1L]], 2)
