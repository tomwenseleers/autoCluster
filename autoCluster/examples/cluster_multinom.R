# Multi-locus bacterial strain typing (MLST) on nominal categorical alleles with NAs
set.seed(12L)
n <- 150L
clonal_complex <- rep(1:3, each = 50L)
alleles <- c("A", "B", "C", "D")

# Distinct allelic distributions across 3 clonal complexes and 8 MLST loci
prob_profiles <- list(
  c(0.75, 0.10, 0.10, 0.05),
  c(0.08, 0.72, 0.12, 0.08),
  c(0.07, 0.08, 0.73, 0.12)
)
mlst <- as.data.frame(lapply(seq_len(8L), function(loc) {
  # Rotate dominant allele per locus across clonal complexes
  shift <- (loc - 1L) %% 3L
  draw <- vapply(clonal_complex, function(cc) {
    p_cc <- prob_profiles[[((cc - 1L + shift) %% 3L) + 1L]]
    sample(alleles, 1L, prob = p_cc)
  }, character(1L))
  # Introduce 8% missing allele calls handled natively by autoCluster
  draw[runif(n) < 0.08] <- NA_character_
  factor(draw, levels = alleles)
}))
colnames(mlst) <- paste0("Locus_", seq_len(8L))
rownames(mlst) <- paste0("Isolate_", seq_len(n))

# Fit multinomial/categorical mixture with automatic K selection
fams <- rep(list(cluster_multinom(levels = 4L)), ncol(mlst))
fit_cat <- gcluster(
  mlst, K_max = 5L, family = fams,
  ic = "icl", nstart = 3L, ncores = 1L, seed = 12L
)
fit_cat
table(inferred = fit_cat$cluster, truth = clonal_complex)

# Inspect estimated allele probabilities for Locus_1 across recovered complexes
loc1_probs <- fit_cat$cat_p[[1L]]
rownames(loc1_probs) <- alleles
colnames(loc1_probs) <- paste0("C", seq_len(fit_cat$K))
round(loc1_probs, 2)
