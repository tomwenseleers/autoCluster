# 2-bit PLINK 1.9 binary genotype I/O (.bed/.bim/.fam) + direct ancestry admixture
set.seed(21L)
n_ind <- 90L; n_snp <- 180L
Q_true <- rbind(
  matrix(c(0.96, 0.02, 0.02), 25L, 3L, byrow = TRUE),
  matrix(c(0.02, 0.96, 0.02), 25L, 3L, byrow = TRUE),
  matrix(c(0.02, 0.02, 0.96), 25L, 3L, byrow = TRUE),
  matrix(c(0.50, 0.50, 0.00), 15L, 3L, byrow = TRUE)
)
F_anc <- matrix(rbeta(n_snp * 3L, 0.5, 0.5), n_snp, 3L)
P_ind <- Q_true %*% t(F_anc)
G <- matrix(
  rbinom(n_ind * n_snp, size = 2L, prob = as.numeric(P_ind)),
  nrow = n_ind, ncol = n_snp,
  dimnames = list(paste0("Ind_", seq_len(n_ind)), paste0("rs", seq_len(n_snp)))
)
# Add 3% missing genotype calls (encoded as 01 in 2-bit PLINK .bed)
na_idx <- sample.int(length(G), round(0.03 * length(G)))
G[na_idx] <- NA_real_

# 1. Write 2-bit PLINK .bed / .bim / .fam files and read back as sparse dgCMatrix
pref <- tempfile("plink_cohort_")
write_plink(G, pref)
G_sp <- read_plink(pref, sparse = TRUE)
c(
  dims = paste(dim(G_sp), collapse = "x"),
  n_missing_preserved = identical(attr(G_sp, "n_missing"), length(na_idx)),
  observed_exact = all(as.matrix(G_sp)[!is.na(G)] == G[!is.na(G)])
)

# 2. Infer continuous diploid ancestry proportions directly from the PLINK prefix
fit_plink <- gcluster(pref, mode = "admixture", K = 3L, ncores = 1L, seed = 21L)
round(fit_plink$Q[c(1, 26, 51, 80), ], 2)

# Clean up temporary PLINK files
unlink(paste0(pref, c(".bed", ".bim", ".fam")))
