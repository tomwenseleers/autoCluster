# Co-clustering tumor RNA-seq samples x functional gene modules (Latent Block Model)
set.seed(7L)
subtype <- rep(1:3, each = 20L)  # 3 tumor subtypes (60 samples)
module  <- rep(1:3, each = 8L)   # 3 gene modules (24 genes)

# Block-level expected expression rates (subtype x gene module)
block_rates <- matrix(
  c(10.0, 1.2, 2.0,
     1.5, 9.5, 1.8,
     2.0, 1.4, 11.0),
  nrow = 3L, ncol = 3L, byrow = TRUE
)
Y <- matrix(
  rpois(60L * 24L, lambda = block_rates[subtype, module]),
  nrow = 60L, ncol = 24L,
  dimnames = list(
    paste0("Tumor_", seq_len(60L)),
    c(paste0("CellCycle_", 1:8), paste0("Immune_", 1:8), paste0("Metabolic_", 1:8))
  )
)

# Introduce 5% missing measurements handled natively by variational EM
Y[sample.int(length(Y), round(0.05 * length(Y)))] <- NA_real_

# Select optimal (Kr, Kc) block structure automatically by ICL
fit_bi <- gbicluster(Y, Kr = 2:4, Kc = 2:4, family = poisson(), ncores = 1L, seed = 7L)
c(Kr = fit_bi$Kr, Kc = fit_bi$Kc)
round(fit_bi$block_mean, 2)
table(inferred_subtype = fit_bi$row_cluster, true_subtype = subtype)
table(inferred_module = fit_bi$col_cluster, true_module = module)
head(fit_bi$icl_table[order(fit_bi$icl_table$icl), ], 4)
