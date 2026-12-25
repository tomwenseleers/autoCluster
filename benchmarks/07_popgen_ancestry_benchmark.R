#!/usr/bin/env Rscript
# ==============================================================================
# Realistic Population Structure & Ancestry Inference Benchmarks
#   - Scenario 1 (1000-Genomes scale): n = 2,500 individuals x p = 50,000 diploid SNPs
#     (125M genotypes, Balding-Nichols F_ST = 0.08, K* = 5, 35% continuously admixed!)
#   - Scenario 2 (Fine-scale low-F_ST): n = 1,500 individuals x p = 50,000 diploid SNPs
#     (Balding-Nichols F_ST = 0.015, K* = 4, 25% admixed + 5% missing genotypes NA!)
#   - Scenario 3 (Panmictic null): n = 1,000 individuals x p = 20,000 diploid SNPs
#     (F_ST = 0, K* = 1): verifies zero false population splitting + validate_K()!
#
# Benchmarked head-to-head against standard population-genetics tools:
#   1. autoCluster Diploid Admixture (mode = "admixture", trials = 2, auto-K SQUAREM EM)
#   2. autoCluster Diploid Sparse X-e-means (mode = "mixture", trials = 2, auto-K + AIMs)
#   3. LEA::snmf() (Frichot et al. 2014 C engine — canonical fast rival to ADMIXTURE &
#      fastSTRUCTURE, sweeping K = 1..7 with cross-entropy K selection)
#   4. adegenet::find.clusters() (Jombart et al. 2010 DAPC — PCA + BIC k-means)
#   5. Sparse irlba EIGENSTRAT PCA + mclust GMM
# ==============================================================================

suppressPackageStartupMessages({
  library(autoCluster)
  library(Matrix)
  library(LEA)
  library(adegenet)
  library(irlba)
  library(mclust)
})

out_dir <- "c:/Users/bherr/Documents/Github/autoCluster/benchmarks/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
nc_max <- min(8L, max(2L, parallel::detectCores(logical = FALSE)))

ari <- function(a, b) {
  if (length(unique(a)) == 1L && length(unique(b)) == 1L) return(1.0)
  if (length(unique(a)) == 1L || length(unique(b)) == 1L) return(0.0)
  tab <- table(a, b)
  n <- sum(tab)
  c2 <- function(x) sum(x * (x - 1) / 2)
  idx <- c2(tab); r <- c2(rowSums(tab)); cc <- c2(colSums(tab)); tot <- n * (n - 1) / 2
  exp_i <- r * cc / tot
  (idx - exp_i) / max(1e-12, 0.5 * (r + cc) - exp_i)
}

# Optimal column alignment of estimated Q (n x K_hat) to true Q (n x K_true)
eval_Q <- function(Q_hat, Q_true) {
  Kh <- ncol(Q_hat); Kt <- ncol(Q_true)
  if (Kh != Kt) {
    # Still report mean best-matched correlation across true ancestries
    C <- suppressWarnings(stats::cor(Q_true, Q_hat))
    C[!is.finite(C)] <- 0
    return(list(Q_rmse = NA_real_, Q_cor = mean(apply(C, 1L, max)), Q_aligned = NULL))
  }
  # Exact permutation search for K <= 7
  perms <- function(v) {
    if (length(v) == 1L) return(matrix(v, 1L, 1L))
    res <- NULL
    for (i in seq_along(v)) {
      sub <- perms(v[-i])
      res <- rbind(res, cbind(v[i], sub))
    }
    res
  }
  P <- perms(seq_len(Kt))
  best_rmse <- Inf; best_perm <- seq_len(Kt)
  for (r in seq_len(nrow(P))) {
    rm_v <- sqrt(mean((Q_hat[, P[r, ], drop = FALSE] - Q_true)^2))
    if (rm_v < best_rmse) { best_rmse <- rm_v; best_perm <- P[r, ] }
  }
  Qa <- Q_hat[, best_perm, drop = FALSE]
  cors <- vapply(seq_len(Kt), function(k) {
    v <- suppressWarnings(stats::cor(Qa[, k], Q_true[, k]))
    if (is.finite(v)) v else 0.0
  }, 0.0)
  list(Q_rmse = best_rmse, Q_cor = mean(cors), Q_aligned = Qa)
}

# Realistic Balding-Nichols (1995) diploid SNP simulator (zero-densification chunked dgCMatrix!)
sim_balding_nichols <- function(n = 2500L, p = 50000L, K = 5L, fst = 0.08,
                                admixed_frac = 0.35, dir_alpha = 0.35,
                                na_frac = 0.0, seed = 2026L) {
  set.seed(seed)
  # Realistic site-frequency spectrum: minor allele frequency p0 in [0.03, 0.45]
  p0 <- 0.03 + 0.42 * stats::rbeta(p, 0.55, 2.2)

  # Population-specific allele frequencies F (p x K) via Balding-Nichols Beta drift
  F_mat <- matrix(0, p, K)
  if (K == 1L || fst <= 0) {
    F_mat[, 1L] <- p0
  } else {
    s_bn <- (1.0 - fst) / fst
    for (k in seq_len(K)) {
      F_mat[, k] <- pmax(0.002, pmin(0.998, stats::rbeta(p, p0 * s_bn, (1.0 - p0) * s_bn)))
    }
  }

  # Individual ancestry matrix Q (n x K)
  Q_mat <- matrix(0, n, K)
  if (K == 1L) {
    Q_mat[, 1L] <- 1.0
  } else {
    n_adm <- round(n * admixed_frac)
    n_pure <- n - n_adm
    pure_cl <- rep(seq_len(K), length.out = n_pure)
    Q_mat[cbind(seq_len(n_pure), pure_cl)] <- 1.0
    if (n_adm > 0L) {
      for (i in (n_pure + 1L):n) {
        g <- stats::rgamma(K, shape = dir_alpha, rate = 1.0)
        Q_mat[i, ] <- g / sum(g)
      }
    }
    # Shuffle rows
    ord <- sample.int(n)
    Q_mat <- Q_mat[ord, , drop = FALSE]
  }
  primary <- max.col(Q_mat, ties.method = "first")

  # Generate sparse dgCMatrix in SNP chunks (keeps peak RAM minimal!)
  chunk_sz <- 2000L
  i_list <- vector("list", ceiling(p / chunk_sz))
  j_list <- vector("list", ceiling(p / chunk_sz))
  x_list <- vector("list", ceiling(p / chunk_sz))
  # Also write LEA .geno file directly if needed (0/1/2/9 per SNP row x ind col, no spaces)
  cidx <- 0L
  for (j0 in seq.int(1L, p, by = chunk_sz)) {
    cidx <- cidx + 1L
    j1 <- min(p, j0 + chunk_sz - 1L)
    cols <- j0:j1
    P_blk <- Q_mat %*% t(F_mat[cols, , drop = FALSE])
    g_blk <- stats::rbinom(length(P_blk), 2L, as.numeric(P_blk))
    if (na_frac > 0) {
      is_na <- stats::runif(length(g_blk)) < na_frac
      g_blk[is_na] <- NA_integer_
    }
    nz <- which(is.na(g_blk) | g_blk > 0L)
    if (length(nz) > 0L) {
      i_list[[cidx]] <- ((nz - 1L) %% n) + 1L
      j_list[[cidx]] <- ((nz - 1L) %/% n) + j0
      x_list[[cidx]] <- as.numeric(g_blk[nz])
    }
  }
  G <- Matrix::sparseMatrix(
    i = unlist(i_list, use.names = FALSE),
    j = unlist(j_list, use.names = FALSE),
    x = unlist(x_list, use.names = FALSE),
    dims = c(n, p),
    dimnames = list(paste0("Ind", seq_len(n)), paste0("SNP", seq_len(p)))
  )
  G <- methods::as(G, "dgCMatrix")
  list(G = G, Q = Q_mat, F = F_mat, primary = primary, K = K, fst = fst,
       sparsity = 1.0 - Matrix::nnzero(G) / (as.double(n) * as.double(p)))
}

# Fast C-like writer of LEA .geno file (p lines x n characters: '0','1','2','9' for NA)
write_lea_geno <- function(G_sp, path) {
  n <- nrow(G_sp); p <- ncol(G_sp)
  con <- file(path, open = "wb")
  on.exit(close(con), add = TRUE)
  chunk <- 2000L
  for (j0 in seq.int(1L, p, by = chunk)) {
    j1 <- min(p, j0 + chunk - 1L)
    M <- as.matrix(G_sp[, j0:j1, drop = FALSE]) # n x nc
    M[is.na(M)] <- 9L
    # Transpose to nc x n so each line is 1 SNP across n individuals
    Mt <- t(M)
    lines <- apply(Mt, 1L, paste0, collapse = "")
    writeLines(lines, con, sep = "\n")
  }
}

# Helper: LEA::snmf sweep over K_grid with cross-entropy K selection (gold-standard fast ADMIXTURE rival!)
run_lea_snmf <- function(G_sp, K_grid = 1:7, ncores = 8L) {
  td <- tempfile("lea_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE, force = TRUE), add = TRUE)
  geno_file <- file.path(td, "data.geno")
  write_lea_geno(G_sp, geno_file)

  t0 <- proc.time()[3L]
  proj <- LEA::snmf(geno_file, K = K_grid, entropy = TRUE, repetitions = 1L,
                    project = "new", CPU = ncores, iterations = 100L, seed = 1L)
  el <- proc.time()[3L] - t0
  ce <- vapply(K_grid, function(k) min(LEA::cross.entropy(proj, K = k)), 0.0)
  best_idx <- which.min(ce)
  K_hat <- K_grid[best_idx]
  Q_hat <- LEA::Q(proj, K = K_hat, run = 1L)
  LEA::remove.snmfProject(file.path(td, "data.snmfProject"))
  list(K = K_hat, Q = Q_hat, cluster = max.col(Q_hat, ties.method = "first"),
       ce = ce, time = el)
}

# Helper: Sparse EIGENSTRAT standardized PCA (irlba) + adegenet::find.clusters (DAPC BIC) & mclust GMM
run_pca_dapc_mclust <- function(G_sp, K_max = 8L, n_pcs = 20L) {
  t0 <- proc.time()[3L]
  n <- nrow(G_sp); p <- ncol(G_sp)
  # Replace NAs with 0 for sparse PCA centering
  G0 <- G_sp
  if (any(!is.finite(G0@x))) G0@x[!is.finite(G0@x)] <- 0.0
  mu <- Matrix::colMeans(G0)
  af <- pmax(0.01, pmin(0.99, mu / 2.0))
  # Standardize columns by sqrt(2*af*(1-af)) (Patterson EIGENSTRAT scaling)
  inv_sd <- 1.0 / sqrt(2.0 * af * (1.0 - af))
  G_std <- G0 %*% Matrix::Diagonal(x = inv_sd)
  set.seed(1L)
  sv <- irlba::irlba(G_std, nv = n_pcs, center = mu * inv_sd)
  pcs <- sv$u %*% diag(sv$d, nrow = length(sv$d))
  t_pca <- proc.time()[3L] - t0

  # 1. adegenet::find.clusters (DAPC BIC k-means directly on PCs via stat = BIC)
  t_d0 <- proc.time()[3L]
  set.seed(1L)
  fc <- adegenet::find.clusters(as.data.frame(pcs), n.pca = n_pcs, max.n.clust = K_max,
                                choose.n.clust = FALSE, criterion = "diffNgroup",
                                stat = "BIC", n.iter = 30L, n.start = 5L)
  # Also inspect exact min-BIC K
  k_min_bic <- which.min(fc$Kstat)
  set.seed(1L)
  fc_min <- adegenet::find.clusters(as.data.frame(pcs), n.pca = n_pcs, n.clust = k_min_bic,
                                    n.iter = 30L, n.start = 5L)
  t_dapc <- proc.time()[3L] - t_d0

  # 2. EIGENSTRAT PCA + mclust BIC GMM (top 10 PCs)
  t_m0 <- proc.time()[3L]
  mc <- mclust::Mclust(pcs[, 1:min(10L, ncol(pcs))], G = 1:K_max, verbose = FALSE)
  t_mc <- proc.time()[3L] - t_m0

  list(
    dapc = list(K = length(unique(fc_min$grp)), cluster = as.integer(fc_min$grp), time = t_pca + t_dapc),
    mclust = list(K = mc$G, cluster = as.integer(mc$classification), time = t_pca + t_mc),
    pcs = pcs
  )
}

rows <- list()
rec <- function(scenario, method, auto_K, K_true, K_hat, ari_v, q_rmse, q_cor, time_s) {
  cat(sprintf("  [%s] %-42s | K=%d (K*=%d) | ARI=%6.4f | Q_RMSE=%s | Q_r=%s | %6.2fs\n",
              scenario, method, K_hat, K_true, ari_v,
              if (is.na(q_rmse)) "  --  " else sprintf("%.4f", q_rmse),
              if (is.na(q_cor)) "  --  " else sprintf("%.4f", q_cor),
              time_s)); flush.console()
  rows[[length(rows) + 1L]] <<- data.frame(
    scenario = scenario, method = method, auto_K = auto_K,
    K_true = K_true, K_hat = K_hat, ARI = round(ari_v, 4),
    Q_RMSE = if (is.na(q_rmse)) NA_real_ else round(q_rmse, 4),
    Q_cor = if (is.na(q_cor)) NA_real_ else round(q_cor, 4),
    elapsed_s = round(time_s, 2), stringsAsFactors = FALSE
  )
}

cat(sprintf("=== Population Structure & Ancestry Benchmarks (cores = %d) ===\n", nc_max)); flush.console()

# ==============================================================================
# SCENARIO 1: 1000-Genomes Scale (2,500 individuals x 50,000 diploid SNPs,
#             K* = 5 superpopulations, F_ST = 0.08, 35% continuously admixed!)
# ==============================================================================
cat("\n--- SCENARIO 1: 1000-Genomes Scale (2,500 ind x 50,000 SNPs, K*=5, F_ST=0.08, 35% admixed) ---\n"); flush.console()
s1 <- sim_balding_nichols(n = 2500L, p = 50000L, K = 5L, fst = 0.08,
                          admixed_frac = 0.35, dir_alpha = 0.35, na_frac = 0.0, seed = 2026L)
cat(sprintf("Generated 2,500 x 50,000 dgCMatrix: nnz = %d (%.1f%% zeros, %.1f MB sparse vs 1000 MB dense)\n",
            Matrix::nnzero(s1$G), 100 * s1$sparsity, as.numeric(object.size(s1$G))/1024^2)); flush.console()

# 1a. autoCluster Diploid Sparse X-e-means (discrete + AIMs)
t0 <- proc.time()[3L]
f1_xe <- gcluster(s1$G, K_max = 8L, family = binomial(), trials = 2L,
                  mode = "mixture", sparse = TRUE, engine = "emeans", K_search = "xmeans",
                  epochs = 5L, polish = 1L, ncores = nc_max, seed = 1L)
el <- proc.time()[3L] - t0
rec("1: 1000G Scale 2.5k x 50k (F_ST=0.08)", "autoCluster Diploid X-e-means (discrete)",
    TRUE, 5L, f1_xe$K, ari(f1_xe$cluster, s1$primary), NA_real_, NA_real_, el)

# 1b. autoCluster Diploid Admixture (continuous Q, auto-K SQUAREM OpenMP EM!)
t0 <- proc.time()[3L]
f1_adm <- gcluster(s1$G, K_max = 8L, family = binomial(), trials = 2L,
                   mode = "admixture", epochs = 5L, polish = 1L, max_iter = 45L,
                   ncores = nc_max, seed = 1L)
el <- proc.time()[3L] - t0
eq1 <- eval_Q(f1_adm$Q, s1$Q)
rec("1: 1000G Scale 2.5k x 50k (F_ST=0.08)", "autoCluster Diploid Admixture (auto K)",
    TRUE, 5L, f1_adm$K, ari(f1_adm$cluster, s1$primary), eq1$Q_rmse, eq1$Q_cor, el)

# 1c. LEA::snmf (K = 1:7 cross-entropy sweep, 8 threads)
lea1 <- run_lea_snmf(s1$G, K_grid = 1:7, ncores = nc_max)
eq_l1 <- eval_Q(lea1$Q, s1$Q)
rec("1: 1000G Scale 2.5k x 50k (F_ST=0.08)", "LEA::snmf (K=1:7 cross-entropy, C)",
    TRUE, 5L, lea1$K, ari(lea1$cluster, s1$primary), eq_l1$Q_rmse, eq_l1$Q_cor, lea1$time)

# 1d. adegenet::find.clusters (DAPC BIC) & EIGENSTRAT PCA + mclust
pm1 <- run_pca_dapc_mclust(s1$G, K_max = 8L, n_pcs = 20L)
rec("1: 1000G Scale 2.5k x 50k (F_ST=0.08)", "adegenet::find.clusters (DAPC BIC)",
    TRUE, 5L, pm1$dapc$K, ari(pm1$dapc$cluster, s1$primary), NA_real_, NA_real_, pm1$dapc$time)
rec("1: 1000G Scale 2.5k x 50k (F_ST=0.08)", "EIGENSTRAT PCA(10) + mclust GMM",
    TRUE, 5L, pm1$mclust$K, ari(pm1$mclust$cluster, s1$primary), NA_real_, NA_real_, pm1$mclust$time)

# Save Scenario 1 aligned Q matrices (subsampled 400 individuals: 260 pure + 140 admixed) for STRUCTURE barplot!
set.seed(1L)
is_pure <- apply(s1$Q, 1L, max) > 0.999
idx_plot <- c(sample(which(is_pure), 260L), sample(which(!is_pure), 140L))
Q_tr_p <- s1$Q[idx_plot, , drop = FALSE]
Q_ac_p <- if (!is.null(eq1$Q_aligned)) eq1$Q_aligned[idx_plot, , drop = FALSE] else f1_adm$Q[idx_plot, , drop = FALSE]
Q_le_p <- if (!is.null(eq_l1$Q_aligned)) eq_l1$Q_aligned[idx_plot, , drop = FALSE] else lea1$Q[idx_plot, , drop = FALSE]
saveRDS(list(Q_true = Q_tr_p, Q_autoCluster = Q_ac_p, Q_LEA = Q_le_p,
             K_ac = f1_adm$K, K_lea = lea1$K,
             rmse_ac = eq1$Q_rmse, rmse_lea = eq_l1$Q_rmse,
             time_ac = rows[[2]]$elapsed_s, time_lea = lea1$time),
        file.path(out_dir, "popgen_admixture_Q.rds"))
rm(s1, f1_xe, f1_adm, lea1, pm1); gc(FALSE)

# ==============================================================================
# SCENARIO 2: Fine-Scale Low-F_ST Population Structure (1,500 ind x 50,000 SNPs,
#             K* = 4, F_ST = 0.015, 25% admixed + 5% missing genotype calls NA!)
# ==============================================================================
cat("\n--- SCENARIO 2: Fine-Scale Low-F_ST (1,500 ind x 50,000 SNPs, K*=4, F_ST=0.015, 5% NA) ---\n"); flush.console()
s2 <- sim_balding_nichols(n = 1500L, p = 50000L, K = 4L, fst = 0.015,
                          admixed_frac = 0.25, dir_alpha = 0.35, na_frac = 0.05, seed = 2027L)

# Note: for sparse input with 5% NA, pass dense matrix to autoCluster admixture (1-byte int8_t internally = 75 MB!)
G2_dense <- as.matrix(s2$G)
t0 <- proc.time()[3L]
f2_adm <- gcluster(G2_dense, K_max = 7L, family = binomial(), trials = 2L,
                   mode = "admixture", epochs = 5L, polish = 1L, max_iter = 50L,
                   ncores = nc_max, seed = 1L)
el <- proc.time()[3L] - t0
eq2 <- eval_Q(f2_adm$Q, s2$Q)
rec("2: Fine-Scale 1.5k x 50k (F_ST=0.015, 5% NA)", "autoCluster Diploid Admixture (auto K)",
    TRUE, 4L, f2_adm$K, ari(f2_adm$cluster, s2$primary), eq2$Q_rmse, eq2$Q_cor, el)

lea2 <- run_lea_snmf(s2$G, K_grid = 1:6, ncores = nc_max)
eq_l2 <- eval_Q(lea2$Q, s2$Q)
rec("2: Fine-Scale 1.5k x 50k (F_ST=0.015, 5% NA)", "LEA::snmf (K=1:6 cross-entropy, C)",
    TRUE, 4L, lea2$K, ari(lea2$cluster, s2$primary), eq_l2$Q_rmse, eq_l2$Q_cor, lea2$time)

pm2 <- run_pca_dapc_mclust(s2$G, K_max = 7L, n_pcs = 20L)
rec("2: Fine-Scale 1.5k x 50k (F_ST=0.015, 5% NA)", "adegenet::find.clusters (DAPC BIC)",
    TRUE, 4L, pm2$dapc$K, ari(pm2$dapc$cluster, s2$primary), NA_real_, NA_real_, pm2$dapc$time)
rec("2: Fine-Scale 1.5k x 50k (F_ST=0.015, 5% NA)", "EIGENSTRAT PCA(10) + mclust GMM",
    TRUE, 4L, pm2$mclust$K, ari(pm2$mclust$cluster, s2$primary), NA_real_, NA_real_, pm2$mclust$time)

# Universal Inference test of population subdivision (H0: panmictic K0 = 1 vs K > 1!) on split sample
tr2 <- 1:750; va2 <- 751:1500
f2_tr <- gcluster(G2_dense[tr2, ], K = 4L, family = binomial(), trials = 2L,
                  mode = "mixture", engine = "emeans", epochs = 5L, ncores = nc_max, seed = 1L)
kt2 <- validate_K(f2_tr, G2_dense[va2, ], K0 = 1L, ncores = nc_max)
cat(sprintf("  Universal Inference validate_K() on F_ST=0.015 (H0: panmictic K=1): log_e = %.1f, p = %.2e (rejected = %s)\n",
            kt2$log_e, kt2$p_value, kt2$rejected)); flush.console()
rm(s2, G2_dense, f2_adm, lea2, pm2, f2_tr); gc(FALSE)

# ==============================================================================
# SCENARIO 3: Panmictic Null Population (1,000 ind x 20,000 SNPs, F_ST = 0, K* = 1)
# ==============================================================================
cat("\n--- SCENARIO 3: Panmictic Null (1,000 ind x 20,000 SNPs, F_ST=0, K*=1) ---\n"); flush.console()
s3 <- sim_balding_nichols(n = 1000L, p = 20000L, K = 1L, fst = 0.0,
                          admixed_frac = 0.0, na_frac = 0.0, seed = 2028L)

t0 <- proc.time()[3L]
f3_adm <- gcluster(s3$G, K_max = 6L, family = binomial(), trials = 2L,
                   mode = "admixture", epochs = 5L, polish = 1L, ncores = nc_max, seed = 1L)
el <- proc.time()[3L] - t0
rec("3: Panmictic Null 1k x 20k (K*=1)", "autoCluster Diploid Admixture (auto K)",
    TRUE, 1L, f3_adm$K, as.numeric(f3_adm$K == 1L), NA_real_, NA_real_, el)

lea3 <- run_lea_snmf(s3$G, K_grid = 1:5, ncores = nc_max)
rec("3: Panmictic Null 1k x 20k (K*=1)", "LEA::snmf (K=1:5 cross-entropy, C)",
    TRUE, 1L, lea3$K, as.numeric(lea3$K == 1L), NA_real_, NA_real_, lea3$time)

pm3 <- run_pca_dapc_mclust(s3$G, K_max = 6L, n_pcs = 15L)
rec("3: Panmictic Null 1k x 20k (K*=1)", "adegenet::find.clusters (DAPC BIC)",
    TRUE, 1L, pm3$dapc$K, as.numeric(pm3$dapc$K == 1L), NA_real_, NA_real_, pm3$dapc$time)
rec("3: Panmictic Null 1k x 20k (K*=1)", "EIGENSTRAT PCA(10) + mclust GMM",
    TRUE, 1L, pm3$mclust$K, as.numeric(pm3$mclust$K == 1L), NA_real_, NA_real_, pm3$mclust$time)

pop_df <- do.call(rbind, rows)
write.csv(pop_df, file.path(out_dir, "popgen_ancestry_benchmark.csv"), row.names = FALSE)
cat("\n=== POPULATION STRUCTURE BENCHMARK SUMMARY ===\n")
print(pop_df, row.names = FALSE)
cat("Saved popgen_ancestry_benchmark.csv cleanly!\n")
