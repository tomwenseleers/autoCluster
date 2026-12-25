#!/usr/bin/env Rscript
# ==============================================================================
# State-of-the-Art (2024-2026) 2-Bit PLINK (.bed) Population Structure Benchmark
#   Compares directly on the EXACT SAME 2-bit PLINK .bed/.bim/.fam files (8 CPU threads):
#     1. autoCluster Diploid X-e-means    (auto K, direct .bed, OpenMP C++17)
#     2. autoCluster Diploid Admixture    (oracle K* & full auto K, direct .bed, SNP-major SQUAREM)
#     3. fastmixture 1.3.0                (Santander et al. 2024/2025, oracle K*, 8 threads, default flags)
#     4. Neural ADMIXTURE 1.6.7           (Dominguez Mantes et al. 2023/2025, oracle K*, 8 CPU threads)
#     5. LEA::snmf 3.20.0                 (Frichot et al. 2014, from 07_popgen_ancestry_benchmark.R)
#     6. adegenet::find.clusters (DAPC)   (Jombart et al. 2010, from 07_popgen_ancestry_benchmark.R)
#     7. EIGENSTRAT PCA + mclust GMM      (from 07_popgen_ancestry_benchmark.R)
#   Plus end-to-end 2-bit PLINK multilocus GWAS verification with autoSelect::gselect("s1.bed", ...)!
# ==============================================================================

suppressPackageStartupMessages({
  library(autoCluster)
  library(autoSelect)
  library(Matrix)
})

out_dir <- "c:/Users/bherr/Documents/Github/autoCluster/benchmarks/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
plink_dir <- file.path(tempdir(), "sota_plink_bench")
dir.create(plink_dir, showWarnings = FALSE, recursive = TRUE)
nc_max <- min(8L, max(2L, parallel::detectCores(logical = FALSE)))

win_to_wsl <- function(p) {
  p <- normalizePath(p, winslash = "/", mustWork = FALSE)
  sub("^([A-Za-z]):/", "/mnt/\\L\\1/", p, perl = TRUE)
}

run_wsl_bash <- function(script_lines) {
  tf <- tempfile("wsl_run_", fileext = ".sh")
  on.exit(unlink(tf), add = TRUE)
  txt <- paste(c(
    "#!/usr/bin/env bash",
    "set -e",
    'export PATH="$HOME/popgen_tools/venv311/bin:$PATH"',
    script_lines
  ), collapse = "\n")
  con <- file(tf, open = "wb")
  writeBin(charToRaw(paste0(txt, "\n")), con)
  close(con)
  wsl_tf <- win_to_wsl(tf)
  out <- system2("wsl", args = c("-d", "Ubuntu", "--", "bash", wsl_tf),
                 stdout = TRUE, stderr = TRUE)
  st <- attr(out, "status")
  if (!is.null(st) && st != 0L) {
    stop("WSL command failed (exit ", st, "):\n", paste(tail(out, 25L), collapse = "\n"))
  }
  out
}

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

eval_Q <- function(Q_hat, Q_true) {
  Kh <- ncol(Q_hat); Kt <- ncol(Q_true)
  if (Kh != Kt) {
    C <- suppressWarnings(stats::cor(Q_true, Q_hat))
    C[!is.finite(C)] <- 0
    return(list(Q_rmse = NA_real_, Q_cor = mean(apply(C, 1L, max)), Q_aligned = NULL))
  }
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

# EXACT same Balding-Nichols simulator & seeds (2026L, 2027L, 2028L) as 07_popgen_ancestry_benchmark.R!
sim_balding_nichols <- function(n = 2500L, p = 50000L, K = 5L, fst = 0.08,
                                admixed_frac = 0.35, dir_alpha = 0.35,
                                na_frac = 0.0, seed = 2026L) {
  set.seed(seed)
  p0 <- 0.03 + 0.42 * stats::rbeta(p, 0.55, 2.2)
  F_mat <- matrix(0, p, K)
  if (K == 1L || fst <= 0) {
    F_mat[, 1L] <- p0
  } else {
    s_bn <- (1.0 - fst) / fst
    for (k in seq_len(K)) {
      F_mat[, k] <- pmax(0.002, pmin(0.998, stats::rbeta(p, p0 * s_bn, (1.0 - p0) * s_bn)))
    }
  }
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
    ord <- sample.int(n)
    Q_mat <- Q_mat[ord, , drop = FALSE]
  }
  primary <- max.col(Q_mat, ties.method = "first")
  chunk_sz <- 2000L
  i_list <- vector("list", ceiling(p / chunk_sz))
  j_list <- vector("list", ceiling(p / chunk_sz))
  x_list <- vector("list", ceiling(p / chunk_sz))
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
  list(G = G, Q = Q_mat, F = F_mat, primary = primary, K = K, fst = fst)
}

rows <- list()
rec <- function(scenario, method, auto_K, K_true, K_hat, ari_v, q_rmse, q_cor, time_s) {
  cat(sprintf("  [%s] %-46s | autoK=%-5s | K=%d (K*=%d) | ARI=%6.4f | Q_RMSE=%s | Q_r=%s | %6.2fs\n",
              scenario, method, auto_K, K_hat, K_true, ari_v,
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

# fastmixture 1.3.0 (Santander et al. 2024/2025) on native WSL /tmp, default flags, 8 threads
run_fastmixture <- function(bed_pref, K, threads = 8L, tag = "fm") {
  w_bed <- win_to_wsl(bed_pref)
  bn <- basename(bed_pref)
  out_log <- run_wsl_bash(c(
    'mkdir -p /tmp/sota_plink',
    sprintf('cp -f "%s.bed" "%s.bim" "%s.fam" /tmp/sota_plink/', w_bed, w_bed, w_bed),
    'T0=$(date +%s.%N)',
    sprintf('fastmixture -b "/tmp/sota_plink/%s" -k %d -t %d -s 1 --no-freqs -o "/tmp/sota_plink/%s_K%d"',
            bn, K, threads, tag, K),
    'T1=$(date +%s.%N)',
    'awk -v t0="$T0" -v t1="$T1" "BEGIN{printf(\\"WALL_ELAPSED=%.4f\\n\\", t1-t0)}"',
    sprintf('cp -f /tmp/sota_plink/%s_K%d*.Q "%s/"', tag, K, win_to_wsl(plink_dir))
  ))
  el_line <- grep("^WALL_ELAPSED=", out_log, value = TRUE)
  el <- as.numeric(sub("^WALL_ELAPSED=", "", tail(el_line, 1L)))
  cand <- list.files(plink_dir, pattern = paste0("^", tag, "_K", K, ".*\\.Q$"), full.names = TRUE)
  if (!length(cand)) stop("fastmixture Q file not found for ", tag, " K=", K)
  Q_hat <- as.matrix(utils::read.table(cand[1L], header = FALSE))
  list(Q = Q_hat, cluster = max.col(Q_hat, ties.method = "first"), time = el)
}

# Neural ADMIXTURE 1.6.7 (Dominguez Mantes et al. 2023/2025) on native WSL /tmp, 8 CPU threads
run_neural_admixture <- function(bed_pref, K, threads = 8L, tag = "na") {
  na_dir <- file.path(plink_dir, paste0("na_out_", tag))
  dir.create(na_dir, showWarnings = FALSE, recursive = TRUE)
  w_bed <- win_to_wsl(bed_pref)
  bn <- basename(bed_pref)
  out_log <- run_wsl_bash(c(
    sprintf('mkdir -p /tmp/sota_plink /tmp/sota_plink/na_%s', tag),
    sprintf('cp -f "%s.bed" "%s.bim" "%s.fam" /tmp/sota_plink/', w_bed, w_bed, w_bed),
    'T0=$(date +%s.%N)',
    sprintf('neural-admixture train --k %d --data_path "/tmp/sota_plink/%s.bed" --save_dir "/tmp/sota_plink/na_%s" --name "%s" --threads %d --num_gpus 0 --seed 1',
            K, bn, tag, tag, threads),
    'T1=$(date +%s.%N)',
    'awk -v t0="$T0" -v t1="$T1" "BEGIN{printf(\\"WALL_ELAPSED=%.4f\\n\\", t1-t0)}"',
    sprintf('cp -f /tmp/sota_plink/na_%s/*.Q "%s/"', tag, win_to_wsl(na_dir))
  ))
  el_line <- grep("^WALL_ELAPSED=", out_log, value = TRUE)
  el <- as.numeric(sub("^WALL_ELAPSED=", "", tail(el_line, 1L)))
  cand <- list.files(na_dir, pattern = paste0("\\.", K, "\\.Q$"), full.names = TRUE)
  if (!length(cand)) cand <- list.files(na_dir, pattern = "\\.Q$", full.names = TRUE)
  Q_hat <- as.matrix(utils::read.table(cand[1L], header = FALSE))
  list(Q = Q_hat, cluster = max.col(Q_hat, ties.method = "first"), time = el)
}

cat(sprintf("=== SOTA 2-Bit PLINK (.bed) Population Structure Benchmarks (%d CPU threads) ===\n", nc_max)); flush.console()

# ==============================================================================
# SCENARIO 1: 1000-Genomes Scale (2,500 ind x 50,000 SNPs, K*=5, F_ST=0.08, 35% admixed)
# ==============================================================================
sc1_name <- "1: 1000G Scale 2.5k x 50k (F_ST=0.08)"
cat("\n--- SCENARIO 1: 2,500 ind x 50,000 SNPs (K*=5, F_ST=0.08, 35% admixed) ---\n"); flush.console()
s1 <- sim_balding_nichols(n = 2500L, p = 50000L, K = 5L, fst = 0.08,
                          admixed_frac = 0.35, dir_alpha = 0.35, na_frac = 0.0, seed = 2026L)
pref1 <- file.path(plink_dir, "s1_2500x50k")
t_w <- proc.time()[3L]
autoCluster::write_plink(s1$G, pref1)
cat(sprintf("Wrote 2-bit PLINK .bed (%.1f MB) in %.2fs\n",
            file.info(paste0(pref1, ".bed"))$size / 1024^2, proc.time()[3L] - t_w)); flush.console()

# 1a. autoCluster Diploid X-e-means directly from .bed (auto K)
t0 <- proc.time()[3L]
f1_xe <- autoCluster::gcluster(paste0(pref1, ".bed"), K_max = 8L,
                               mode = "mixture", sparse = TRUE, engine = "emeans",
                               K_search = "xmeans", epochs = 5L, polish = 1L,
                               ncores = nc_max, seed = 1L)
el_xe1 <- proc.time()[3L] - t0
rec(sc1_name, "autoCluster Diploid X-e-means (direct .bed)", TRUE, 5L, f1_xe$K,
    ari(f1_xe$cluster, s1$primary), NA_real_, NA_real_, el_xe1)

# 1b. autoCluster Diploid Admixture directly from .bed (fixed oracle K*=5 — apples-to-apples!)
t0 <- proc.time()[3L]
f1_adm_k5 <- autoCluster::gcluster(paste0(pref1, ".bed"), K = 5L,
                                   mode = "admixture", epochs = 3L, polish = 0L,
                                   max_iter = 14L, ncores = nc_max, seed = 1L)
el_k5 <- proc.time()[3L] - t0
eq1_ack5 <- eval_Q(f1_adm_k5$Q, s1$Q)
rec(sc1_name, "autoCluster Diploid Admixture (oracle K*=5)", FALSE, 5L, 5L,
    ari(f1_adm_k5$cluster, s1$primary), eq1_ack5$Q_rmse, eq1_ack5$Q_cor, el_k5)

# 1c. autoCluster Diploid Admixture directly from .bed (full automatic K, ZERO CV!)
t0 <- proc.time()[3L]
f1_adm <- autoCluster::gcluster(paste0(pref1, ".bed"), K_max = 8L,
                                mode = "admixture", epochs = 4L, polish = 1L,
                                max_iter = 14L, ncores = nc_max, seed = 1L)
el_adm1 <- proc.time()[3L] - t0
eq1_ac <- eval_Q(f1_adm$Q, s1$Q)
rec(sc1_name, "autoCluster Diploid Admixture (auto K, .bed)", TRUE, 5L, f1_adm$K,
    ari(f1_adm$cluster, s1$primary), eq1_ac$Q_rmse, eq1_ac$Q_cor, el_adm1)

# 1d. fastmixture 1.3.0 (oracle K*=5, 8 threads, official defaults)
fm1 <- run_fastmixture(pref1, K = 5L, threads = nc_max, tag = "fm1_oracle")
eq1_fm <- eval_Q(fm1$Q, s1$Q)
rec(sc1_name, "fastmixture 1.3.0 (oracle K*=5, 8 thr)", FALSE, 5L, 5L,
    ari(fm1$cluster, s1$primary), eq1_fm$Q_rmse, eq1_fm$Q_cor, fm1$time)

# 1e. Neural ADMIXTURE 1.6.7 (oracle K*=5, 8 CPU threads, official defaults)
na1 <- run_neural_admixture(pref1, K = 5L, threads = nc_max, tag = "na1_k5")
eq1_na <- eval_Q(na1$Q, s1$Q)
rec(sc1_name, "Neural ADMIXTURE 1.6.7 (oracle K*=5, CPU)", FALSE, 5L, 5L,
    ari(na1$cluster, s1$primary), eq1_na$Q_rmse, eq1_na$Q_cor, na1$time)

# Save Scenario 1 multi-track aligned Q matrices (merging with saved LEA::snmf Q!)
old_q <- readRDS(file.path(out_dir, "popgen_admixture_Q.rds"))
set.seed(1L)
is_pure <- apply(s1$Q, 1L, max) > 0.999
idx_plot <- c(sample(which(is_pure), 260L), sample(which(!is_pure), 140L))
saveRDS(list(
  Q_true = s1$Q[idx_plot, , drop = FALSE],
  Q_autoCluster = eq1_ac$Q_aligned[idx_plot, , drop = FALSE],
  Q_fastmixture = eq1_fm$Q_aligned[idx_plot, , drop = FALSE],
  Q_NeuralADM = eq1_na$Q_aligned[idx_plot, , drop = FALSE],
  Q_LEA = old_q$Q_LEA,
  metrics = list(
    ac = list(rmse = eq1_ac$Q_rmse, r = eq1_ac$Q_cor, time_auto = el_adm1, time_oracle = el_k5),
    fm = list(rmse = eq1_fm$Q_rmse, r = eq1_fm$Q_cor, time = fm1$time),
    na = list(rmse = eq1_na$Q_rmse, r = eq1_na$Q_cor, time = na1$time),
    lea = list(rmse = old_q$rmse_lea, time = old_q$time_lea)
  )
), file.path(out_dir, "popgen_sota_Q.rds"))

# BONUS: End-to-End 2-Bit PLINK Multilocus GWAS Benchmark via autoSelect::gselect("s1.bed", ...)
cat("\n--- BONUS: End-to-End 2-Bit PLINK Multilocus GWAS (2,500 ind x 50,000 SNPs, ancestry-adjusted!) ---\n"); flush.console()
set.seed(2026L)
causal_snps <- c(1200L, 8450L, 17300L, 26100L, 34900L, 43200L)
beta_causal <- c(0.65, -0.60, 0.55, -0.58, 0.62, -0.52)
pop_eff <- as.numeric(s1$Q %*% c(-1.8, -0.7, 0.0, 0.9, 1.9))
G_causal <- as.matrix(s1$G[, causal_snps, drop = FALSE])
y_gwas <- 2.0 + pop_eff + as.numeric(G_causal %*% beta_causal) + stats::rnorm(nrow(s1$G), 0, 1.0)
t_gw <- proc.time()[3L]
fit_gwas <- autoSelect::gselect(paste0(pref1, ".bed"), y = y_gwas,
                                covariates = f1_adm$Q[, -1L, drop = FALSE],
                                family = stats::gaussian(), ic = "fdr", alpha = 0.05,
                                ncores = nc_max)
el_gw <- proc.time()[3L] - t_gw
true_rs <- paste0("SNP", causal_snps)
tp_gw <- sum(true_rs %in% fit_gwas$selected)
fp_gw <- sum(!(fit_gwas$selected %in% true_rs))
cat(sprintf("  autoSelect::gselect('s1.bed', y, covariates = pop$Q[,-1], ic='fdr') on 2.5k x 50k SNPs:\n"))
cat(sprintf("    Selected %d SNPs | TP = %d / %d | FP = %d | Time = %.2fs (engine = %s)\n",
            length(fit_gwas$selected), tp_gw, length(true_rs), fp_gw, el_gw, fit_gwas$engine)); flush.console()
write.csv(data.frame(n = nrow(s1$G), p = ncol(s1$G), n_causal = length(true_rs),
                     tp = tp_gw, fp = fp_gw, elapsed_s = round(el_gw, 2),
                     engine = fit_gwas$engine, stringsAsFactors = FALSE),
          file.path(out_dir, "plink_gwas_demo.csv"), row.names = FALSE)
rm(s1, f1_xe, f1_adm_k5, f1_adm, fm1, na1, fit_gwas); gc(FALSE)

# ==============================================================================
# SCENARIO 2: Fine-Scale Low-F_ST (1,500 ind x 50,000 SNPs, K*=4, F_ST=0.015, 5% NA!)
# ==============================================================================
sc2_name <- "2: Fine-Scale 1.5k x 50k (F_ST=0.015, 5% NA)"
cat("\n--- SCENARIO 2: 1,500 ind x 50,000 SNPs (K*=4, F_ST=0.015, 25% admixed, 5% NA) ---\n"); flush.console()
s2 <- sim_balding_nichols(n = 1500L, p = 50000L, K = 4L, fst = 0.015,
                          admixed_frac = 0.25, dir_alpha = 0.35, na_frac = 0.05, seed = 2027L)
pref2 <- file.path(plink_dir, "s2_1500x50k_na")
autoCluster::write_plink(s2$G, pref2)

# 2a. autoCluster Diploid Admixture directly from .bed (oracle K*=4)
t0 <- proc.time()[3L]
f2_adm_k4 <- autoCluster::gcluster(paste0(pref2, ".bed"), K = 4L,
                                   mode = "admixture", epochs = 3L, polish = 0L,
                                   max_iter = 16L, ncores = nc_max, seed = 1L)
el_2k4 <- proc.time()[3L] - t0
eq2_ack4 <- eval_Q(f2_adm_k4$Q, s2$Q)
rec(sc2_name, "autoCluster Diploid Admixture (oracle K*=4)", FALSE, 4L, 4L,
    ari(f2_adm_k4$cluster, s2$primary), eq2_ack4$Q_rmse, eq2_ack4$Q_cor, el_2k4)

# 2b. autoCluster Diploid Admixture directly from .bed (full automatic K, native 5% NA!)
t0 <- proc.time()[3L]
f2_adm <- autoCluster::gcluster(paste0(pref2, ".bed"), K_max = 7L,
                                mode = "admixture", epochs = 4L, polish = 1L,
                                max_iter = 16L, ncores = nc_max, seed = 1L)
el_2auto <- proc.time()[3L] - t0
eq2_ac <- eval_Q(f2_adm$Q, s2$Q)
rec(sc2_name, "autoCluster Diploid Admixture (auto K, .bed)", TRUE, 4L, f2_adm$K,
    ari(f2_adm$cluster, s2$primary), eq2_ac$Q_rmse, eq2_ac$Q_cor, el_2auto)

# 2c. fastmixture 1.3.0 (oracle K*=4, 8 threads, native 5% NA)
fm2 <- run_fastmixture(pref2, K = 4L, threads = nc_max, tag = "fm2_oracle")
eq2_fm <- eval_Q(fm2$Q, s2$Q)
rec(sc2_name, "fastmixture 1.3.0 (oracle K*=4, 8 thr)", FALSE, 4L, 4L,
    ari(fm2$cluster, s2$primary), eq2_fm$Q_rmse, eq2_fm$Q_cor, fm2$time)

# 2d. Neural ADMIXTURE 1.6.7 (oracle K*=4, 8 CPU threads)
na2 <- run_neural_admixture(pref2, K = 4L, threads = nc_max, tag = "na2_k4")
eq2_na <- eval_Q(na2$Q, s2$Q)
rec(sc2_name, "Neural ADMIXTURE 1.6.7 (oracle K*=4, CPU)", FALSE, 4L, 4L,
    ari(na2$cluster, s2$primary), eq2_na$Q_rmse, eq2_na$Q_cor, na2$time)
rm(s2, f2_adm_k4, f2_adm, fm2, na2); gc(FALSE)

# ==============================================================================
# SCENARIO 3: Panmictic Null (1,000 ind x 20,000 SNPs, K*=1)
# ==============================================================================
sc3_name <- "3: Panmictic Null 1k x 20k (K*=1)"
cat("\n--- SCENARIO 3: Panmictic Null (1,000 ind x 20,000 SNPs, K*=1) ---\n"); flush.console()
s3 <- sim_balding_nichols(n = 1000L, p = 20000L, K = 1L, fst = 0.0,
                          admixed_frac = 0.0, na_frac = 0.0, seed = 2028L)
pref3 <- file.path(plink_dir, "s3_1000x20k_null")
autoCluster::write_plink(s3$G, pref3)

t0 <- proc.time()[3L]
f3_adm <- autoCluster::gcluster(paste0(pref3, ".bed"), K_max = 6L,
                                mode = "admixture", epochs = 4L, polish = 1L,
                                ncores = nc_max, seed = 1L)
el_3 <- proc.time()[3L] - t0
rec(sc3_name, "autoCluster Diploid Admixture (auto K, .bed)", TRUE, 1L, f3_adm$K,
    as.numeric(f3_adm$K == 1L), NA_real_, NA_real_, el_3)

# Merge cleanly with LEA::snmf, adegenet::find.clusters (DAPC), and EIGENSTRAT PCA + mclust from 07!
sota_new <- do.call(rbind, rows)
old_csv <- utils::read.csv(file.path(out_dir, "popgen_ancestry_benchmark.csv"), stringsAsFactors = FALSE)
keep_old <- old_csv[!grepl("^autoCluster", old_csv$method), , drop = FALSE]
merged <- rbind(sota_new, keep_old)
merged <- merged[order(merged$scenario, -merged$auto_K, merged$elapsed_s), ]
write.csv(merged, file.path(out_dir, "popgen_sota_benchmark.csv"), row.names = FALSE)

cat("\n=== FULL SOTA POPULATION STRUCTURE BENCHMARK TABLE ===\n")
print(merged, row.names = FALSE)
cat("Saved popgen_sota_benchmark.csv cleanly!\n")
unlink(plink_dir, recursive = TRUE, force = TRUE)
