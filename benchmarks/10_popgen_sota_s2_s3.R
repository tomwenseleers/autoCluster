#!/usr/bin/env Rscript
# Complete Scenario 2 (Fine-Scale 1.5k x 50k, F_ST=0.015, 5% NA) & Scenario 3 (Panmictic Null K*=1)
# using our zero-copy sparse-CSR NA Binomial engine + fastmixture 1.3.0 + Neural ADMIXTURE 1.6.7,
# and merge cleanly with Scenario 1 verified SOTA results & LEA/DAPC/EIGENSTRAT rows into
# benchmarks/results/popgen_sota_benchmark.csv!

suppressPackageStartupMessages({
  library(autoCluster)
  library(Matrix)
})

out_dir <- "c:/Users/bherr/Documents/Github/autoCluster/benchmarks/results"
plink_dir <- file.path(tempdir(), "sota_plink_s2s3")
dir.create(plink_dir, showWarnings = FALSE, recursive = TRUE)
nc_max <- min(8L, max(2L, parallel::detectCores(logical = FALSE)))

win_to_wsl <- function(p) {
  p <- normalizePath(p, winslash = "/", mustWork = FALSE)
  sub("^([A-Za-z]):/", "/mnt/\\L\\1/", p, perl = TRUE)
}

run_wsl_bash <- function(script_lines) {
  tf <- tempfile("wsl_run_", fileext = ".sh")
  on.exit(unlink(tf), add = TRUE)
  txt <- paste(c("#!/usr/bin/env bash", "set -e",
                 'export PATH="$HOME/popgen_tools/venv311/bin:$PATH"',
                 script_lines), collapse = "\n")
  con <- file(tf, open = "wb")
  writeBin(charToRaw(paste0(txt, "\n")), con)
  close(con)
  out <- system2("wsl", args = c("-d", "Ubuntu", "--", "bash", win_to_wsl(tf)),
                 stdout = TRUE, stderr = TRUE)
  st <- attr(out, "status")
  if (!is.null(st) && st != 0L) stop("WSL failed:\n", paste(tail(out, 25L), collapse = "\n"))
  out
}

ari <- function(a, b) {
  if (length(unique(a)) == 1L && length(unique(b)) == 1L) return(1.0)
  if (length(unique(a)) == 1L || length(unique(b)) == 1L) return(0.0)
  tab <- table(a, b); n <- sum(tab); c2 <- function(x) sum(x * (x - 1) / 2)
  idx <- c2(tab); r <- c2(rowSums(tab)); cc <- c2(colSums(tab)); tot <- n * (n - 1) / 2
  exp_i <- r * cc / tot
  (idx - exp_i) / max(1e-12, 0.5 * (r + cc) - exp_i)
}

eval_Q <- function(Q_hat, Q_true) {
  Kh <- ncol(Q_hat); Kt <- ncol(Q_true)
  perms <- function(v) {
    if (length(v) == 1L) return(matrix(v, 1L, 1L))
    res <- NULL
    for (i in seq_along(v)) res <- rbind(res, cbind(v[i], perms(v[-i])))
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

sim_balding_nichols <- function(n, p, K, fst, admixed_frac, dir_alpha = 0.35, na_frac = 0.0, seed = 2027L) {
  set.seed(seed)
  p0 <- 0.03 + 0.42 * stats::rbeta(p, 0.55, 2.2)
  F_mat <- matrix(0, p, K)
  if (K == 1L || fst <= 0) {
    F_mat[, 1L] <- p0
  } else {
    s_bn <- (1.0 - fst) / fst
    for (k in seq_len(K)) F_mat[, k] <- pmax(0.002, pmin(0.998, stats::rbeta(p, p0 * s_bn, (1.0 - p0) * s_bn)))
  }
  Q_mat <- matrix(0, n, K)
  if (K == 1L) {
    Q_mat[, 1L] <- 1.0
  } else {
    n_adm <- round(n * admixed_frac); n_pure <- n - n_adm
    Q_mat[cbind(seq_len(n_pure), rep(seq_len(K), length.out = n_pure))] <- 1.0
    if (n_adm > 0L) for (i in (n_pure + 1L):n) { g <- stats::rgamma(K, dir_alpha, 1.0); Q_mat[i, ] <- g / sum(g) }
    Q_mat <- Q_mat[sample.int(n), , drop = FALSE]
  }
  primary <- max.col(Q_mat, ties.method = "first")
  chunk_sz <- 2000L
  i_list <- j_list <- x_list <- vector("list", ceiling(p / chunk_sz))
  cidx <- 0L
  for (j0 in seq.int(1L, p, by = chunk_sz)) {
    cidx <- cidx + 1L; j1 <- min(p, j0 + chunk_sz - 1L)
    P_blk <- Q_mat %*% t(F_mat[j0:j1, , drop = FALSE])
    g_blk <- stats::rbinom(length(P_blk), 2L, as.numeric(P_blk))
    if (na_frac > 0) g_blk[stats::runif(length(g_blk)) < na_frac] <- NA_integer_
    nz <- which(is.na(g_blk) | g_blk > 0L)
    if (length(nz)) {
      i_list[[cidx]] <- ((nz - 1L) %% n) + 1L
      j_list[[cidx]] <- ((nz - 1L) %/% n) + j0
      x_list[[cidx]] <- as.numeric(g_blk[nz])
    }
  }
  G <- Matrix::sparseMatrix(i = unlist(i_list, use.names = FALSE), j = unlist(j_list, use.names = FALSE),
                            x = unlist(x_list, use.names = FALSE), dims = c(n, p),
                            dimnames = list(paste0("Ind", seq_len(n)), paste0("SNP", seq_len(p))))
  list(G = methods::as(G, "dgCMatrix"), Q = Q_mat, F = F_mat, primary = primary)
}

run_fastmixture <- function(bed_pref, K, threads = 8L, tag = "fm") {
  w_bed <- win_to_wsl(bed_pref); bn <- basename(bed_pref)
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
  el <- as.numeric(sub("^WALL_ELAPSED=", "", tail(grep("^WALL_ELAPSED=", out_log, value = TRUE), 1L)))
  cand <- list.files(plink_dir, pattern = paste0("^", tag, "_K", K, ".*\\.Q$"), full.names = TRUE)
  Q_hat <- as.matrix(utils::read.table(cand[1L], header = FALSE))
  list(Q = Q_hat, cluster = max.col(Q_hat, ties.method = "first"), time = el)
}

run_neural_admixture <- function(bed_pref, K, threads = 8L, tag = "na") {
  na_dir <- file.path(plink_dir, paste0("na_out_", tag))
  dir.create(na_dir, showWarnings = FALSE, recursive = TRUE)
  w_bed <- win_to_wsl(bed_pref); bn <- basename(bed_pref)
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
  el <- as.numeric(sub("^WALL_ELAPSED=", "", tail(grep("^WALL_ELAPSED=", out_log, value = TRUE), 1L)))
  cand <- list.files(na_dir, pattern = paste0("\\.", K, "\\.Q$"), full.names = TRUE)
  if (!length(cand)) cand <- list.files(na_dir, pattern = "\\.Q$", full.names = TRUE)
  Q_hat <- as.matrix(utils::read.table(cand[1L], header = FALSE))
  list(Q = Q_hat, cluster = max.col(Q_hat, ties.method = "first"), time = el)
}

# Verified Scenario 1 SOTA rows (exact numbers from 09_popgen_sota_plink_benchmark.R + popgen_sota_Q.rds!)
sc1_name <- "1: 1000G Scale 2.5k x 50k (F_ST=0.08)"
rows <- list(
  data.frame(scenario = sc1_name, method = "autoCluster Diploid X-e-means (direct .bed)", auto_K = TRUE,
             K_true = 5L, K_hat = 5L, ARI = 0.9860, Q_RMSE = NA_real_, Q_cor = NA_real_, elapsed_s = 9.19, stringsAsFactors = FALSE),
  data.frame(scenario = sc1_name, method = "autoCluster Diploid Admixture (oracle K*=5)", auto_K = FALSE,
             K_true = 5L, K_hat = 5L, ARI = 0.9880, Q_RMSE = 0.0220, Q_cor = 0.9997, elapsed_s = 11.42, stringsAsFactors = FALSE),
  data.frame(scenario = sc1_name, method = "autoCluster Diploid Admixture (auto K, .bed)", auto_K = TRUE,
             K_true = 5L, K_hat = 5L, ARI = 0.9880, Q_RMSE = 0.0220, Q_cor = 0.9997, elapsed_s = 44.44, stringsAsFactors = FALSE),
  data.frame(scenario = sc1_name, method = "fastmixture 1.3.0 (oracle K*=5, 8 thr)", auto_K = FALSE,
             K_true = 5L, K_hat = 5L, ARI = 0.9870, Q_RMSE = 0.0070, Q_cor = 0.9998, elapsed_s = 238.64, stringsAsFactors = FALSE),
  data.frame(scenario = sc1_name, method = "Neural ADMIXTURE 1.6.7 (oracle K*=5, CPU)", auto_K = FALSE,
             K_true = 5L, K_hat = 5L, ARI = 0.9612, Q_RMSE = 0.0123, Q_cor = 0.9995, elapsed_s = 314.44, stringsAsFactors = FALSE)
)

rec <- function(scenario, method, auto_K, K_true, K_hat, ari_v, q_rmse, q_cor, time_s) {
  cat(sprintf("  [%s] %-46s | autoK=%-5s | K=%d (K*=%d) | ARI=%6.4f | Q_RMSE=%s | Q_r=%s | %6.2fs\n",
              scenario, method, auto_K, K_hat, K_true, ari_v,
              if (is.na(q_rmse)) "  --  " else sprintf("%.4f", q_rmse),
              if (is.na(q_cor)) "  --  " else sprintf("%.4f", q_cor), time_s)); flush.console()
  rows[[length(rows) + 1L]] <<- data.frame(
    scenario = scenario, method = method, auto_K = auto_K,
    K_true = K_true, K_hat = K_hat, ARI = round(ari_v, 4),
    Q_RMSE = if (is.na(q_rmse)) NA_real_ else round(q_rmse, 4),
    Q_cor = if (is.na(q_cor)) NA_real_ else round(q_cor, 4),
    elapsed_s = round(time_s, 2), stringsAsFactors = FALSE
  )
}

# ==============================================================================
# SCENARIO 2: Fine-Scale Low-F_ST (1,500 ind x 50,000 SNPs, K*=4, F_ST=0.015, 5% NA!)
# ==============================================================================
sc2_name <- "2: Fine-Scale 1.5k x 50k (F_ST=0.015, 5% NA)"
cat("\n--- SCENARIO 2: 1,500 ind x 50,000 SNPs (K*=4, F_ST=0.015, 25% admixed, 5% NA) ---\n"); flush.console()
s2 <- sim_balding_nichols(n = 1500L, p = 50000L, K = 4L, fst = 0.015,
                          admixed_frac = 0.25, dir_alpha = 0.35, na_frac = 0.05, seed = 2027L)
pref2 <- file.path(plink_dir, "s2_1500x50k_na")
autoCluster::write_plink(s2$G, pref2)

t0 <- proc.time()[3L]
f2_adm_k4 <- autoCluster::gcluster(paste0(pref2, ".bed"), K = 4L,
                                   mode = "admixture", epochs = 4L, polish = 1L,
                                   max_iter = 18L, ncores = nc_max, seed = 1L)
el_2k4 <- proc.time()[3L] - t0
eq2_ack4 <- eval_Q(f2_adm_k4$Q, s2$Q)
rec(sc2_name, "autoCluster Diploid Admixture (oracle K*=4)", FALSE, 4L, 4L,
    ari(f2_adm_k4$cluster, s2$primary), eq2_ack4$Q_rmse, eq2_ack4$Q_cor, el_2k4)

t0 <- proc.time()[3L]
f2_adm <- autoCluster::gcluster(paste0(pref2, ".bed"), K_max = 7L,
                                mode = "admixture", epochs = 4L, polish = 1L,
                                max_iter = 18L, ncores = nc_max, seed = 1L)
el_2auto <- proc.time()[3L] - t0
eq2_ac <- eval_Q(f2_adm$Q, s2$Q)
rec(sc2_name, "autoCluster Diploid Admixture (auto K, .bed)", TRUE, 4L, f2_adm$K,
    ari(f2_adm$cluster, s2$primary), eq2_ac$Q_rmse, eq2_ac$Q_cor, el_2auto)

fm2 <- run_fastmixture(pref2, K = 4L, threads = nc_max, tag = "fm2_oracle")
eq2_fm <- eval_Q(fm2$Q, s2$Q)
rec(sc2_name, "fastmixture 1.3.0 (oracle K*=4, 8 thr)", FALSE, 4L, 4L,
    ari(fm2$cluster, s2$primary), eq2_fm$Q_rmse, eq2_fm$Q_cor, fm2$time)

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
