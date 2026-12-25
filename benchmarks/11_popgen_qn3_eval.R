#!/usr/bin/env Rscript
# Benchmark Upgraded autoCluster (Spectral EIGENSTRAT SVD + Archetypal Barycentric ALS
# + Zero-Bias Zhou-Alexander-Lange QN-3 Accelerated Monotone EM) on Scenarios 1, 2, 3!

suppressPackageStartupMessages({
  library(autoCluster)
  library(Matrix)
})

out_dir <- "c:/Users/bherr/Documents/Github/autoCluster/benchmarks/results"
plink_dir <- file.path(tempdir(), "qn3_eval")
dir.create(plink_dir, showWarnings = FALSE, recursive = TRUE)
nc_max <- min(8L, max(2L, parallel::detectCores(logical = FALSE)))

ari <- function(a, b) {
  if (length(unique(a)) == 1L && length(unique(b)) == 1L) return(1.0)
  if (length(unique(a)) == 1L || length(unique(b)) == 1L) return(0.0)
  tab <- table(a, b); n <- sum(tab); c2 <- function(x) sum(x * (x - 1) / 2)
  idx <- c2(tab); r <- c2(rowSums(tab)); cc <- c2(colSums(tab)); tot <- n * (n - 1) / 2
  exp_i <- r * cc / tot
  (idx - exp_i) / max(1e-12, 0.5 * (r + cc) - exp_i)
}

eval_Q <- function(Q_hat, Q_true) {
  Kt <- ncol(Q_true)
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

sim_bn <- function(n, p, K, fst, admixed_frac, dir_alpha = 0.35, na_frac = 0.0, seed = 2026L) {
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
  list(G = methods::as(G, "CsparseMatrix"), Q = Q_mat, F = F_mat, primary = primary)
}

cat("=== UPGRADED autoCluster (Spectral Barycentric + QN-3 Admixture) ===\n")

# Scenario 1
s1 <- sim_bn(2500L, 50000L, 5L, 0.08, 0.35, 0.35, 0.0, 2026L)
p1 <- file.path(plink_dir, "s1"); write_plink(s1$G, p1)

t0 <- proc.time()[3L]
f1_o <- gcluster(paste0(p1, ".bed"), K = 5L, mode = "admixture", ncores = nc_max, seed = 1L)
el1_o <- proc.time()[3L] - t0
q1_o <- eval_Q(f1_o$Q, s1$Q)
ar1_o <- ari(f1_o$cluster, s1$primary)
cat(sprintf("S1 Oracle K=5 : ARI=%.4f | Q_RMSE=%.4f | Q_r=%.4f | LL=%.1f | it=%d | %.2fs\n",
            ar1_o, q1_o$Q_rmse, q1_o$Q_cor, f1_o$loglik, f1_o$n_updates, el1_o)); flush.console()

t0 <- proc.time()[3L]
f1_a <- gcluster(paste0(p1, ".bed"), K_max = 8L, mode = "admixture", ncores = nc_max, seed = 1L)
el1_a <- proc.time()[3L] - t0
q1_a <- eval_Q(f1_a$Q, s1$Q)
ar1_a <- ari(f1_a$cluster, s1$primary)
k1_a <- f1_a$K
cat(sprintf("S1 Auto-K (K=%d): ARI=%.4f | Q_RMSE=%.4f | Q_r=%.4f | LL=%.1f | it=%d | %.2fs\n",
            k1_a, ar1_a, q1_a$Q_rmse, q1_a$Q_cor, f1_a$loglik, f1_a$n_updates, el1_a)); flush.console()

# Update popgen_sota_Q.rds with upgraded Q_autoCluster
qdat <- readRDS(file.path(out_dir, "popgen_sota_Q.rds"))
set.seed(1L)
is_pure <- apply(s1$Q, 1L, max) > 0.999
idx_plot <- c(sample(which(is_pure), 260L), sample(which(!is_pure), 140L))
qdat$Q_autoCluster <- q1_a$Q_aligned[idx_plot, , drop = FALSE]
qdat$metrics$ac <- list(rmse = q1_a$Q_rmse, r = q1_a$Q_cor, time_auto = el1_a, time_oracle = el1_o)
saveRDS(qdat, file.path(out_dir, "popgen_sota_Q.rds"))
rm(s1, f1_o, f1_a); gc(FALSE)

# Scenario 2
s2 <- sim_bn(1500L, 50000L, 4L, 0.015, 0.25, 0.35, 0.05, 2027L)
p2 <- file.path(plink_dir, "s2"); write_plink(s2$G, p2)

t0 <- proc.time()[3L]
f2_o <- gcluster(paste0(p2, ".bed"), K = 4L, mode = "admixture", ncores = nc_max, seed = 1L)
el2_o <- proc.time()[3L] - t0
q2_o <- eval_Q(f2_o$Q, s2$Q)
ar2_o <- ari(f2_o$cluster, s2$primary)
cat(sprintf("S2 Oracle K=4 : ARI=%.4f | Q_RMSE=%.4f | Q_r=%.4f | LL=%.1f | it=%d | %.2fs\n",
            ar2_o, q2_o$Q_rmse, q2_o$Q_cor, f2_o$loglik, f2_o$n_updates, el2_o)); flush.console()

t0 <- proc.time()[3L]
f2_a <- gcluster(paste0(p2, ".bed"), K_max = 7L, mode = "admixture", ncores = nc_max, seed = 1L)
el2_a <- proc.time()[3L] - t0
q2_a <- eval_Q(f2_a$Q, s2$Q)
ar2_a <- ari(f2_a$cluster, s2$primary)
k2_a <- f2_a$K
cat(sprintf("S2 Auto-K (K=%d): ARI=%.4f | Q_RMSE=%.4f | Q_r=%.4f | LL=%.1f | it=%d | %.2fs\n",
            k2_a, ar2_a, q2_a$Q_rmse, q2_a$Q_cor, f2_a$loglik, f2_a$n_updates, el2_a)); flush.console()
rm(s2, f2_o, f2_a); gc(FALSE)

# Scenario 3
s3 <- sim_bn(1000L, 20000L, 1L, 0.0, 0.0, 0.35, 0.0, 2028L)
p3 <- file.path(plink_dir, "s3"); write_plink(s3$G, p3)
t0 <- proc.time()[3L]
f3_a <- gcluster(paste0(p3, ".bed"), K_max = 6L, mode = "admixture", ncores = nc_max, seed = 1L)
el3_a <- proc.time()[3L] - t0
cat(sprintf("S3 Null  (K=%d): exact=%s | %.2fs\n", f3_a$K, f3_a$K == 1L, el3_a)); flush.console()

# Update popgen_sota_benchmark.csv cleanly with the upgraded autoCluster Admixture rows!
df <- read.csv(file.path(out_dir, "popgen_sota_benchmark.csv"), stringsAsFactors = FALSE)
upd <- function(sc_pat, meth, Kh, ar, rm, qr, tm) {
  w <- which(grepl(sc_pat, df$scenario) & df$method == meth)
  if (length(w)) {
    df$K_hat[w] <<- Kh
    df$ARI[w] <<- round(ar, 4)
    df$Q_RMSE[w] <<- if (is.na(rm)) NA_real_ else round(rm, 4)
    df$Q_cor[w] <<- if (is.na(qr)) NA_real_ else round(qr, 4)
    df$elapsed_s[w] <<- round(tm, 2)
  }
}
upd("^1:", "autoCluster Diploid Admixture (oracle K*=5)", 5L, ar1_o, q1_o$Q_rmse, q1_o$Q_cor, el1_o)
upd("^1:", "autoCluster Diploid Admixture (auto K, .bed)", k1_a, ar1_a, q1_a$Q_rmse, q1_a$Q_cor, el1_a)
upd("^2:", "autoCluster Diploid Admixture (oracle K*=4)", 4L, ar2_o, q2_o$Q_rmse, q2_o$Q_cor, el2_o)
upd("^2:", "autoCluster Diploid Admixture (auto K, .bed)", k2_a, ar2_a, q2_a$Q_rmse, q2_a$Q_cor, el2_a)
upd("^3:", "autoCluster Diploid Admixture (auto K, .bed)", f3_a$K, as.numeric(f3_a$K == 1L), NA_real_, NA_real_, el3_a)
write.csv(df, file.path(out_dir, "popgen_sota_benchmark.csv"), row.names = FALSE)
cat("\n=== UPDATED SOTA COMPARISON TABLE ===\n")
print(df, row.names = FALSE)
unlink(plink_dir, recursive = TRUE, force = TRUE)
