#!/usr/bin/env Rscript
# ==============================================================================
# Flagship Sparse CSR Bregman e-means & Divisive Bregman X-e-means Benchmarks
# Includes direct 20,000 cells x 20,000 genes sparse scRNA-seq UMI clustering
# (Poisson, NB2, ZINB; fixed K and automatic-K Bregman X-e-means), OpenMP
# scaling, and head-to-head speedup vs. full-batch EM!
# ==============================================================================

suppressPackageStartupMessages({
  library(autoCluster)
  library(Matrix)
})

out_dir <- "c:/Users/bherr/Documents/Github/autoCluster/benchmarks/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ari <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  c2 <- function(x) sum(x * (x - 1) / 2)
  idx <- c2(tab); r <- c2(rowSums(tab)); cc <- c2(colSums(tab)); tot <- n * (n - 1) / 2
  exp_i <- r * cc / tot
  (idx - exp_i) / max(1e-12, 0.5 * (r + cc) - exp_i)
}

f1_score <- function(sel, truth) {
  tp <- length(intersect(sel, truth))
  if (tp == 0L) return(0.0)
  2 * tp / (length(sel) + length(truth))
}

nc_max <- min(8L, max(2L, parallel::detectCores(logical = FALSE)))
cat(sprintf("Running Bregman e-means / X-e-means benchmarks (max cores = %d)\n", nc_max))

# ==============================================================================
# 1. Head-to-head speedup: Full-Batch EM (grid) vs Bregman e-means & X-e-means
#    (n = 1,200 cells x p = 200 genes, K* = 5, 30% ZINB dropout)
# ==============================================================================
cat("\n=== 1. Full-Batch EM vs Sparse Bregman e-means / X-e-means (1,200 x 200) ===\n"); flush.console()
sc_mid <- sim_sparse_scrna(n = 1200L, p = 200L, K = 5L, n_markers = 60L,
                           family = "zinb", mean_bg = 0.08, marker_fold = 15,
                           theta = 2.5, dropout = 0.30, seed = 42L)
Y_mid_dense <- as.matrix(sc_mid$Y)

cmp_rows <- list()
add_cmp <- function(method, K_hat, ari_v, f1_v, elapsed_s, detail) {
  cmp_rows[[length(cmp_rows) + 1L]] <<- data.frame(
    method = method, K_hat = K_hat, ARI = round(ari_v, 4),
    Marker_F1 = round(f1_v, 4), elapsed_s = round(elapsed_s, 3),
    detail = detail, stringsAsFactors = FALSE
  )
}

# Full-batch EM (grid K=1..7, nstart=1) on dense matrix
t0 <- proc.time()[3L]
fit_em_grid <- gcluster(Y_mid_dense, K_max = 7L, family = cluster_zinb(),
                        offset = sc_mid$offset, sparse = TRUE, engine = "em",
                        nstart = 1L, max_iter = 40L, ncores = nc_max, seed = 1L)
t_em <- proc.time()[3L] - t0
cat(sprintf("  Full-batch dense ZINB EM: K=%d ARI=%.4f time=%.2fs\n", fit_em_grid$K, ari(fit_em_grid$cluster, sc_mid$cluster), t_em)); flush.console()
add_cmp("Full-batch ZINB EM (grid 1:7, dense)", fit_em_grid$K,
        ari(fit_em_grid$cluster, sc_mid$cluster),
        f1_score(fit_em_grid$selected_features, sc_mid$markers), t_em, "dense O(npK)")

# Sparse CSR Bregman X-e-means (auto K, K_max=8)
t0 <- proc.time()[3L]
fit_xe_zinb <- gcluster(sc_mid$Y, K_max = 8L, family = cluster_zinb(),
                        offset = sc_mid$offset, sparse = TRUE, engine = "emeans",
                        K_search = "xmeans", epochs = 6L, ncores = nc_max, seed = 1L)
t_xe <- proc.time()[3L] - t0
add_cmp("Sparse CSR ZINB Bregman X-e-means (auto K)", fit_xe_zinb$K,
        ari(fit_xe_zinb$cluster, sc_mid$cluster),
        f1_score(fit_xe_zinb$selected_features, sc_mid$markers), t_xe,
        sprintf("%.1fx faster than full-batch EM", t_em / max(1e-3, t_xe)))

# Sparse CSR Poisson Bregman X-e-means (auto K)
t0 <- proc.time()[3L]
fit_xe_pois <- gcluster(sc_mid$Y, K_max = 8L, family = poisson(),
                        offset = sc_mid$offset, sparse = TRUE, engine = "emeans",
                        K_search = "xmeans", epochs = 6L, ncores = nc_max, seed = 1L)
t_xp <- proc.time()[3L] - t0
add_cmp("Sparse CSR Poisson Bregman X-e-means (auto K)", fit_xe_pois$K,
        ari(fit_xe_pois$cluster, sc_mid$cluster),
        f1_score(fit_xe_pois$selected_features, sc_mid$markers), t_xp,
        sprintf("%.1fx faster than full-batch EM", t_em / max(1e-3, t_xp)))

# Sparse CSR NB2 Bregman X-e-means (auto K)
t0 <- proc.time()[3L]
fit_xe_nb <- gcluster(sc_mid$Y, K_max = 8L, family = cluster_nb(),
                      offset = sc_mid$offset, sparse = TRUE, engine = "emeans",
                      K_search = "xmeans", epochs = 6L, ncores = nc_max, seed = 1L)
t_xnb <- proc.time()[3L] - t0
add_cmp("Sparse CSR NB2 Bregman X-e-means (auto K)", fit_xe_nb$K,
        ari(fit_xe_nb$cluster, sc_mid$cluster),
        f1_score(fit_xe_nb$selected_features, sc_mid$markers), t_xnb,
        sprintf("%.1fx faster than full-batch EM", t_em / max(1e-3, t_xnb)))

cmp_df <- do.call(rbind, cmp_rows)
write.csv(cmp_df, file.path(out_dir, "emeans_vs_em.csv"), row.names = FALSE)
print(cmp_df, row.names = FALSE)
rm(Y_mid_dense, sc_mid); gc()

# ==============================================================================
# 2. FLAGSHIP 20,000 CELLS x 20,000 GENES SPARSE scRNA-seq BENCHMARK
#    (400 million entries = 3.2 GB dense; ~93% zeros -> ~28M nnz in dgCMatrix!)
# ==============================================================================
cat("\n=== 2. Flagship 20,000 x 20,000 Sparse scRNA-seq Benchmark ===\n")
t_gen0 <- proc.time()[3L]
sc20k <- sim_sparse_scrna(n = 20000L, p = 20000L, K = 8L, n_markers = 800L,
                          family = "zinb", mean_bg = 0.06, marker_fold = 15,
                          theta = 2.5, dropout = 0.30, seed = 2026L)
t_gen <- proc.time()[3L] - t_gen0
cat(sprintf("Generated 20,000 x 20,000 dgCMatrix in %.2f s: nnz = %d (%.2f%% zeros, %.1f MB sparse vs 3200 MB dense)\n",
            t_gen, Matrix::nnzero(sc20k$Y), 100 * sc20k$sparsity,
            as.numeric(object.size(sc20k$Y)) / 1024^2)); flush.console()

big_rows <- list()
add_big <- function(task, family_lbl, mode_lbl, K_search_lbl, K_hat, ari_v, f1_v, elapsed_s, detail) {
  cat(sprintf("  [%s | %s %s %s] K=%d ARI=%.4f F1=%.4f time=%.2fs (%s)\n",
              task, family_lbl, mode_lbl, K_search_lbl, K_hat, ari_v, f1_v, elapsed_s, detail)); flush.console()
  big_rows[[length(big_rows) + 1L]] <<- data.frame(
    task = task, family = family_lbl, mode = mode_lbl, K_search = K_search_lbl,
    K_hat = K_hat, ARI = round(ari_v, 4), Marker_F1 = round(f1_v, 4),
    elapsed_s = round(elapsed_s, 2), detail = detail, stringsAsFactors = FALSE
  )
}

# 2a. Fixed K = 8 Sparse Poisson Bregman e-means (hard & mixture)
t0 <- proc.time()[3L]
f_p_hard <- gcluster(sc20k$Y, K = 8L, family = poisson(), offset = sc20k$offset,
                     mode = "hard", sparse = TRUE, engine = "emeans",
                     epochs = 5L, polish = 1L, ncores = nc_max, seed = 1L)
t_el <- proc.time()[3L] - t0
add_big("20k x 20k Fixed K=8", "Poisson", "hard", "fixed", f_p_hard$K,
        ari(f_p_hard$cluster, sc20k$cluster),
        f1_score(f_p_hard$selected_features, sc20k$markers), t_el,
        sprintf("active=%d", length(f_p_hard$selected_features)))

t0 <- proc.time()[3L]
f_p_mix <- gcluster(sc20k$Y, K = 8L, family = poisson(), offset = sc20k$offset,
                    mode = "mixture", sparse = TRUE, engine = "emeans",
                    epochs = 5L, polish = 1L, ncores = nc_max, seed = 1L)
t_el <- proc.time()[3L] - t0
add_big("20k x 20k Fixed K=8", "Poisson", "mixture", "fixed", f_p_mix$K,
        ari(f_p_mix$cluster, sc20k$cluster),
        f1_score(f_p_mix$selected_features, sc20k$markers), t_el,
        sprintf("active=%d", length(f_p_mix$selected_features)))

# 2b. Fixed K = 8 Sparse NB2 & ZINB Bregman e-means
t0 <- proc.time()[3L]
f_nb_fix <- gcluster(sc20k$Y, K = 8L, family = cluster_nb(), offset = sc20k$offset,
                     mode = "mixture", sparse = TRUE, engine = "emeans",
                     epochs = 5L, polish = 1L, ncores = nc_max, seed = 1L)
t_el <- proc.time()[3L] - t0
add_big("20k x 20k Fixed K=8", "NB2", "mixture", "fixed", f_nb_fix$K,
        ari(f_nb_fix$cluster, sc20k$cluster),
        f1_score(f_nb_fix$selected_features, sc20k$markers), t_el,
        sprintf("active=%d", length(f_nb_fix$selected_features)))

t0 <- proc.time()[3L]
f_zinb_fix <- gcluster(sc20k$Y, K = 8L, family = cluster_zinb(), offset = sc20k$offset,
                       mode = "mixture", sparse = TRUE, engine = "emeans",
                       epochs = 5L, polish = 1L, ncores = nc_max, seed = 1L)
t_el <- proc.time()[3L] - t0
add_big("20k x 20k Fixed K=8", "ZINB", "mixture", "fixed", f_zinb_fix$K,
        ari(f_zinb_fix$cluster, sc20k$cluster),
        f1_score(f_zinb_fix$selected_features, sc20k$markers), t_el,
        sprintf("active=%d", length(f_zinb_fix$selected_features)))

# 2c. Automatic-K Divisive Bregman X-e-means (K_max = 12, sparse = TRUE)
t0 <- proc.time()[3L]
f_p_xm <- gcluster(sc20k$Y, K_max = 12L, family = poisson(), offset = sc20k$offset,
                   mode = "mixture", sparse = TRUE, engine = "emeans", K_search = "xmeans",
                   epochs = 5L, polish = 1L, ncores = nc_max, seed = 1L)
t_el <- proc.time()[3L] - t0
add_big("20k x 20k Auto-K (K*=8)", "Poisson", "mixture", "xmeans", f_p_xm$K,
        ari(f_p_xm$cluster, sc20k$cluster),
        f1_score(f_p_xm$selected_features, sc20k$markers), t_el,
        sprintf("active=%d", length(f_p_xm$selected_features)))

t0 <- proc.time()[3L]
f_nb_xm <- gcluster(sc20k$Y, K_max = 12L, family = cluster_nb(), offset = sc20k$offset,
                    mode = "mixture", sparse = TRUE, engine = "emeans", K_search = "xmeans",
                    epochs = 5L, polish = 1L, ncores = nc_max, seed = 1L)
t_el <- proc.time()[3L] - t0
add_big("20k x 20k Auto-K (K*=8)", "NB2", "mixture", "xmeans", f_nb_xm$K,
        ari(f_nb_xm$cluster, sc20k$cluster),
        f1_score(f_nb_xm$selected_features, sc20k$markers), t_el,
        sprintf("active=%d", length(f_nb_xm$selected_features)))

t0 <- proc.time()[3L]
f_zinb_xm <- gcluster(sc20k$Y, K_max = 12L, family = cluster_zinb(), offset = sc20k$offset,
                      mode = "mixture", sparse = TRUE, engine = "emeans", K_search = "xmeans",
                      epochs = 5L, polish = 1L, ncores = nc_max, seed = 1L)
t_el <- proc.time()[3L] - t0
add_big("20k x 20k Auto-K (K*=8)", "ZINB", "mixture", "xmeans", f_zinb_xm$K,
        ari(f_zinb_xm$cluster, sc20k$cluster),
        f1_score(f_zinb_xm$selected_features, sc20k$markers), t_el,
        sprintf("active=%d", length(f_zinb_xm$selected_features)))

# 2d. Zero-copy sparse predict() on 20,000 x 20,000
t0 <- proc.time()[3L]
pr20 <- predict(f_zinb_xm, newdata = sc20k$Y, offset = sc20k$offset, type = "cluster")
t_pr <- proc.time()[3L] - t0
cat(sprintf("Zero-copy sparse predict() on 20k x 20k ZINB: %.2f s (ARI = %.4f)\n",
            t_pr, ari(pr20, sc20k$cluster)))

big_df <- do.call(rbind, big_rows)
write.csv(big_df, file.path(out_dir, "emeans_20k_scrna.csv"), row.names = FALSE)
print(big_df, row.names = FALSE)

# ==============================================================================
# 3. OpenMP Thread Scaling on 20,000 x 20,000 Sparse Poisson & ZINB e-means
# ==============================================================================
cat("\n=== 3. OpenMP Thread Scaling on 20,000 x 20,000 Sparse scRNA-seq ===\n")
thr_grid <- unique(c(1L, 2L, 4L, nc_max))
thr_grid <- thr_grid[thr_grid <= nc_max]
sc_rows <- list()
for (nc in thr_grid) {
  t0 <- proc.time()[3L]
  fp <- gcluster(sc20k$Y, K = 8L, family = poisson(), offset = sc20k$offset,
                 mode = "hard", sparse = TRUE, engine = "emeans",
                 epochs = 5L, polish = 1L, ncores = nc, seed = 1L)
  tp <- proc.time()[3L] - t0
  t0 <- proc.time()[3L]
  fz <- gcluster(sc20k$Y, K = 8L, family = cluster_zinb(), offset = sc20k$offset,
                 mode = "mixture", sparse = TRUE, engine = "emeans",
                 epochs = 5L, polish = 1L, ncores = nc, seed = 1L)
  tz <- proc.time()[3L] - t0
  sc_rows[[length(sc_rows) + 1L]] <- data.frame(
    ncores = nc, poisson_s = round(tp, 2), zinb_s = round(tz, 2),
    poisson_ari = round(ari(fp$cluster, sc20k$cluster), 4),
    zinb_ari = round(ari(fz$cluster, sc20k$cluster), 4)
  )
}
sc_df <- do.call(rbind, sc_rows)
sc_df$poisson_speedup <- round(sc_df$poisson_s[1L] / sc_df$poisson_s, 2)
sc_df$zinb_speedup <- round(sc_df$zinb_s[1L] / sc_df$zinb_s, 2)
write.csv(sc_df, file.path(out_dir, "emeans_openmp_20k.csv"), row.names = FALSE)
print(sc_df, row.names = FALSE)
cat("\nAll Bregman e-means & 20k x 20k scRNA-seq benchmarks completed cleanly!\n")
