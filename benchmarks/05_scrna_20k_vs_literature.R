#!/usr/bin/env Rscript
# ==============================================================================
# Head-to-Head 20,000 x 20,000 Sparse scRNA-seq Benchmark vs. Literature Pipelines
#
# Compares autoCluster Sparse CSR Bregman X-e-means (Poisson, NB2, ZINB; auto-K,
# group-L0 marker selection, zero densification) directly against:
#   1. Seurat v5 standard LogNormalize -> HVG(2000) -> ScaleData -> PCA(30) -> SNN -> Louvain (res = 0.2, 0.5, 0.8)
#   2. Seurat v5 SCTransform (glmGamPoi NB residuals) -> PCA(30) -> SNN -> Louvain (res = 0.5, 0.8)
#   3. Scanpy-style sparse log1p(CP10K) -> HVG(2000) -> irlba PCA(30) -> RANN kNN -> igraph Leiden (res = 0.3, 0.8)
#   4. Sparse irlba PCA(30) + classical k-means (handed oracle K = 8)
#
# Three 20,000-cell x 20,000-gene sparse scRNA-seq scenarios:
#   (A) Balanced atlas (K* = 8, s = 800 markers, 30% dropout, 15x fold)
#   (B) Challenging realistic atlas (K* = 8, imbalanced with 2% rare subtype [400 cells],
#       45% ZINB dropout, theta = 1.2 overdispersion, ~10x depth spread, moderate 6x fold)
#   (C) Homogeneous null population (K* = 1, 10,000 x 20,000 ZINB): tests false over-splitting!
# ==============================================================================

suppressPackageStartupMessages({
  library(autoCluster)
  library(Matrix)
  library(Seurat)
  library(irlba)
  library(RANN)
  library(igraph)
  library(uwot)
})

options(future.globals.maxSize = 8 * 1024^3)

out_dir <- "c:/Users/bherr/Documents/Github/autoCluster/benchmarks/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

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

f1_score <- function(sel, truth) {
  if (length(truth) == 0L) return(NA_real_)
  tp <- length(intersect(sel, truth))
  if (tp == 0L) return(0.0)
  2 * tp / (length(sel) + length(truth))
}

# Best-matching cluster F1 on a target rare subtype
rare_f1 <- function(pred, truth, rare_label) {
  is_rare <- (truth == rare_label)
  best <- 0.0
  for (cl in unique(pred)) {
    is_cl <- (pred == cl)
    tp <- sum(is_rare & is_cl)
    if (tp > 0L) {
      f1 <- 2 * tp / (sum(is_rare) + sum(is_cl))
      if (f1 > best) best <- f1
    }
  }
  best
}

# Zero-densification sparse ZINB scRNA-seq generator supporting imbalanced/rare types & strong depth spread
sim_realistic_sparse_scrna <- function(n = 20000L, p = 20000L, probs = rep(1/8, 8L),
                                       n_markers = 640L, mean_bg = 0.05, marker_fold = 6.0,
                                       theta = 1.2, dropout = 0.45, depth_sd = 0.65, seed = 1L) {
  set.seed(seed)
  K <- length(probs)
  probs <- probs / sum(probs)
  cl <- sample.int(K, n, replace = TRUE, prob = probs)
  off <- stats::rnorm(n, 0.0, depth_sd)
  off <- pmax(-2.0, pmin(2.0, off)) # ~10-50x library size range
  s_cell <- exp(off)

  # Base background rate per gene
  bg_rate <- mean_bg * stats::rlnorm(p, 0, 0.45)
  mu_mat <- matrix(bg_rate, nrow = K, ncol = p, byrow = TRUE)
  n_m <- min(p, as.integer(n_markers))
  markers <- seq_len(n_m)
  if (K > 1L && n_m > 0L) {
    per_k <- floor(n_m / K)
    for (k in seq_len(K)) {
      idx_k <- ((k - 1L) * per_k + 1L):min(n_m, k * per_k)
      mu_mat[k, idx_k] <- bg_rate[idx_k] * stats::runif(length(idx_k), 0.75 * marker_fold, 1.35 * marker_fold)
    }
  }

  # Generate sparse dgCMatrix in gene chunks (zero dense allocation!)
  chunk_sz <- 500L
  i_list <- vector("list", ceiling(p / chunk_sz))
  j_list <- vector("list", ceiling(p / chunk_sz))
  x_list <- vector("list", ceiling(p / chunk_sz))
  cidx <- 0L
  for (j0 in seq.int(1L, p, by = chunk_sz)) {
    cidx <- cidx + 1L
    j1 <- min(p, j0 + chunk_sz - 1L)
    cols <- j0:j1
    nc <- length(cols)
    # Expected NB2 rate for cells x cols
    lam <- mu_mat[cl, cols, drop = FALSE] * s_cell
    n_tot <- length(lam)
    y_nb <- stats::rnbinom(n_tot, size = theta, mu = as.numeric(lam))
    if (dropout > 0) {
      keep <- stats::runif(n_tot) >= dropout
      y_nb[!keep] <- 0L
    }
    nz <- which(y_nb > 0L)
    if (length(nz) > 0L) {
      r_pos <- ((nz - 1L) %% n) + 1L
      c_pos <- ((nz - 1L) %/% n) + j0
      i_list[[cidx]] <- r_pos
      j_list[[cidx]] <- c_pos
      x_list[[cidx]] <- as.numeric(y_nb[nz])
    }
  }
  Y <- Matrix::sparseMatrix(
    i = unlist(i_list, use.names = FALSE),
    j = unlist(j_list, use.names = FALSE),
    x = unlist(x_list, use.names = FALSE),
    dims = c(n, p),
    dimnames = list(paste0("Cell", seq_len(n)), paste0("Gene", seq_len(p)))
  )
  Y <- methods::as(Y, "dgCMatrix")
  # Observed empirical log library-size offset (what practitioners actually have!)
  obs_lib <- pmax(1.0, Matrix::rowSums(Y))
  obs_off <- log(obs_lib / stats::median(obs_lib))
  list(Y = Y, cluster = cl, offset = obs_off, true_offset = off,
       markers = paste0("Gene", markers), K = K,
       sparsity = 1.0 - Matrix::nnzero(Y) / (as.double(n) * as.double(p)))
}

# Helper: Scanpy-style sparse log1p(CP10K) + HVG(2000) + irlba PCA(30) + RANN kNN + igraph Leiden + kmeans
run_scanpy_style <- function(Y_cells_by_genes, K_true, res_grid = c(0.3, 0.8), n_hvg = 2000L, n_pcs = 30L) {
  t0 <- proc.time()[3L]
  n <- nrow(Y_cells_by_genes); p <- ncol(Y_cells_by_genes)
  # 1. Sparse CP10K + log1p (purely on nonzero entries -> zero densification!)
  lib <- pmax(1.0, Matrix::rowSums(Y_cells_by_genes))
  Y_norm <- Y_cells_by_genes
  # Scale rows in CSC using row index i
  Y_norm@x <- log1p(Y_norm@x * (1e4 / lib[Y_norm@i + 1L]))

  # 2. Sparse HVG selection (top n_hvg by variance-to-mean / variance on log1p-CP10K)
  cm <- Matrix::colMeans(Y_norm)
  Y_sq <- Y_norm; Y_sq@x <- Y_sq@x^2
  cv <- pmax(0, Matrix::colMeans(Y_sq) - cm^2)
  hvg <- order(cv, decreasing = TRUE)[seq_len(min(n_hvg, p))]
  Yh <- Y_norm[, hvg, drop = FALSE]
  rm(Y_norm, Y_sq)

  # 3. Truncated sparse SVD / PCA (centered via irlba center=)
  set.seed(1L)
  h_means <- Matrix::colMeans(Yh)
  sv <- irlba::irlba(Yh, nv = min(n_pcs, ncol(Yh) - 1L), center = h_means)
  pcs <- sv$u %*% diag(sv$d, nrow = length(sv$d))
  t_pca <- proc.time()[3L] - t0

  # 4. kNN graph via RANN::nn2 + igraph Leiden (at each resolution)
  t_knn0 <- proc.time()[3L]
  nn <- RANN::nn2(pcs, k = 21L)
  src <- rep(seq_len(n), each = 20L)
  dst <- as.integer(t(nn$nn.idx[, 2:21]))
  g <- igraph::graph_from_edgelist(cbind(src, dst), directed = FALSE)
  g <- igraph::simplify(g)
  t_knn <- proc.time()[3L] - t_knn0

  res_out <- list()
  for (res in res_grid) {
    t_l0 <- proc.time()[3L]
    set.seed(1L)
    cl_l <- igraph::cluster_leiden(g, objective_function = "modularity", resolution = res)
    t_l <- proc.time()[3L] - t_l0
    res_out[[paste0("leiden_", res)]] <- list(
      cluster = as.integer(igraph::membership(cl_l)),
      time = t_pca + t_knn + t_l
    )
  }

  # 5. Oracle-K k-means on top 30 PCs
  if (K_true >= 2L) {
    t_km0 <- proc.time()[3L]
    set.seed(1L)
    km <- stats::kmeans(pcs, centers = K_true, nstart = 5L, iter.max = 50L)
    t_km <- proc.time()[3L] - t_km0
    res_out[["pca_kmeans"]] <- list(cluster = km$cluster, time = t_pca + t_km)
  }
  res_out
}

# Helper: Official Seurat v5 LogNormalize + Louvain (and optional SCTransform)
run_seurat_v5 <- function(Y_cells_by_genes, res_grid = c(0.2, 0.5, 0.8), run_sct = TRUE) {
  # Seurat expects genes x cells dgCMatrix
  counts_gc <- Matrix::t(Y_cells_by_genes)
  out <- list()

  # (1) Standard Seurat v5 LogNormalize workflow
  t0 <- proc.time()[3L]
  seu <- Seurat::CreateSeuratObject(counts = counts_gc, min.cells = 0, min.features = 0)
  seu <- Seurat::NormalizeData(seu, verbose = FALSE)
  seu <- Seurat::FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000L, verbose = FALSE)
  seu <- Seurat::ScaleData(seu, features = Seurat::VariableFeatures(seu), verbose = FALSE)
  seu <- Seurat::RunPCA(seu, features = Seurat::VariableFeatures(seu), npcs = 30L, verbose = FALSE)
  seu <- Seurat::FindNeighbors(seu, dims = 1:20, verbose = FALSE)
  t_prep <- proc.time()[3L] - t0
  for (res in res_grid) {
    t_c0 <- proc.time()[3L]
    seu <- Seurat::FindClusters(seu, resolution = res, verbose = FALSE)
    t_c <- proc.time()[3L] - t_c0
    out[[paste0("seurat_log_", res)]] <- list(
      cluster = as.integer(Idents(seu)),
      time = t_prep + t_c
    )
  }
  rm(seu); gc(FALSE)

  # (2) Seurat v5 SCTransform (glmGamPoi NB Pearson residuals)
  if (run_sct) {
    tryCatch({
      t0 <- proc.time()[3L]
      seu2 <- Seurat::CreateSeuratObject(counts = counts_gc, min.cells = 0, min.features = 0)
      seu2 <- Seurat::SCTransform(seu2, vst.flavor = "v2", ncells = 5000L,
                                  variable.features.n = 2000L, verbose = FALSE)
      seu2 <- Seurat::RunPCA(seu2, npcs = 30L, verbose = FALSE)
      seu2 <- Seurat::FindNeighbors(seu2, dims = 1:20, verbose = FALSE)
      t_sp <- proc.time()[3L] - t0
      for (res in c(0.5, 0.8)) {
        t_c0 <- proc.time()[3L]
        seu2 <- Seurat::FindClusters(seu2, resolution = res, verbose = FALSE)
        t_c <- proc.time()[3L] - t_c0
        out[[paste0("seurat_sct_", res)]] <- list(
          cluster = as.integer(Idents(seu2)),
          time = t_sp + t_c
        )
      }
      rm(seu2); gc(FALSE)
    }, error = function(e) {
      cat("  [SCTransform skipped due to error:", conditionMessage(e), "]\n")
    })
  }
  rm(counts_gc); gc(FALSE)
  out
}

nc_max <- min(8L, max(2L, parallel::detectCores(logical = FALSE)))
cat(sprintf("=== Head-to-Head 20,000 x 20,000 scRNA-seq Benchmark vs Literature (cores=%d) ===\n", nc_max)); flush.console()

lit_rows <- list()
record_row <- function(scenario, method, auto_K, K_true, K_hat, ari_v, rare_f1_v, marker_f1_v, time_s) {
  cat(sprintf("  [%s] %-42s | K=%2d (K*=%d) | ARI=%6.4f | RareF1=%s | MrkF1=%s | %6.2fs\n",
              scenario, method, K_hat, K_true, ari_v,
              if (is.na(rare_f1_v)) "  --  " else sprintf("%.4f", rare_f1_v),
              if (is.na(marker_f1_v)) "  --  " else sprintf("%.4f", marker_f1_v),
              time_s)); flush.console()
  lit_rows[[length(lit_rows) + 1L]] <<- data.frame(
    scenario = scenario, method = method, auto_K = auto_K,
    K_true = K_true, K_hat = K_hat, ARI = round(ari_v, 4),
    rare_F1 = if (is.na(rare_f1_v)) NA_real_ else round(rare_f1_v, 4),
    marker_F1 = if (is.na(marker_f1_v)) NA_real_ else round(marker_f1_v, 4),
    elapsed_s = round(time_s, 2), stringsAsFactors = FALSE
  )
}

# ==============================================================================
# SCENARIO A: Balanced 20,000 x 20,000 Sparse scRNA-seq Atlas (K* = 8, 30% drop)
# ==============================================================================
cat("\n--- SCENARIO A: Balanced 20,000 x 20,000 scRNA-seq (K*=8, s=800, 30% dropout) ---\n"); flush.console()
scA <- sim_sparse_scrna(n = 20000L, p = 20000L, K = 8L, n_markers = 800L,
                        family = "zinb", mean_bg = 0.06, marker_fold = 15,
                        theta = 2.5, dropout = 0.30, seed = 2026L)
cat(sprintf("Matrix: 20k x 20k, nnz = %d (%.2f%% zeros, %.1f MB sparse)\n",
            Matrix::nnzero(scA$Y), 100 * scA$sparsity, as.numeric(object.size(scA$Y))/1024^2)); flush.console()

for (spec in list(
  list(lbl = "autoCluster Poisson X-e-means (auto K)", fam = poisson()),
  list(lbl = "autoCluster NB2 X-e-means (auto K)", fam = cluster_nb()),
  list(lbl = "autoCluster ZINB X-e-means (auto K)", fam = cluster_zinb())
)) {
  t0 <- proc.time()[3L]
  fit <- gcluster(scA$Y, K_max = 12L, family = spec$fam, offset = scA$offset,
                  sparse = TRUE, engine = "emeans", K_search = "xmeans",
                  epochs = 5L, polish = 1L, ncores = nc_max, seed = 1L)
  el <- proc.time()[3L] - t0
  record_row("A: Balanced 20k x 20k (K*=8)", spec$lbl, TRUE, 8L, fit$K,
             ari(fit$cluster, scA$cluster), NA_real_,
             f1_score(fit$selected_features, scA$markers), el)
}

seuA <- run_seurat_v5(scA$Y, res_grid = c(0.2, 0.5, 0.8), run_sct = TRUE)
for (nm in names(seuA)) {
  lbl <- switch(nm,
    seurat_log_0.2 = "Seurat v5 LogNorm + Louvain (res=0.2)",
    seurat_log_0.5 = "Seurat v5 LogNorm + Louvain (res=0.5)",
    seurat_log_0.8 = "Seurat v5 LogNorm + Louvain (res=0.8, def)",
    seurat_sct_0.5 = "Seurat v5 SCTransform + Louvain (res=0.5)",
    seurat_sct_0.8 = "Seurat v5 SCTransform + Louvain (res=0.8)",
    nm)
  cl <- seuA[[nm]]$cluster
  record_row("A: Balanced 20k x 20k (K*=8)", lbl, FALSE, 8L, length(unique(cl)),
             ari(cl, scA$cluster), NA_real_, NA_real_, seuA[[nm]]$time)
}

scpyA <- run_scanpy_style(scA$Y, K_true = 8L, res_grid = c(0.3, 0.8))
for (nm in names(scpyA)) {
  lbl <- switch(nm,
    leiden_0.3 = "Scanpy-style log1p+PCA+Leiden (res=0.3)",
    leiden_0.8 = "Scanpy-style log1p+PCA+Leiden (res=0.8)",
    pca_kmeans = "Sparse PCA(30) + k-means (oracle K=8)",
    nm)
  cl <- scpyA[[nm]]$cluster
  record_row("A: Balanced 20k x 20k (K*=8)", lbl, FALSE, 8L, length(unique(cl)),
             ari(cl, scA$cluster), NA_real_, NA_real_, scpyA[[nm]]$time)
}
rm(scA, seuA, scpyA); gc(FALSE)

# ==============================================================================
# SCENARIO B: Challenging Realistic 20,000 x 20,000 scRNA-seq Stress Test
#   Imbalanced subtypes (22% down to 2% rare = 400 cells!), 45% ZINB dropout,
#   strong overdispersion (theta=1.2), ~15x library-size spread, moderate 6x fold
# ==============================================================================
cat("\n--- SCENARIO B: Challenging 20,000 x 20,000 (45% dropout, theta=1.2, 2% rare type, 6x fold) ---\n"); flush.console()
probs_B <- c(0.22, 0.20, 0.18, 0.14, 0.11, 0.08, 0.05, 0.02)
scB <- sim_realistic_sparse_scrna(n = 20000L, p = 20000L, probs = probs_B,
                                  n_markers = 640L, mean_bg = 0.05, marker_fold = 6.0,
                                  theta = 1.2, dropout = 0.45, depth_sd = 0.65, seed = 2027L)
cat(sprintf("Matrix: 20k x 20k, nnz = %d (%.2f%% zeros, rare cluster #8 = %d cells)\n",
            Matrix::nnzero(scB$Y), 100 * scB$sparsity, sum(scB$cluster == 8L))); flush.console()

fit_zinb_B <- NULL
for (spec in list(
  list(lbl = "autoCluster Poisson X-e-means (auto K)", fam = poisson()),
  list(lbl = "autoCluster NB2 X-e-means (auto K)", fam = cluster_nb()),
  list(lbl = "autoCluster ZINB X-e-means (auto K)", fam = cluster_zinb())
)) {
  t0 <- proc.time()[3L]
  fit <- gcluster(scB$Y, K_max = 12L, family = spec$fam, offset = scB$offset,
                  sparse = TRUE, engine = "emeans", K_search = "xmeans",
                  epochs = 5L, polish = 1L, ncores = nc_max, seed = 1L)
  el <- proc.time()[3L] - t0
  if (grepl("ZINB", spec$lbl)) fit_zinb_B <- fit
  record_row("B: Challenging 20k x 20k (45% drop, 2% rare)", spec$lbl, TRUE, 8L, fit$K,
             ari(fit$cluster, scB$cluster), rare_f1(fit$cluster, scB$cluster, 8L),
             f1_score(fit$selected_features, scB$markers), el)
}

seuB <- run_seurat_v5(scB$Y, res_grid = c(0.2, 0.5, 0.8), run_sct = TRUE)
for (nm in names(seuB)) {
  lbl <- switch(nm,
    seurat_log_0.2 = "Seurat v5 LogNorm + Louvain (res=0.2)",
    seurat_log_0.5 = "Seurat v5 LogNorm + Louvain (res=0.5)",
    seurat_log_0.8 = "Seurat v5 LogNorm + Louvain (res=0.8, def)",
    seurat_sct_0.5 = "Seurat v5 SCTransform + Louvain (res=0.5)",
    seurat_sct_0.8 = "Seurat v5 SCTransform + Louvain (res=0.8)",
    nm)
  cl <- seuB[[nm]]$cluster
  record_row("B: Challenging 20k x 20k (45% drop, 2% rare)", lbl, FALSE, 8L, length(unique(cl)),
             ari(cl, scB$cluster), rare_f1(cl, scB$cluster, 8L), NA_real_, seuB[[nm]]$time)
}

scpyB <- run_scanpy_style(scB$Y, K_true = 8L, res_grid = c(0.3, 0.8))
for (nm in names(scpyB)) {
  lbl <- switch(nm,
    leiden_0.3 = "Scanpy-style log1p+PCA+Leiden (res=0.3)",
    leiden_0.8 = "Scanpy-style log1p+PCA+Leiden (res=0.8)",
    pca_kmeans = "Sparse PCA(30) + k-means (oracle K=8)",
    nm)
  cl <- scpyB[[nm]]$cluster
  record_row("B: Challenging 20k x 20k (45% drop, 2% rare)", lbl, FALSE, 8L, length(unique(cl)),
             ari(cl, scB$cluster), rare_f1(cl, scB$cluster, 8L), NA_real_, scpyB[[nm]]$time)
}
# Save stratified 4,000-cell UMAP embedding of Scenario B for side-by-side visual comparison!
tryCatch({
  set.seed(42L)
  idx_u <- sort(unlist(lapply(1:8, function(k) {
    ik <- which(scB$cluster == k)
    take <- max(80L, min(length(ik), round(4000L * length(ik) / length(scB$cluster))))
    sample(ik, take)
  }), use.names = FALSE))
  use_g <- if (!is.null(fit_zinb_B) && sum(fit_zinb_B$active_features) >= 20L) {
    which(fit_zinb_B$active_features)
  } else seq_len(640L)
  Ys_u <- scB$Y[idx_u, use_g, drop = FALSE]
  lib_u <- pmax(1.0, Matrix::rowSums(scB$Y[idx_u, , drop = FALSE]))
  Ys_u@x <- log1p(Ys_u@x * (1e4 / lib_u[Ys_u@i + 1L]))
  sv_u <- irlba::irlba(Ys_u, nv = min(25L, ncol(Ys_u) - 1L), center = Matrix::colMeans(Ys_u))
  xy_u <- uwot::umap(sv_u$u %*% diag(sv_u$d, nrow = length(sv_u$d)), n_neighbors = 20L, verbose = FALSE)
  umap_df <- data.frame(
    UMAP1 = xy_u[, 1L], UMAP2 = xy_u[, 2L],
    Truth = scB$cluster[idx_u],
    autoCluster_ZINB = fit_zinb_B$cluster[idx_u],
    Seurat_Louvain_08 = seuB[["seurat_log_0.8"]]$cluster[idx_u],
    Seurat_SCT_08 = if (!is.null(seuB[["seurat_sct_0.8"]])) seuB[["seurat_sct_0.8"]]$cluster[idx_u] else NA_integer_,
    Scanpy_Leiden_08 = scpyB[["leiden_0.8"]]$cluster[idx_u]
  )
  write.csv(umap_df, file.path(out_dir, "scrna_20k_umap_B.csv"), row.names = FALSE)
  cat("Saved 4,000-cell Scenario B UMAP coordinates (scrna_20k_umap_B.csv)\n"); flush.console()
}, error = function(e) cat("UMAP save warning:", conditionMessage(e), "\n"))
rm(scB, seuB, scpyB, fit_zinb_B); gc(FALSE)

# ==============================================================================
# SCENARIO C: Homogeneous Null Population (10,000 x 20,000, K* = 1, 0 markers)
#   Tests whether methods hallucinate spurious clusters when no subtypes exist!
# ==============================================================================
cat("\n--- SCENARIO C: Pure Homogeneous Null (10,000 x 20,000, K* = 1) ---\n"); flush.console()
scC <- sim_realistic_sparse_scrna(n = 10000L, p = 20000L, probs = 1.0,
                                  n_markers = 0L, mean_bg = 0.05, marker_fold = 1.0,
                                  theta = 2.0, dropout = 0.35, depth_sd = 0.5, seed = 2028L)

for (spec in list(
  list(lbl = "autoCluster NB2 X-e-means (auto K)", fam = cluster_nb()),
  list(lbl = "autoCluster ZINB X-e-means (auto K)", fam = cluster_zinb())
)) {
  t0 <- proc.time()[3L]
  fit <- gcluster(scC$Y, K_max = 8L, family = spec$fam, offset = scC$offset,
                  sparse = TRUE, engine = "emeans", K_search = "xmeans",
                  epochs = 5L, polish = 1L, ncores = nc_max, seed = 1L)
  el <- proc.time()[3L] - t0
  record_row("C: Pure Null 10k x 20k (K*=1)", spec$lbl, TRUE, 1L, fit$K,
             as.numeric(fit$K == 1L), NA_real_, NA_real_, el)
}

seuC <- run_seurat_v5(scC$Y, res_grid = c(0.2, 0.8), run_sct = FALSE)
for (nm in names(seuC)) {
  lbl <- switch(nm,
    seurat_log_0.2 = "Seurat v5 LogNorm + Louvain (res=0.2)",
    seurat_log_0.8 = "Seurat v5 LogNorm + Louvain (res=0.8, def)",
    nm)
  cl <- seuC[[nm]]$cluster
  record_row("C: Pure Null 10k x 20k (K*=1)", lbl, FALSE, 1L, length(unique(cl)),
             as.numeric(length(unique(cl)) == 1L), NA_real_, NA_real_, seuC[[nm]]$time)
}

scpyC <- run_scanpy_style(scC$Y, K_true = 1L, res_grid = c(0.3, 0.8))
for (nm in names(scpyC)) {
  lbl <- switch(nm,
    leiden_0.3 = "Scanpy-style log1p+PCA+Leiden (res=0.3)",
    leiden_0.8 = "Scanpy-style log1p+PCA+Leiden (res=0.8)",
    nm)
  cl <- scpyC[[nm]]$cluster
  record_row("C: Pure Null 10k x 20k (K*=1)", lbl, FALSE, 1L, length(unique(cl)),
             as.numeric(length(unique(cl)) == 1L), NA_real_, NA_real_, scpyC[[nm]]$time)
}

lit_df <- do.call(rbind, lit_rows)
write.csv(lit_df, file.path(out_dir, "scrna_20k_vs_literature.csv"), row.names = FALSE)
cat("\n=== SUMMARY TABLE ===\n")
print(lit_df, row.names = FALSE)
cat("Saved scrna_20k_vs_literature.csv cleanly!\n")
