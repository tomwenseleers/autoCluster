# Comprehensive High-Impact Benchmarks for autoCluster:
#  1. scRNA-seq ZINB vs NB2 vs Poisson vs log1p-PCA k-means (dropout + offsets + sparse markers)
#  2. Microbiome Overdispersed Dirichlet-Multinomial (DM) vs Poisson vs CLR k-means
#  3. Mixed-Type Medical Cohort (Tobit LOD + Ordinal + Binary + Poisson + Gaussian + 15% NA)
#     & Outlier-Robust Student-t vs Gaussian GMM vs k-means
#  4. High-Dim Sparse Clustering (p=1,500, s=30), Real Ecology (vegan::mite LBM Co-clustering),
#     Real Evolution (ape::carnivora), GC/MS Channel Aggregation (glmCluster/glmAggregate for logconNMF),
#     and 100-Rep Universal K-Test & Post-Clustering Double-Dipping Calibration!

suppressPackageStartupMessages({
  library(autoCluster)
  library(Matrix)
})

res_dir <- "c:/Users/bherr/Documents/Github/autoCluster/benchmarks/results"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

ari <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  s_ij <- sum(choose(tab, 2))
  s_i <- sum(choose(rowSums(tab), 2))
  s_j <- sum(choose(colSums(tab), 2))
  exp_i <- s_i * s_j / choose(n, 2)
  (s_ij - exp_i) / max(1e-12, 0.5 * (s_i + s_j) - exp_i)
}

f1_fn <- function(sel, truth) {
  tp <- length(intersect(sel, truth))
  fp <- length(setdiff(sel, truth))
  fn <- length(setdiff(truth, sel))
  if (tp == 0L) return(c(TP = 0, FP = fp, FN = fn, F1 = 0))
  2 * tp / (2 * tp + fp + fn)
}

cat("=================================================================\n")
cat("BENCHMARK 1: scRNA-seq ZINB CLUSTERING (600 cells x 300 genes, 40% dropout)\n")
cat("=================================================================\n")
sc <- sim_cluster(n = 600L, p = 300L, K = 4L, s = 60L, family = "zinb",
                  sep = 1.9, theta = 2.0, dropout = 0.40, seed = 101L)
scrna_rows <- list()

run_sc <- function(label, fam_obj, sparse_flag, ic_use = "icl") {
  t0 <- proc.time()[3L]
  fit <- gcluster(sc$Y, K_max = 6L, family = fam_obj, offset = sc$offset,
                  sparse = sparse_flag, ic = ic_use, nstart = 3L, ncores = 8L, seed = 11L)
  el <- proc.time()[3L] - t0
  a <- ari(fit$cluster, sc$cluster)
  f1 <- if (sparse_flag) f1_fn(fit$selected_features, sc$active_features) else NA_real_
  cat(sprintf("%-34s | %.2fs | K=%d | ARI=%.3f | Marker F1=%s\n",
              label, el, fit$K, a, if (is.na(f1)) "NA" else sprintf("%.3f", f1)))
  data.frame(method = label, seconds = round(el, 3), K_hat = fit$K, K_true = 4L,
             ARI = round(a, 4), marker_F1 = round(f1, 4), stringsAsFactors = FALSE)
}

scrna_rows[[1]] <- run_sc("autoCluster ZINB (sparse=TRUE)", cluster_zinb(), TRUE)
scrna_rows[[2]] <- run_sc("autoCluster NB2 (sparse=TRUE)", cluster_nb(), TRUE)
scrna_rows[[3]] <- run_sc("autoCluster Poisson (sparse=TRUE)", poisson(), TRUE)
# Standard log1p(CPM) PCA + k-means (K fixed at 4, oracle K!)
t0 <- proc.time()[3L]
Y_cpm <- log1p(1e4 * sweep(sc$Y, 1L, pmax(1, rowSums(sc$Y)), "/"))
pc_sc <- prcomp(Y_cpm, center = TRUE, scale. = TRUE)$x[, 1:10]
km_sc <- kmeans(pc_sc, centers = 4L, nstart = 10L)
el_km <- proc.time()[3L] - t0
a_km <- ari(km_sc$cluster, sc$cluster)
cat(sprintf("%-34s | %.2fs | K=%d | ARI=%.3f | Marker F1=NA\n", "log1p-CPM PCA + k-means (oracle K)", el_km, 4L, a_km))
scrna_rows[[4]] <- data.frame(method = "log1p-CPM PCA + k-means (oracle K)", seconds = round(el_km, 3),
                              K_hat = 4L, K_true = 4L, ARI = round(a_km, 4), marker_F1 = NA_real_, stringsAsFactors = FALSE)
write.csv(do.call(rbind, scrna_rows), file.path(res_dir, "scrna_zinb.csv"), row.names = FALSE)

cat("\n=================================================================\n")
cat("BENCHMARK 2: MICROBIOME DIRICHLET-MULTINOMIAL (300 samples x 80 taxa, K=4)\n")
cat("=================================================================\n")
dm <- sim_cluster(n = 300L, p = 80L, K = 4L, s = 80L, family = "dm", sep = 1.9, seed = 202L)
dm_rows <- list()

t0 <- proc.time()[3L]
f_dm <- gcluster(dm$Y, K_max = 6L, family = cluster_dm(), ic = "icl", nstart = 4L, ncores = 8L, seed = 22L)
el_dm <- proc.time()[3L] - t0
dm_rows[[1]] <- data.frame(method = "autoCluster Dirichlet-Multinomial", seconds = round(el_dm, 3),
                           K_hat = f_dm$K, K_true = 4L, ARI = round(ari(f_dm$cluster, dm$cluster), 4),
                           stringsAsFactors = FALSE)

t0 <- proc.time()[3L]
f_dp <- gcluster(dm$Y, K_max = 6L, family = poisson(), offset = log(pmax(1, rowSums(dm$Y))),
                 ic = "icl", nstart = 3L, ncores = 8L, seed = 22L)
el_dp <- proc.time()[3L] - t0
dm_rows[[2]] <- data.frame(method = "autoCluster Poisson + log(depth)", seconds = round(el_dp, 3),
                           K_hat = f_dp$K, K_true = 4L, ARI = round(ari(f_dp$cluster, dm$cluster), 4),
                           stringsAsFactors = FALSE)

# CLR + k-means (oracle K=4, pseudocount 0.5)
t0 <- proc.time()[3L]
L_clr <- log(dm$Y + 0.5)
L_clr <- sweep(L_clr, 1L, rowMeans(L_clr), "-")
km_clr <- kmeans(L_clr, centers = 4L, nstart = 15L)
el_clr <- proc.time()[3L] - t0
dm_rows[[3]] <- data.frame(method = "CLR + k-means (pseudocount, oracle K)", seconds = round(el_clr, 3),
                           K_hat = 4L, K_true = 4L, ARI = round(ari(km_clr$cluster, dm$cluster), 4),
                           stringsAsFactors = FALSE)
dm_df <- do.call(rbind, dm_rows)
print(dm_df)
write.csv(dm_df, file.path(res_dir, "microbiome_dm.csv"), row.names = FALSE)

cat("\n=================================================================\n")
cat("BENCHMARK 3: MIXED-TYPE MEDICAL COHORT (15% NA, Tobit/Ord/Bin/Pois) & OUTLIERS\n")
cat("=================================================================\n")
mx <- sim_mixed_cluster(n = 420L, K = 3L, na_frac = 0.15, seed = 303L)
med_rows <- list()
t0 <- proc.time()[3L]
f_mx <- gcluster(mx$data, K_max = 6L, family = mx$families, ic = "icl", nstart = 4L, ncores = 8L, seed = 33L)
el_mx <- proc.time()[3L] - t0
med_rows[[1]] <- data.frame(scenario = "Mixed-Type Medical (15% NA, Tobit)",
                            method = "autoCluster Mixed-Type (exact)", seconds = round(el_mx, 3),
                            K_hat = f_mx$K, K_true = 3L, ARI = round(ari(f_mx$cluster, mx$cluster), 4),
                            stringsAsFactors = FALSE)

# Baseline: mean-imputed numeric + k-means (oracle K=3)
t0 <- proc.time()[3L]
Z_imp <- sapply(mx$data, as.numeric)
for (j in seq_len(ncol(Z_imp))) {
  na_j <- is.na(Z_imp[, j]); Z_imp[na_j, j] <- mean(Z_imp[!na_j, j])
}
km_mx <- kmeans(scale(Z_imp), centers = 3L, nstart = 15L)
el_kmx <- proc.time()[3L] - t0
med_rows[[2]] <- data.frame(scenario = "Mixed-Type Medical (15% NA, Tobit)",
                            method = "Mean-Imputed Scaled k-means (oracle K)", seconds = round(el_kmx, 3),
                            K_hat = 3L, K_true = 3L, ARI = round(ari(km_mx$cluster, mx$cluster), 4),
                            stringsAsFactors = FALSE)

# Outlier robustness: 8% heavy outliers
st <- sim_cluster(n = 360L, p = 15L, K = 3L, family = "student_t", sep = 1.8, outlier_frac = 0.08, seed = 304L)
t0 <- proc.time()[3L]
f_st <- gcluster(st$Y, K_max = 6L, family = cluster_student_t(df = 4), ic = "icl", nstart = 4L, ncores = 8L)
el_st <- proc.time()[3L] - t0
med_rows[[3]] <- data.frame(scenario = "Heavy Outliers (8% extreme spikes)",
                            method = "autoCluster Student-t (df=4)", seconds = round(el_st, 3),
                            K_hat = f_st$K, K_true = 3L, ARI = round(ari(f_st$cluster, st$cluster), 4),
                            stringsAsFactors = FALSE)

t0 <- proc.time()[3L]
f_sg <- gcluster(st$Y, K_max = 6L, family = gaussian(), ic = "icl", nstart = 4L, ncores = 8L)
el_sg <- proc.time()[3L] - t0
med_rows[[4]] <- data.frame(scenario = "Heavy Outliers (8% extreme spikes)",
                            method = "autoCluster Gaussian GMM", seconds = round(el_sg, 3),
                            K_hat = f_sg$K, K_true = 3L, ARI = round(ari(f_sg$cluster, st$cluster), 4),
                            stringsAsFactors = FALSE)

t0 <- proc.time()[3L]
km_st <- kmeans(st$Y, centers = 3L, nstart = 15L)
el_kst <- proc.time()[3L] - t0
med_rows[[5]] <- data.frame(scenario = "Heavy Outliers (8% extreme spikes)",
                            method = "Classical k-means (oracle K)", seconds = round(el_kst, 3),
                            K_hat = 3L, K_true = 3L, ARI = round(ari(km_st$cluster, st$cluster), 4),
                            stringsAsFactors = FALSE)

med_df <- do.call(rbind, med_rows)
print(med_df)
write.csv(med_df, file.path(res_dir, "medical_and_robust.csv"), row.names = FALSE)

cat("\n=================================================================\n")
cat("BENCHMARK 4: HIGH-DIM SPARSE, ECOLOGY CO-CLUSTERING, EVOLUTION & GC/MS CHANNELS\n")
cat("=================================================================\n")
eco_rows <- list()

# 4A: High-dim sparse clustering (n=300, p=1,500, s=30 informative genes, K=3)
hd <- sim_cluster(n = 300L, p = 1500L, K = 3L, s = 30L, family = "gaussian", sep = 1.9, seed = 401L)
t0 <- proc.time()[3L]
f_hd_sp <- gcluster(hd$Y, K_max = 5L, family = gaussian(), sparse = TRUE, ic = "icl", nstart = 3L, ncores = 8L)
el_hsp <- proc.time()[3L] - t0
f1_hd <- f1_fn(f_hd_sp$selected_features, hd$active_features)
eco_rows[[1]] <- data.frame(
  task = "High-Dim Sparse (300 x 1,500, s=30)", method = "autoCluster Sparse L0 (ICL)",
  seconds = round(el_hsp, 3), result = sprintf("K=%d, ARI=%.3f, Feature F1=%.3f (k=%d)",
                                               f_hd_sp$K, ari(f_hd_sp$cluster, hd$cluster), f1_hd, sum(f_hd_sp$active_features)),
  stringsAsFactors = FALSE
)
t0 <- proc.time()[3L]
km_hd <- kmeans(hd$Y, centers = 3L, nstart = 10L)
el_hkm <- proc.time()[3L] - t0
eco_rows[[2]] <- data.frame(
  task = "High-Dim Sparse (300 x 1,500, s=30)", method = "Classical k-means (oracle K)",
  seconds = round(el_hkm, 3), result = sprintf("K=3, ARI=%.3f (no feature selection)", ari(km_hd$cluster, hd$cluster)),
  stringsAsFactors = FALSE
)

# 4B: Real Ecology vegan::mite Latent Block Model Co-clustering (70 cores x 35 species, NB2!)
data(mite, mite.env, package = "vegan")
t0 <- proc.time()[3L]
fb_mite <- gbicluster(as.matrix(mite), Kr = 2:4, Kc = 2:4, family = cluster_nb(theta = 2), ncores = 4L, seed = 402L)
el_bm <- proc.time()[3L] - t0
# Compare recovered site blocks with habitat water content (ANOVA R2!)
r2_wat <- summary(lm(mite.env$WatrCont ~ factor(fb_mite$row_cluster)))$r.squared
eco_rows[[3]] <- data.frame(
  task = "Real Ecology vegan::mite (70 x 35 NB2)", method = "autoCluster LBM Co-clustering",
  seconds = round(el_bm, 3), result = sprintf("Kr=%d site blocks x Kc=%d species guilds (Water R2=%.3f)",
                                              fb_mite$Kr, fb_mite$Kc, r2_wat),
  stringsAsFactors = FALSE
)

# 4C: Real Evolution ape::carnivora morphological clustering (log traits with NAs!)
data(carnivora, package = "ape")
X_carn <- log(as.matrix(carnivora[, c("FW", "SW", "FB", "SB", "LS", "GL", "BW", "WA")]))
t0 <- proc.time()[3L]
f_carn <- gcluster(X_carn, K_max = 5L, family = cluster_student_t(df = 4), ic = "icl", nstart = 5L, ncores = 4L)
el_cn <- proc.time()[3L] - t0
eco_rows[[4]] <- data.frame(
  task = sprintf("Real Evolution ape::carnivora (112 x 8, %d NAs)", sum(is.na(X_carn))),
  method = "autoCluster Student-t (native NA)", seconds = round(el_cn, 3),
  result = sprintf("K=%d body-plan clusters (SuperFamily ARI=%.3f)", f_carn$K, ari(f_carn$cluster, carnivora$SuperFamily)),
  stringsAsFactors = FALSE
)

# 4D: GC/MS Channel Preclustering & Aggregation (logconNMF workflow: 5,000 scans x 226 m/z -> 32 groups)
set.seed(404L)
t_grid <- seq_len(5000L)
n_pk <- 40L
pk_pos <- sort(sample(50:4950, n_pk))
shapes <- sapply(pk_pos, function(p0) dnorm(t_grid, p0, 4.0))
ch_grp <- sample.int(32L, 226L, replace = TRUE)
# Each channel group shares a sparse set of 3 peaks
grp_mix <- matrix(0, n_pk, 32L)
for (g in 1:32) grp_mix[sample.int(n_pk, 3L), g] <- runif(3L, 200, 1500)
Y_gcms <- matrix(rpois(5000L * 226L, as.numeric((shapes %*% grp_mix[, ch_grp]) * rep(runif(226L, 0.5, 2.0), each = 5000L))), 5000L, 226L)
colnames(Y_gcms) <- paste0("mz", 1:226)
t0 <- proc.time()[3L]
cl_gc <- glmCluster(Y_gcms, family = poisson("identity"), method = "poissondist",
                    rowbins = 5L, k = 32L, linkage = "ward", nthreads = 8L)
el_gc <- proc.time()[3L] - t0
eco_rows[[5]] <- data.frame(
  task = "GC/MS Preclustering (5,000 x 226 -> 32)", method = "autoCluster glmCluster/glmAggregate",
  seconds = round(el_gc, 3), result = sprintf("Exact channel ARI=%.3f, count conservation=%s",
                                              ari(cl_gc$clusterids, ch_grp), sum(cl_gc$Y_agg) == sum(Y_gcms)),
  stringsAsFactors = FALSE
)
eco_df <- do.call(rbind, eco_rows)
print(eco_df)
write.csv(eco_df, file.path(res_dir, "sparse_eco_gcms.csv"), row.names = FALSE)

cat("\n=================================================================\n")
cat("BENCHMARK 5: 100-REP UNIVERSAL K-TEST & POST-CLUSTERING DOUBLE-DIPPING CALIBRATION\n")
cat("=================================================================\n")
set.seed(505L)
R_cal <- 100L
ktest_null_fp <- ktest_alt_tp <- 0L
naive_dd_fwer <- thin_null_fwer <- fiss_null_fwer <- 0L
thin_alt_f1 <- numeric(30L)

for (r in seq_len(R_cal)) {
  # 1. Pure-null K*=1 Poisson (n=200, p=20): cluster forced to K=2!
  Y_null_p <- matrix(rpois(200L * 20L, lambda = 4.0), 200L, 20L,
                     dimnames = list(paste0("c", 1:200), paste0("g", 1:20)))
  # Naive double-dipped t-test after k-means(K=2) (Bonferroni 5%)
  km_n <- kmeans(Y_null_p, centers = 2L, nstart = 5L)$cluster
  p_naive <- vapply(seq_len(20L), function(j) t.test(Y_null_p[km_n == 1, j], Y_null_p[km_n == 2, j])$p.value, 0.0)
  if (any(p.adjust(p_naive, "bonferroni") <= 0.05)) naive_dd_fwer <- naive_dd_fwer + 1L

  # Split-sample Universal K-test on null (train 100, val 100, forced K=2 vs K0=1)
  f_n2 <- gcluster(Y_null_p[1:100, ], K = 2L, family = poisson(), nstart = 2L, ncores = 4L, seed = r)
  kt_n <- validate_K(f_n2, Y_null_p[101:200, ], K0 = 1L, nstart = 1L, ncores = 4L)
  if (kt_n$rejected) ktest_null_fp <- ktest_null_fp + 1L

  # Single-matrix Poisson Count Thinning FWER on null (forced K=2)
  ct_n <- confirm_thinning_clusters(Y_null_p, train_frac = 0.5, K = 2L, control = "FWER",
                                    alpha = 0.05, seed = 2000L + r, nstart = 2L, ncores = 4L)
  if (length(ct_n$confirmed_features) > 0L) thin_null_fwer <- thin_null_fwer + 1L

  # Single-matrix Gaussian Data Fission FWER on pure null (forced K=2)
  Y_null_g <- matrix(rnorm(160L * 15L), 160L, 15L, dimnames = list(paste0("o", 1:160), paste0("x", 1:15)))
  cf_n <- cluster_fission(Y_null_g, dispersion = 1.0, gamma = 1.0, K = 2L, control = "FWER",
                          alpha = 0.05, seed = 3000L + r, nstart = 2L, ncores = 4L)
  if (length(cf_n$confirmed_features) > 0L) fiss_null_fwer <- fiss_null_fwer + 1L

  # Power check (30 reps) on genuine K*=3 Poisson with 8 true markers out of 20 genes
  if (r <= 30L) {
    sa <- sim_cluster(n = 240L, p = 20L, K = 3L, s = 8L, family = "poisson", sep = 1.9, seed = 4000L + r)
    f_a <- gcluster(sa$Y[1:120, ], K = 3L, family = poisson(), offset = sa$offset[1:120], nstart = 2L, ncores = 4L)
    if (validate_K(f_a, sa$Y[121:240, ], K0 = 1L, offset_val = sa$offset[121:240], nstart = 1L, ncores = 4L)$rejected) {
      ktest_alt_tp <- ktest_alt_tp + 1L
    }
    ct_a <- confirm_thinning_clusters(sa$Y, train_frac = 0.5, offset = sa$offset, K = 3L,
                                      sparse = TRUE, control = "FWER", alpha = 0.05, seed = 5000L + r,
                                      nstart = 2L, ncores = 4L)
    thin_alt_f1[r] <- f1_fn(ct_a$confirmed_features, sa$active_features)
  }
}

cal_df <- data.frame(
  check = c(
    "Naive double-dipped DE after k-means (K*=1 null)",
    "Universal validate_K() FWER (K*=1 null, K=2 vs 1)",
    "Poisson count-thinning DE FWER (K*=1 null, forced K=2)",
    "Gaussian data-fission DE FWER (K*=1 null, forced K=2)",
    "Universal validate_K() power (K*=3 alt, K=3 vs 1)",
    "Poisson count-thinning DE mean F1 (K*=3, s=8/20 markers)"
  ),
  target = c(0.05, 0.05, 0.05, 0.05, 1.0, 1.0),
  empirical = round(c(
    naive_dd_fwer / R_cal,
    ktest_null_fp / R_cal,
    thin_null_fwer / R_cal,
    fiss_null_fwer / R_cal,
    ktest_alt_tp / 30,
    mean(thin_alt_f1)
  ), 4),
  replicates = c(R_cal, R_cal, R_cal, R_cal, 30L, 30L),
  stringsAsFactors = FALSE
)
print(cal_df)
write.csv(cal_df, file.path(res_dir, "calibration_double_dipping.csv"), row.names = FALSE)
cat("ALL autoCluster BENCHMARKS COMPLETE!\n")
