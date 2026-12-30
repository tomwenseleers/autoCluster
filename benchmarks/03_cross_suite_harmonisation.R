#!/usr/bin/env Rscript
# ==============================================================================
# Cross-Suite Harmonisation & GLRM Validation Benchmarks
# Evaluates the newly harmonised families (ZIP, ZINB, DM, Student-t, Tobit,
# Ordinal, Mixed-Type GLRM), simplex/archetypal NMF, sparse_tensor COO input,
# native NA support, and Poisson count thinning across autoGMF, autoGTF,
# autoGRRR, and autoSelect.
# ==============================================================================

suppressPackageStartupMessages({
  library(autoGMF)
  library(autoGTF)
  library(autoGRRR)
  library(autoSelect)
  library(Matrix)
})

out_dir <- "c:/Users/bherr/Documents/Github/autoCluster/benchmarks/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

rows <- list()
add_row <- function(pkg, task, metric_name, value, elapsed_s, detail) {
  rows[[length(rows) + 1L]] <<- data.frame(
    package = pkg, task = task, metric = metric_name,
    value = round(as.numeric(value), 4),
    elapsed_s = round(as.numeric(elapsed_s), 3),
    detail = detail, stringsAsFactors = FALSE
  )
}

cat("=== 1. autoGMF Extended GLRM & Harmonised Families ===\n")

# 1a. ZINB scRNA-seq with 40% technical dropout + 10% NA
set.seed(2026)
n <- 100; p <- 60
U <- cbind(rnorm(n), rnorm(n)); V <- cbind(rnorm(p), rnorm(p))
eta_true <- 1.4 + 0.65 * (U %*% t(V))
mu_true <- exp(eta_true)
Y_zinb <- matrix(rnbinom(n * p, mu = mu_true, size = 3), n, p)
Y_zinb[matrix(runif(n * p) < 0.40, n, p)] <- 0
na_m <- matrix(runif(n * p) < 0.10, n, p)
Y_zinb_na <- Y_zinb; Y_zinb_na[na_m] <- NA_real_

t0 <- proc.time()[3L]
fit_zinb <- autoGMF::gmf(Y_zinb_na, family = gmf_zinb(), max_rank = 4L, ncores = 2L)
t_el <- proc.time()[3L] - t0
cor_zinb <- cor(as.numeric(fit_zinb$eta[na_m]), as.numeric(eta_true[na_m]))
add_row("autoGMF", "scRNA-seq ZINB (40% dropout + 10% NA)", "Held-out eta r",
        cor_zinb, t_el, sprintf("k_hat=%d, mean_pi0=%.2f", fit_zinb$k, mean(fit_zinb$pi0)))

# 1b. Overdispersed Dirichlet-Multinomial microbiome (zero pseudocounts)
set.seed(2027)
n <- 90; p <- 30
U <- cbind(rnorm(n), rnorm(n)); V <- cbind(rnorm(p), rnorm(p))
eta_dm <- 0.8 + 0.6 * (U %*% t(V))
A_dm <- exp(eta_dm)
P_true <- sweep(A_dm, 1L, rowSums(A_dm), "/")
Y_dm <- matrix(0, n, p)
for (i in seq_len(n)) {
  g <- rgamma(p, shape = A_dm[i, ], rate = 1)
  Y_dm[i, ] <- as.numeric(rmultinom(1, size = 600, prob = g / sum(g)))
}
t0 <- proc.time()[3L]
fit_dm <- autoGMF::gmf(Y_dm, family = gmf_dm(), max_rank = 4L, ncores = 2L)
t_el <- proc.time()[3L] - t0
cor_dm <- cor(as.numeric(fit_dm$mu), as.numeric(P_true))
add_row("autoGMF", "Microbiome DM (zero pseudocounts)", "Composition r",
        cor_dm, t_el, sprintf("k_hat=%d", fit_dm$k))

# 1c. Outlier-robust Student-t matrix completion (8% gross spikes + 10% NA)
set.seed(2028)
n <- 80; p <- 50
M_clean <- 1.5 * matrix(rnorm(n * 2), n, 2) %*% t(matrix(rnorm(p * 2), p, 2))
Y_out <- M_clean + matrix(rnorm(n * p, 0, 0.5), n, p)
sp_mask <- matrix(runif(n * p) < 0.08, n, p)
Y_out[sp_mask] <- Y_out[sp_mask] + sample(c(-1, 1), sum(sp_mask), TRUE) * 25
na_t <- matrix(runif(n * p) < 0.10, n, p)
Y_out_na <- Y_out; Y_out_na[na_t] <- NA_real_

t0 <- proc.time()[3L]
fit_t <- autoGMF::gmf(Y_out_na, family = gmf_student_t(df = 4), max_rank = 4L, ncores = 2L)
t_el <- proc.time()[3L] - t0
rmse_t <- sqrt(mean((fit_t$eta[na_t] - M_clean[na_t])^2))
fit_g_out <- autoGMF::gmf(Y_out_na, family = gaussian(), max_rank = 4L, ncores = 2L)
rmse_g <- sqrt(mean((fit_g_out$eta[na_t] - M_clean[na_t])^2))
add_row("autoGMF", "Student-t Robust Completion (8% spikes + 10% NA)", "Imputation RMSE",
        rmse_t, t_el, sprintf("k_hat=%d (vs Gaussian RMSE=%.2f)", fit_t$k, rmse_g))

# 1d. Left-censored Tobit metabolomics (LOD censoring)
set.seed(2029)
M_tob <- 1.0 + 1.2 * matrix(rnorm(n * 2), n, 2) %*% t(matrix(rnorm(40 * 2), 40, 2))
Y_tob_lat <- M_tob + matrix(rnorm(n * 40, 0, 0.5), n, 40)
Y_tob <- pmax(Y_tob_lat, 0)
cens_pct <- round(100 * mean(Y_tob <= 0))
t0 <- proc.time()[3L]
fit_tob <- autoGMF::gmf(Y_tob, family = gmf_tobit(lod = 0), max_rank = 4L, ncores = 2L)
t_el <- proc.time()[3L] - t0
cor_tob <- cor(as.numeric(fit_tob$eta), as.numeric(M_tob))
add_row("autoGMF", sprintf("Tobit LOD Metabolomics (%d%% censored)", cens_pct), "Latent eta r",
        cor_tob, t_el, sprintf("k_hat=%d", fit_tob$k))

# 1e. Mixed-Type GLRM Data Table (20 features across 5 modalities + 10% NA)
set.seed(2030)
n <- 100
Z <- cbind(rnorm(n), rnorm(n))
df_mix <- data.frame(
  g1 = 2 + 1.5 * Z[, 1] + rnorm(n, 0, 0.4), g2 = -1 + 1.4 * Z[, 2] + rnorm(n, 0, 0.4),
  g3 = 1 + 1.3 * Z[, 1] - 0.8 * Z[, 2] + rnorm(n, 0, 0.4), g4 = 0.5 * Z[, 1] + 1.4 * Z[, 2] + rnorm(n, 0, 0.4),
  p1 = rpois(n, exp(1.2 + 0.7 * Z[, 1])), p2 = rpois(n, exp(1.0 - 0.7 * Z[, 2])),
  p3 = rpois(n, exp(1.1 + 0.6 * Z[, 1] + 0.5 * Z[, 2])), p4 = rpois(n, exp(1.2 - 0.5 * Z[, 1] + 0.6 * Z[, 2])),
  b1 = rbinom(n, 1, plogis(2.0 * Z[, 1])), b2 = rbinom(n, 1, plogis(-2.0 * Z[, 2])),
  b3 = rbinom(n, 1, plogis(1.5 * Z[, 1] + 1.5 * Z[, 2])), b4 = rbinom(n, 1, plogis(-1.5 * Z[, 1] + 1.5 * Z[, 2])),
  o1 = as.integer(cut(1.8 * Z[, 1] + rnorm(n, 0, 0.5), c(-Inf, -1, 0, 1, Inf))),
  o2 = as.integer(cut(1.8 * Z[, 2] + rnorm(n, 0, 0.5), c(-Inf, -1, 0, 1, Inf))),
  o3 = as.integer(cut(1.3 * Z[, 1] - 1.3 * Z[, 2] + rnorm(n, 0, 0.5), c(-Inf, -1, 0, 1, Inf))),
  o4 = as.integer(cut(1.3 * Z[, 1] + 1.3 * Z[, 2] + rnorm(n, 0, 0.5), c(-Inf, -1, 0, 1, Inf))),
  t1 = pmax(0, 0.8 + 1.4 * Z[, 1] + rnorm(n, 0, 0.4)), t2 = pmax(0, 0.8 + 1.4 * Z[, 2] + rnorm(n, 0, 0.4)),
  t3 = pmax(0, 0.9 + 1.1 * Z[, 1] + 0.9 * Z[, 2] + rnorm(n, 0, 0.4)), t4 = pmax(0, 0.9 - 1.0 * Z[, 1] + 1.1 * Z[, 2] + rnorm(n, 0, 0.4))
)
for (j in c(1, 5, 9, 13, 17)) df_mix[[j]][sample.int(n, 10)] <- NA
fams <- c(rep(list(gaussian()), 4), rep(list(poisson()), 4), rep(list(binomial()), 4),
          rep(list(gmf_ordinal()), 4), rep(list(gmf_tobit(lod = 0)), 4))
t0 <- proc.time()[3L]
fit_mix <- autoGMF::gmf(df_mix, family = fams, max_rank = 4L, ncores = 2L)
t_el <- proc.time()[3L] - t0
cc_mix <- mean(cancor(fit_mix$U, Z)$cor)
add_row("autoGMF", "Mixed-Type GLRM (20 cols, 5 modalities + NA)", "Latent mean canon r",
        cc_mix, t_el, sprintf("k_hat=%d", fit_mix$k))

# 1f. Simplex/Topic NMF & Archetypal Analysis
set.seed(2031)
W_true <- matrix(rgamma(90 * 3, 0.4, 1), 90, 3); W_true <- W_true / rowSums(W_true)
H_true <- matrix(rgamma(3 * 25, 0.5, 1), 3, 25); H_true <- H_true / rowSums(H_true)
Y_top <- matrix(rpois(90 * 25, 250 * (W_true %*% H_true)), 90, 25)
t0 <- proc.time()[3L]
fit_simp <- autoGMF::gmf(Y_top, family = poisson("identity"), nonnegative = TRUE,
                         simplex = TRUE, max_rank = 4L, ncores = 2L)
t_el <- proc.time()[3L] - t0
cor_simp <- cor(as.numeric(fit_simp$mu), as.numeric(250 * (W_true %*% H_true)))
add_row("autoGMF", "Simplex/Topic NMF (Poisson-KL)", "Mean matrix r",
        cor_simp, t_el, sprintf("k_hat=%d, max|rowSum-1|=%.1e", fit_simp$k, max(abs(rowSums(fit_simp$U) - 1))))

# 1g. Poisson Count Thinning Single-Matrix Validation
set.seed(2032)
U_th <- cbind(rnorm(80), rnorm(80)); V_th <- cbind(rnorm(40), rnorm(40))
Y_th <- matrix(rpois(80 * 40, exp(1.5 + 0.55 * (U_th %*% t(V_th)))), 80, 40)
t0 <- proc.time()[3L]
th_res <- autoGMF::confirm_thinning(Y_th, train_frac = 0.5, max_rank = 4L, control = "FWER", ncores = 2L)
t_el <- proc.time()[3L] - t0
add_row("autoGMF", "Poisson Count Thinning Confirmation", "Confirmed terms",
        length(th_res$confirmed_terms), t_el,
        sprintf("fitted_k=%d, min_e=%.1f", th_res$fit$k, min(th_res$validation$e_value)))

cat("=== 2. autoGTF Extended Tensor Families & Sparse Tensor ===\n")

# 2a. 3-way ZINB scRNA-seq Tensor (donors x cell types x genes)
set.seed(2033)
d1 <- 25; d2 <- 15; d3 <- 20
a1 <- rnorm(d1); a2 <- rnorm(d2); a3 <- rnorm(d3)
b1 <- rnorm(d1); b2 <- rnorm(d2); b3 <- rnorm(d3)
eta_3 <- 1.4 + 0.8 * outer(outer(a1, a2), a3) + 0.7 * outer(outer(b1, b2), b3)
T_zinb <- array(rnbinom(d1 * d2 * d3, mu = exp(eta_3), size = 4), c(d1, d2, d3))
T_zinb[runif(length(T_zinb)) < 0.35] <- 0
t0 <- proc.time()[3L]
fit_t_zinb <- autoGTF::gtf(T_zinb, family = gtf_zinb(), max_rank = 4L, ncores = 2L)
t_el <- proc.time()[3L] - t0
add_row("autoGTF", "3-Way ZINB Tensor (35% dropout)", "Latent eta r",
        cor(as.numeric(fit_t_zinb$eta), as.numeric(eta_3)), t_el,
        sprintf("k_hat=%d, pi0=%.2f", fit_t_zinb$k, fit_t_zinb$pi0))

# 2b. 3-way Dirichlet-Multinomial Microbiome Tensor
set.seed(2034)
A_3 <- exp(0.8 + 0.7 * outer(outer(a1, a2), a3))
T_dm <- array(0, c(d1, d2, d3))
P_3 <- array(0, c(d1, d2, d3))
for (i in seq_len(d1)) for (j in seq_len(d2)) {
  al <- A_3[i, j, ]
  P_3[i, j, ] <- al / sum(al)
  g <- rgamma(d3, shape = al, rate = 1)
  T_dm[i, j, ] <- as.numeric(rmultinom(1, 500, g / sum(g)))
}
t0 <- proc.time()[3L]
fit_t_dm <- autoGTF::gtf(T_dm, family = gtf_dm(mode = 3L), max_rank = 3L, ncores = 2L)
t_el <- proc.time()[3L] - t0
add_row("autoGTF", "3-Way DM Microbiome Tensor (mode-3 simplex)", "Composition r",
        cor(as.numeric(fit_t_dm$mu), as.numeric(P_3)), t_el,
        sprintf("k_hat=%d", fit_t_dm$k))

# 2c. Student-t Outlier-Robust Tensor + Sparse COO Tensor
set.seed(2035)
M_3 <- 2.2 * outer(outer(a1, a2), a3)
T_out <- M_3 + array(rnorm(length(M_3), 0, 0.5), dim(M_3))
sp3 <- runif(length(T_out)) < 0.06
T_out[sp3] <- T_out[sp3] + sample(c(-1, 1), sum(sp3), TRUE) * 30
t0 <- proc.time()[3L]
fit_t_rob <- autoGTF::gtf(T_out, family = gtf_student_t(df = 4), max_rank = 3L, ncores = 2L)
t_el <- proc.time()[3L] - t0
add_row("autoGTF", "3-Way Student-t Robust Tensor (6% spikes)", "Signal r",
        cor(as.numeric(fit_t_rob$eta), as.numeric(M_3)), t_el,
        sprintf("k_hat=%d", fit_t_rob$k))

# 2d. Sparse COO Tensor (sparse_tensor)
idx_obs <- which(abs(M_3) > 0.2, arr.ind = TRUE)
st_obj <- autoGTF::sparse_tensor(idx_obs, M_3[idx_obs] + rnorm(nrow(idx_obs), 0, 0.3),
                                 dims = dim(M_3), missing_as_na = TRUE)
t0 <- proc.time()[3L]
fit_st <- autoGTF::gtf(st_obj, family = gaussian(), max_rank = 3L, ncores = 2L)
t_el <- proc.time()[3L] - t0
add_row("autoGTF", "Sparse COO Tensor Input (missing_as_na=TRUE)", "Signal r",
        cor(as.numeric(fit_st$eta), as.numeric(M_3)), t_el,
        sprintf("k_hat=%d, nnz=%d/%d", fit_st$k, nrow(idx_obs), length(M_3)))

cat("=== 3. autoGRRR Extended Constrained Ordination Families ===\n")

# 3a. ZINB Constrained Ordination
set.seed(2036)
n <- 120; q <- 8; p <- 24
X <- matrix(rnorm(n * q), n, q)
U_r <- matrix(rnorm(q * 2), q, 2); V_r <- matrix(rnorm(p * 2), p, 2)
eta_gr <- 1.3 + 0.5 * (X %*% U_r %*% t(V_r))
Y_gr_zinb <- matrix(rnbinom(n * p, mu = exp(eta_gr), size = 4), n, p)
Y_gr_zinb[matrix(runif(n * p) < 0.35, n, p)] <- 0
t0 <- proc.time()[3L]
fit_gr_zinb <- autoGRRR::grrr(Y_gr_zinb, X, family = grda_zinb(), max_rank = 4L, ncores = 2L)
t_el <- proc.time()[3L] - t0
add_row("autoGRRR", "ZINB Constrained Ordination (35% dropout)", "Predictor eta r",
        cor(as.numeric(fit_gr_zinb$eta), as.numeric(eta_gr)), t_el,
        sprintf("k_hat=%d, mean_pi0=%.2f", fit_gr_zinb$k, mean(fit_gr_zinb$pi0)))

# 3b. Dirichlet-Multinomial Constrained Microbiome Ordination
set.seed(2037)
A_gr <- exp(0.9 + 0.5 * (X %*% U_r %*% t(V_r)))
P_gr <- sweep(A_gr, 1L, rowSums(A_gr), "/")
Y_gr_dm <- matrix(0, n, p)
for (i in seq_len(n)) {
  g <- rgamma(p, shape = A_gr[i, ], rate = 1)
  Y_gr_dm[i, ] <- as.numeric(rmultinom(1, 600, g / sum(g)))
}
t0 <- proc.time()[3L]
fit_gr_dm <- autoGRRR::grrr(Y_gr_dm, X, family = grda_dm(), max_rank = 4L, ncores = 2L)
t_el <- proc.time()[3L] - t0
add_row("autoGRRR", "DM Overdispersed Constrained Microbiome", "Composition r",
        cor(as.numeric(fit_gr_dm$mu), as.numeric(P_gr)), t_el,
        sprintf("k_hat=%d", fit_gr_dm$k))

# 3c. Student-t Outlier-Robust RRR
set.seed(2038)
M_gr <- 1.2 * (X %*% U_r %*% t(V_r))
Y_gr_t <- M_gr + matrix(rnorm(n * p, 0, 0.6), n, p)
sp_gr <- matrix(runif(n * p) < 0.07, n, p)
Y_gr_t[sp_gr] <- Y_gr_t[sp_gr] + sample(c(-1, 1), sum(sp_gr), TRUE) * 28
t0 <- proc.time()[3L]
fit_gr_t <- autoGRRR::grrr(Y_gr_t, X, family = grda_student_t(df = 4), max_rank = 4L, ncores = 2L)
t_el <- proc.time()[3L] - t0
add_row("autoGRRR", "Student-t Robust RRR (7% spikes)", "Signal r",
        cor(as.numeric(fit_gr_t$eta), as.numeric(M_gr)), t_el,
        sprintf("k_hat=%d", fit_gr_t$k))

cat("=== 4. autoSelect Extended Families & Native NA Support ===\n")

# 4a. ZINB Best Subset Selection
set.seed(2039)
n <- 240; p <- 25
Xs <- matrix(rnorm(n * p), n, p); colnames(Xs) <- paste0("x", seq_len(p))
b_t <- rep(0, p); b_t[c(2, 7, 15)] <- c(0.85, -0.75, 0.70)
mu_s <- exp(1.3 + as.numeric(Xs %*% b_t))
ys_zinb <- ifelse(rbinom(n, 1, 0.35) == 1, 0, rnbinom(n, mu = mu_s, size = 3))
t0 <- proc.time()[3L]
fs_zinb <- autoSelect::gselect(Xs, ys_zinb, family = autoSelect::zinb(), ic = "support", ncores = 2L)
t_el <- proc.time()[3L] - t0
tp <- length(intersect(fs_zinb$selected, c("x2", "x7", "x15")))
f1 <- 2 * tp / (length(fs_zinb$selected) + 3)
add_row("autoSelect", "ZINB Best Subset Selection (35% dropout)", "Support F1",
        f1, t_el, sprintf("selected=%s, pi0=%.2f", paste(fs_zinb$selected, collapse = ","), fs_zinb$pi0))

# 4b. DM Compositional Multi-Taxon Group Selection
set.seed(2040)
m <- 6; B_dm <- matrix(0, p, m)
B_dm[1, ] <- c(0.9, -0.8, 0.5, -0.5, 0.2, -0.3)
B_dm[5, ] <- c(-0.7, 0.8, -0.4, 0.6, -0.3, 0.2)
A_s <- exp(1.1 + Xs %*% B_dm)
Ys_dm <- matrix(0, n, m)
for (i in seq_len(n)) {
  g <- rgamma(m, shape = A_s[i, ], rate = 1)
  Ys_dm[i, ] <- as.numeric(rmultinom(1, 500, g / sum(g)))
}
t0 <- proc.time()[3L]
fs_dm <- autoSelect::gselect(Xs, Ys_dm, family = autoSelect::dirichlet_multinomial(), ic = "support", ncores = 2L)
t_el <- proc.time()[3L] - t0
tp <- length(intersect(fs_dm$selected, c("x1", "x5")))
f1 <- 2 * tp / (length(fs_dm$selected) + 2)
add_row("autoSelect", "DM Compositional Driver Selection", "Support F1",
        f1, t_el, sprintf("selected=%s", paste(fs_dm$selected, collapse = ",")))

# 4c. Student-t Outlier-Robust & Tobit LOD Selection + Multichannel NA
set.seed(2041)
b_r <- rep(0, p); b_r[c(3, 11)] <- c(1.6, -1.4)
eta_r <- 1.0 + as.numeric(Xs %*% b_r)
y_out <- eta_r + rnorm(n, 0, 0.6)
oi <- sample.int(n, 18); y_out[oi] <- y_out[oi] + sample(c(-1, 1), 18, TRUE) * 24
t0 <- proc.time()[3L]
fs_t <- autoSelect::gselect(Xs, y_out, family = autoSelect::student_t(df = 4), ic = "support", ncores = 2L)
t_el <- proc.time()[3L] - t0
tp <- length(intersect(fs_t$selected, c("x3", "x11")))
f1 <- 2 * tp / (length(fs_t$selected) + 2)
add_row("autoSelect", "Student-t Robust Selection (7.5% spikes)", "Support F1",
        f1, t_el, sprintf("selected=%s", paste(fs_t$selected, collapse = ",")))

y_tob <- pmax(0, eta_r + rnorm(n, 0, 0.6))
t0 <- proc.time()[3L]
fs_tob <- autoSelect::gselect(Xs, y_tob, family = autoSelect::tobit(lod = 0), ic = "support", ncores = 2L)
t_el <- proc.time()[3L] - t0
tp <- length(intersect(fs_tob$selected, c("x3", "x11")))
f1 <- 2 * tp / (length(fs_tob$selected) + 2)
add_row("autoSelect", "Tobit LOD Selection (left-censored at 0)", "Support F1",
        f1, t_el, sprintf("selected=%s, eta r=%.3f", paste(fs_tob$selected, collapse = ","),
                          cor(as.numeric(fs_tob$eta), eta_r)))

B_mc <- matrix(0, p, 4)
B_mc[c(4, 12), ] <- matrix(c(1.3, -1.2, 1.1, -1.4, -1.2, 1.3, 1.2, -1.1), 2, 4)
Y_mc <- 1.0 + Xs %*% B_mc + matrix(rnorm(n * 4, 0, 0.6), n, 4)
Y_mc[sample.int(length(Y_mc), round(0.15 * length(Y_mc)))] <- NA_real_
t0 <- proc.time()[3L]
fs_na <- autoSelect::gselect(Xs, Y_mc, family = gaussian(), grouped = TRUE, ic = "support", ncores = 2L)
t_el <- proc.time()[3L] - t0
tp <- length(intersect(fs_na$selected, c("x4", "x12")))
f1 <- 2 * tp / (length(fs_na$selected) + 2)
add_row("autoSelect", "Multichannel Native NA Support (15% NA)", "Support F1",
        f1, t_el, sprintf("selected=%s", paste(fs_na$selected, collapse = ",")))

res_df <- do.call(rbind, rows)
write.csv(res_df, file.path(out_dir, "cross_suite_harmonisation.csv"), row.names = FALSE)
print(res_df, row.names = FALSE)
cat("\nSaved:", file.path(out_dir, "cross_suite_harmonisation.csv"), "\n")
