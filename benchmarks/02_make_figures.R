# Generate 3 publication-grade figures (PDF + PNG) for autoCluster
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

res_dir <- "c:/Users/bherr/Documents/Github/autoCluster/benchmarks/results"
pdf_dir <- "c:/Users/bherr/Documents/Github/autoCluster/autoCluster-paper/source/figures"
man_dir <- "c:/Users/bherr/Documents/Github/autoCluster/autoCluster/man/figures"
vig_dir <- "c:/Users/bherr/Documents/Github/autoCluster/autoCluster/vignettes/figures"
for (d in c(pdf_dir, man_dir, vig_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

col_teal  <- "#00798c"
col_coral <- "#d1495b"
col_ink   <- "#1b2a4a"
col_amber <- "#e88d14"
col_green <- "#15803d"
col_slate <- "#64748b"

theme_pub <- function(base_size = 10) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", colour = col_ink, size = base_size + 0.5),
      plot.subtitle = element_text(colour = "#475569", size = base_size - 1.2),
      axis.title = element_text(colour = col_ink, face = "bold", size = base_size - 0.5),
      axis.text = element_text(colour = "#1e293b", size = base_size - 1),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#e2e8f0", linewidth = 0.35),
      legend.title = element_text(face = "bold", size = base_size - 1),
      legend.text = element_text(size = base_size - 1.2),
      plot.margin = margin(6, 10, 6, 8)
    )
}

save_both <- function(p, stem, w, h) {
  ggsave(file.path(pdf_dir, paste0(stem, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  for (d in c(man_dir, vig_dir)) {
    ggsave(file.path(d, paste0(stem, ".png")), p, width = w, height = h, dpi = 240, bg = "white")
  }
  cat("Saved", stem, "\n")
}

# Figure 1: scRNA-seq ZINB + Microbiome Dirichlet-Multinomial
sc <- read.csv(file.path(res_dir, "scrna_zinb.csv"), stringsAsFactors = FALSE)
dm <- read.csv(file.path(res_dir, "microbiome_dm.csv"), stringsAsFactors = FALSE)

sc$label <- factor(sc$method, levels = rev(sc$method))
sc$grp <- ifelse(grepl("ZINB", sc$method), "ZINB (Exact K=4)", ifelse(grepl("k-means", sc$method), "Baseline", "Other Count"))
sc$ann <- sprintf("ARI=%.3f | K=%d%s", sc$ARI, sc$K_hat, ifelse(is.na(sc$marker_F1), "", sprintf(" | F1=%.2f", sc$marker_F1)))

p1a <- ggplot(sc, aes(x = label, y = ARI, fill = grp)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = ann), hjust = -0.04, size = 2.7, fontface = "bold", colour = col_ink) +
  scale_y_continuous(breaks = c(0, 0.5, 1.0)) +
  coord_flip(ylim = c(0, 1.68)) +
  scale_fill_manual(values = c("ZINB (Exact K=4)" = col_green, "Other Count" = col_teal, "Baseline" = col_coral)) +
  labs(title = "A. scRNA-seq with 40% Dropout & Offsets",
       subtitle = "600 cells x 300 genes (K* = 4, s = 60 markers)",
       x = NULL, y = "Adjusted Rand Index (ARI)") +
  theme_pub(9.5) + theme(panel.grid.major.y = element_blank())

dm$label <- factor(dm$method, levels = rev(dm$method))
dm$grp <- ifelse(grepl("Dirichlet", dm$method), "DM (Exact K=4)", ifelse(grepl("CLR", dm$method), "Oracle K Baseline", "Poisson"))
dm$ann <- sprintf("ARI=%.3f | K=%d | %.2fs", dm$ARI, dm$K_hat, dm$seconds)

p1b <- ggplot(dm, aes(x = label, y = ARI, fill = grp)) +
  geom_col(width = 0.55, show.legend = FALSE) +
  geom_text(aes(label = ann), hjust = -0.04, size = 2.7, fontface = "bold", colour = col_ink) +
  scale_y_continuous(breaks = c(0, 0.5, 1.0)) +
  coord_flip(ylim = c(0, 1.65)) +
  scale_fill_manual(values = c("DM (Exact K=4)" = col_teal, "Poisson" = col_coral, "Oracle K Baseline" = col_slate)) +
  labs(title = "B. Microbiome Compositional Clustering",
       subtitle = "300 samples x 80 taxa (K* = 4, pseudocount-free DM)",
       x = NULL, y = "Adjusted Rand Index (ARI)") +
  theme_pub(9.5) + theme(panel.grid.major.y = element_blank())

save_both(p1a + p1b, "fig1_scrna_and_dm", 11.4, 3.85)

# Figure 2: Mixed-Type Clinical (15% NA, Tobit LOD) + Heavy Outlier Student-t Robustness
med <- read.csv(file.path(res_dir, "medical_and_robust.csv"), stringsAsFactors = FALSE)
med$label <- factor(med$method, levels = rev(unique(med$method)))
med$hl <- ifelse(grepl("Mixed-Type|Student-t", med$method), "autoCluster (Exact K=3)", "Baseline / Non-Robust")
med$ann <- sprintf("ARI=%.3f | K=%d", med$ARI, med$K_hat)

fig2 <- ggplot(med, aes(x = label, y = ARI, fill = hl)) +
  geom_col(width = 0.58) +
  geom_text(aes(label = ann), hjust = -0.05, size = 2.9, fontface = "bold", colour = col_ink) +
  facet_wrap(~ scenario, scales = "free_y", ncol = 1) +
  scale_y_continuous(breaks = c(0, 0.5, 1.0)) +
  coord_flip(ylim = c(0, 1.42)) +
  scale_fill_manual(values = c("autoCluster (Exact K=3)" = col_teal, "Baseline / Non-Robust" = col_coral)) +
  labs(title = "Mixed-Type Clinical Phenotyping (15% NA, Tobit LOD) & Heavy-Outlier Robustness",
       subtitle = "autoCluster recovers exact K = 3 and ARI > 0.985 while Gaussian GMM & k-means collapse under 8% spikes",
       x = NULL, y = "Adjusted Rand Index (ARI)", fill = NULL) +
  theme_pub(10) +
  theme(strip.text = element_text(face = "bold", colour = col_ink),
        legend.position = "bottom", legend.margin = margin(-4, 0, 0, 0),
        panel.grid.major.y = element_blank())

save_both(fig2, "fig2_medical_and_outliers", 10.2, 4.5)

# Figure 3: 100-Replicate Universal K-Test & Post-Clustering Double-Dipping Calibration
cal <- read.csv(file.path(res_dir, "calibration_double_dipping.csv"), stringsAsFactors = FALSE)
cal$pct <- cal$empirical * 100
cal$grp <- ifelse(grepl("Naive", cal$check), "Double-Dipped Failure (100% FWER!)",
           ifelse(cal$target == 0.05, "autoCluster Null FWER (<= 5%)", "autoCluster Alt Power / F1"))
cal$label <- factor(cal$check, levels = rev(cal$check))
cal$ann <- sprintf("%.1f%%  (n=%d)", cal$pct, cal$replicates)

fig3 <- ggplot(cal, aes(x = label, y = pct, fill = grp)) +
  geom_hline(yintercept = 5, linetype = "dashed", colour = col_ink, linewidth = 0.65) +
  geom_col(width = 0.6) +
  geom_text(aes(y = ifelse(pct < 1, 6.8, pct + 1.5), label = ann), hjust = 0,
            size = 2.85, fontface = "bold", colour = col_ink) +
  annotate("text", x = 6.45, y = 6.2, label = "Nominal 5% FWER", hjust = 0,
           size = 2.8, fontface = "bold", colour = col_ink) +
  scale_x_discrete(expand = expansion(add = c(0.5, 0.85))) +
  coord_flip(ylim = c(0, 124)) +
  scale_fill_manual(values = c("Double-Dipped Failure (100% FWER!)" = col_coral,
                               "autoCluster Null FWER (<= 5%)" = col_teal,
                               "autoCluster Alt Power / F1" = col_green)) +
  labs(title = "Eliminating Post-Clustering Double-Dipping (100-Replicate Calibration & Power)",
       subtitle = "Naive DE fails 100% under K* = 1; universal K-test, thinning & fission hold 0% FWER with 100% power",
       x = NULL, y = "Empirical Rate / Score (%)", fill = NULL) +
  theme_pub(9.8) +
  theme(legend.position = "bottom", legend.margin = margin(-4, 0, 0, 0),
        panel.grid.major.y = element_blank())

save_both(fig3, "fig3_calibration_double_dipping", 10.6, 4.35)
cat("ALL autoCluster FIGURES GENERATED CLEANLY!\n")
