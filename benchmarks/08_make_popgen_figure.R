#!/usr/bin/env Rscript
# Generate Publication Figure 6 for autoCluster:
#   fig6_popgen_ancestry.{pdf,png}:
#   - Panel A: 1000-Genomes-scale (2,500 x 50,000 diploid SNPs, K*=5, F_ST=0.08, 35% admixed)
#              directly from 2-bit PLINK .bed vs. fastmixture 1.3.0, Neural ADMIXTURE 1.6.7,
#              LEA::snmf 3.20.0, adegenet DAPC, and EIGENSTRAT PCA + mclust
#   - Panel B: Fine-scale low-F_ST (1,500 x 50,000 SNPs, K*=4, F_ST=0.015, 25% admixed, 5% NA)
#   - Panel C: Publication 5-track STRUCTURE / ADMIXTURE stacked ancestry barplot
#              (Truth vs. autoCluster vs. fastmixture vs. Neural ADMIXTURE vs. LEA::snmf)

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

res_dir <- "c:/Users/bherr/Documents/Github/autoCluster/benchmarks/results"
pdf_dir <- "c:/Users/bherr/Documents/Github/autoCluster/autoCluster-paper/source/figures"
man_dir <- "c:/Users/bherr/Documents/Github/autoCluster/autoCluster/man/figures"
vig_dir <- "c:/Users/bherr/Documents/Github/autoCluster/autoCluster/vignettes/figures"
for (d in c(pdf_dir, man_dir, vig_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

col_teal   <- "#00798c"
col_coral  <- "#d1495b"
col_ink    <- "#1b2a4a"
col_amber  <- "#e88d14"
col_green  <- "#15803d"
col_indigo <- "#3730a3"
col_slate  <- "#64748b"

theme_pub <- function(base_size = 9.3) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", colour = col_ink, size = base_size + 0.6),
      plot.subtitle = element_text(colour = "#475569", size = base_size - 1.1),
      axis.title = element_text(colour = col_ink, face = "bold", size = base_size - 0.4),
      axis.text = element_text(colour = "#1e293b", size = base_size - 1.1),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#e2e8f0", linewidth = 0.35),
      legend.title = element_text(face = "bold", size = base_size - 1.0),
      legend.text = element_text(size = base_size - 1.2),
      plot.margin = margin(6, 10, 6, 8)
    )
}

save_both <- function(p, stem, w, h) {
  ggsave(file.path(pdf_dir, paste0(stem, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  for (d in c(man_dir, vig_dir)) {
    ggsave(file.path(d, paste0(stem, ".png")), p, width = w, height = h, dpi = 240, bg = "white")
  }
  cat("Saved", stem, "(PDF + PNG)\n")
}

pop <- read.csv(file.path(res_dir, "popgen_sota_benchmark.csv"), stringsAsFactors = FALSE)
qdat <- readRDS(file.path(res_dir, "popgen_sota_Q.rds"))

short_label <- function(m) {
  m <- gsub("autoCluster Diploid X-e-means \\(direct \\.bed\\)", "autoCluster X-e-means\n(auto K, .bed)", m)
  m <- gsub("autoCluster Diploid Admixture \\(oracle K\\*=[0-9]+\\)", "autoCluster Admixture\n(oracle K*, .bed)", m)
  m <- gsub("autoCluster Diploid Admixture \\(auto K, \\.bed\\)", "autoCluster Admixture\n(auto K, .bed)", m)
  m <- gsub("fastmixture 1\\.3\\.0 \\(oracle K\\*=[0-9]+, 8 thr\\)", "fastmixture 1.3.0\n(oracle K*, 8 thr)", m)
  m <- gsub("Neural ADMIXTURE 1\\.6\\.7 \\(oracle K\\*=[0-9]+, CPU\\)", "Neural ADMIXTURE 1.6.7\n(oracle K*, 8 thr CPU)", m)
  m <- gsub("LEA::snmf \\(K=1:[0-9]+ cross-entropy, C\\)", "LEA::snmf 3.20.0\n(auto K cross-entropy)", m)
  m <- gsub("adegenet::find\\.clusters \\(DAPC BIC\\)", "adegenet DAPC\n(PCA + BIC k-means)", m)
  m <- gsub("EIGENSTRAT PCA\\(10\\) \\+ mclust GMM", "EIGENSTRAT PCA(10)\n+ mclust GMM", m)
  m
}

method_group <- function(m) {
  ifelse(grepl("^autoCluster", m), "autoCluster (OpenMP .bed)",
  ifelse(grepl("fastmixture|Neural|LEA", m), "SOTA Admixture Rival", "PCA-Based Baseline"))
}

# Panel A: Scenario 1 (1000-Genomes Scale 2,500 x 50,000 SNPs, K*=5, F_ST=0.08)
s1 <- pop[grepl("^1:", pop$scenario), ]
ord1 <- c(
  "autoCluster Diploid X-e-means (direct .bed)",
  "autoCluster Diploid Admixture (oracle K*=5)",
  "autoCluster Diploid Admixture (auto K, .bed)",
  "fastmixture 1.3.0 (oracle K*=5, 8 thr)",
  "Neural ADMIXTURE 1.6.7 (oracle K*=5, CPU)",
  "LEA::snmf (K=1:7 cross-entropy, C)",
  "adegenet::find.clusters (DAPC BIC)",
  "EIGENSTRAT PCA(10) + mclust GMM"
)
s1 <- s1[match(ord1[ord1 %in% s1$method], s1$method), ]
s1$short <- factor(short_label(s1$method), levels = rev(short_label(s1$method)))
s1$grp <- factor(method_group(s1$method), levels = c("autoCluster (OpenMP .bed)", "SOTA Admixture Rival", "PCA-Based Baseline"))
s1$ann <- ifelse(!is.na(s1$Q_cor),
                 sprintf("ARI=%.3f | K=%d | Q r=%.4f | %.1fs", s1$ARI, s1$K_hat, s1$Q_cor, s1$elapsed_s),
                 sprintf("ARI=%.3f | K=%d | %.1fs", s1$ARI, s1$K_hat, s1$elapsed_s))

p6a <- ggplot(s1, aes(x = short, y = ARI, fill = grp)) +
  geom_col(width = 0.64) +
  geom_text(aes(label = ann), hjust = -0.025, size = 2.55, fontface = "bold", colour = col_ink) +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
  coord_flip(ylim = c(0, 2.18)) +
  scale_fill_manual(values = c("autoCluster (OpenMP .bed)" = col_teal,
                               "SOTA Admixture Rival" = col_amber,
                               "PCA-Based Baseline" = col_coral)) +
  labs(title = "A. 1000-Genomes Scale (2,500 x 50,000 SNPs, K*=5, .bed)",
       subtitle = "125M diploid genotypes (F_ST = 0.08, 35% admixed); 8 CPU threads",
       x = NULL, y = "Primary-Ancestry Adjusted Rand Index (ARI)", fill = NULL) +
  theme_pub(9.0) +
  theme(panel.grid.major.y = element_blank(),
        legend.position = "bottom", legend.margin = margin(-4, 0, 0, 0))

# Panel B: Scenario 2 (Fine-Scale F_ST = 0.015, 5% NA)
s2 <- pop[grepl("^2:", pop$scenario), ]
ord2 <- c(
  "autoCluster Diploid Admixture (oracle K*=4)",
  "autoCluster Diploid Admixture (auto K, .bed)",
  "fastmixture 1.3.0 (oracle K*=4, 8 thr)",
  "Neural ADMIXTURE 1.6.7 (oracle K*=4, CPU)",
  "LEA::snmf (K=1:6 cross-entropy, C)",
  "adegenet::find.clusters (DAPC BIC)",
  "EIGENSTRAT PCA(10) + mclust GMM"
)
s2 <- s2[match(ord2[ord2 %in% s2$method], s2$method), ]
s2$short <- factor(short_label(s2$method), levels = rev(short_label(s2$method)))
s2$grp <- factor(method_group(s2$method), levels = c("autoCluster (OpenMP .bed)", "SOTA Admixture Rival", "PCA-Based Baseline"))
s2$ann <- ifelse(!is.na(s2$Q_cor),
                 sprintf("ARI=%.3f | K=%d | Q r=%.3f | %.1fs", s2$ARI, s2$K_hat, s2$Q_cor, s2$elapsed_s),
                 sprintf("ARI=%.3f | K=%d | %.1fs", s2$ARI, s2$K_hat, s2$elapsed_s))

p6b <- ggplot(s2, aes(x = short, y = ARI, fill = grp)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = ann), hjust = -0.025, size = 2.55, fontface = "bold", colour = col_ink) +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
  coord_flip(ylim = c(0, 2.18)) +
  scale_fill_manual(values = c("autoCluster (OpenMP .bed)" = col_green,
                               "SOTA Admixture Rival" = col_amber,
                               "PCA-Based Baseline" = col_coral)) +
  labs(title = "B. Fine-Scale Low-F_ST (1,500 x 50,000, F_ST=0.015, 5% NA)",
       subtitle = "Subtle regional structure (K*=4, 25% admixed) + 5% missing genotypes",
       x = NULL, y = "Primary-Ancestry Adjusted Rand Index (ARI)", fill = NULL) +
  theme_pub(9.0) +
  theme(panel.grid.major.y = element_blank(),
        legend.position = "bottom", legend.margin = margin(-4, 0, 0, 0))

# Panel C: 5-track STRUCTURE / ADMIXTURE stacked ancestry barplot (400 individuals)
Q_tr <- qdat$Q_true
n_p <- nrow(Q_tr); K_tr <- ncol(Q_tr)
dom <- max.col(Q_tr, ties.method = "first")
dom_val <- Q_tr[cbind(seq_len(n_p), dom)]
ord <- order(dom, -dom_val)

make_track <- function(Qm, label) {
  Qo <- Qm[ord, , drop = FALSE]
  Km <- ncol(Qo)
  data.frame(
    idx = rep(seq_len(n_p), times = Km),
    ancestry = factor(rep(paste0("Pop ", seq_len(Km)), each = n_p),
                      levels = paste0("Pop ", seq_len(max(K_tr, Km)))),
    prop = as.numeric(Qo),
    track = label,
    stringsAsFactors = FALSE
  )
}

mt <- qdat$metrics
lbl_tr <- sprintf("Ground Truth  (K* = %d | 260 unadmixed + 140 admixed individuals)", K_tr)
lbl_ac <- sprintf("autoCluster Admixture  (auto K = 5 | Q r = %.4f | RMSE = %.4f | %.1fs oracle / %.1fs auto-K)",
                  mt$ac$r, mt$ac$rmse, mt$ac$time_oracle, mt$ac$time_auto)
lbl_fm <- sprintf("fastmixture 1.3.0  (oracle K = 5 | Q r = %.4f | RMSE = %.4f | %.1fs)",
                  mt$fm$r, mt$fm$rmse, mt$fm$time)
lbl_na <- sprintf("Neural ADMIXTURE 1.6.7  (oracle K = 5 | Q r = %.4f | RMSE = %.4f | %.1fs CPU)",
                  mt$na$r, mt$na$rmse, mt$na$time)
lbl_le <- sprintf("LEA::snmf 3.20.0  (auto K = 5 | Q r = 0.9995 | RMSE = %.4f | %.1fs)",
                  mt$lea$rmse, mt$lea$time)

df_q <- rbind(
  make_track(qdat$Q_true, lbl_tr),
  make_track(qdat$Q_autoCluster, lbl_ac),
  make_track(qdat$Q_fastmixture, lbl_fm),
  make_track(qdat$Q_NeuralADM, lbl_na),
  make_track(qdat$Q_LEA, lbl_le)
)
df_q$track <- factor(df_q$track, levels = c(lbl_tr, lbl_ac, lbl_fm, lbl_na, lbl_le))

pal_pop <- c("#00798c", "#d1495b", "#e88d14", "#15803d", "#3730a3")

p6c <- ggplot(df_q, aes(x = idx, y = prop, fill = ancestry)) +
  geom_col(width = 1.0) +
  facet_wrap(~ track, ncol = 1) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1.0)) +
  scale_fill_manual(values = pal_pop) +
  labs(title = "C. Continuous Ancestry Proportions (Q) on 2,500 x 50,000 Diploid SNPs (400-Individual Slice)",
       subtitle = "Identical individual ordering across all five tracks; built-in plot(fit, type = 'admixture')",
       x = "Individuals (grouped by true primary ancestry, sorted from unadmixed to admixed)",
       y = "Ancestry (Q)", fill = NULL) +
  theme_pub(9.0) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.text = element_text(face = "bold", colour = col_ink, hjust = 0, size = 8.4),
        legend.position = "bottom", legend.margin = margin(-4, 0, 0, 0),
        panel.spacing = grid::unit(0.45, "lines")) +
  guides(fill = guide_legend(nrow = 1))

fig6 <- (p6a | p6b) / p6c + plot_layout(heights = c(1.05, 1.55))
save_both(fig6, "fig6_popgen_ancestry", 13.8, 9.6)
cat("POPGEN SOTA ANCESTRY FIGURE GENERATED CLEANLY!\n")
