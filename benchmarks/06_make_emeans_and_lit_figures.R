#!/usr/bin/env Rscript
# Generate Publication Figures 4 & 5 for autoCluster:
#   - fig4_emeans_20k_scrna.{pdf,png}: Sparse CSR Bregman e-means & X-e-means 20k x 20k
#     speedup, accuracy, and OpenMP scaling
#   - fig5_scrna_20k_vs_seurat.{pdf,png}: Head-to-head 20k x 20k comparison vs.
#     Seurat v5 LogNormalize/SCTransform Louvain, Scanpy-style Leiden, & PCA k-means,
#     including Pure-Null K*=1 hallucination check and side-by-side UMAP visualization!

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

theme_pub <- function(base_size = 9.5) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", colour = col_ink, size = base_size + 0.6),
      plot.subtitle = element_text(colour = "#475569", size = base_size - 1.1),
      axis.title = element_text(colour = col_ink, face = "bold", size = base_size - 0.4),
      axis.text = element_text(colour = "#1e293b", size = base_size - 1.0),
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

# ==============================================================================
# FIGURE 4: Sparse CSR Bregman e-means & X-e-means (20k x 20k + Speedup + OpenMP)
# ==============================================================================
cmp <- read.csv(file.path(res_dir, "emeans_vs_em.csv"), stringsAsFactors = FALSE)
big <- read.csv(file.path(res_dir, "emeans_20k_scrna.csv"), stringsAsFactors = FALSE)
omp <- read.csv(file.path(res_dir, "emeans_openmp_20k.csv"), stringsAsFactors = FALSE)

# Panel A: Full-batch dense EM vs Sparse CSR Bregman X-e-means (Speedup vs Dense EM — bars cleanly left-to-right!)
cmp$short <- c("Dense ZINB EM\n(grid K=1..7)", "Sparse CSR ZINB\nX-e-means (auto K)",
               "Sparse CSR Poisson\nX-e-means (auto K)", "Sparse CSR NB2\nX-e-means (auto K)")
cmp$short <- factor(cmp$short, levels = rev(cmp$short))
cmp$speedup <- cmp$elapsed_s[1] / cmp$elapsed_s
cmp$grp <- ifelse(grepl("Dense", cmp$short), "Full-Batch Dense EM", "Sparse CSR X-e-means")
cmp$ann <- sprintf("%.1fx  (%.2fs | K=%d | ARI=%.3f)", cmp$speedup, cmp$elapsed_s, cmp$K_hat, cmp$ARI)

p4a <- ggplot(cmp, aes(x = short, y = speedup, fill = grp)) +
  geom_col(width = 0.58, show.legend = FALSE) +
  geom_text(aes(label = ann), hjust = -0.04, size = 2.6, fontface = "bold", colour = col_ink) +
  scale_y_continuous(breaks = c(0, 200, 400, 600)) +
  coord_flip(ylim = c(0, 1180)) +
  scale_fill_manual(values = c("Full-Batch Dense EM" = col_coral, "Sparse CSR X-e-means" = col_teal)) +
  labs(title = "A. Dense EM vs. Sparse X-e-means",
       subtitle = "1,200 x 200 ZINB (K*=5): 102x-630x faster",
       x = NULL, y = "Speedup vs. Full-Batch Dense EM (x)") +
  theme_pub(9.2) + theme(panel.grid.major.y = element_blank())

# Panel B: 20,000 x 20,000 sparse scRNA-seq fixed-K & auto-K X-e-means
big_sub <- big[c(1, 2, 4, 5, 6, 7), ]
big_sub$lbl <- c("Poisson hard\n(fixed K=8)", "Poisson mixture\n(fixed K=8)",
                 "ZINB mixture\n(fixed K=8)", "Poisson X-e-means\n(auto K)",
                 "NB2 X-e-means\n(auto K)", "ZINB X-e-means\n(auto K)")
big_sub$lbl <- factor(big_sub$lbl, levels = rev(big_sub$lbl))
big_sub$grp <- ifelse(big_sub$K_search == "xmeans", "Auto-K X-e-means", "Fixed-K e-means")
big_sub$ann <- sprintf("%.2fs | K=%d | ARI=%.3f | F1=%.2f",
                       big_sub$elapsed_s, big_sub$K_hat, big_sub$ARI, big_sub$Marker_F1)

p4b <- ggplot(big_sub, aes(x = lbl, y = elapsed_s, fill = grp)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = ann), hjust = -0.04, size = 2.55, fontface = "bold", colour = col_ink) +
  scale_y_log10(breaks = c(1, 3, 10, 30, 100), labels = c("1s", "3s", "10s", "30s", "100s")) +
  coord_flip(ylim = c(0.5, 4800)) +
  scale_fill_manual(values = c("Fixed-K e-means" = col_teal, "Auto-K X-e-means" = col_green)) +
  labs(title = "B. 20,000 x 20,000 Sparse scRNA-seq",
       subtitle = "16.7M nnz (194 MB sparse vs 3.2 GB dense), K*=8",
       x = NULL, y = "Wall-Clock Time (s, log scale)", fill = NULL) +
  theme_pub(9.2) +
  theme(panel.grid.major.y = element_blank(),
        legend.position = "bottom", legend.margin = margin(-4, 0, 0, 0))

# Panel C: OpenMP thread scaling on 20,000 x 20,000
omp_long <- rbind(
  data.frame(ncores = omp$ncores, speedup = omp$zinb_speedup,
             sec = omp$zinb_s, fam = "ZINB 20k x 20k", vj = -0.55),
  data.frame(ncores = omp$ncores, speedup = omp$poisson_speedup,
             sec = omp$poisson_s, fam = "Poisson 20k x 20k", vj = 1.45)
)
omp_long$ann <- sprintf("%.2fx\n(%.1fs)", omp_long$speedup, omp_long$sec)

p4c <- ggplot(omp_long, aes(x = ncores, y = speedup, colour = fam, shape = fam)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#cbd5e1", linewidth = 0.6) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.8) +
  geom_text(aes(label = ann, vjust = vj), size = 2.45, fontface = "bold", show.legend = FALSE) +
  scale_x_continuous(breaks = omp$ncores, limits = c(0.4, max(omp$ncores) + 1.0)) +
  scale_y_continuous(limits = c(0.1, max(omp$zinb_speedup) * 1.28)) +
  scale_colour_manual(values = c("ZINB 20k x 20k" = col_coral, "Poisson 20k x 20k" = col_teal)) +
  labs(title = "C. OpenMP Scaling (20k x 20k)",
       subtitle = "Zero-copy CSR kernels across 1 to 8 threads",
       x = "OpenMP Threads", y = "Speedup vs. 1 Thread", colour = NULL, shape = NULL) +
  theme_pub(9.2) +
  theme(legend.position = "bottom", legend.margin = margin(-4, 0, 0, 0))

fig4 <- (p4a | p4b | p4c) + plot_layout(widths = c(1.15, 1.30, 0.90))
save_both(fig4, "fig4_emeans_20k_scrna", 13.8, 4.4)

# ==============================================================================
# FIGURE 5: 20,000 x 20,000 Head-to-Head vs. Seurat v5, SCTransform & Leiden
# ==============================================================================
lit <- read.csv(file.path(res_dir, "scrna_20k_vs_literature.csv"), stringsAsFactors = FALSE)

# Panel A: Challenging 20k x 20k (Scenario B) ARI + K_hat + Time
scB <- lit[grepl("^B:", lit$scenario), ]
keep_m <- c(
  "autoCluster Poisson X-e-means (auto K)",
  "autoCluster NB2 X-e-means (auto K)",
  "autoCluster ZINB X-e-means (auto K)",
  "Seurat v5 LogNorm + Louvain (res=0.8, def)",
  "Seurat v5 LogNorm + Louvain (res=0.2)",
  "Seurat v5 SCTransform + Louvain (res=0.8)",
  "Scanpy-style log1p+PCA+Leiden (res=0.8)",
  "Sparse PCA(30) + k-means (oracle K=8)"
)
scB <- scB[match(keep_m, scB$method), ]
scB$short <- c(
  "autoCluster Poisson X-e-means",
  "autoCluster NB2 X-e-means",
  "autoCluster ZINB X-e-means",
  "Seurat v5 LogNorm (res=0.8, def)",
  "Seurat v5 LogNorm (res=0.2)",
  "Seurat v5 SCTransform (res=0.8)",
  "Scanpy-style Leiden (res=0.8)",
  "Sparse PCA + k-means (oracle K)"
)
scB$short <- factor(scB$short, levels = rev(scB$short))
scB$grp <- ifelse(grepl("^autoCluster", scB$short), "autoCluster (Auto K + Markers)",
           ifelse(grepl("Seurat", scB$short), "Seurat v5 (Tuned Res.)", "Scanpy / PCA Baseline"))
scB$ann <- ifelse(!is.na(scB$marker_F1),
                  sprintf("ARI=%.3f | K=%d | F1=%.2f | %.1fs", scB$ARI, scB$K_hat, scB$marker_F1, scB$elapsed_s),
                  sprintf("ARI=%.3f | K=%d | %.1fs", scB$ARI, scB$K_hat, scB$elapsed_s))

p5a <- ggplot(scB, aes(x = short, y = ARI, fill = grp)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = ann), hjust = -0.03, size = 2.55, fontface = "bold", colour = col_ink) +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
  coord_flip(ylim = c(0, 1.88)) +
  scale_fill_manual(values = c("autoCluster (Auto K + Markers)" = col_teal,
                               "Seurat v5 (Tuned Res.)" = col_amber,
                               "Scanpy / PCA Baseline" = col_coral)) +
  labs(title = "A. Challenging 20k x 20k Atlas (45% Dropout, K*=8)",
       subtitle = "Imbalanced subtypes + 15x depth spread + 6x fold; autoCluster selects K & markers jointly",
       x = NULL, y = "Adjusted Rand Index (ARI)", fill = NULL) +
  theme_pub(9.2) +
  theme(panel.grid.major.y = element_blank(),
        legend.position = "bottom", legend.margin = margin(-4, 0, 0, 0))

# Panel B: Pure Homogeneous Null (10k x 20k, K* = 1) False Splitting!
scC <- lit[grepl("^C:", lit$scenario), ]
scC$short <- c(
  "autoCluster NB2\nX-e-means",
  "autoCluster ZINB\nX-e-means",
  "Seurat v5 LogNorm\n(res=0.2)",
  "Seurat v5 LogNorm\n(res=0.8, def)",
  "Scanpy-style Leiden\n(res=0.3)",
  "Scanpy-style Leiden\n(res=0.8)"
)
scC$short <- factor(scC$short, levels = rev(scC$short))
scC$grp <- ifelse(scC$K_hat == 1L, "Exact K = 1 (No False Splits)", "Spurious Hallucinated Clusters!")
scC$ann <- sprintf("K = %d  (%.1fs)", scC$K_hat, scC$elapsed_s)

p5b <- ggplot(scC, aes(x = short, y = K_hat, fill = grp)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = col_green, linewidth = 0.75) +
  geom_col(width = 0.58) +
  geom_text(aes(label = ann), hjust = -0.08, size = 2.65, fontface = "bold", colour = col_ink) +
  scale_y_continuous(breaks = c(1, 2, 4, 6, 8, 10)) +
  coord_flip(ylim = c(0, 12.2)) +
  scale_fill_manual(values = c("Exact K = 1 (No False Splits)" = col_green,
                               "Spurious Hallucinated Clusters!" = col_coral)) +
  labs(title = "B. Homogeneous Null (10k x 20k, K*=1)",
       subtitle = "Graph clustering hallucinates 2-9 fake subtypes; autoCluster returns K=1",
       x = NULL, y = "Predicted Number of Clusters (K_hat)", fill = NULL) +
  theme_pub(9.2) +
  theme(panel.grid.major.y = element_blank(),
        legend.position = "bottom", legend.margin = margin(-4, 0, 0, 0))

# Panel C: Side-by-side UMAP visualization (autoCluster vs Seurat v5 default res=0.8)
umap_file <- file.path(res_dir, "scrna_20k_umap_B.csv")
if (file.exists(umap_file)) {
  ud <- read.csv(umap_file, stringsAsFactors = FALSE)
  pal_u <- c("#00798c", "#d1495b", "#e88d14", "#15803d", "#3730a3",
             "#0f766e", "#b45309", "#7c3aed", "#be123c", "#475569",
             "#0284c7", "#65a30d", "#db2777", "#ea580c", "#6366f1")

  k_ac <- length(unique(ud$autoCluster_ZINB))
  k_se <- length(unique(ud$Seurat_Louvain_08))
  ud_long <- rbind(
    data.frame(UMAP1 = ud$UMAP1, UMAP2 = ud$UMAP2,
               cl = factor(paste0("C", ud$autoCluster_ZINB)),
               panel = sprintf("autoCluster ZINB X-e-means (K=%d)", k_ac)),
    data.frame(UMAP1 = ud$UMAP1, UMAP2 = ud$UMAP2,
               cl = factor(paste0("S", ud$Seurat_Louvain_08)),
               panel = sprintf("Seurat v5 Louvain res=0.8 (K=%d, over-split)", k_se))
  )
  ud_long$panel <- factor(ud_long$panel, levels = unique(ud_long$panel))

  p5c <- ggplot(ud_long, aes(x = UMAP1, y = UMAP2, colour = cl)) +
    geom_point(size = 0.45, alpha = 0.65, show.legend = FALSE) +
    facet_wrap(~ panel, ncol = 2) +
    scale_colour_manual(values = rep_len(pal_u, length(levels(ud_long$cl)))) +
    labs(title = "C. Side-by-Side UMAP on Challenging 20k x 20k Atlas (4,000 stratified cells)",
         subtitle = "Built-in plot(fit, type = 'umap', newdata = Y) projects active group-L0 markers via irlba + uwot",
         x = "UMAP 1", y = "UMAP 2") +
    theme_pub(9.2) +
    theme(strip.text = element_text(face = "bold", colour = col_ink, size = 9.0),
          panel.spacing = grid::unit(1.4, "lines"))

  fig5 <- (p5a | p5b) / p5c + plot_layout(heights = c(1.05, 1.05))
  save_both(fig5, "fig5_scrna_20k_vs_seurat", 13.0, 8.2)
} else {
  fig5 <- (p5a | p5b) + plot_layout(widths = c(1.25, 1.0))
  save_both(fig5, "fig5_scrna_20k_vs_seurat", 13.0, 4.4)
}
cat("ALL NEW BENCHMARK FIGURES GENERATED CLEANLY!\n")
