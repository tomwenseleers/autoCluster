# autoCluster

**Fast Generalised Clustering with Automatic Cluster Selection and Valid Inference**

This repository contains the R/C++17 package (`autoCluster/`), the JMLR preprint and LaTeX source (`autoCluster-paper/`), complete reproducible benchmarks (`benchmarks/`), and the `pkgdown` website (`docs/`).

- **13 harmonised noise families:** Gaussian (shared/diagonal/spherical), outlier-robust `cluster_student_t()`, Poisson, binomial/Bernoulli, NB2 (`cluster_nb()`), Gamma, inverse Gaussian, **Zero-Inflated Poisson (`cluster_zip()`)**, **Zero-Inflated Negative Binomial (`cluster_zinb()`)**, **overdispersed Dirichlet–Multinomial (`cluster_dm()`)**, categorical (`cluster_multinom()`), cumulative-logit ordinal (`cluster_ordinal()`), and left-censored Tobit Gaussian (`cluster_tobit()`), plus **mixed-type tables** (`family = list(...)`) and native `NA` handling.
- **Atlas-scale zero-copy sparse CSR Bregman e-means & divisive Bregman X-e-means (`engine = "emeans"`, `K_search = "xmeans"`):** Generalises cosine-EMA e-means to all exponential, zero-inflated, and compositional families in $O(\mathrm{nnz}\cdot K)$ without ever densifying `dgCMatrix` inputs (`102×–630×` faster than full-batch EM; clusters **$20{,}000 \text{ cells} \times 20{,}000 \text{ genes}$** sparse scRNA-seq with automatic $K$ and group-$L_0$ markers in **4.1–12.7 s** for Poisson/NB2 and **60–82 s** for ZINB, while returning exact $\widehat K = 1$ on pure null populations where Seurat Louvain and Scanpy-style Leiden hallucinate 2–9 spurious clusters).
- **High-dimensional feature-selecting clustering (`sparse = TRUE`):** Kraft-coded group-$L_0$ contrast selection inside OpenMP EM (`p = 1,500, s = 30`: exact $K = 3$, ARI = `1.000`, feature $F_1 = 0.947$ in `1.91 s`).
- **Built-in UMAP & t-SNE cluster visualisations:** `plot(fit, type = "umap")` and `plot(fit, type = "tsne")` support dense, mixed-type, and large sparse `dgCMatrix` fits (projecting active group-$L_0$ markers via `irlba` + `uwot`/`Rtsne`).
- **Co-clustering (`gbicluster()`):** Variational EM Latent Block Model for ecological site $\times$ species guilds (`vegan::mite` NB2: $R^2 = 0.549$ with water content in `0.18 s`).
- **Multichannel GC/MS channel pre-clustering:** `glmCluster()` / `glmAggregate()` / `glmDist()` (`5,000 × 226 → 32` chromatographic channels in `0.44 s`, exact ARI = `1.000`, exact count conservation).
- **Exact finite-sample post-clustering inference:** `validate_K()`, `validate_cluster_features()`, `confirm_thinning_clusters()`, and `cluster_fission()` cut post-clustering double-dipping FWER from **100.0% to 0.0%** with **100.0% alternative power**.

![Sparse CSR Bregman e-means and divisive Bregman X-e-means on 20,000 x 20,000 sparse scRNA-seq](autoCluster/man/figures/fig4_emeans_20k_scrna.png)

![20,000 x 20,000 scRNA-seq head-to-head comparison against Seurat v5 Louvain, SCTransform, and Scanpy-style Leiden with side-by-side UMAP](autoCluster/man/figures/fig5_scrna_20k_vs_seurat.png)

![Single-cell RNA-seq ZINB and microbiome Dirichlet-Multinomial clustering benchmarks](autoCluster/man/figures/fig1_scrna_and_dm.png)

![Mixed-type clinical phenotyping and Student-t outlier robustness benchmarks](autoCluster/man/figures/fig2_medical_and_outliers.png)

![100-replicate double-dipping calibration for Universal K-test, Poisson count thinning, and Gaussian fission](autoCluster/man/figures/fig3_calibration_double_dipping.png)

## Installation

```r
remotes::install_github("tomwenseleers/autoCluster", subdir = "autoCluster")
```

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the authors' own, and the authors take full responsibility for the work presented here.
