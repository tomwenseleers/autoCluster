# autoCluster

**Fast Generalised Clustering with Automatic Cluster Selection and Valid Inference**

This repository contains the R/C++17 package (`autoCluster/`), a preliminary manuscript draft (potential target journal: *JMLR*) and LaTeX source (`autoCluster-paper/`), complete reproducible benchmarks (`benchmarks/`), and the `pkgdown` website (`docs/`).

## Flagship Highlights

- **Atlas-Scale Single-Cell Transcriptomics ($20{,}000 \times 20{,}000$ sparse counts, direct 10x `.mtx.gz` / `.h5` / `.h5ad`):** Zero-copy $O(\mathrm{nnz}\cdot K)$ sparse CSR Bregman e-means & divisive Bregman X-e-means (`102×–630×` faster than full-batch EM; `4.1–12.7 s` Poisson/NB2 and `60–82 s` ZINB on `20k × 20k` with exact $\widehat K = 8$, `ARI = 1.000`, `Marker F1 = 1.000`), beating Seurat v5 Louvain, SCTransform, and Scanpy-style Leiden while returning exact $\widehat K = 1$ on pure null tissue (`0.74–2.45 s` vs. 2–9 hallucinated clusters) with built-in UMAP/t-SNE (`plot(fit, type = "umap" / "tsne")`) and native `read_10x()` / `write_10x()`.
- **Population Structure & Continuous Admixture Directly from 2-Bit PLINK `.bed` Files (`read_plink()` / `mode = "admixture"`):** Powered by randomized EIGENSTRAT spectral SVD + QN-3 Block-Relaxation Projected-Newton MLE, on `2,500 × 50,000` simulated SNPs ($K^\star = 5$, $F_{ST} = 0.08$, 35% admixed, 8 threads) it matches `fastmixture 1.3.0` to 4 decimal places (**`ARI = 0.987`, `Q RMSE = 0.0070`, `Q r = 0.9998`**) in **`34.1 s`** (oracle $K^\star$, **7.0× faster** than `fastmixture 1.3.0`, **9.2× faster** than `Neural ADMIXTURE 1.6.7`) and **`50.3 s`** with **full automatic $K$ selection** (zero CV, **4.7× faster** than single-$K$ `fastmixture`, **18.2× faster** than `LEA::snmf`), and recovers subtle $F_{ST} = 0.015$ with 5% `NA` in **`14.7 s` oracle / `20.8 s` auto-$K$** (**`ARI = 0.993`, `Q r = 0.9987`, `Q RMSE = 0.0351`**, exact $\widehat K = 4$; **18.2× / 12.9× faster** than `fastmixture`) while returning exact $\widehat K = 1$ on panmictic nulls in **`1.42 s`**. Composes directly with `autoGLM::autoglm("cohort.bed", y, covariates = pop$Q[, -1], ic = "fdr")` (`0.86 s`, `6/6` TP, `0` FP).
- **13 Harmonised Noise Families & Native `NA`s:** Gaussian, outlier-robust `cluster_student_t()`, Poisson, binomial/diploid, NB2 (`cluster_nb()`), Gamma, inverse Gaussian, **ZIP (`cluster_zip()`)**, **ZINB (`cluster_zinb()`)**, **overdispersed Dirichlet–Multinomial (`cluster_dm()`)**, categorical, cumulative-logit ordinal, and left-censored Tobit (`cluster_tobit()`), plus **mixed-type tables** (`420` patients, 15% `NA`: exact $K = 3$, `ARI = 0.986` in `1.06 s`).
- **Co-clustering, Agglomerative Trees & Sufficient-Statistic `aggregate()`:** Variational LBM `gbicluster()` (`vegan::mite` Water $R^2 = 0.549$ in `0.18 s`), unified `gcluster(..., margin = 1/2, engine = "agglomerative" / "emeans")` with `plot(fit, type = "dendrogram")`, and `aggregate(fit, Y)` conserving exact sufficient statistics for both scRNA-seq pseudobulking (`margin = 1`) and multichannel GC/MS channel compression (`margin = 2`: `5,000 × 226 → 32` in `0.44 s`, exact channel `ARI = 1.000`).
- **Exact Finite-Sample Post-Clustering Inference:** `validate_K()`, `validate_cluster_features()`, `confirm_thinning_clusters()`, and `cluster_fission()` slash post-clustering double-dipping FWER from **100.0% to 0.0%** with **100.0% alternative power**.

![20,000 x 20,000 scRNA-seq head-to-head comparison against Seurat v5 Louvain, SCTransform, and Scanpy-style Leiden with side-by-side UMAP](autoCluster/man/figures/fig5_scrna_20k_vs_seurat.png)

![Simulated population structure and admixture on 2-bit PLINK files with five estimates of mixture proportions](autoCluster/man/figures/fig6_popgen_ancestry.png)

## 1000 Genomes Phase 3 and the Human Genome Diversity Project

**Can we dispense with fitting every possible number of components?** We masked two entire chromosomes per person in two panels of 22,000 SNPs. Reading the PLINK files directly, `autoCluster` selected **15 components** in each cohort and reduced test mean squared error by **13.04% in Phase 3** and **14.30% in HGDP**, relative to the SNP means.

The automatic fits took **54 and 20 seconds**. Trying every $K$ from 1 to 16 by validation and refitting took **482 and 189 seconds** in `autoCluster` with little change in test error. For a single fit at the same chosen $K$, `fastmixture2` was faster.

On **all 291,658 and 213,431 linkage-pruned SNPs**, the automatic fits took **12.1 and 3.3 minutes** and selected **15 and 16 components**, respectively. Repeating the HGDP fit with a higher search limit again selected 16. The number of components describes the fitted model and has no direct interpretation as a population count.

![Validation by component count and chromosome-level test differences between automatic autoCluster and validation-selected fastmixture2](autoCluster/man/figures/genomes_admixture.png)

[Compare the methods](https://tomwenseleers.github.io/autoCluster/articles/benchmarks.html#human-genomes) · [Reproduce the benchmark](https://github.com/tomwenseleers/autoCluster/tree/main/benchmarks/population_genetics) · [Read the paper](https://github.com/tomwenseleers/autoCluster/blob/main/autoCluster-paper/autoCluster.pdf)

## Further applications

![Sparse CSR Bregman e-means and divisive Bregman X-e-means scaling on 20,000 x 20,000 scRNA-seq](autoCluster/man/figures/fig4_emeans_20k_scrna.png)

![Single-cell RNA-seq ZINB and microbiome Dirichlet-Multinomial clustering benchmarks](autoCluster/man/figures/fig1_scrna_and_dm.png)

![Mixed-type clinical phenotyping and Student-t outlier robustness benchmarks](autoCluster/man/figures/fig2_medical_and_outliers.png)

![100-replicate double-dipping calibration for Universal K-test, Poisson count thinning, and Gaussian fission](autoCluster/man/figures/fig3_calibration_double_dipping.png)

**Grouping GC–MS ion traces.** The size-adjusted Poisson distance in
`cluster_dist()` uses vector instructions for complete, unit-weight data on
compatible processors. [GCMSprime](https://tomwenseleers.github.io/GCMSprime/articles/multisample.html)
accumulates these distances one injection at a time to learn one channel
map for the entire batch.

## Installation

**Windows x64 with R 4.5 or 4.6**

Run this in a fresh R session to install the compiled package and its dependencies without Rtools.

```r
install.packages(
  "autoCluster",
  repos = c("https://tomwenseleers.github.io/autoCluster",
            "https://cloud.r-project.org"),
  type = "win.binary"
)
library(autoCluster)
```

**autoCluster 0.1.1** · [R 4.5 ZIP](https://tomwenseleers.github.io/autoCluster/bin/windows/contrib/4.5/autoCluster_0.1.1.zip) · [R 4.6 ZIP](https://tomwenseleers.github.io/autoCluster/bin/windows/contrib/4.6/autoCluster_0.1.1.zip) · [Source](https://tomwenseleers.github.io/autoCluster/src/contrib/autoCluster_0.1.1.tar.gz)

**Build from source**

To install the development version from GitHub, use R 4.1 or later and a C++17 compiler.

```r
install.packages("remotes")
remotes::install_github("tomwenseleers/autoCluster", subdir = "autoCluster")
```

## Documentation & Preliminary Manuscript Draft

- **Website & Vignettes:** [https://tomwenseleers.github.io/autoCluster/](https://tomwenseleers.github.io/autoCluster/)
- **Preliminary manuscript draft (potential target journal: *JMLR*):** [autoCluster.pdf](https://github.com/tomwenseleers/autoCluster/blob/main/autoCluster-paper/autoCluster.pdf)

## Citation

To cite **autoCluster** in publications, please use the software citation and/or the accompanying preliminary manuscript draft (also available via `citation("autoCluster")` in R and on the [Authors and Citation](https://tomwenseleers.github.io/autoCluster/authors.html#citation) page):

**Author(s):** Tom Wenseleers (KU Leuven)

**R package:**

> Wenseleers T (2027). *autoCluster: Fast Generalised Clustering with Automatic Cluster Selection and Valid Inference*. R package version 0.1.1, <https://tomwenseleers.github.io/autoCluster/>.

```bibtex
@Manual{autocluster_pkg,
  title  = {autoCluster: Fast Generalised Clustering with Automatic Cluster Selection and Valid Inference},
  author = {Tom Wenseleers},
  year   = {2027},
  note   = {R package version 0.1.1},
  url    = {https://tomwenseleers.github.io/autoCluster/}
}
```

**Preliminary manuscript draft (tentative title):**

> Wenseleers T (2027). *autoCluster: Fast Generalised Clustering with Automatic Cluster Selection and Valid Inference*. Preliminary manuscript draft, KU Leuven. Available at <https://github.com/tomwenseleers/autoCluster/blob/main/autoCluster-paper/autoCluster.pdf>.

```bibtex
@Misc{autocluster_paper,
  title        = {autoCluster: Fast Generalised Clustering with Automatic Cluster Selection and Valid Inference},
  author       = {Tom Wenseleers},
  year         = {2027},
  howpublished = {Preliminary manuscript draft, KU Leuven},
  url          = {https://github.com/tomwenseleers/autoCluster/blob/main/autoCluster-paper/autoCluster.pdf}
}
```

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the author's own, and the author takes full responsibility for the work presented here.