# autoCluster

**Fast Generalised Clustering with Automatic Cluster Selection and Valid Inference**

`autoCluster` (`gcluster()` / `auto_cluster()`) is part of the unified **`auto`-suite** alongside [`autoGMF`](https://tomwenseleers.github.io/autoGMF/), [`autoGTF`](https://tomwenseleers.github.io/autoGTF/), [`autoGRRR`](https://tomwenseleers.github.io/autoGRRR/), and [`autoGLM`](https://tomwenseleers.github.io/autoGLM/). It unifies probabilistic mixture clustering (`engine = "em"`), zero-copy sparse CSR **Bregman e-means** & divisive **Bregman X-e-means** (`engine = "emeans"`), **agglomerative Bregman/Ward trees** (`engine = "agglomerative"`), row or column clustering (`margin = 1 / 2`), **diploid population structure & continuous admixture** (`mode = "admixture"` directly from 2-bit PLINK `.bed` files), **direct 10x Genomics `.mtx`/`.mtx.gz`/`.h5` & AnnData `.h5ad` sparse scRNA-seq I/O** (`read_10x()`), high-dimensional group-$L_0$ feature selection, Latent Block Model co-clustering (`gbicluster()`), built-in UMAP/t-SNE/STRUCTURE/dendrogram plots (`plot(fit, type = ...)`), and exact sufficient-statistic **`aggregate(fit, Y)`** (for scRNA-seq pseudobulking and GC/MS channel compression) inside one lean OpenMP R/C++17 engine—paired with exact finite-sample Universal Inference (`validate_K()`, `validate_cluster_features()`), Poisson count thinning (`confirm_thinning_clusters()`), and Gaussian data fission (`cluster_fission()`).

---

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

---

## Flagship Applications & Benchmarks

### 1. Atlas-Scale $20{,}000 \times 20{,}000$ Single-Cell RNA-seq vs. Seurat v5 & Scanpy-Style Leiden

Pass a sparse `dgCMatrix` or a 10x Genomics directory / `.mtx.gz` / `.h5` / AnnData `.h5ad` path directly (`gcluster("filtered_feature_bc_matrix.h5", family = cluster_zinb())`):

- **102×–630× faster than full-batch EM:** On `1,200 × 200` ZINB scRNA-seq ($K^\star = 5$), sparse CSR Bregman X-e-means runs in **0.05–0.31 s** (vs. `31.52 s` for dense EM) with exact $\widehat K = 5$, $\mathrm{ARI} \ge 0.969$, and marker $F_1 = 1.000$.
- **Zero-copy $20{,}000 \times 20{,}000$ sparse atlas (`16.7M nnz`, `194 MB` sparse vs. `3.2 GB` dense, $K^\star = 8$, $s = 800$ markers):** `autoCluster` Poisson X-e-means (`4.1–4.5 s`), NB2 X-e-means (`11.4–12.7 s`), and ZINB X-e-means (`60.2–81.6 s`) recover **exact $\widehat K = 8$, `ARI = 1.000`, and `Marker F1 = 1.000` (800/800)** automatically—beating Seurat v5 LogNorm + Louvain (`ARI = 0.951`, `15.6 s`), Seurat v5 SCTransform + Louvain (`ARI = 0.968`, `50.4 s`), and oracle-$K$ sparse PCA + $k$-means (`ARI = 0.838`), with **4.70×** 8-core OpenMP scaling (`8.79 s` fixed-$K$ ZINB).
- **Challenging imbalanced / 45%-dropout atlas & pure-null protection:** Under 45% dropout and 15× library-depth spread, `autoCluster` reaches **`ARI = 0.866`** and **`Marker F1 = 0.857`** in **4.0–8.9 s** (outperforming Seurat v5 default `res = 0.8` `ARI = 0.731, K = 11`, SCTransform `ARI = 0.736, K = 13`, and Scanpy-style Leiden `ARI = 0.324, K = 15`). On homogeneous null tissue ($10{,}000 \times 20{,}000$, $K^\star = 1$), `autoCluster` NB2 (`0.74 s`) and ZINB (`2.45 s`) return **exact $\widehat K = 1$**, whereas Seurat v5 Louvain hallucinates **2–4** and Scanpy-style Leiden hallucinates **2–9** spurious clusters!

![20,000 x 20,000 scRNA-seq head-to-head comparison against Seurat v5 Louvain, SCTransform, and Scanpy-style Leiden with side-by-side UMAP](man/figures/fig5_scrna_20k_vs_seurat.png)

![Sparse CSR Bregman e-means and divisive Bregman X-e-means scaling on 20,000 x 20,000 scRNA-seq](man/figures/fig4_emeans_20k_scrna.png)

### 2. Population Structure & Continuous Admixture Directly from 2-Bit PLINK `.bed` Files

Pass a 2-bit PLINK 1.9 `.bed` path directly (`pop <- gcluster("cohort.bed", mode = "admixture")`) to select the model dimension $K$ and continuous ancestry proportions $Q \in \Delta^{K-1}$, visualise via `plot(pop, type = "admixture")`, formally test panmixia via `validate_K()`, and compose directly with `autoGLM::autoglm("cohort.bed", y, covariates = pop$Q[, -1], ic = "fdr")` for ancestry-adjusted multilocus GWAS (`0.86 s`, `6/6` causal SNPs, `0` FP):

- **Simulated genotypes (`2,500 individuals × 50,000 diploid SNPs`, `125M` genotypes, `29.8 MB` `.bed`, $K^\star = 5$, $F_{ST} = 0.08$, 35% admixed, 8 CPU threads):**
  - `autoCluster` Diploid X-e-means (auto-$K$): **exact $\widehat K = 5$, `ARI = 0.986`** in **`9.19 s`**
  - `autoCluster` Diploid Admixture (oracle $K^\star = 5$): **`ARI = 0.987`, `Q r = 0.9998`, `RMSE = 0.0070`** (**matching `fastmixture 1.3.0` to 4 decimal places!**) in **`34.12 s`** (**7.0× faster** than `fastmixture 1.3.0` at `238.64 s` and **9.2× faster** than `Neural ADMIXTURE 1.6.7` at `314.44 s`)
  - `autoCluster` Diploid Admixture (full auto-$K$, zero CV): **exact $\widehat K = 5$, `ARI = 0.987`, `Q r = 0.9998`, `RMSE = 0.0070`** in **`50.26 s`** (**4.7× faster** than single-oracle-$K$ `fastmixture 1.3.0` and **18.2× faster** than `LEA::snmf 3.20.0`'s `914.33 s` cross-entropy sweep)
- **Fine-scale low-$F_{ST} = 0.015$ with 5% missing genotypes (`1,500 × 50,000`, $K^\star = 4$):** Spectral + QN-3 Projected-Newton MLE recovers **exact $\widehat K = 4$, `ARI = 0.993`, `Q r = 0.9987`** (matching `fastmixture` on both metrics!) and **`RMSE = 0.0351`** (59% lower than `LEA::snmf`'s `0.0853`, beating `Neural ADMIXTURE`'s `0.0373`) in **`14.71 s` oracle / `20.78 s` auto-$K$** (**18.2× / 12.9× faster** than oracle-$K$ `fastmixture`, **13.4× / 9.5× faster** than `Neural ADMIXTURE`, **21.1× faster** than `LEA::snmf`), while DAPC and EIGENSTRAT PCA + `mclust` over-split hybrids into $\widehat K = 7$–$8$ and DAPC hallucinates $\widehat K = 6$ on panmictic nulls ($K^\star = 1$, where `autoCluster` returns exact $\widehat K = 1$ in **`1.42 s`**).

![Simulated population structure and admixture on 2-bit PLINK files with five estimates of mixture proportions](man/figures/fig6_popgen_ancestry.png)

### 1000 Genomes Phase 3 and the Human Genome Diversity Project

**Can we dispense with fitting every possible number of components?** We masked two entire chromosomes per person in two panels of 22,000 SNPs. Reading the PLINK files directly, `autoCluster` selected **15 components** in each cohort and reduced test mean squared error by **13.04% in Phase 3** and **14.30% in HGDP**, relative to the SNP means.

The automatic fits took **54 and 20 seconds**. Trying every $K$ from 1 to 16 by validation and refitting took **482 and 189 seconds** in `autoCluster` with little change in test error. For a single fit at the same chosen $K$, `fastmixture2` was faster.

On **all 291,658 and 213,431 linkage-pruned SNPs**, the automatic fits took **12.1 and 3.3 minutes** and selected **15 and 16 components**, respectively. Repeating the HGDP fit with a higher search limit again selected 16. The number of components describes the fitted model and has no direct interpretation as a population count.

![Validation by component count and chromosome-level test differences between automatic autoCluster and validation-selected fastmixture2](man/figures/genomes_admixture.png)

[Compare the methods](https://tomwenseleers.github.io/autoCluster/articles/benchmarks.html#human-genomes) · [Reproduce the benchmark](https://github.com/tomwenseleers/autoCluster/tree/main/benchmarks/population_genetics) · [Read the paper](https://github.com/tomwenseleers/autoCluster/blob/main/autoCluster-paper/autoCluster.pdf)

### 3. Zero-Inflated scRNA-seq Dropout (ZINB) & Pseudocount-Free Microbiome Enterotyping (DM)

- **scRNA-seq (`600 cells × 300 genes, 40% technical dropout, offsets, K* = 4`):** `autoCluster ZINB (sparse = TRUE)` automatically recovers **exact $K = 4$**, **ARI = 0.991**, and marker $F_1 = 0.909$—beating NB2 (`ARI = 0.682`), Poisson (`ARI = 0.708`), and oracle-$K$ `log1p-CPM PCA + k-means` (`ARI = 0.761`).
- **Microbiome (`300 samples × 80 taxa, K* = 4`):** `autoCluster Dirichlet-Multinomial` runs on raw counts with zero pseudocounts in **2.66 s**, recovering **exact $K = 4$** and **ARI = 1.000** (vs. `ARI = 0.845`, $K = 6$ for Poisson + log depth).

![Single-cell RNA-seq ZINB and microbiome Dirichlet-Multinomial clustering benchmarks](man/figures/fig1_scrna_and_dm.png)

### 4. Incomplete Mixed-Type Clinical Phenotyping (15% `NA`, Tobit LOD) & Heavy-Outlier Robustness

- **Mixed-Type Clinical Cohort (`420 patients, 15% NA, Tobit LOD + Ordinal + Binary + Poisson + Gaussian`):** Recovers **exact $K = 3$** and **ARI = 0.986** in **1.06 s** natively without mean-imputation distortion.
- **Heavy Outliers (`8% extreme spikes`):** `cluster_student_t(df = 4)` maintains **exact $K = 3$** and **ARI = 0.992** in **0.92 s**, while Gaussian GMM (`ARI = 0.430`, $K = 6$) and oracle-$K$ $k$-means (`ARI = 0.587`) break down.

![Mixed-type clinical phenotyping and Student-t outlier robustness benchmarks](man/figures/fig2_medical_and_outliers.png)

### 5. Eliminating Post-Clustering Double-Dipping (100-Replicate Calibration)

On pure homogeneous null data ($K^\star = 1$) forced into $K = 2$, naive post-clustering $t$-tests suffer **100.0% FWER** (spurious markers on every single run!). `validate_K()`, `confirm_thinning_clusters()`, and `cluster_fission()` all achieve **0.0% null FWER** while maintaining **100.0% power** and **0.909 marker $F_1$** when true clusters exist ($K^\star = 3$).

![100-replicate double-dipping calibration for Universal K-test, Poisson count thinning, and Gaussian fission](man/figures/fig3_calibration_double_dipping.png)

---

## Thirteen Harmonised Noise Families + Native Bioinformatic I/O

| Scientific Domain | Family / Mode / I/O | Key Capabilities |
|---|---|---|
| **Atlas-Scale scRNA-seq ($20\text{k}\times 20\text{k}$)** | `read_10x()` (`.mtx.gz`/`.h5`/`.h5ad`), `engine = "emeans"`, `K_search = "xmeans"` | Zero-copy $O(\mathrm{nnz}\cdot K)$ CSR, auto library `offset`, auto $K$, group-$L_0$ markers, UMAP/t-SNE |
| **Population Structure & Admixture** | `read_plink()` (2-bit `.bed`), `trials = 2`, `mode = "admixture"` | Spectral + QN-3 Projected-Newton MLE, auto-$K$ (zero CV), native `NA`, STRUCTURE barplots, `validate_K()` |
| **scRNA-seq Dropout** | `cluster_zinb()`, `cluster_zip()`, `cluster_nb()` | Exact dropout EM + NB2 overdispersion + cell library `offset` + `sparse = TRUE` markers |
| **Microbiome / Compositional** | `cluster_dm()` | Pseudocount-free overdispersed Dirichlet–Multinomial via Minka's $O(p)$ monotone EM |
| **Mixed-Type Medical Cohorts** | `family = list(...)` or `family = "auto"` | Continuous + `cluster_tobit(lod)` + `cluster_ordinal()` + binary + categorical + counts + `NA`s |
| **Outlier-Prone Assays** | `cluster_student_t(df = 4)` | Exact scale-mixture EM resisting extreme measurement spikes |
| **Ecological Site $\times$ Species Guilds** | `gbicluster(Y, Kr, Kc)` | Variational EM Latent Block Model co-clustering (`vegan::mite` Water $R^2 = 0.549$ in `0.18 s`) |
| **Multichannel GC/MS & Pseudobulking** | `gcluster(..., margin = 1/2, engine = "agglomerative" / "emeans")` + `aggregate(fit, Y)` | Exact Bregman/Ward tree or size-offset Poisson/NB2 + sufficient-statistic `aggregate()` (`5k × 226 → 32` in `0.44 s`, ARI `1.000`) |

---

## Documentation & Preliminary Manuscript Draft

- **Website & Vignettes:** [https://tomwenseleers.github.io/autoCluster/](https://tomwenseleers.github.io/autoCluster/)
- **Preliminary manuscript draft (potential target journal: *JMLR*):** [autoCluster.pdf](https://github.com/tomwenseleers/autoCluster/blob/main/autoCluster-paper/autoCluster.pdf)
- **Reproducible Benchmarks:** `benchmarks/`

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