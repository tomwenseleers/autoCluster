# autoCluster

**Unified Exponential-Family Mixture, Bregman, Feature-Sparse, and Co-Clustering with Automatic $K$ Selection and Universal Inference**

`autoCluster` (`gcluster()` / `auto_cluster()`) is the fifth pillar of the unified **`auto`-suite** alongside [`autoGMF`](https://tomwenseleers.github.io/autoGMF/), [`autoGTF`](https://tomwenseleers.github.io/autoGTF/), [`autoGRRR`](https://tomwenseleers.github.io/autoGRRR/), and [`autoSelect`](https://tomwenseleers.github.io/autoSelect/). It unifies probabilistic mixture clustering, Bregman hard clustering, high-dimensional group-$L_0$ feature-selecting clustering, Latent Block Model co-clustering (`gbicluster()`), and drop-in agglomerative GC/MS channel aggregation (`glmCluster()` / `glmAggregate()` / `glmDist()` for `logconNMF`) inside one lean, OpenMP-parallelised R/C++17 engine—paired with exact finite-sample Universal Inference (`validate_K()`, `validate_cluster_features()`), Poisson count thinning (`confirm_thinning_clusters()`), and Gaussian data fission (`cluster_fission()`).

---

## Thirteen Harmonised Noise Families + Mixed-Type Tables + Native `NA`s

| Scientific Domain | Family / Mode | Key Capabilities |
|---|---|---|
| **Single-cell RNA-seq** | `cluster_zinb()`, `cluster_zip()`, `cluster_nb()` | Exact dropout EM + NB2 overdispersion + cell library `offset` + `sparse = TRUE` markers |
| **Microbiome / Compositional** | `cluster_dm()` | Pseudocount-free overdispersed Dirichlet-Multinomial via Minka's $O(p)$ monotone EM |
| **Mixed-Type Medical Cohorts** | `family = list(...)` or `family = "auto"` | Continuous + `cluster_tobit(lod)` + `cluster_ordinal()` + binary + categorical + counts + `NA`s |
| **Outlier-Prone Assays** | `cluster_student_t(df = 4)` | Exact scale-mixture EM resisting extreme measurement spikes |
| **High-Dim. Gene Panels ($p \gg n$)** | `sparse = TRUE` | Kraft-coded group-$L_0$ contrast selection pooling noise genes to null |
| **Ecological Site $\times$ Species Guilds** | `gbicluster(Y, Kr, Kc)` | Variational EM Latent Block Model co-clustering across EDF/NB2/ZINB with `NA`s |
| **GC/MS Channel Pre-Clustering (`logconNMF`)** | `glmCluster()` / `glmAggregate()` / `glmDist()` | OpenMP Witten `poissondist`, exact priority-queue Bregman tree, exact count conservation |

---

## Installation

```r
remotes::install_github("tomwenseleers/autoCluster", subdir = "autoCluster")
```

---

## Showcase Highlights

### 1. Single-Cell RNA-seq (ZINB) & Microbiome (Dirichlet-Multinomial)

- **scRNA-seq (`600 cells × 300 genes, 40% technical dropout, offsets, K* = 4`):** `autoCluster ZINB (sparse = TRUE)` automatically recovers **exact $K = 4$**, **ARI = 0.991**, and marker $F_1 = 0.909$—beating NB2 (`ARI = 0.682`), Poisson (`ARI = 0.708`), and oracle-$K$ `log1p-CPM PCA + k-means` (`ARI = 0.761`).
- **Microbiome (`300 samples × 80 taxa, K* = 4`):** `autoCluster Dirichlet-Multinomial` runs on raw counts with zero pseudocounts in **2.66 s**, recovering **exact $K = 4$** and **ARI = 1.000** (vs. `ARI = 0.845`, $K = 6$ for Poisson + log depth).

![Single-cell RNA-seq ZINB and microbiome Dirichlet-Multinomial clustering benchmarks](man/figures/fig1_scrna_and_dm.png)

### 2. Mixed-Type Clinical Phenotyping (15% `NA`, Tobit LOD) & Heavy-Outlier Robustness

- **Mixed-Type Clinical Cohort (`420 patients, 15% NA, Tobit LOD + Ordinal + Binary + Poisson + Gaussian`):** Recovers **exact $K = 3$** and **ARI = 0.986** in **1.06 s** natively without mean-imputation distortion.
- **Heavy Outliers (`8% extreme spikes`):** `cluster_student_t(df = 4)` maintains **exact $K = 3$** and **ARI = 0.992** in **0.92 s**, while Gaussian GMM (`ARI = 0.430`, $K = 6$) and oracle-$K$ $k$-means (`ARI = 0.587`) break down.

![Mixed-type clinical phenotyping and Student-t outlier robustness benchmarks](man/figures/fig2_medical_and_outliers.png)

### 3. Eliminating Post-Clustering Double-Dipping (100-Replicate Calibration)

On pure homogeneous null data ($K^\star = 1$) forced into $K = 2$, naive post-clustering $t$-tests suffer **100.0% FWER** (spurious markers on every single run!). `validate_K()`, `confirm_thinning_clusters()`, and `cluster_fission()` all achieve **0.0% null FWER** while maintaining **100.0% power** and **0.909 marker $F_1$** when true clusters exist ($K^\star = 3$).

![100-replicate double-dipping calibration for Universal K-test, Poisson count thinning, and Gaussian fission](man/figures/fig3_calibration_double_dipping.png)

---

## Documentation & Preprint

- **Website & Vignettes:** [https://tomwenseleers.github.io/autoCluster/](https://tomwenseleers.github.io/autoCluster/)
- **JMLR Preprint:** `autoCluster-paper/autoCluster.pdf`
- **Reproducible Benchmarks:** `benchmarks/`
