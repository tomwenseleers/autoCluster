# autoCluster

**Fast Generalised Clustering with Automatic Cluster Selection and Valid Inference**

`autoCluster` (`gcluster()` / `auto_cluster()`) is the fifth pillar of the unified **`auto`-suite** alongside [`autoGMF`](https://tomwenseleers.github.io/autoGMF/), [`autoGTF`](https://tomwenseleers.github.io/autoGTF/), [`autoGRRR`](https://tomwenseleers.github.io/autoGRRR/), and [`autoSelect`](https://tomwenseleers.github.io/autoSelect/). It unifies probabilistic mixture clustering, zero-copy sparse CSR **Bregman e-means** & divisive **Bregman X-e-means**, high-dimensional group-$L_0$ feature-selecting clustering, Latent Block Model co-clustering (`gbicluster()`), built-in UMAP/t-SNE visualisation (`plot(fit, type = "umap" / "tsne")`), and agglomerative multichannel GC/MS channel aggregation (`glmCluster()` / `glmAggregate()` / `glmDist()`) inside one lean, OpenMP-parallelised R/C++17 engine—paired with exact finite-sample Universal Inference (`validate_K()`, `validate_cluster_features()`), Poisson count thinning (`confirm_thinning_clusters()`), and Gaussian data fission (`cluster_fission()`).

---

## Thirteen Harmonised Noise Families + Atlas-Scale Sparse X-e-means + Native `NA`s

| Scientific Domain | Family / Mode | Key Capabilities |
|---|---|---|
| **Atlas-Scale Sparse scRNA-seq ($20\text{k}\times 20\text{k}$)** | `engine = "emeans"`, `K_search = "xmeans"` | Zero-copy $O(\mathrm{nnz}\cdot K)$ CSR (`194 MB` vs `3.2 GB`), auto $K$, group-$L_0$ markers, UMAP/t-SNE |
| **Single-Cell RNA-seq Dropout** | `cluster_zinb()`, `cluster_zip()`, `cluster_nb()` | Exact dropout EM + NB2 overdispersion + cell library `offset` + `sparse = TRUE` markers |
| **Microbiome / Compositional** | `cluster_dm()` | Pseudocount-free overdispersed Dirichlet–Multinomial via Minka's $O(p)$ monotone EM |
| **Mixed-Type Medical Cohorts** | `family = list(...)` or `family = "auto"` | Continuous + `cluster_tobit(lod)` + `cluster_ordinal()` + binary + categorical + counts + `NA`s |
| **Outlier-Prone Assays** | `cluster_student_t(df = 4)` | Exact scale-mixture EM resisting extreme measurement spikes |
| **High-Dim. Gene Panels ($p \gg n$)** | `sparse = TRUE` | Kraft-coded group-$L_0$ contrast selection pooling noise genes to null |
| **Ecological Site $\times$ Species Guilds** | `gbicluster(Y, Kr, Kc)` | Variational EM Latent Block Model co-clustering across EDF/NB2/ZINB with `NA`s |
| **Multichannel GC/MS Pre-Clustering** | `glmCluster()` / `glmAggregate()` / `glmDist()` | OpenMP Witten `poissondist`, exact priority-queue Bregman tree, exact count conservation |

---

## Installation

```r
remotes::install_github("tomwenseleers/autoCluster", subdir = "autoCluster")
```

---

## Showcase Highlights

### 1. Atlas-Scale $20{,}000 \times 20{,}000$ Sparse scRNA-seq vs. Seurat v5 & Scanpy-Style Leiden

- **102×–630× faster than full-batch EM:** On `1,200 × 200` ZINB scRNA-seq ($K^\star = 5$), sparse CSR Bregman X-e-means runs in **0.05–0.31 s** (vs. `31.52 s` for dense EM) with exact $\widehat K = 5$, $\mathrm{ARI} \ge 0.969$, and marker $F_1 = 1.000$.
- **Zero-copy $20{,}000 \times 20{,}000$ sparse `dgCMatrix` (`16.7M nnz`, `194 MB` sparse vs. `3.2 GB` dense, $K^\star = 8$, $s = 800$ markers):** `autoCluster` Poisson X-e-means (`4.1–4.5 s`), NB2 X-e-means (`11.4–12.7 s`), and ZINB X-e-means (`60.2–81.6 s`) all recover **exact $\widehat K = 8$, `ARI = 1.000`, and `Marker F1 = 1.000` (800/800)** automatically—beating Seurat v5 LogNorm + Louvain (`ARI = 0.951`, `15.6 s`), Seurat v5 SCTransform + Louvain (`ARI = 0.968`, `50.4 s`), and oracle-$K$ sparse PCA + $k$-means (`ARI = 0.838`), with **4.70×** 8-core OpenMP scaling (`8.79 s` fixed-$K$ ZINB).
- **Challenging imbalanced / 45% dropout atlas & pure-null protection:** Under 45% dropout, 15× library-depth spread, and imbalanced subtypes, `autoCluster` reaches **`ARI = 0.866`** and **`Marker F1 = 0.857`** in **4.0–8.9 s** (outperforming Seurat v5 default `res = 0.8` `ARI = 0.731, K = 11`, SCTransform `res = 0.8` `ARI = 0.736, K = 13`, and Scanpy-style Leiden `ARI = 0.30–0.32`). Crucially, on a pure homogeneous null population ($10{,}000 \times 20{,}000$, $K^\star = 1$), `autoCluster` NB2 (`0.74 s`) and ZINB (`2.45 s`) return **exact $\widehat K = 1$**, whereas Seurat v5 Louvain hallucinates **2–4** and Scanpy-style Leiden hallucinates **2–9** spurious clusters!

![Sparse CSR Bregman e-means and divisive Bregman X-e-means on 20,000 x 20,000 sparse scRNA-seq](man/figures/fig4_emeans_20k_scrna.png)

![20,000 x 20,000 scRNA-seq head-to-head comparison against Seurat v5 Louvain, SCTransform, and Scanpy-style Leiden with side-by-side UMAP](man/figures/fig5_scrna_20k_vs_seurat.png)

### 2. Single-Cell RNA-seq Dropout (ZINB) & Microbiome (Dirichlet–Multinomial)

- **scRNA-seq (`600 cells × 300 genes, 40% technical dropout, offsets, K* = 4`):** `autoCluster ZINB (sparse = TRUE)` automatically recovers **exact $K = 4$**, **ARI = 0.991**, and marker $F_1 = 0.909$—beating NB2 (`ARI = 0.682`), Poisson (`ARI = 0.708`), and oracle-$K$ `log1p-CPM PCA + k-means` (`ARI = 0.761`).
- **Microbiome (`300 samples × 80 taxa, K* = 4`):** `autoCluster Dirichlet-Multinomial` runs on raw counts with zero pseudocounts in **2.66 s**, recovering **exact $K = 4$** and **ARI = 1.000** (vs. `ARI = 0.845`, $K = 6$ for Poisson + log depth).

![Single-cell RNA-seq ZINB and microbiome Dirichlet-Multinomial clustering benchmarks](man/figures/fig1_scrna_and_dm.png)

### 3. Mixed-Type Clinical Phenotyping (15% `NA`, Tobit LOD) & Heavy-Outlier Robustness

- **Mixed-Type Clinical Cohort (`420 patients, 15% NA, Tobit LOD + Ordinal + Binary + Poisson + Gaussian`):** Recovers **exact $K = 3$** and **ARI = 0.986** in **1.06 s** natively without mean-imputation distortion.
- **Heavy Outliers (`8% extreme spikes`):** `cluster_student_t(df = 4)` maintains **exact $K = 3$** and **ARI = 0.992** in **0.92 s**, while Gaussian GMM (`ARI = 0.430`, $K = 6$) and oracle-$K$ $k$-means (`ARI = 0.587`) break down.

![Mixed-type clinical phenotyping and Student-t outlier robustness benchmarks](man/figures/fig2_medical_and_outliers.png)

### 4. Eliminating Post-Clustering Double-Dipping (100-Replicate Calibration)

On pure homogeneous null data ($K^\star = 1$) forced into $K = 2$, naive post-clustering $t$-tests suffer **100.0% FWER** (spurious markers on every single run!). `validate_K()`, `confirm_thinning_clusters()`, and `cluster_fission()` all achieve **0.0% null FWER** while maintaining **100.0% power** and **0.909 marker $F_1$** when true clusters exist ($K^\star = 3$).

![100-replicate double-dipping calibration for Universal K-test, Poisson count thinning, and Gaussian fission](man/figures/fig3_calibration_double_dipping.png)

---

## Documentation & Preprint

- **Website & Vignettes:** [https://tomwenseleers.github.io/autoCluster/](https://tomwenseleers.github.io/autoCluster/)
- **JMLR Preprint:** `autoCluster-paper/autoCluster.pdf`
- **Reproducible Benchmarks:** `benchmarks/`

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the authors' own, and the authors take full responsibility for the work presented here.
