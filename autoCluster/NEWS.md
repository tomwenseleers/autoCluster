# autoCluster 0.1.1

* Speed up the unit-weight Poisson dissimilarity for complete count
  matrices on compatible x86-64 processors. Keep the scalar path for
  missing values, weights and other platforms.
* Show how to accumulate distances over files using shared size factors.

# autoCluster 0.1.0

* Initial release of **autoCluster** (*Fast Generalised Clustering with Automatic Cluster Selection and Valid Inference*), part of the unified `auto`-suite (alongside `autoGMF`, `autoGTF`, `autoGRRR`, `autoGLM`, and companion packages).
* Unified OpenMP C++17 probabilistic mixture and Bregman hard clustering (`gcluster()` / `auto_cluster()`) across 13 statistical noise families:
  * Gaussian (shared, diagonal, spherical), outlier-robust `cluster_student_t(df = 4)`, and left-censored `cluster_tobit(lod)`.
  * Poisson, Negative Binomial (`cluster_nb()`), **Zero-Inflated Poisson (`cluster_zip()`)**, and **Zero-Inflated Negative Binomial (`cluster_zinb()`)** with cell library-size offsets.
  * **Overdispersed Dirichlet-Multinomial (`cluster_dm()`)** via Minka's $O(p)$ monotone fixed-point EM without pseudocounts.
  * Binomial/Bernoulli, Gamma, inverse Gaussian, categorical (`cluster_multinom()`), cumulative-logit ordinal (`cluster_ordinal()`), and **heterogeneous mixed-type tables** (`family = list(...)` or `family = "auto"` on `data.frame`).
* **Zero-copy sparse CSR Bregman e-means & Divisive Bregman X-e-means (`engine = "emeans"`, `K_search = "xmeans"`):** Cosine-scheduled online sufficient-statistic EM scaling natively to $20{,}000 \times 20{,}000$ sparse single-cell RNA-seq UMI matrices (`dgCMatrix`) in seconds without densification, with automatic $K$ selection, Fano-screened kNN seeding, group-$L_0$ marker discovery (`sparse = TRUE`), and zero-copy sparse `predict()` / `validate_K()`.
* Native missing-entry (`NA`) support across all families, high-dimensional group-$L_0$ feature selection (`sparse = TRUE`) with exact Kraft subset-search penalties, and automatic $K$ selection (`ic = "icl"`, `"bic"`, `"prediction"`, `"support"`).
* **Population genomics & continuous diploid admixture (`mode = "admixture"`, `trials = 2`):** Exact Hardy–Weinberg diploid Binomial sparse CSR Bregman X-e-means and SQUAREM-accelerated OpenMP Binomial Admixture EM ($G_{ij} \sim \mathrm{Binomial}(2, \sum_k Q_{ik} F_{jk})$) with Marchenko–Pastur automatic $K$ selection, native missing genotype (`NA`) handling, and built-in STRUCTURE-style stacked ancestry barplots (`plot(fit, type = "admixture")`).
* Built-in **UMAP** (`plot(fit, type = "umap")`) and **t-SNE** (`plot(fit, type = "tsne")`) cluster visualisations (including sparse `dgCMatrix` inputs via active group-$L_0$ marker projection).
* Latent Block Model co-clustering (`gbicluster()`) for simultaneous row $\times$ column block discovery with `NA`s.
* OpenMP multichannel chromatographic channel clustering and aggregation (`cluster_dist()` / `glmDist()`, `cluster_channels()` / `glmCluster()`, `cluster_aggregate()` / `glmAggregate()`) with exact count conservation for GC/MS deconvolution.
* Exact finite-sample post-clustering inference avoiding double-dipping: `validate_K()` (Universal Inference for $K$), `validate_cluster_features()` (weighted e-Bonferroni / e-BH), `confirm_thinning_clusters()` (Poisson count thinning), and `cluster_fission()` (Gaussian data fission).
