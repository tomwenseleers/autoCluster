# autoCluster

**Unified Exponential-Family Mixture, Bregman, Feature-Sparse, and Co-Clustering with Automatic $K$ Selection and Universal Inference**

This repository contains the R/C++17 package (`autoCluster/`), the JMLR preprint and LaTeX source (`autoCluster-paper/`), complete reproducible benchmarks (`benchmarks/`), and the `pkgdown` website (`docs/`).

- **13 harmonised noise families:** Gaussian (shared/diagonal/spherical), outlier-robust `cluster_student_t()`, Poisson, binomial/Bernoulli, NB2 (`cluster_nb()`), Gamma, inverse Gaussian, **Zero-Inflated Poisson (`cluster_zip()`)**, **Zero-Inflated Negative Binomial (`cluster_zinb()`)**, **overdispersed Dirichlet-Multinomial (`cluster_dm()`)**, categorical (`cluster_multinom()`), cumulative-logit ordinal (`cluster_ordinal()`), and left-censored Tobit Gaussian (`cluster_tobit()`), plus **mixed-type tables** (`family = list(...)`) and native `NA` handling.
- **High-dimensional feature-selecting clustering (`sparse = TRUE`):** Kraft-coded group-$L_0$ contrast selection inside OpenMP EM (`p = 1,500, s = 30`: exact $K = 3$, ARI = `1.000`, feature $F_1 = 0.947$ in `1.91 s`).
- **Co-clustering (`gbicluster()`):** Variational EM Latent Block Model for ecological site $\times$ species guilds (`vegan::mite` NB2: $R^2 = 0.549$ with water content in `0.18 s`).
- **Drop-in `logconNMF` channel pre-clustering:** `glmCluster()` / `glmAggregate()` / `glmDist()` (`5,000 × 226 → 32` GC/MS channels in `0.44 s`, exact ARI = `1.000`, exact count conservation).
- **Exact finite-sample post-clustering inference:** `validate_K()`, `validate_cluster_features()`, `confirm_thinning_clusters()`, and `cluster_fission()` cut post-clustering double-dipping FWER from **100.0% to 0.0%** with **100.0% alternative power**.

![Single-cell RNA-seq ZINB and microbiome Dirichlet-Multinomial clustering benchmarks](autoCluster/man/figures/fig1_scrna_and_dm.png)

![Mixed-type clinical phenotyping and Student-t outlier robustness benchmarks](autoCluster/man/figures/fig2_medical_and_outliers.png)

![100-replicate double-dipping calibration for Universal K-test, Poisson count thinning, and Gaussian fission](autoCluster/man/figures/fig3_calibration_double_dipping.png)

## Installation

```r
remotes::install_github("tomwenseleers/autoCluster", subdir = "autoCluster")
```
