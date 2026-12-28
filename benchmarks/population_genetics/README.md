# Predicting genotypes across chromosomes

How much of a person's genotype on one chromosome can we predict from the other chromosomes? We masked two entire autosomes per participant. The task measures prediction from genome-wide structure. Local haplotype imputation uses additional information from nearby markers.

We fitted both cohorts separately. Population labels played no part in filtering, fitting or choosing the dimension. The number of factors describes each fitted model. There is no known true rank or true number of populations to recover.

| Cohort | People | Balanced SNPs | Observed test calls | All LD-pruned SNPs | Observed test calls at all sites |
|:--|--:|--:|--:|--:|--:|
| [1000 Genomes Phase 3](https://doi.org/10.1038/nature15393) | 2,504 | 22,000 | 5,008,000 | 291,658 | 66,413,267 |
| [Human Genome Diversity Project](https://doi.org/10.1126/science.aay5012) | 929 | 22,000 | 1,851,267 | 213,431 | 17,975,252 |

The [autoGMF](https://tomwenseleers.github.io/autoGMF/articles/benchmarks.html#human-genomes) and [autoCluster](https://tomwenseleers.github.io/autoCluster/articles/benchmarks.html#human-genomes) articles use the same test sets and scripts. [Results by method](results/performance.csv) include the extra checks as well as the comparisons in the papers. Only code, aggregate results and file fingerprints are distributed.

## Check the tables or remake the figures

Run the following from `benchmarks/population_genetics` in either repository. These two steps use base R and the checked-in summaries. No genotype files or compiled packages are needed.

```sh
Rscript --vanilla check.R results
Rscript --vanilla figures.R results out
```

The first command recomputes the pooled errors from the chromosome totals, checks the rank and validation decisions and accounts for every held-out call. The second writes the two figures as PDF and PNG.

## Refit the models

Choose an empty private working directory **outside any Git checkout**. Use an absolute path to this directory of scripts when running the commands below. Allow several hours on a laptop. The input archives occupy about 5.5 GiB and the fits write additional intermediate files. Preparing one chromosome at a time avoids decompressing the entire release at once.

We used R 4.5.0 on Windows, an Intel Core i9-11950H, 64 GB RAM and up to 16 threads per fit. The R packages were [autoGMF 0.3.0](https://github.com/tomwenseleers/autoGMF/tree/b8b3151014ee03f889466d3929abf9a41caefb62/autoGMF), [autoCluster 0.1.1](https://github.com/tomwenseleers/autoCluster/tree/34ea1d798e495761992dbc39b4ba56494fdf1b50/autoCluster), [lfa 2.10.0](https://bioconductor.org/packages/lfa), Matrix 1.7-8, RSpectra 0.16-2, Rcpp 1.1.2 and RcppEigen 0.5.0.1-1. Install a matching C++ toolchain for the two `Rcpp::sourceCpp` helpers. Python 3.13.9 ran the driver. [PLINK 2](https://www.cog-genomics.org/plink/2.0/) was v2.0.0-b.1.6 AVX2 (8 Dec 2026). We used the Linux CPU builds of [PCAone 0.9.0](https://github.com/Zilong-Li/PCAone) and [fastmixture2 2.3.0](https://github.com/MeisnerLab/fastmixture2) via Ubuntu on WSL.

For example, on Linux with `plink2`, `PCAone`, `fastmixture2` and `Rscript` on the executable search path, use the following commands. Install the external programs separately. `requirements.txt` pins the Python driver's dependencies.

```sh
scripts=/absolute/path/to/benchmarks/population_genetics
python -m pip install -r "$scripts/requirements.txt"
python "$scripts/run.py" download prepare verify --full
python "$scripts/run.py" pca factors admixture validation matched score
python "$scripts/run.py" transfer large sensitivity report --full
Rscript --vanilla "$scripts/check.R" summary
Rscript --vanilla "$scripts/figures.R" summary out
```

Under Windows use Python, Rscript and PLINK 2 on Windows and add `--wsl Ubuntu` to the last two Python commands. The Linux executables must be on the non-interactive WSL path or supplied by absolute Linux paths via `--pcaone` and `--fastmixture2`. Use `--plink` and `--rscript` to specify local executable paths. The original measurements used the default `--threads 16` and one BLAS thread for the R fits. Numerical results, convergence and times can vary across builds.

For a smaller run, pass `--cohort hgdp` to each driver command. Omit `--full` and the `large` step to skip fitting the full matrices. The two-cohort figure and consistency tests expect both cohorts and the transfer analysis. Keep Python assertions enabled. Check file provenance before replacing a version whose hashes differ.

## From PLINK files to masked genotypes

1. Download the [original Phase 3 autosomes](https://www.cog-genomics.org/plink/2.0/resources#1kg_phase3) on GRCh37 with `phase3_corrected.psam` and the [HGDP autosomes](https://www.cog-genomics.org/plink/2.0/resources#hgdp) on GRCh38. We used the May 2019 HGDP calls. [The manifest](sources.csv) lists every source file, size and SHA-256 digest.
2. Within each cohort, sort identifiers by a salted SHA-256 digest. Assign them in turn to 11 folds of almost equal size. For chromosome $c$, fold $(c-1)\bmod 11$ forms the test set. Each participant contributes two test chromosomes 11 apart. A second mask with fold $c\bmod 11$ splits the remaining observations for tuning. The outer test set stays hidden during this step.
3. Analyse chromosomes 1–22 separately. Retain biallelic A/C/G/T SNPs with unique positions. Exclude the test participants for that chromosome before applying PLINK's `--maf 0.05 --geno 0.02 --indep-pairwise 200kb 1 0.2`. PLINK uses its usual founder rules. In `filtering.csv`, `mf` is the smallest observed minor allele frequency across *all* training participants, so it can differ slightly from PLINK's founder-based filter. Re-extract the selected sites for all participants. The [filtering counts](filtering.csv) record each step. The inner comparison reuses the markers selected on the outer training sample.
4. Sort SNP IDs by a second salted digest, take 1,000 per chromosome, then restore genomic order. `--full` also retains all pruned sites. For every run, replace withheld calls with missing entries before writing training data. Natural non-calls never count towards test performance.
5. The fitting scripts read masked PLINK `.bed` files or the equivalent one-byte matrix of A1 counts. The separate `.truth` files contain targets for scoring. We check the packed and unpacked data, PLINK allele counts, original calls, disjoint test and validation masks and the [published matrix digests](panels.csv). An independent test compares all 75,526,000 balanced entries with `autoCluster::read_plink`.

## Models and controls

* **Binomial autoGMF** fits $G_{ij}\sim\mathrm{Bin}(2,p_{ij})$ with $\mathrm{logit}(p_{ij})=b_j+u_i^\top v_j$. We pass `G/2`, `trials=2L`, a SNP intercept, `ic="prediction"` and a rank limit of 48. [The criterion path](results/rank_path.csv) includes the first rejected proposal. `auto48` records the selected rank in `dimension`. The number in a method code can denote a search limit.
* **autoCluster** fits $p_{ij}=\sum_k Q_{ik}F_{jk}$ with nonnegative proportions summing to one. `admixture16` uses `mode="admixture"`, `ic="prediction"` and `K_max=16L`. [The screen](results/screen.csv) reports only the candidate dimensions evaluated. It uses up to 16 spectral directions. The pilot estimate and its neighbours can therefore reach at most 17 even if the user requests a larger search limit. A specified `K` bypasses this screen. `fixed` and `fm2_k` denote separate fixed-dimension fits in autoCluster and fastmixture2.
* **PCA** uses PLINK mean-imputed exact PCs (`plink`) or PCAone exact PCs (`exact`). Each centred SNP is projected onto the orthonormal sample scores after mean imputation. `approx10` and `window10` use the respective randomised alternatives. `spectral48` fits Gaussian autoGMF on allele counts centred on training means and divided by $\sqrt{2\bar p_j(1-\bar p_j)}$, with missing entries set to zero on that scale. On the 22,000-SNP panels, `masked48` uses the same standardisation but leaves missing entries as `NA` for the Gaussian EM-SVD in `autoGMF`. Both Gaussian fits use the unshrunk prediction method by default.
* **Logistic factor analysis** uses `lfa::lfa` with RSpectra and `lfa::af`. The intercept accounts for one additional column. `lfa10` has ten nonconstant factors. The `matched` step tests `K_max=8` and `K_max=32` with autoCluster and supplies the dimension selected by binomial autoGMF to logistic factor analysis and PLINK. It checks ordinary least-squares prediction using only observed training genotypes at each SNP, with an intercept and scores from PLINK (`ols`) or PCAone's [EMU algorithm](https://doi.org/10.1093/bioinformatics/btab027) (`emu`).
* **Validation** uses a single inner split. Mean-imputed PCA fits up to 48 PCs and scores the nested prefixes, including the mean-only predictor. For PCAone EMU we tried 0 through 16 PCs, 20 and 24. We refitted EMU at each positive dimension because the missing-value estimates depend on the dimension. The per-SNP regressions use the observed training calls. Each admixture program fits separate models at $K=2,\ldots,16$ and uses the SNP means at $K=1$. The lowest validation RMSE determines the outer refit. [The complete grid](results/validation.csv) records the costs and convergence of fastmixture2 and EMU. For EMU fits that reached 100 iterations we checked the choice of dimension by refitting those candidates with a limit of 400. The three `retry_` columns give the additional runs separately, outside the primary timing. For nested PCA the total selection time is recorded once at dimension 48. The [extra HGDP checks](results/sensitivity.csv) use the inner mask to explore larger fixed dimensions separately, preserving the original comparison.
* **Additional loci** use the balanced-panel sample scores, held fixed. The same binomial logistic regression predicts each remaining SNP from the available training calls. Centre and orthogonalise the scores to unit root mean square, drop redundant columns and penalise only slopes by $\|\beta\|_2^2/2$. [Transfer results](results/transfer.csv) report the number of independent score columns, at most $K-1$ for an admixture model. The reported decoder time only covers those numerical updates. [Direct fits](results/performance.csv) labelled `full` fit the entire LD-pruned matrix jointly. The two analyses share test calls and must not be added together.

## Checking for structure induced by the mask

For a centred rank-one signal $qv^\top$, filling masked entries by zero after centring gives

$$
qv^\top-\sum_{f=1}^{11}(q\odot m_f)(v\odot h_f)^\top ,
$$

where $m_f$ indicates the participants in fold $f$ and $h_f$ indicates the two autosomes withheld in that fold. Since the masks partition the rows, this equals

$$
\sum_{f=1}^{11}(q\odot m_f)\{v\odot(\mathbf{1}-h_f)\}^\top .
$$

Choose $q$ to have mean zero in each fold, so that leaving out one fold does not change the SNP means. Suppose every row fold and every chromosome pair has nonzero signal. The 11 left vectors have disjoint support. To see that the 11 right vectors are also independent, pick one SNP with nonzero loading per pair and divide by its loading. The resulting matrix is $\mathbf{1}\mathbf{1}^\top-I_{11}$ with eigenvalues 10 and $-1$. Both sets of vectors therefore span 11 dimensions. Filling in the missing cells in this example raises the rank from one to 11.

For a diagnostic, we took the leading mean-imputed PC $q$ from the training matrix (checked against PLINK). We formed the 11 vectors $q\odot m_f$, removed their projections on the intercept and $q$, and found an orthonormal basis $H$ for the ten remaining contrasts. With $U$ an orthonormal basis for a method's centred sample scores, [mask.py](mask.py) reports $100\|H^\top U\|_F^2/10$. This is the average squared projection of the ten contrasts onto the fitted score space, expressed as a percentage. It is not the percentage of genotype variance explained. For context we held the scores fixed and shuffled the fold labels 200 times. [Results](results/mask_overlap.csv) include the mean and standard deviation of this descriptive comparison. Neither fitting nor scoring uses the diagnostic to choose the rank.

## Scoring and timing

For observed test entries $\mathcal{T}$, we compare predicted dosage $2\widehat p_{ij}$ with the observed allele count $G_{ij}$. Our main summary is the percentage reduction in pooled mean squared error (MSE) relative to predicting each SNP by its training mean $\bar G_j$.

$$
100\left(1-\frac{\sum_{(i,j)\in\mathcal T}(G_{ij}-2\widehat p_{ij})^2}
                   {\sum_{(i,j)\in\mathcal T}(G_{ij}-\bar G_j)^2}\right).
$$

We sum errors over calls before forming the ratio. RMSE is in allele copies. For the binomial log score we bound probabilities to $[10^{-6},1-10^{-6}]$ and use natural logs. Predicted probabilities outside $[0,1]$ are counted in `outside` and clipped before dosage scoring. `modal_acc` scores the most probable genotype under the binomial model, assigning ties to the heterozygote, whereas `round_acc` rounds expected dosage. Both are percentages. [Chromosome-level scores](results/chromosomes.csv) and [transfer scores](results/transfer_by_chromosome.csv) preserve the denominators. [Restricted scores](results/restricted.csv) omit the 14 Phase 3 samples identified in PLINK's second-degree exclusion list at scoring only. The fitted models use the same original training participants.

Seconds are elapsed times for one run per setting. They include fitting, any internal dimension search and prediction. A separate validation sweep is charged once in addition to the selected refit. File downloads, common quality control, external scoring and building C++ helpers are excluded. The R timers start inside R after loading packages. For the automatic admixture fits, we also sampled the R process working set on Windows, including input and output buffers. [These peak measurements](memory.csv) are machine-specific. External executable times include invocation and, where used, WSL launch. Short timings depend strongly on caching and startup.

## Data acknowledgements

We thank the participants, the 1000 Genomes Project Consortium, the HGDP–CEPH panel and the groups of Chris Tyler-Smith and Richard Durbin at the Wellcome Sanger Institute. Please consult the [IGSR data-use guidance](https://www.internationalgenome.org/data-portal/data-usage-policy/) and the [HGDP reuse statement](https://github.com/igsr/1000Genomes_data_indexes/blob/master/data_collections/HGDP/README_HGDP_datareuse_statement.md) before downloading, and cite the [1000 Genomes](https://doi.org/10.1038/nature15393), [HGDP](https://doi.org/10.1126/science.aay5012) and [PLINK](https://doi.org/10.1186/s13742-015-0047-8) publications. Keep individual genotypes, identifiers, fitted scores and predictions in the private working directory.
