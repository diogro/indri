# Examples

Runnable scripts for `indri`. Run them from the repository root (results go to
`results/`, figures to `examples/figures/`), with `indri` installed plus the
engines a script uses:

```sh
R CMD INSTALL .
Rscript examples/six_traits.R
```

Scripts that fork or run in parallel require BLAS and OpenMP thread limits to
be set before R starts (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
MKL_NUM_THREADS=1 Rscript ...`), preventing each worker from spawning hundreds
of threads. Configurable scripts document `INDRI_*` environment variables in
their headers; the table below lists the main options. `*_CORES` sets the
total process budget passed to `fit_G()`.

| script | description | settings |
|---|---|---|
| `six_traits.R` | full pipeline on six simulated traits with known `G`: coverage, pairwise correlations, variances, and plot (~3 min) | none |
| `gwas.R` | simulated sibship scan using `fit_G()` (`sommer`) for `G` and `E`, followed by multi-trait, single-trait, and dominance scans on four simulated causal SNPs, permutations, and Manhattan/QQ plots (<1 min) | `INDRI_GWAS_CORES`, `_SEED` |
| `gwas_calibration.R` | null scans of simulated sibships comparing genomic inflation and type-I error across tests using estimated versus true `G` and `E` | `INDRI_GWAS_STUDY_P`, `_SEEDS`, `_N_FAM`, `_M`, `_CORES` |
| `gwas_power.R` | power comparison of multi-trait, single-trait, and dominance tests across effect patterns | `INDRI_GWAS_STUDY_P`, `_SEEDS`, `_N_FAM`, `_REPS`, `_H`, `_CORES` |
| `gwas_random_calibration.R` | litter-effect benchmark (each litter is one full-sib family in a two-generation pedigree) comparing ignored, fixed-dummy, and random-effect litter models on type-I error, inflation, QTL power, and estimated `G` (~3 min per seed) | `INDRI_GWAS_RANDOM_SEEDS`, `_N_FAM`, `_SIZE`, `_M`, `_QTL` |
| `local_vc_study.R` | window variance-component scans (`indri_gwas_local()`): type-I error and power relative to SNP scans at matched genome-wide thresholds for multi-allelic and biallelic QTLs (~20 s per seed and scenario) | `INDRI_LOCAL_REPS`, `_N`, `_F`, `_M`, `_GEN`, `_NE`, `_WINDOW`, `_STEP`, `_H`, `_REFIT`, `_CORES`, `_TAG` |
| `epistasis_study.R` | `indri_epistasis()` on the LG/SM F3 genotypes: false positives with and without background epistasis, around QTL on and off the marker map, and power for each interaction (one process per seed) | seed and folder as arguments; `INDRI_EPI_P` |
| `gwas_gxe_calibration.R` | null genotype-by-sex scans under unmodelled background G×E (heteroscedastic residuals or polygenic G×E) | `INDRI_GWAS_STUDY_P`, `_SEEDS`, `_N_FAM`, `_M`, `_G`, `_CORES` |
| `shrinkage_G.R` | evaluates Schafer-Strimmer shrinkage of assembled genetic correlations toward zero, phenotypic correlations, or the mean correlation | `INDRI_SHRINK_K`, `_N_FAM`, `_SEEDS`, `_G`, `_CORES` |
| `ratones_G.R` | real-data analysis of `ratones` mice shipped with `stanimal` (329 mice, 35 skull traits, pedigree), comparing `G` against `P` | `INDRI_RATONES_ENGINE`, `_CORES`, `_ITER`, `_CHAINS`, `_LKJ`, `_BASIS`, `_SEED`, `_TAG` |
| `compare_engines.R` | compares `stanimal`, `sommer`, and `asreml` on a single simulated dataset against truth and each other | `INDRI_ENGINE_K`, `_CORES`, `_CORES_SOMMER`, `_CORES_ASREML`, `_S*`, `_SOMMER`, `_ASREML` |
| `engine_reml.R` | compares the built-in REML engine with `sommer` on identical data and subsets (runtime, uncertified blocks, agreement, error, interval width; <1 min per seed) | `INDRI_REML_K`, `_N`, `_H2`, `_LEVELS`, `_GAPS`, `_SEEDS` |
| `stanimal_priors.R` | compares the priors of the `stanimal` blocks (phenotypic or traits basis, LKJ 1 or 2) and `reml` over five simulated designs: `G` accuracy, coverage, scan calibration and power (one process per population and prior) | design, seed, prior and folder as arguments; `INDRI_PRIORS_ITER` |
| [`gwas_engines.R`](gwas_engines.R) | compares `reml` and `stanimal` for association mapping (`G` accuracy, scan calibration, and power) | `INDRI_GWAS_STUDY_P`, `_SEEDS`, `_N_FAM`, `_M`, `_REPS`, `_H`, `_G`, `_TAG`, `_CORES` |

Earlier benchmark scripts used to select package defaults (validation against
the full model, uncertainty coverage, block sizes, REML convergence, and
eigendecomposition timing) have been removed; their summaries remain in
[DEVELOPMENT.md](../DEVELOPMENT.md) and the scripts are preserved in git
history at `7b67eab`.

## Reading `six_traits.R`

- **Pair coverage:** every trait pair appears in multiple distinct subsets.
  `indri_subsets()` constructs subsets deterministically around pair coverage
  rather than random sampling so no pair is left unestimated.
- **Correlations:** estimates track true correlations in sign and magnitude,
  with slight shrinkage toward zero due to the block correlation prior at
  moderate sample sizes.
- **Minimum eigenvalue of `G`:** remains non-negative after
  `indri_project_psd()` projects the generally indefinite block average onto
  the positive semi-definite cone.
- **Genetic variances:** because `fit$G` is returned in the units of `Y`, its
  diagonal is directly comparable with the simulated variances.

## Reading `gwas.R`

- **Null variance ratio (`delta`):** values near 1 indicate that `G` and `E`
  from `fit_G()` match the scanned data. Because `delta` is re-estimated under
  the null, scale offsets leave the test calibrated, though values far from 1
  indicate a mismatch worth inspecting.
- **Genomic inflation:** values near 1 on null SNPs confirm that including `A`
  accounts for relatedness in the sample.
- **Test specificity:** the multi-trait joint test is strongest for pleiotropic
  effects across multiple traits, especially when effects oppose the trait
  correlations (`rs_pleio`); single-trait tests are stronger for a large
  effect restricted to one trait (`rs_one`), where the joint test spends 10
  degrees of freedom; the dominance test detects overdominant effects missed
  by additive coding (`rs_dom`).
- **Dominance estimability:** low minor allele frequencies yield rare minor
  homozygotes, making additive and dominance codings nearly collinear and
  inflating estimation variance.

## Adjusting runtime

```r
# Fewer subsets (faster, noisier): cover each pair in at least one subset.
fit_G(Y, A = A, min_cooccurrence = 1L, ...)

# Use a REML engine instead of the Bayesian sampler for faster fits at large N.
fit_G(Y, A = A, engine = "sommer", cores = 8)

# Run blocks in parallel; for stanimal, one chain per block allocates cores across blocks.
fit_G(Y, A = A, cores = 16, engine_args = list(chains = 1, refresh = 0))
```

Runtime is dominated by the subset fits. `cores` in `fit_G()` sets the total
process budget shared across concurrent blocks and, for `stanimal`, concurrent
chains within each block.
