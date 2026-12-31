# Genome-wide association scan with the assembled covariances

Tests each SNP for association with the traits in `Y`, either jointly
across all traits or separately per trait, using a linear mixed model
with relationship matrix `A` or a linear model. In multi-trait
mixed-model mode, the genetic and residual covariances `G` and `E` are
typically supplied from
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md), making
joint scans feasible for high-dimensional trait sets.

## Usage

``` r
indri_gwas(
  Y,
  genotypes,
  fit = NULL,
  G = NULL,
  E = NULL,
  A = NULL,
  X = NULL,
  snp_info = NULL,
  mode = c("multi_trait", "single_trait"),
  model = c("lmm", "lm"),
  single_trait_variance = c("reml", "fit"),
  delta = NULL,
  dominance = FALSE,
  gxe = NULL,
  adjust = c("none", "bonferroni", "effective"),
  n_permutations = 0L,
  fdr = NULL,
  seed = NULL,
  cores = 1L,
  chunk_size = 1000L,
  random = NULL,
  random_cov = NULL
)
```

## Arguments

- Y:

  Numeric matrix with individuals in rows and traits in columns,
  containing no missing values.

- genotypes:

  Numeric matrix with individuals in rows and SNPs in columns (typically
  0/1/2 dosages). Missing values are imputed with the SNP mean;
  monomorphic SNPs return `NA`.

- fit:

  An `indri_fit` object from
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)
  supplying `G` and `E`, or an `indri_fit_env` object from
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  for an environment-specific background.

- G, E:

  Genetic and residual covariance matrices in the units of `Y`, supplied
  directly instead of `fit` (matched to columns of `Y` by name when both
  are named). In the multi-trait LM, `E` overrides the residual
  covariance.

- A:

  Relationship matrix of the individuals; required when `model = "lmm"`.

- X:

  Full-rank fixed-effects design matrix able to represent a constant, as
  in [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md);
  defaults to an intercept. Population-structure principal components
  should be included here.

- snp_info:

  Optional data frame with one row per column of `genotypes` (for
  example `snp`, `chrom`, `pos`), carried into the output object.

- mode:

  `"multi_trait"` for one joint test per SNP, or `"single_trait"` for
  separate tests per SNP and trait.

- model:

  `"lmm"` (requiring `A`) or `"lm"`.

- single_trait_variance:

  For the single-trait LMM, `"reml"` fits each trait's variance ratio
  separately, whereas `"fit"` takes it from `G` and `E`.

- delta:

  Optional fixed variance ratio for LMMs: a scalar for multi-trait
  scans, or one value per trait for single-trait scans.

- dominance:

  Logical; if `TRUE`, fits a heterozygote dominance term alongside
  additive dosage (requires 0/1/2 genotype coding). See the Dominance
  section.

- gxe:

  Character vector naming columns of `X` whose interactions with each
  SNP's additive effect are fitted (factors enter via their indicator
  columns in `X`). See the Genotype-by-environment section.

- adjust:

  Single-trait multiple-testing adjustment across traits: `"bonferroni"`
  multiplies by `P`, and `"effective"` multiplies by
  [`indri_effective_tests()`](https://diogro.github.io/indri/reference/indri_effective_tests.md)
  computed on residuals after `X` (both capped at 1).

- n_permutations:

  Number of genotype permutations for empirical p-values (`0` by
  default). See the Permutations section.

- fdr:

  Optional target false discovery rate for determining `fdr_threshold`;
  if `n_permutations == 0`, 10 permutations are run (as in LiMMBo).

- seed:

  Optional seed for permutations; the caller's random state is restored
  afterwards.

- cores:

  Number of threads for the scan. Permutation runs use forked processes
  instead, except on Windows where each run uses the thread pool.
  Results are independent of `cores`.

- chunk_size:

  Number of SNPs rotated per batch.

- random:

  Optional extra random effects specified as a named list of factors or
  vectors aligned with `Y` (for example `list(nurse = nurse_id)`).
  Missing values are treated as unshared singleton levels. See the Extra
  random effects section.

- random_cov:

  Named list of trait covariance matrices corresponding to each term in
  `random` (in the units of `Y`, matched by name); defaults to
  `fit$random`.

## Value

An object of class `indri_gwas` containing `pvalues` (vector over SNPs,
or matrix of SNPs by traits), `a` (additive effects, SNPs by traits, in
the units of `Y` per allele), `delta`, `pvalues_adjust` and `n_tests`
(when adjusted), `snp_info`, `mode`, `model`, and `call`. With
`dominance = TRUE`, also `pvalues_dominance`, `d` (heterozygote
deviation from the homozygote midpoint), and `dominance_estimable`;
`pvalues_adjust` then adjusts the joint test. With `gxe`, also
`pvalues_gxe`, `gxe` (SNPs by traits by environments), `gxe_estimable`,
and `gxe_terms`; `pvalues_adjust` again adjusts the joint test. With
`random`, also `random_terms` (and `delta` multiplies `E`). With
permutations, `pvalues_empirical`, `qvalues_empirical`, and
`n_permutations`; with `fdr`, `fdr` and `fdr_threshold`.

## Models

For `N` individuals, `P` traits, and a single SNP vector `g`, the model
is `Y = X B + g beta' + U + Eps`. Each test profiles an overall variance
scale `sigma^2` and computes a likelihood-ratio statistic:

- multi-trait LMM:
  `vec(U + Eps) ~ N(0, sigma^2 (G (x) A + delta E (x) I))`, with `P`
  degrees of freedom. `G` and `E` specify the covariance structure,
  while the variance ratio `delta` is estimated once by REML under the
  null model and held fixed across SNPs. When `G` and `E` come from the
  same dataset, `delta` is typically near 1.

- multi-trait LM: `sigma^2 E (x) I`, with `P` degrees of freedom; `E`
  defaults to the residual covariance of `Y` after removing `X`.

- single-trait LMM: per trait, `sigma^2 (A + delta I)` with 1 degree of
  freedom; `delta` is fitted by REML under the null
  (`single_trait_variance = "reml"`) or set to `E[k, k] / G[k, k]`
  (`"fit"`).

- single-trait LM: ordinary least squares.

## Dominance

When `dominance = TRUE`, each SNP enters with both an additive dosage
(0/1/2) and a heterozygote indicator (1 for genotype 1, 0 for
homozygotes). `pvalues` then reports the joint test of both terms (2
degrees of freedom per trait), `pvalues_dominance` tests dominance
conditional on the additive effect (1 degree of freedom per trait), and
`a` and `d` store the additive and dominance effects from the joint
model. If a SNP has only two observed genotype classes, its dominance
indicator is collinear with dosage; it retains the additive-only test in
`pvalues`, receives `NA` for dominance outputs, and is marked `FALSE` in
`dominance_estimable`. Missing genotypes are imputed by the column mean
in each coding. The null variance ratio is estimated without SNP terms.

## Genotype-by-environment

When `gxe` is supplied, each SNP dosage `g` is additionally interacted
with each named column `e` of `X` (`g * e`), alongside the environment
main effects already present in `X`. `pvalues` then reports the joint
test of the main effect, interactions, and (if enabled) dominance, with
`P * (1 + n_gxe [+ 1])` degrees of freedom for `P` traits, while
`pvalues_gxe` tests the interactions conditional on the main effect (and
dominance). `a` stores the main effect (the SNP effect when all named
environment columns equal 0), and `gxe` stores the interaction effects
(SNPs by traits by environments). When `dominance = TRUE`, dominance
enters as a main effect only and `pvalues_dominance` tests it
conditional on the remaining terms. SNPs whose interactions are
non-estimable (for example, when all carriers occur in a single
environment) retain the main-effect test, receive `NA` interaction
outputs, and are marked `FALSE` in `gxe_estimable`. The default
covariance model excludes background genotype-by-environment terms such
as polygenic GxE or heteroscedastic residual variances.

## Environment-specific background

Passing a
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
object as `fit` allows the polygenic background to vary across levels of
a discrete environment: individuals `i` and `j` have genetic covariance
`A_ij G[(env_i), (env_j)]` plus `delta E[(env_i)]` when `i = j`.
Including this background removes inflation from polygenic GxE during
interaction scans. Because the resulting covariance does not factor as a
single Kronecker product, the scan applies a generalised
eigendecomposition once per connected component of `A`, remaining fast
for family-structured designs (block-diagonal `A`) but scaling cubically
in individuals times traits for dense `A`. `delta` is estimated by REML
as usual, and `single_trait_variance` does not apply.

## Extra random effects

Passing `random` adds extra random-effect terms (such as litter, nurse,
or cage) to the covariance:
`V = G (x) A + sum_r C_r (x) Z_r Z_r' + delta E (x) I`, where `Z_r` is
the incidence matrix of term `r` and `C_r` is its trait covariance (from
`fit$random` of
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) fitted
with the same terms, or via `random_cov`). Omitting a shared environment
confounds it with relatedness, whereas fitting it as fixed dummies
discards between-family information when each level coincides with a
single family (for example, in whole-litter cross-fostering designs,
dummies absorb family means and roughly half of the genotype variance).

The scan preserves the eigendecomposition of `A` and the whitening of
`G` relative to `E`, incorporating random terms through a Woodbury
low-rank update of width `P sum_r L_r` (`L_r` levels) without forming
the full `NP x NP` covariance matrix. Each SNP incurs `O(N P sum_r L_r)`
additional cost, and each REML evaluation of `delta` requires one
Cholesky factorisation of that width. `G`, `C_r`, and `E` specify the
covariance shape, `delta` scales `E` (fitted by REML under the null or
supplied directly), and the overall scale is profiled. In
`mode = "single_trait"`, each trait uses its diagonal entries from `G`,
`E`, and `C_r`, with `delta` still scaling `E` (so `delta = 1` preserves
the fitted ratios under `single_trait_variance = "fit"`, differing from
the no-random case where `delta = E / G`). With an environment-specific
`fit`, the covariances are those of the character states (from
`fit_G_env(random = )`), and individuals that share a level join the
same component, which makes the eigendecompositions larger.

Variance components are held fixed at their null-model values across
SNPs (as in EMMAX and GEMMA's approximate tests), so estimating them
under the same random-effect specification keeps `delta` near 1.

## Permutations

When `n_permutations > 0`, genotype rows are permuted across individuals
and the scan is repeated while holding the observed null variance ratio
fixed. `pvalues_empirical` is calculated as
`(1 + #{permuted p <= observed p}) / (n_permutations + 1)` per SNP (and
per trait in single-trait mode); with `dominance = TRUE` it corresponds
to the joint test.

Permutations also provide a permutation-based false discovery rate
estimate per SNP (using each SNP's smallest adjusted p-value in
single-trait mode, or raw p-value when `adjust = "none"`): at threshold
`t`,
`FDR(t) = (mean # permuted p <= t per permutation) / (# observed p <= t)`.
`qvalues_empirical` reports the smallest `FDR(t)` over thresholds at or
above each SNP's p-value, and when `fdr` is specified, `fdr_threshold`
returns the largest observed p-value satisfying `FDR(t) <= fdr` (`NA` if
none). (By contrast, LiMMBo's "empirical FDR" returned the
`fdr`-quantile of permuted p-values, which lies near `fdr` itself rather
than estimating the false discovery rate.) Permutations are drawn in the
main process (`set.seed(seed)` followed by `n_permutations` calls to
`sample.int(N)`), so results are independent of `cores`.

**Relatedness.** Permuting genotypes across individuals assumes
exchangeability, breaking the correlation between genotypes and
relatedness accounted for by the mixed model. Following LiMMBo,
empirical p-values provide a diagnostic reference alongside analytic
mixed-model p-values in structured samples.

Diagonalising the covariance once (eigenvectors of `A`, then `G`
relative to `E`) reduces scan cost to one `N x N` genotype rotation plus
`O(N P)` operations per SNP.

## References

Meyer, H. V., Casale, F. P., Stegle, O., and Birney, E. (2018). LiMMBo:
a simple, scalable approach for linear mixed models in high-dimensional
genetic association studies. bioRxiv, preprint.
[doi:10.1101/255497](https://doi.org/10.1101/255497)

## See also

[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md),
[`indri_effective_tests()`](https://diogro.github.io/indri/reference/indri_effective_tests.md)
