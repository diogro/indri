# Using indri — guide for agents

`indri` estimates the additive genetic covariance matrix **G** (traits ×
traits) for trait counts where fitting a single multivariate animal
model is too slow or poorly conditioned. Following LiMMBo, it fits small
animal models across overlapping trait subsets and reassembles the
estimates into one positive semi-definite matrix. The assembled `G` and
residual covariance `E` are then used in genome-wide association scans.
`G`, `E`, and all effect estimates are returned in the **units of `Y`**.

This file summarises the package interface, return objects, and
empirical accuracy for users and agents running analyses with `indri`.
Worked examples are in `README.md` and `vignettes/` (rendered at
<https://diogro.github.io/indri/>). Package internals, development
commands, and the full simulation tables behind the figures cited here
live in `DEVELOPMENT.md`.

## Quick decision table

| Goal | Call |
|----|----|
| `G` for many traits | `fit_G(Y, X, A)` |
| A posterior of `G`, or a small sample | `fit_G(Y, X, A, engine = "stanimal")` (slow; needs CmdStan) |
| A litter, nurse or cage effect next to `G` | `fit_G(..., random = list(litter = litter))` |
| One full model of a few traits, no subsets | `fit_G(..., subsets = matrix(1:K, 1), assembly = "average")` |
| `G` within and between sexes or other environments | `fit_G_env(Y, env, X, A)` (experimental) |
| One joint test per SNP across all traits | `indri_gwas(Y, genotypes, fit = fit, A = A, X = X)` |
| One test per SNP and trait | `indri_gwas(..., mode = "single_trait", adjust = "effective")` |
| Additive and dominance effects | `indri_gwas(..., dominance = TRUE)` |
| SNP-by-environment interaction | `indri_gwas(..., gxe = "sex")`, with a [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md) fit as `fit` |
| A scan with a litter or nurse effect | `indri_gwas(..., fit = fitr, random = list(litter = litter))` |
| Founder haplotypes of a multi-parent cross | `indri_gwas_haplotypes(Y, haplotypes, fit = fit, A = A)` |
| Variance from local haplotype sharing, window by window (cLDLA; experimental) | `indri_gwas_local(Y, haplotypes, fit = fit, A = A, snp_info = info)` |
| Epistasis: chosen SNPs against the genome (experimental) | `indri_epistasis(Y, genotypes, fit = fit, A = A, X = X, snps = hits, snp_info = info)` |
| Epistasis: all pairs of SNPs (experimental) | `indri_epistasis(Y, genotypes, fit = fit, A = A, X = X, snp_info = info, cores = 8)` |
| Many marker terms estimated jointly | `indri_gls(Y, X, fit = fit, A = A)` |
| GEMMA’s tests, with LOCO | `indri_gemma(Y, genotypes, loco = TRUE)` |
| `G` implied by mapped loci | `indri_locus_G(scan, genotypes = genotypes)` |
| The few dimensions of genotype-phenotype association | `indri_mgp(Y, genotypes, X = X, n_components = 80, n_permutations = 999, cv = 10)` |
| Build `Y`, `X` and `A` from a formula and a pedigree | [`stanimal::animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.html) |

## The interface

``` r

fit_G(Y, X = NULL, A, s = NULL, min_cooccurrence = NULL, subsets = NULL,
      engine = "reml", engine_args = list(), random = NULL,
      assembly = c("ls", "average"), weights = c("none", "inverse_variance"),
      missing = c("model", "complete_block"), spread = c("mixture", "average"),
      cores = NULL, n_draws = 1000L, seed = NULL,
      progress = getOption("indri.progress", interactive()))

fit_G_env(Y, env, X = NULL, A, engine = "sommer", ...)

indri_gwas(Y, genotypes, fit = NULL, G = NULL, E = NULL, A = NULL, X = NULL,
           snp_info = NULL, mode = c("multi_trait", "single_trait"),
           model = c("lmm", "lm"), single_trait_variance = c("reml", "fit"),
           delta = NULL, dominance = FALSE, gxe = NULL,
           adjust = c("none", "bonferroni", "effective"),
           n_permutations = 0L, fdr = NULL, seed = NULL, cores = 1L,
           chunk_size = 1000L, random = NULL, random_cov = NULL)
```

`Y` is a numeric matrix (individuals × traits), `A` a relationship
matrix matched to `Y` by row name, and `X` a design with full column
rank that can represent a constant (an intercept, or every level of a
factor); it defaults to an intercept.
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) refuses
an `X` without a constant, because the engines would otherwise fit
different models.

### Return value of `fit_G()`

| slot | description |
|----|----|
| `G`, `corrG`, `sigma_G` | assembled estimate (`G` and `sigma_G` in the units of `Y`) |
| `G_draws`, `corrG_draws` | assembled draws (traits × traits × draws) for per-entry intervals |
| `G_bar` | average of the subset estimates before PSD projection |
| `E`, `E_bar` | residual covariance used by scans (residual covariance of `Y` after `X` minus `G`, eigenvalue-floored), and average of the block residual covariances |
| `random` | when `random` is set, trait covariance for each extra random term (also subtracted from `E`) |
| `subsets`, `s`, `min_cooccurrence`, `coverage`, `counts` | fitted trait subsets and pairwise coverage counts |
| `diagnostics` | `converged`, `max_rhat`, `n_unconverged`, and `unconverged` (listed by trait) |
| `blocks` | raw subset fits on the internal standardised scale |
| `y_mean`, `y_sd` | means and standard deviations used for internal standardisation |

[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html), and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods are
available for fits and scans (`plot(scan)` draws a Manhattan plot,
`plot(scan, type = "qq")` draws a QQ plot, and `as.data.frame(scan)`
returns one row per SNP).

## Choosing an engine

| engine | estimator | uncertainty | notes |
|----|----|----|----|
| `"reml"` (default) | REML (built in) | normal draws from each block’s sampling covariance | matches `sommer` and `asreml`; fastest unless `A` has a sparse inverse with many gaps or random-effect levels; supports gaps and `random` |
| `"stanimal"` | posterior mean, priors on the axes of `P`, `lkj_prior = 2` | posterior draws | lower error when genetic correlations are weak; slowest; requires CmdStan |
| `"sommer"` | REML | normal draws from each block’s sampling covariance | fast; supports gaps and `random` |
| `"asreml"` | REML | normal draws from each block’s sampling covariance | fast; requires one licence seat per worker; supports `random` |
| `"wombat"` | REML (WOMBAT program) | normal draws from each block’s sampling covariance | Linux and Windows only |

- Use one engine per fit: estimands differ (posterior mean under a prior
  versus REML), so blocks are never combined across engines.
- In simulations with 10 to 30 traits and 300 individuals, correlations
  between estimated and true genetic correlations were 0.95-0.97 for
  `stanimal` and 0.93-0.94 for the REML engines (which agreed with each
  other within ~0.01). In a later comparison at 10 and 30 traits,
  `"reml"` and `stanimal` had equal accuracy for strong genetic
  correlations, while `stanimal` achieved lower error for weak
  correlations.
- For association scans, the default `"reml"` engine is calibrated and
  yielded 2-3 percentage points higher power than `stanimal` at 300
  individuals and 10 traits.
- Runtime of a `"reml"` block grows with the cube of its missing cells
  plus its traits times random-effect levels. With a dense genomic `A`,
  `"reml"` was 40 to 800 times faster than `sommer` at 300 and 600
  individuals; with a sparse pedigree inverse, `sommer` became faster
  once those extra columns approached half the number of records.
- `"asreml"` launches two workers by default (matching a standard
  two-process licence). Set `cores = 1` with a single-seat licence, and
  avoid loading `asreml` in the calling session because loading checks
  out a seat.
- `cores` specifies a total process budget across blocks and chains.
  Each `stanimal` block uses one process per chain, so `cores = 4` with
  four chains runs one block at a time.
- Set BLAS thread caps before starting R for parallel runs
  (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`);
  setting them inside R takes effect too late and can oversubscribe
  workers.

## Defaults, and when to change them

By default, blocks hold up to four traits (`s = min(floor(sqrt(K)), 3)`,
with each subset spanning up to `2 (s - 1)` traits). Every trait pair
appears in at least one block for REML engines and in three distinct
blocks for `stanimal`. Weights are equal, assembly uses least-squares
PSD projection, and draws are combined as a mixture. Empirical findings
behind these defaults (details in `DEVELOPMENT.md`):

- **Block size:** six-trait `stanimal` blocks increased shrinkage and
  lowered interval coverage; REML engines gained little accuracy
  relative to the two- to five-fold increase in runtime.
- **Prior of the `stanimal` blocks:** `stanimal`’s own default,
  `prior_basis = "phenotypic"` with `lkj_prior = 2` (needs
  `stanimal >= 0.10.0`). It shrinks `G` toward the shape of the
  phenotypic covariance. Over 70 simulated populations of 10 traits it
  had a lower error of `G` than LKJ(1) on the traits, the earlier
  default, in 56, with coverage of 0.95. Association scans did not
  depend on the prior.
- **When to doubt that prior:** it is the worse choice when `G` and `P`
  differ in shape. With a strong axis in `E` only (a shared
  environmental or technical factor), it pulled genetic correlations up
  by 0.15 and coverage fell to 0.90. If you suspect this, refit with
  `engine_args = list(prior_basis = "traits")`, which then uses
  `lkj_prior = 1`, or compare with `"reml"`.
- **Fallback to the traits:** blocks with a pair of traits never
  observed together (all blocks of
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)),
  and other `stanimal` models, use priors on the traits with
  `lkj_prior = 1`.
- **Non-converged REML blocks:** these are reported in `fit$diagnostics`
  rather than refitted. They correspond to uncertified optima for
  difficult pairs (strong correlations or boundary estimates) and showed
  accuracy comparable to certified blocks; refitting did not improve
  them.

## Reading the uncertainty

- **Per-entry intervals only:** draws are pooled across dependent
  overlapping blocks and should be used for marginal intervals on single
  covariances or correlations
  (`apply(fit$corrG_draws, 1:2, quantile, c(0.025, 0.975))`). Because
  individual mixed draws need not be positive semi-definite, avoid
  computing whole-matrix summaries (eigenvalues, integration, selection
  responses) per draw.
- **Empirical coverage:** at nominal 95%, intervals covered true
  correlations 96-98% of the time for REML engines (mildly conservative)
  and 95-96% for `stanimal` under default settings.
- **Keep `spread = "mixture"`:** averaging independent block draws
  narrows intervals by roughly the square root of pair coverage (40%
  empirical coverage at nominal 95% in simulations).
- **Shrinkage of strong correlations:** in 35-trait simulations, the
  slope of estimated on true correlations was 0.93 (`sommer`) and 0.85
  (`stanimal`), reducing eigenvalue variance of `corrG` to 0.83 and 0.74
  of the true value.
- **Noise under weak structure:** when true correlations are small and
  `K` is large relative to `N` (35 to 100 traits on 300 individuals),
  relative error in `corrG` exceeded 1 and integration was overstated
  two- to four-fold. No shrinkage option is currently exposed because
  the tested intensity overshrank strongly structured matrices. Compare
  per-entry interval widths against the spread of estimates before
  interpreting a matrix.

## Missing data

Place `NA` values directly in `Y`. Under the default
`missing = "model"`, all engines retain each individual’s observed
traits. `missing = "complete_block"` drops incomplete individuals prior
to subsetting and widens standard errors (29% wider versus 7% under
`"model"` with 15% missingness in simulations). Accuracy of the
assembled `G` when missingness varies strongly across traits has not yet
been benchmarked; pair `coverage` does not reflect per-trait sample
sizes. Association scans require a complete `Y`.

## Association scans

Each test is a likelihood ratio in a model whose covariance is
diagonalised once, giving a cost of one `N × N` genotype rotation plus
`O(N P)` operations per SNP. Mixed models require `A`, and the
multi-trait LMM requires `G` and `E` (via `fit` or directly).
`genotypes` is an individuals × SNPs matrix (0/1/2); missing genotypes
are mean-imputed, and monomorphic SNPs return `NA`.

| `mode`, `model` | test per SNP | covariance |
|----|----|----|
| `"multi_trait"`, `"lmm"` (default) | joint, `P` degrees of freedom | `G ⊗ A + δ E ⊗ I` |
| `"multi_trait"`, `"lm"` | joint | `E ⊗ I` |
| `"single_trait"`, `"lmm"` | one per trait | `A + δ I` per trait |
| `"single_trait"`, `"lm"` | one per trait | ordinary least squares |
| either `"lmm"`, with `random` | as above | plus `Σ C_r ⊗ Z_r Z_r'` |

A scan returns `pvalues` (per SNP or SNP × trait), `a` (additive effects
in the units of `Y` per allele), `delta`, and `snp_info`, plus
option-specific slots: `pvalues_dominance`, `d`, `dominance_estimable`;
`pvalues_gxe`, `gxe`, `gxe_estimable`; `pvalues_adjust`, `n_tests`; and
`pvalues_empirical`, `qvalues_empirical`, `fdr_threshold`.

Key empirical findings:

- **Calibration:** with `indri`’s estimated `G` and `E` at 10 and 30
  traits (`N = 500`), mixed-model genomic inflation was 0.98-0.99 with
  type-I error slightly below nominal, whereas linear models ignoring
  relatedness showed inflation of 1.2-1.5.
- **Inspect `scan$delta`:** `G` and `E` specify covariance shape while
  `δ` is re-estimated under the null. Values near 1 indicate agreement
  between the supplied covariances and the scanned data; values far from
  1 indicate a mismatch, although the test remains calibrated.
- **High `K / N` is conservative:** at 100 traits and 300 individuals,
  the multi-trait test rejected at 1% of its nominal rate because `G` is
  noise-dominated. P-value ranking was preserved, but absolute p-values
  are uncalibrated.
- **Power:** the joint test outperformed single-trait tests across all
  simulated effect patterns, with the largest gain when SNP effects
  opposed the phenotypic correlation. Bonferroni and effective-tests
  adjustments achieved similar single-trait power.
- **Fixed variance components:** scans condition on point estimates of
  `G` and `E` without propagating their estimation uncertainty.
- **Permutations:** permuting across relatives disrupts pedigree
  structure, so empirical p-values serve as a diagnostic reference
  alongside analytic mixed-model p-values.

### Shared environment (`random`)

When a factor such as litter, nurse, or cage groups related individuals,
pass it as a random term in both `fit_G(random = )` and
`indri_gwas(random = )` (covariances are read from `fit$random` or
`random_cov`). On simulated litters coinciding with full-sib families:

| litter        | lambda | type-I at 0.05 | genetic correlation (true 0.37) |
|---------------|--------|----------------|---------------------------------|
| random        | 1.00   | 0.051          | 0.36                            |
| ignored       | 1.00   | 0.051          | -0.17                           |
| fixed dummies | 1.19   | 0.083          | 0.14                            |

Omitting litter left the test calibrated but inflated `G` roughly
threefold; fixed dummies absorbed family means, inflated test
statistics, and reduced power. `random` requires the `reml`, `sommer`,
or `asreml` engine in
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) and
cannot currently be combined with `dominance`, `gxe`, permutations,
`fdr`, or a
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
object in
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).

### Genotype by environment

Setting `gxe = "sex"` (or any column names of `X`) adds
SNP-by-environment interaction terms, with `pvalues` testing main plus
interaction effects and `pvalues_gxe` testing interactions conditional
on the main effect. Unmodelled polygenic G×E inflates the interaction
test (`lambda` ~1.15). Passing a
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
object as `fit` removes this inflation but leaves the test conservative
(`lambda` 0.91-0.99), because
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
currently underestimates cross-environment genetic correlations
(approximately 0.85 when the truth is 1).
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
should be labelled experimental when reporting results.

### Epistasis

[`indri_epistasis()`](https://diogro.github.io/indri/reference/indri_epistasis.md)
tests four interactions per pair of SNPs, given the additive and
dominance effects of both: `aa`, `ad`, `da` and `dd`, together
(`p_joint`) and each given the others.

- **Pass `snp_info` with `chrom`.** Pairs on the same chromosome are
  then left out. A QTL with dominance makes the SNPs around it look
  epistatic (up to 87% of `aa` tests at p \< 0.05 for flanking markers,
  6% with an additive QTL), and a low `r2` does not protect against it.
  To test linked SNPs, put the known QTL (dosage and heterozygote
  indicator) in `X`.
- **Keep `dominance = TRUE`.** Without it, the false signal around a
  dominant QTL is much stronger.
- **Prefer `snps = hits` to all pairs** when there are known QTL: far
  fewer tests, all exact.
- **Correct for all pairs tested** (`scan$n_pairs`), not for the pairs
  returned, and for the five tests per pair if you read all of them. In
  single-trait mode, also for the number of traits.
- Rare genotypes: an interaction needs `min_count` individuals in each
  cell of its table, so with rare alleles most pairs are tested for `aa`
  only.
- **Pass `random`** (litter, nurse) when the fit has it: `fit$random`
  gives the covariances, and the scan warns if the levels are missing.
- Not available:
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  fits, permutations.

### Dominance, haplotypes, and GEMMA

- `dominance = TRUE` requires 0/1/2 genotypes with all three classes
  present; SNPs with two classes retain the additive test and receive
  `NA` for dominance outputs.
- [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
  tests multi-parent founder dosages jointly at each position (`F - 1`
  degrees of freedom per trait) and returns an `indri_gwas` object with
  founder effects centred on the unweighted founder mean.
- [`indri_gemma()`](https://diogro.github.io/indri/reference/indri_gemma.md)
  wraps the GEMMA executable (`options(indri.gemma = <path>)`) using
  isolated temporary directories per run so parallel calls are safe.
- [`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md)
  maps `a` and `d` (or founder effects) to the implied additive and
  dominance covariance matrices, decomposing `G` into genic and LD
  components plus per-locus contributions.

### Multivariate genotype-phenotype mapping

[`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
(Mitteroecker, Cheverud and Pavlicev 2016) uses a single SVD to
summarise marker-by-trait associations as orthogonal pairs of latent
variables (`Za` and `Yb`), testing each dimension sequentially by
permutation. It is an exploratory decomposition without a mixed model or
per-SNP tests.

- `approach = "variance"` (default; reduced-rank regression) maximises
  the genetic variance of `Yb` and decomposes
  `G_markers = Y'Z(Z'Z)^-1 Z'Y / df`. Other options are `"effect"`,
  `"heritability"` (canonical correlation), and `"covariance"` (PLS).
- **Selecting `n_components`:** approaches other than `"covariance"`
  invert `Z'Z`. With 353 markers plus dominance on 1521 LG/SM mice, 80
  components captured 75% of genotype variation; 10-fold `r2_cv`
  plateaued at 80-160 components for dimension 1 and dropped to zero for
  dimension 2 at 320. The first `b` vector remained stable (cosine \>=
  0.99) from 20 to 320 components, whereas `a` varied substantially.
  Retaining all components when columns approach sample size produces a
  trivial perfect in-sample fit and triggers a warning; always report
  `r2_cv` alongside `r2`.
- Set `scale = TRUE` when traits have different units so `b` has unit
  length.
- `X` is partialled out of both `Y` and genotypes. Supplying `A` enables
  the GLS variant using `A` directly (`A + delta I` represents
  phenotypic covariance among relatives, whereas `A` alone removes all
  sib sharing). On the LG/SM organ weights, both preserved dimension
  directions (cosines \>= 0.97).
- **Sequential testing:** unlike the paper’s comparison of the `k`-th
  observed singular value to the `k`-th permuted value—which inflated
  false positives after a strong first dimension (21% at 0.05 on a null
  second dimension, versus 3% sequentially; see
  [`?indri_mgp`](https://diogro.github.io/indri/reference/indri_mgp.md))—[`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
  projects out earlier directions before permuting. P-values therefore
  differ from the paper’s.
- Unrestricted permutations assume exchangeability; `strata = family`
  restricts permutations within families to test segregation among sibs.
- With six heritable traits and 1521 LG/SM F3 mice (80 components), all
  six dimensions were statistically significant under both unrestricted
  and within-family tests, while `r2_cv` stayed positive for the first
  four. Inspect `fraction` and `r2_cv` to judge practical
  dimensionality.
- The *Multivariate genotype-phenotype mapping* vignette reproduces the
  paper’s analyses on `lgsm_f3`. The original Dryad deposit is
  unsuitable because its weight and tail-length columns are misaligned
  with mouse IDs (`DEVELOPMENT.md`).

## Anti-patterns

- **Do not compute eigenvalues, integration, or selection responses per
  draw** of `G_draws`; mixed draws are pointwise only.
- **Do not multiply `fit$G` by trait standard deviations.** Since
  version 0.2.0, `G` is already in the units of `Y`; only `blocks`
  remain standardised.
- **Do not enter litter or nurse as fixed dummies** when levels coincide
  with families.
- **Do not lengthen MCMC chains for an `Rhat` warning** before trying a
  stronger `lkj_prior`.
- **Do not report calibrated p-values from a multi-trait scan** when `G`
  is estimated from ~100 traits on ~300 individuals.
- **Do not average block draws** (`spread = "average"`) to obtain
  narrower intervals.
- **Do not wrap `fit_G(..., engine = "stanimal")` in `mclapply()`.**
  Forked children conflict with `cmdstanr` and fail silently.

## Where to look next

- `README.md`: overview and runnable examples.
- `vignettes/`: five LG/SM growth-trait analyses (`lgsm_f3`,
  `lgsm_genotypes`, `lgsm_A`) covering `G` estimation, genome scans,
  locus-implied `G`, genotype-by-sex scans, and epistasis, plus the
  [`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
  vignette on organ and body weights.
- `examples/`: calibration and power scripts (indexed in
  `examples/README.md`).
- [`?fit_G`](https://diogro.github.io/indri/reference/fit_G.md),
  [`?indri_gwas`](https://diogro.github.io/indri/reference/indri_gwas.md),
  [`?fit_G_env`](https://diogro.github.io/indri/reference/fit_G_env.md),
  [`?indri_locus_G`](https://diogro.github.io/indri/reference/indri_locus_G.md),
  [`?indri_mgp`](https://diogro.github.io/indri/reference/indri_mgp.md):
  argument-level documentation.
- `DEVELOPMENT.md`: maintainer reference covering architecture, engine
  contract, simulation tables, and open issues.
