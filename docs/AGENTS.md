# Using indri — guide for agents

`indri` estimates the additive genetic covariance matrix **G** (traits ×
traits) for trait counts where one multivariate animal model is too slow
or too poorly conditioned. It fits a small animal model on many
overlapping trait subsets and reassembles the estimates into one
positive semi-definite matrix (LiMMBo’s idea). The assembled `G`, with a
residual covariance `E`, then drives genome-wide association scans. `G`,
`E` and every effect are returned in the **units of `Y`**.

This file is the interface guide: what to call, what comes back, and
what the measurements say about how far to trust it. It is written for
anyone *using* the package. Worked examples are in `README.md` and the
vignettes (`vignettes/`, rendered at <https://diogro.github.io/indri/>);
if you are changing the package itself, read `DEVELOPMENT.md`, which
also holds the studies behind every number quoted here.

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

### What `fit_G()` returns

| slot | what it is |
|----|----|
| `G`, `corrG`, `sigma_G` | the assembled estimate (`G` and `sigma_G` in the units of `Y`) |
| `G_draws`, `corrG_draws` | assembled draws (traits × traits × draws), for per-entry intervals |
| `G_bar` | the average of the blocks before the PSD projection |
| `E`, `E_bar` | the residual covariance the scans use (residual covariance of `Y` after `X` minus `G`, kept well conditioned), and the average of the block residual covariances |
| `random` | with `random =`: each extra term’s trait covariance; `E` has them removed |
| `subsets`, `s`, `min_cooccurrence`, `coverage`, `counts` | the trait subsets fitted, and how many covered each pair |
| `diagnostics` | `converged`, `max_rhat`, `n_unconverged`, `unconverged` (blocks, by trait) |
| `blocks` | the raw block fits, on the internal standardised scale |
| `y_mean`, `y_sd` | that standardisation |

[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) work on a fit,
and on a scan (`plot(scan)` is a Manhattan plot,
`plot(scan, type = "qq")` a QQ plot; `as.data.frame(scan)` gives one row
per SNP).

## Choosing an engine

| engine | estimator | uncertainty | notes |
|----|----|----|----|
| `"reml"` (default) | REML (built in) | normal draws from each block’s sampling covariance | same estimates as sommer and asreml; the fastest unless `A` has a sparse inverse and there are many gaps or levels; takes gaps and `random` |
| `"stanimal"` | posterior mean, `lkj_prior = 1` | posterior draws | more accurate when the genetic correlations are weak; slowest by far; needs CmdStan |
| `"sommer"` | REML | normal draws from each block’s sampling covariance | fast; takes gaps and `random` |
| `"asreml"` | REML | the same | fast; a licence seat per worker; takes `random` |
| `"wombat"` | REML (the WOMBAT program) | the same | Linux and Windows only |

- One engine per fit: the estimands differ (a posterior mean under a
  prior against REML), so blocks are never mixed across engines.
- On simulations at 10 to 30 traits and 300 individuals, the correlation
  of the estimated genetic correlations with the truth was 0.95-0.97 for
  stanimal and 0.93-0.94 for the REML engines, which agree with each
  other to about 0.01. In a later comparison at 10 and 30 traits the
  `"reml"` and stanimal estimates were equally accurate when the genetic
  correlations were strong, and stanimal’s error was smaller when they
  were weak.
- For scans use the default. With 300 individuals and 10 traits, scans
  with the `"reml"` estimates were calibrated and had 2 to 3 points more
  power than with stanimal’s.
- The cost of a `"reml"` block grows with the cube of its gaps plus its
  traits times the levels of the random terms. With a genomic `A` it was
  40 to 800 times faster than sommer at 300 and 600 individuals. With a
  pedigree whose inverse is sparse, sommer was faster once those columns
  neared half the number of records.
- asreml runs two workers by default, because a standard licence allows
  two processes on one machine. Use `cores = 1` with a single seat, and
  do not load asreml in the session that calls
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md):
  loading takes a seat.
- `cores` is a budget of processes, not a number of workers: a stanimal
  block uses one core per chain, so `cores = 4` with four chains runs
  one block at a time.
- Before anything parallel, cap the BLAS threads in the environment that
  starts R:
  `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`. Setting
  them inside R is too late, and each worker otherwise starts hundreds
  of threads.

## Defaults, and when to change them

Blocks hold up to four traits (`s = min(floor(sqrt(K)), 3)`; a subset
holds up to `2 (s - 1)` traits). Every pair of traits is in at least one
block for the REML engines and in three distinct ones for stanimal.
Weights are equal, the assembly is a least-squares projection onto
positive semi-definite matrices, and draws are assembled as a mixture.
Each of these was measured against its alternatives (`DEVELOPMENT.md`);
the ones worth knowing:

- **Larger blocks do not help.** Six-trait stanimal blocks shrank the
  correlations and their intervals undercovered; the REML engines gained
  nothing for two to five times the cost.
- **`lkj_prior = 1` for stanimal blocks**, not stanimal’s own default of
  2, which shrank the correlations more. The exception is thin data: on
  35 skull traits of 329 mice, a third of the blocks had split-Rhat
  above 1.05 under LKJ 1 and longer chains did not change that. When
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) warns
  about Rhat or divergent transitions, raise the prior
  (`engine_args = list(lkj_prior = 2)`) and do not lengthen the chains.
- **Non-converged REML blocks are reported, not refitted.** They are
  uncertified optima of hard pairs (strong correlations, boundaries), as
  accurate as the rest, and no refit improved them. Read
  `fit$diagnostics`.

## Reading the uncertainty

- **Intervals are per entry.** The draws are assembled from blocks that
  share traits and data. Use them for intervals on single covariances
  and correlations
  (`apply(fit$corrG_draws, 1:2, quantile, c(0.025, 0.975))`), never for
  functions of the whole matrix (eigenvalues, integration, responses to
  selection): a mixed draw need not be positive semi-definite.
- **Report the measured coverage, not “95%”.** At nominal 95% the
  intervals covered the true correlations 0.96-0.98 of the time for the
  REML engines (slightly conservative) and 0.95-0.96 for stanimal at the
  defaults.
- **Leave `spread = "mixture"`.** Averaging the block draws is
  overconfident by about the square root of the number of blocks per
  pair: 40% coverage where 95% was asked.
- **Strong correlations are shrunk.** The slope of estimate on truth was
  0.93 (sommer) and 0.85 (stanimal) at 35 traits, so integration (the
  eigenvalue variance of `corrG`) came out at 0.83 and 0.74 of the
  truth’s. With a strong genetic structure indri understates
  integration.
- **With a weak structure the estimate is mostly noise.** When the true
  genetic correlations are small and K is large for N (35 to 100 traits,
  300 individuals), the relative error of `corrG` exceeded 1 and
  integration was *overstated* two to four times. No shrinkage option is
  offered: the one tried overshrank strong structure. Compare the width
  of the per-entry intervals with the spread of the estimates before
  interpreting a matrix.

## Missing data

Put the `NA`s in `Y`. Every engine keeps an individual’s observed traits
(`missing = "model"`, the default); `"complete_block"` drops incomplete
individuals and costs information (29% wider standard errors against 7%,
with 15% of values missing). Not yet measured: the assembled `G` when
traits have very unequal gaps. A trait with many gaps is weakly
estimated in every block it enters, and `coverage` does not show that.
The scans need a complete `Y`.

## Association scans

Every test is a likelihood ratio in a model whose covariance is
diagonalised once, so a scan costs one `N × N` rotation of the genotypes
plus `O(N P)` per SNP. The mixed models need `A`; the multi-trait one
needs `G` and `E`, from `fit` or given directly. `genotypes` is an
individuals × SNPs matrix (0/1/2); missing genotypes are replaced by the
SNP’s mean, and monomorphic SNPs get `NA`.

| `mode`, `model` | test per SNP | covariance |
|----|----|----|
| `"multi_trait"`, `"lmm"` (default) | joint, `P` degrees of freedom | `G ⊗ A + δ E ⊗ I` |
| `"multi_trait"`, `"lm"` | joint | `E ⊗ I` |
| `"single_trait"`, `"lmm"` | one per trait | `A + δ I` per trait |
| `"single_trait"`, `"lm"` | one per trait | ordinary least squares |
| either `"lmm"`, with `random` | as above | plus `Σ C_r ⊗ Z_r Z_r'` |

A scan returns `pvalues` (per SNP, or SNP × trait), `a` (additive
effects in the units of `Y` per allele), `delta`, `snp_info`, and with
the matching option `pvalues_dominance`, `d`, `dominance_estimable`;
`pvalues_gxe`, `gxe`, `gxe_estimable`; `pvalues_adjust`, `n_tests`;
`pvalues_empirical`, `qvalues_empirical`, `fdr_threshold`.

What the measurements say:

- **The mixed models are calibrated; the linear models are not.** With
  indri’s `G` and `E` at 10 and 30 traits (N = 500) the genomic
  inflation factor was 0.98-0.99 and the type-I rate slightly below
  nominal; the linear models, which ignore relatedness, ran at 1.2-1.5.
- **Check `scan$delta`.** `G` and `E` set the shape of the covariance
  and the ratio `δ` is refitted under the null. It is near 1 when they
  describe the data scanned; far from 1 means they do not, though the
  test stays calibrated.
- **K close to N is very conservative.** At 100 traits and 300
  individuals the multi-trait test ran at 1% of its nominal rate,
  because the assembled `G` is noise-dominated there. It kept its power
  ranking, but do not read its p-values as calibrated.
- **The joint test is the more powerful one** in every effect pattern
  simulated, most when a SNP’s effects run against the phenotypic
  correlations. Bonferroni and the effective-tests adjustment gave
  nearly the same power for the single-trait tests.
- **The scans condition on the point estimates** of `G` and `E`; their
  uncertainty is not propagated.
- **Permutation p-values are a check, not the answer**: permuting across
  relatives ignores their relatedness.

### A shared environment: `random`

When a level of a litter, nurse or cage groups relatives, enter it as a
random term in both steps, `fit_G(random = )` and
`indri_gwas(random = )` (the scan takes the covariances from
`fit$random`, or from `random_cov`). On simulated litters that were each
one full-sib family:

| litter        | lambda | type-I at 0.05 | genetic correlation (true 0.37) |
|---------------|--------|----------------|---------------------------------|
| random        | 1.00   | 0.051          | 0.36                            |
| ignored       | 1.00   | 0.051          | -0.17                           |
| fixed dummies | 1.19   | 0.083          | 0.14                            |

Ignoring the litter kept the test calibrated but made `G` three times
too large; dummies absorbed the family means, inflated the test and lost
power. `random` needs the reml, sommer or asreml engine in
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md), and in a
scan does not combine with `dominance`, `gxe`, permutations, `fdr` or a
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
fit.

### Genotype by environment

`gxe = "sex"` (any columns of `X`) adds each SNP’s interaction with
those environments: `pvalues` is the joint test, `pvalues_gxe` the
interaction given the main effect. A polygenic G × E in the background
that the scan’s covariance does not model inflates the interaction test
(lambda about 1.15). Passing a
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
fit as `fit` removes the inflation, and leaves the test conservative
(lambda 0.91-0.99), because
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
still underestimates cross-environment genetic correlations: about 0.85
where the truth is 1.
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
is experimental; say so when reporting it.

### Dominance, haplotypes, GEMMA

- `dominance = TRUE` needs genotypes coded 0/1/2 with all three classes
  present; a SNP seen in two classes keeps the additive test and gets
  `NA` dominance results.
- [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
  tests the founder dosages of a multi-parent cross jointly at each
  position (`F - 1` degrees of freedom per trait) and returns an
  `indri_gwas` scan with founder effects centred on the mean founder.
- [`indri_gemma()`](https://diogro.github.io/indri/reference/indri_gemma.md)
  runs the GEMMA program (`options(indri.gemma = <path>)`) and returns
  the same kind of scan; each run writes its own files, so runs in
  parallel are safe.
- [`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md)
  turns a scan’s `a` and `d` (or founder effects) into the additive and
  dominance covariance the loci imply, with its genic and
  linkage-disequilibrium parts and each locus’s contribution.

### Multivariate genotype-phenotype mapping

[`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
(Mitteroecker, Cheverud and Pavlicev 2016) summarises the association of
all markers with all traits by a few pairs of latent variables, `Za` and
`Yb`, from one singular value decomposition, and tests each pair as a
whole by permutation. It is exploratory, like a PCA of the
genotype-phenotype map, not a scan: no mixed model, no test per SNP.

- `approach = "variance"` (default; reduced-rank regression) maximises
  the genetic variance of `Yb`, and its dimensions decompose
  `G_markers = Y'Z(Z'Z)^-1 Z'Y / df`. `"effect"`, `"heritability"`
  (canonical correlation) and `"covariance"` (PLS) are the other three.
- **Choose `n_components`.** Approaches other than `"covariance"` invert
  `Z'Z`. With 353 markers and dominance on 1521 LG/SM mice, 80
  components held 75% of the genotype variation, and `r2_cv` (10 folds)
  peaked at 80 to 160 components for dimension 1 and fell to zero for
  dimension 2 at
  320. The first `b` hardly moved over 20 to 320; the first `a` did.
       With every component kept and as many columns as individuals, the
       fit is perfect and meaningless; the function warns. Report
       `r2_cv` next to `r2`.
- `scale = TRUE` for traits in different units: `b` has unit length.
- `X` is partialled out of both `Y` and the genotypes; `A` gives the
  paper’s GLS variant, with `A` used as given. `A + delta I` is the
  covariance of relatives’ phenotypes; `A` alone discounts everything
  sibs share. On the LG/SM organ weights both kept the directions of the
  dimensions (cosines \>= 0.97).
- **The test is sequential, not the paper’s.** The paper compared the
  `k`-th singular value with the `k`-th permuted one, which rejects too
  often after a strong dimension (21% at 0.05 for a null second
  dimension, 3% sequentially; simulation in
  [`?indri_mgp`](https://diogro.github.io/indri/reference/indri_mgp.md)).
  P-values will not match the paper’s.
- The permutations treat individuals as exchangeable; `strata = family`
  restricts them to within families, testing segregation among sibs.
- On the six LG/SM organ and body weights (1521 F3, 80 components) all
  six dimensions were significant by every test, within families
  included, and `r2_cv` was positive for the first four: with many
  heritable traits and large N, expect every dimension to be “real”.
  Read `fraction` and `r2_cv` to decide how many to interpret.
- The vignette *Multivariate genotype-phenotype mapping* runs the
  paper’s analyses on those F3 mice. The paper’s own Dryad deposit is
  not usable: its weight and tail-length columns are not in the order of
  the mice (`DEVELOPMENT.md`).

## Anti-patterns

- **Do not compute eigenvalues, integration or a response to selection
  per draw** of `G_draws`: the draws are pointwise.
- **Do not multiply `fit$G` by the trait standard deviations.** It is in
  the units of `Y` since 0.2.0; only `blocks` are standardised.
- **Do not pass litter or nurse as fixed dummies to a scan** when each
  level is a family.
- **Do not lengthen chains for an Rhat warning** before trying a
  stronger `lkj_prior`.
- **Do not scan with a `G` from 100 traits on 300 individuals** and
  report calibrated p-values.
- **Do not average block draws** (`spread = "average"`) to get narrower
  intervals.
- **Do not use `mclapply()` around
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)** with
  the stanimal engine: forked children conflict with cmdstanr and die
  silently.

## Where to look next

- `README.md`: the narrative and runnable examples.
- The vignettes: four analyses of the LG/SM mouse growth data shipped
  with the package (`lgsm_f3`, `lgsm_genotypes`, `lgsm_A`): G and
  engines, genome scans, G from locus effects, genotype-by-environment
  scans; and the analyses of Mitteroecker, Cheverud and Pavlicev (2016)
  with
  [`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
  on the organ weights.
- `examples/`: the calibration and power studies (`examples/README.md`).
- [`?fit_G`](https://diogro.github.io/indri/reference/fit_G.md),
  [`?indri_gwas`](https://diogro.github.io/indri/reference/indri_gwas.md),
  [`?fit_G_env`](https://diogro.github.io/indri/reference/fit_G_env.md),
  [`?indri_locus_G`](https://diogro.github.io/indri/reference/indri_locus_G.md),
  [`?indri_mgp`](https://diogro.github.io/indri/reference/indri_mgp.md):
  argument-level detail.
- `DEVELOPMENT.md`: **only if you are changing indri itself**, or need
  the full table behind a number above: layout, commands, the engine
  contract, the design, the measurements and what is still open.
