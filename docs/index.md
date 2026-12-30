# indri

Estimates the **additive genetic covariance matrix G** (traits × traits)
for trait sets too large for a single multivariate animal model.

It follows LiMMBo ([reference](#reference)): the traits are split into
many small, overlapping subsets, a small animal model is fitted to each,
and the estimates are reassembled into one positive semi-definite
matrix. The subset fit uses indri’s own REML engine unless you ask for
another one (sommer, ASReml-R, WOMBAT or a Bayesian sampler), and every
engine gives per-entry uncertainty.

The assembled `G`, with the residual covariance `E` (the residual
covariance of `Y` after `X` minus `G`), is then used in **genome-wide
association scans**: one multi-trait test per SNP across all the traits,
or trait-by-trait tests, in a linear mixed model, with optional
dominance effects
([`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md),
[below](#association-scans)).

> **Status (1.3.0):** validated on simulations of up to 35 traits;
> association scans calibrated at 10 and 30 traits;
> genotype-by-environment scans (experimental) mildly conservative;
> window variance-component scans (experimental) slightly conservative.
> The assembled `G` is as accurate as the full model where the full
> model can be fitted; the 95% bands cover the true correlations about
> 95-97% of the time. See
> [DEVELOPMENT.md](https://diogro.github.io/indri/DEVELOPMENT.md) for
> the numbers.

## Install

``` r

remotes::install_github("diogro/indri")
```

That is all the default engine needs. indri has compiled code, so
installing it from source takes a C++ compiler (Rtools on Windows, the
Xcode command line tools on a Mac). The other engines need their own
package or program:

| Engine | Package | Needs | Uncertainty |
|----|----|----|----|
| `"reml"` (default) | built in |  | REML sampling distribution |
| `"stanimal"` | [`stanimal`](https://github.com/diogro/stanimal) (\>= 0.8.0 recommended) | CmdStan | posterior draws |
| `"sommer"` | [`sommer`](https://cran.r-project.org/package=sommer) |  | REML sampling distribution |
| `"asreml"` | [ASReml-R](https://vsni.co.uk/software/asreml-r/) | a licence (one seat per worker) | REML sampling distribution |
| `"wombat"` |  | the WOMBAT program (Linux or Windows) | REML sampling distribution |

Every engine accepts gaps (`NA`) in `Y` and uses each individual’s
observed traits. The REML engines are much faster, `"reml"` most of all
in the cases measured. stanimal gives a posterior; choose it for small
samples, or when `G` is itself the result.

## Quick start

``` r

library(indri)
set.seed(1)

# A known 6-trait genetic covariance on a sibship design.
G_true <- tcrossprod(matrix(rnorm(12, 0, 0.7), 6)) + diag(0.3, 6)
E_true <- matrix(0.2, 6, 6) + diag(0.5, 6)
A <- kronecker(diag(20), matrix(0.5, 8, 8))
diag(A) <- 1
Y <- t(chol(A)) %*% matrix(stats::rnorm(nrow(A) * 6), nrow(A), 6) %*% chol(G_true) +
     matrix(stats::rnorm(nrow(A) * 6), nrow(A), 6) %*% chol(E_true)
colnames(Y) <- paste0("trait", 1:6)

fit <- fit_G(Y, A = A)

fit                                            # summary print
fit$G                                          # G, in the units of Y
fit$corrG                                      # genetic correlations
apply(fit$corrG_draws, 1:2, quantile, 0.975)   # per-entry upper 95% bound
```

Fixed effects go in a design matrix with one row per individual, which
must include an intercept (or every level of a factor). stanimal’s
`animal_design()` builds all three inputs from a formula, a data frame
and a pedigree:

``` r

d <- stanimal::animal_design(cbind(t1, t2, t3) ~ sex + age, data = dat,
                             pedigree = ped)
fit <- fit_G(d$Y, X = d$X, A = d$A)
```

## What you get back

| slot | what it is |
|----|----|
| `G`, `corrG`, `sigma_G` | the assembled estimate (`G` and `sigma_G` in the units of `Y`) |
| `G_draws`, `corrG_draws` | assembled draws (traits × traits × draws), for per-entry intervals |
| `G_bar` | the average of the blocks before the PSD projection |
| `E`, `E_bar` | the residual covariance for association scans (residual covariance of `Y` after `X` minus `G`, kept well conditioned; units of `Y`), and the average of the block residual covariances |
| `subsets`, `coverage` | the trait subsets fitted, and how many covered each pair |
| `diagnostics` | per-block convergence; uncertified blocks listed by trait |
| `blocks` | the raw block fits, on the internal standardised scale |
| `y_mean`, `y_sd` | that standardisation |

[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) are provided. A
progress bar of the block fits shows in interactive sessions
(`progress = TRUE` forces it).

## Association scans

[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
tests SNPs against the traits. The multi-trait test takes each SNP
against all the traits jointly, in a mixed model whose covariance is
built from `G`, `E` and the relationship matrix `A`.

``` r

fit <- fit_G(Y, X = X, A = A)                  # G and E, once
scan <- indri_gwas(Y, genotypes, fit = fit, A = A, X = X,
                   snp_info = snp_info)        # one test per SNP, all traits
scan                                           # summary print
summary(scan)                                  # top SNPs, genomic inflation
plot(scan)                                     # Manhattan plot (ggplot2)
plot(scan, type = "qq")                        # QQ plot
head(as.data.frame(scan))                      # one row per SNP, for write.csv()

# trait by trait, adjusted for the effective number of traits
single <- indri_gwas(Y, genotypes, A = A, X = X, mode = "single_trait",
                     adjust = "effective")

# additive and dominance effects
dom <- indri_gwas(Y, genotypes, fit = fit, A = A, X = X, dominance = TRUE)

# with a litter (nurse, cage) as a random effect: G, the litter covariance and
# E from the same fit, then the scan with that covariance
fitr <- fit_G(Y, X = X, A = A, random = list(litter = litter))
rscan <- indri_gwas(Y, genotypes, fit = fitr, A = A, X = X,
                    random = list(litter = litter))

# the same multi-trait scan run by GEMMA, with LOCO relationship matrices
# (needs the GEMMA program; options(indri.gemma = <path>))
gm <- indri_gemma(Y, genotypes, X = X, snp_info = snp_info, loco = TRUE)
```

`genotypes` is an individuals × SNPs matrix (typically 0/1/2); samples
are matched to `Y`, `A` and `X` by row name. `snp_info` is an optional
data frame (for example `snp`, `chrom`, `pos`) carried into the results.

| `mode`, `model` | test per SNP | covariance |
|----|----|----|
| `"multi_trait"`, `"lmm"` (default) | joint, `P` degrees of freedom | `G ⊗ A + δ E ⊗ I` |
| `"multi_trait"`, `"lm"` | joint, `P` degrees of freedom | `E ⊗ I`, `E` the residual covariance after `X` |
| `"single_trait"`, `"lmm"` | one per trait | `A + δ I` per trait, `δ` by REML or from the fit |
| either, `"lmm"`, with `random` | as above | plus `Σ C_r ⊗ Z_r Z_r'` (see below) |
| `"single_trait"`, `"lm"` | one per trait | ordinary least squares |

Every test is a likelihood ratio with the overall scale profiled. The
covariance is diagonalised once, so a scan costs one `N × N` rotation of
the genotypes plus `O(N P)` per SNP: thousands of SNPs take seconds.

- **`delta`.** `G` and `E` set the shape of the covariance; the ratio
  `δ` between them is re-fitted once under the null (no SNP) and held
  fixed for every SNP. With a `G` and `E` from the same data it is near
  1, and it is returned as `scan$delta`. A value far from 1 means the
  covariances do not describe the data being scanned; the test stays
  calibrated in both cases. Pass `delta =` to fix it instead.
- **Extra random effects.** `random = list(litter = litter)` adds terms
  to the covariance, `G ⊗ A + Σ C_r ⊗ Z_r Z_r' + δ E ⊗ I`, with `C_r`
  from `fit_G(random = )` (`fit$random`) or `random_cov`. They enter as
  a low-rank update of the rotation, so a term with `L` levels adds
  about `O(N P L)` per SNP. Use it rather than fixed dummies when a
  level groups relatives: when each litter is one family, litter dummies
  absorb the family means and leave a within-family test, and leaving
  the litter out lets it pass for relatedness and biases `G`
  (`examples/gwas_random_calibration.R`). Works with
  [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
  too; not yet with `dominance`, `gxe` or permutations.
- **Dominance.** `dominance = TRUE` adds a heterozygote indicator next
  to each SNP’s dosage: `pvalues` becomes the joint additive + dominance
  test, `pvalues_dominance` tests dominance given the additive effect,
  and `a` and `d` are the additive and dominance effects (Falconer’s
  symbols). It needs genotypes coded 0/1/2 and all three genotypes in
  numbers: a SNP seen in only two genotype classes keeps the additive
  test and gets `NA` dominance results (`dominance_estimable`).
- **Genotype by environment.** `gxe = "sex"` (any columns of `X`) adds
  each SNP’s interaction with those environments: `pvalues` becomes the
  joint test of the SNP and its interactions, `pvalues_gxe` tests the
  interactions given the main effect, and `gxe` holds their effects. GxE
  in the background (a polygenic G x E, or residual variance differing
  between environments) is not modelled by default: pass a
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  fit (experimental) as `fit` for a background with its own `G` in each
  environment and between environments. That removes the inflation, but
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  currently underestimates cross-environment genetic correlations, so
  its interaction tests are conservative.
- **Permutations.** `n_permutations` reruns the scan with the genotypes
  permuted across individuals: `pvalues_empirical` per SNP, and
  `qvalues_empirical`, the permutation estimate of the false discovery
  rate. With `fdr = 0.05`, `fdr_threshold` is the p-value at or below
  which SNPs are discoveries at that rate. Permuting across relatives
  ignores their relatedness, so treat these as a check on the analytic
  p-values.
- **Adjusting single-trait p-values** for the number of traits:
  `adjust = "bonferroni"` multiplies by the number of traits,
  `"effective"` by the effective number of independent traits (Galwey
  2009,
  [`indri_effective_tests()`](https://diogro.github.io/indri/reference/indri_effective_tests.md)),
  counted on the residuals after `X`.
- **Inputs.** `Y` must be complete. Missing genotypes are replaced by
  the SNP’s mean; monomorphic SNPs get `NA` with a warning. The mixed
  models need `A`; the multi-trait one needs `G` and `E`, from `fit` or
  given directly.

| slot | what it is |
|----|----|
| `pvalues` | one per SNP (multi-trait) or SNP × trait (single-trait) |
| `a` | additive effects, SNP × trait, in the units of `Y` per allele |
| `delta` | the null variance ratio (one, or one per trait) |
| `pvalues_dominance`, `d`, `dominance_estimable` | with `dominance = TRUE` |
| `pvalues_gxe`, `gxe`, `gxe_estimable` | with `gxe` |
| `pvalues_adjust`, `n_tests` | with `adjust` |
| `pvalues_empirical`, `qvalues_empirical`, `fdr_threshold` | with `n_permutations` (and `fdr`) |
| `snp_info` | the SNP information, or the SNP names |

`indri_locus_G(scan, genotypes = genotypes)` turns the loci’s `a` and
`d` into the additive and dominance covariance matrices they imply, with
the allele frequencies and linkage disequilibrium of the genotypes
(Melo, Marroig and Wolf 2019): how the mapped loci build up the genetic
covariance between traits.

`indri_mgp(Y, genotypes)` maps genotypes to phenotypes as a whole
(Mitteroecker, Cheverud and Pavlicev 2016,
[doi:10.1534/genetics.115.181339](https://doi.org/10.1534/genetics.115.181339)):
a singular value decomposition of the markers-by-traits association
finds the few combinations of traits under the strongest genetic control
and the combinations of loci behind them, each tested as a whole by
permutation. Four variants maximise the genetic effect, the genetic
variance (the default; reduced-rank regression), the heritability
(canonical correlation) or the covariance (partial least squares); `cv`
checks for overfitting.

**Data.** The package ships an F3 intercross of the LG/J and SM/J mouse
strains: `lgsm_f3` (1611 mice; growth (weekly gains), raw weekly weight,
mandible area and necropsy traits, listed in `lgsm_traits`),
`lgsm_genotypes` (353 markers coded additive `A`, dominance `D` and
imprinting `I`; `A + 1` is the 0/1/2 dosage
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
takes; data from Melo, Marroig and Wolf 2019,
[doi:10.1093/jhered/esz011](https://doi.org/10.1093/jhered/esz011)),
`lgsm_markers` (the map), and `lgsm_pedigree` and `lgsm_A` (the F3
relationship matrix; the F2 parents are unrelated founders, as the P
strains are inbred and the F1 all heterozygous).

[`examples/gwas.R`](https://github.com/diogro/indri/blob/main/examples/gwas.R)
runs the whole pipeline on simulated sibs in under a minute, with four
planted SNPs showing where each test is strongest, permutations, and the
plots.

## Caveats

- **Intervals are per entry.** The draws are assembled from dependent
  blocks: use them for intervals on individual covariances and
  correlations, not for functions of the whole matrix (eigenvalues,
  integration). Measured coverage at nominal 95%: 0.96-0.98 for the REML
  engines, about 0.95 for stanimal.
- **Strong correlations are shrunk**, so integration is understated: the
  eigenvalue variance of `corrG` came out at about 75-85% of the truth’s
  at 35 traits.
- **Blocks are small by default**: up to four traits each, every pair in
  at least one block for the REML engines and in three distinct ones for
  stanimal (fitted with `lkj_prior = 1`). Larger blocks shrank
  stanimal’s correlations and did not improve the REML engines.
- **asreml needs a licence seat per worker.** It runs two workers by
  default; a standard licence allows two processes on one machine at a
  time. Use `cores = 1` with a single seat.
- **Units.** `G` is in the units of `Y` since 0.2.0; fits saved by 0.1.0
  hold a standardised `G`.
- **Association scans** condition on the point estimates of `G` and `E`;
  their uncertainty is not propagated. Fits made before `E` was
  assembled need refitting to drive the multi-trait test. Genotypes are
  read as matrices only (no PLINK reader).

## Vignettes

Five analyses of the LG/SM F3 mice (`lgsm_f3`), four of the nine weekly
weight gains and one of the organ weights, precomputed (the fits take up
to half an hour), and online at <https://diogro.github.io/indri/>:

- [**Estimating G for many traits: engines and
  priors**](https://diogro.github.io/indri/articles/indri-G.html): reml,
  asreml and stanimal on the same data, reading a fit, choosing the LKJ
  prior, and `G` against `P`.
- [**Genome scans for many
  traits**](https://diogro.github.io/indri/articles/indri-gwas.html):
  multi- and single-trait scans, thresholds and permutations, dominance,
  effects across the growth curve.
- [**G from locus
  effects**](https://diogro.github.io/indri/articles/indri-locus-G.html):
  [`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md)
  on the mapped loci, compared with the polygenic `G`.
- [**Genotype-by-environment
  scans**](https://diogro.github.io/indri/articles/indri-gxe.html):
  genetic covariance within and between the sexes, and interaction scans
  with two backgrounds.
- [**Multivariate genotype-phenotype
  mapping**](https://diogro.github.io/indri/articles/indri-mgp.html):
  [`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
  on the organ weights and body weight, running the analyses of
  Mitteroecker, Cheverud and Pavlicev (2016) one by one.

`browseVignettes("indri")` lists them once the package is installed with
its vignettes. The site is a pkgdown site in `docs/`, with this README
as its home page: rebuild it with `Rscript pkgdown/build_site.R` after
`precompute.R`.

## Repository map

- [`AGENTS.md`](https://diogro.github.io/indri/AGENTS.md): the interface
  guide, with what to call, what comes back and the measured accuracy.
- [`DEVELOPMENT.md`](https://diogro.github.io/indri/DEVELOPMENT.md):
  layout, design, engine contract, the simulation results and open
  problems, for changing the package.
- [`examples/`](https://github.com/diogro/indri/blob/main/examples/README.md):
  worked examples, including the genome scan in `gwas.R`.

## Scope

In scope: `G` and `E` from a phenotype matrix `Y`, a design `X` and a
known relationship matrix `A`, and association scans that use them. Out
of scope for now: `P` and `h2` reporting, breeding values, imputation,
model comparison.

## Citation

Cite indri through its Zenodo archive,
[doi:10.5281/zenodo.24686213](https://doi.org/10.5281/zenodo.24686213).
That DOI always resolves to the latest release; each release also has
its own DOI on the Zenodo page. In R, `citation("indri")` gives the
entry.

## Reference

Meyer, H. V., Casale, F. P., Stegle, O., and Birney, E. (2018). LiMMBo:
a simple, scalable approach for linear mixed models in high-dimensional
genetic association studies. *bioRxiv*, preprint.
<https://www.biorxiv.org/content/10.1101/255497v1>
