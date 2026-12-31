# indri

`indri` estimates the **additive genetic covariance matrix G** (traits ×
traits) for trait sets too large for a single multivariate animal model.

Following LiMMBo ([reference](#reference)), it partitions the traits
into many small, overlapping subsets, fits a small animal model to each
subset, and reassembles the subset estimates into a single positive
semi-definite matrix. Subset models are fitted with indri’s built-in
REML engine by default, with alternatives for sommer, ASReml-R, WOMBAT,
or a Bayesian sampler; all engines return per-entry uncertainty
intervals.

Once estimated, `G` and the residual covariance `E` (the residual
covariance of `Y` after removing fixed effects `X`, minus `G`) can be
passed to
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
for **genome-wide association scans** ([below](#association-scans)).
Scans fit a linear mixed model to run either a single multi-trait test
per SNP or trait-by-trait tests, with optional dominance effects and
genotype-by-environment interactions.

> **Status (1.7.0):** validated on simulations of up to 35 traits;
> association scans are calibrated at 10 and 30 traits;
> genotype-by-environment scans (experimental) are mildly conservative;
> window variance-component scans (experimental) are slightly
> conservative. Where the full multivariate model can be fitted, the
> assembled `G` matches its accuracy, and nominal 95% intervals cover
> the true correlations roughly 95-97% of the time. See
> [DEVELOPMENT.md](https://diogro.github.io/indri/DEVELOPMENT.md) for
> full benchmark results.

## Install

``` r

remotes::install_github("diogro/indri")
```

The default engine requires no additional packages, though installing
from source requires a C++ compiler (Rtools on Windows or the Xcode
command line tools on macOS). The other engines require their respective
package or external program:

| Engine | Package | Needs | Uncertainty |
|----|----|----|----|
| `"reml"` (default) | built in |  | REML sampling distribution |
| `"stanimal"` | [`stanimal`](https://github.com/diogro/stanimal) (\>= 0.10.0 recommended) | CmdStan | posterior draws |
| `"sommer"` | [`sommer`](https://cran.r-project.org/package=sommer) |  | REML sampling distribution |
| `"asreml"` | [ASReml-R](https://vsni.co.uk/software/asreml-r/) | a licence (one seat per worker) | REML sampling distribution |
| `"wombat"` |  | the WOMBAT program (Linux or Windows) | REML sampling distribution |

All engines handle missing values (`NA`) in `Y` by retaining each
individual’s observed traits. The REML engines run considerably faster
than `stanimal`, with the built-in `"reml"` engine fastest in the
benchmarks recorded so far. `stanimal` produces full posterior draws for
each block and is best suited to smaller samples or analyses focused on
`G` itself.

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

Fixed effects are supplied as a design matrix with one row per
individual. The matrix must be able to represent a constant term (either
an intercept column or every level of a factor).
[`stanimal::animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.html)
can build all three inputs (`Y`, `X`, and `A`) from a formula, a data
frame, and a pedigree:

``` r

d <- stanimal::animal_design(cbind(t1, t2, t3) ~ sex + age, data = dat,
                             pedigree = ped)
fit <- fit_G(d$Y, X = d$X, A = d$A)
```

## Return value

| slot | what it is |
|----|----|
| `G`, `corrG`, `sigma_G` | assembled estimate (`G` and `sigma_G` are in the units of `Y`) |
| `G_draws`, `corrG_draws` | assembled draws (traits × traits × draws) for per-entry intervals |
| `G_bar` | average of the subset estimates before PSD projection |
| `E`, `E_bar` | residual covariance for association scans (residual covariance of `Y` after `X` minus `G`, conditioned for numerical stability, in the units of `Y`), and average of the subset residual covariances |
| `subsets`, `coverage` | trait subsets fitted and the number of subsets covering each pair |
| `diagnostics` | per-block convergence summary, listing any uncertified blocks by trait |
| `blocks` | raw subset fits on the internal standardised scale |
| `y_mean`, `y_sd` | means and standard deviations used for internal standardisation |

[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html), and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods are
defined for fitted objects. In interactive sessions a progress bar
tracks the subset fits (`progress = TRUE` forces it on).

## Association scans

[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
tests SNPs for association with the traits. In the default multi-trait
mode, it tests each SNP jointly across all traits in a linear mixed
model whose covariance is constructed from `G`, `E`, and the
relationship matrix `A`.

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

Every test is a likelihood ratio with the overall scale profiled.
Because the covariance matrix is diagonalised once, a scan requires one
`N × N` rotation of the genotypes plus `O(N P)` operations per SNP,
allowing thousands of SNPs to be tested in seconds.

- **`delta`.** `G` and `E` specify the relative structure of the
  covariance, while the variance ratio `δ` between them is re-estimated
  once under the null model and held fixed across SNPs. When `G` and `E`
  are estimated from the same dataset, `scan$delta` is typically close
  to 1. Values far from 1 indicate a mismatch between the supplied
  covariances and the scanned data, although the test remains
  calibrated. Supply `delta =` to fix this ratio manually.
- **Extra random effects.** Passing `random = list(litter = litter)`
  adds random-effect terms to the covariance, giving
  `G ⊗ A + Σ C_r ⊗ Z_r Z_r' + δ E ⊗ I`, where `C_r` is taken from
  `fit_G(random = )` (`fit$random`) or supplied via `random_cov`. These
  enter as a low-rank update to the rotation, so a term with `L` levels
  adds approximately `O(N P L)` operations per SNP. Modelling shared
  family environments as random effects avoids the biases of the
  alternatives: when each litter corresponds to a single family, fixed
  litter dummies absorb the family means and restrict the test to
  within-family variation, whereas omitting litter confounds shared
  environment with relatedness and biases `G`
  (`examples/gwas_random_calibration.R`). This option is also supported
  by
  [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md),
  but not currently combined with `dominance`, `gxe`, or permutations.
- **Dominance.** Setting `dominance = TRUE` adds a heterozygote
  indicator alongside each SNP’s additive dosage. `pvalues` then reports
  the joint additive-plus-dominance test, `pvalues_dominance` tests
  dominance conditional on the additive effect, and `a` and `d` return
  the additive and dominance effects following Falconer’s notation.
  Genotypes must be coded 0/1/2 with all three classes adequately
  represented; SNPs with only two observed classes retain the additive
  test and receive `NA` for dominance outputs (`dominance_estimable`).
- **Genotype by environment.** Setting `gxe = "sex"` (or any column
  names in `X`) adds SNP-by-environment interaction terms. `pvalues`
  then reports the joint test of main and interaction effects,
  `pvalues_gxe` tests the interactions conditional on the main effect,
  and `gxe` stores the interaction effects. Background G×E (such as
  polygenic G×E or heteroscedastic residuals across environments) is not
  included in the default covariance. Passing a
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  object (experimental) as `fit` incorporates separate `G` matrices
  within and between environments, which removes background inflation.
  Because
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  currently underestimates cross-environment genetic correlations, the
  resulting interaction tests are conservative.
- **Epistasis (experimental).**
  [`indri_epistasis()`](https://diogro.github.io/indri/reference/indri_epistasis.md)
  tests the interactions between pairs of SNPs given the additive and
  dominance effects of both: all four together (`p_joint`) and additive
  by additive, additive by dominance, dominance by additive and
  dominance by dominance on their own. It scans all pairs, chosen SNPs
  against the genome (`snps`), or a list (`pairs`), and returns the
  pairs below a p-value threshold. Pass `snp_info` so that pairs on the
  same chromosome are left out: a QTL with dominance between two markers
  makes them look epistatic.
- **Permutations.** Setting `n_permutations` repeats the scan with
  genotypes permuted across individuals, returning `pvalues_empirical`
  and the permutation-based false discovery rate estimate
  `qvalues_empirical`. When `fdr = 0.05`, `fdr_threshold` gives the
  corresponding p-value cutoff. Because permuting across relatives
  disrupts pedigree structure, empirical p-values should be used as a
  diagnostic reference alongside the analytic mixed-model p-values.
- **Adjusting single-trait p-values.** Multiple-trait adjustment
  supports `adjust = "bonferroni"` (multiplying by the number of traits)
  and `adjust = "effective"`, which multiplies by the effective number
  of independent traits (Galwey 2009,
  [`indri_effective_tests()`](https://diogro.github.io/indri/reference/indri_effective_tests.md))
  computed from the residuals after removing `X`.
- **Inputs.** `Y` must contain no missing values. Missing genotypes are
  imputed with the SNP mean, and monomorphic SNPs return `NA` with a
  warning. Mixed models require `A`, and the multi-trait model
  additionally requires `G` and `E` (via `fit` or directly).

| slot | what it is |
|----|----|
| `pvalues` | one per SNP (multi-trait) or SNP × trait (single-trait) |
| `a` | additive effects (SNP × trait) in the units of `Y` per allele |
| `delta` | null variance ratio (scalar, or one per trait) |
| `pvalues_dominance`, `d`, `dominance_estimable` | returned when `dominance = TRUE` |
| `pvalues_gxe`, `gxe`, `gxe_estimable` | returned when `gxe` is set |
| `pvalues_adjust`, `n_tests` | returned when `adjust` is set |
| `pvalues_empirical`, `qvalues_empirical`, `fdr_threshold` | returned when `n_permutations` (and `fdr`) are set |
| `snp_info` | SNP metadata table, or SNP names |

`indri_locus_G(scan, genotypes = genotypes)` maps locus effects `a` and
`d` to the additive and dominance covariance matrices they imply given
the allele frequencies and linkage disequilibrium of `genotypes` (Melo,
Marroig and Wolf 2019), quantifying how mapped loci contribute to
genetic covariance among traits.

`indri_mgp(Y, genotypes)` performs multivariate genotype-phenotype
mapping across all markers and traits simultaneously (Mitteroecker,
Cheverud and Pavlicev 2016,
[doi:10.1534/genetics.115.181339](https://doi.org/10.1534/genetics.115.181339)).
Using a singular value decomposition of the marker-trait association
matrix, it extracts orthogonal pairs of trait and locus combinations and
tests each dimension sequentially by permutation. Four criteria are
available, maximising the genetic effect, the genetic variance (the
default, reduced-rank regression), the heritability (canonical
correlation), or the covariance (partial least squares);
cross-validation is available via `cv` to assess overfitting.

**Data.** The package includes data from an F3 intercross between the
LG/J and SM/J mouse strains: `lgsm_f3` (1611 mice with weekly growth
increments, raw weekly weights, mandible area, and necropsy traits,
indexed in `lgsm_traits`), `lgsm_genotypes` (353 markers with additive
`A`, dominance `D`, and imprinting `I` codings, where `A + 1` gives the
0/1/2 dosage expected by
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md);
Melo, Marroig and Wolf 2019,
[doi:10.1093/jhered/esz011](https://doi.org/10.1093/jhered/esz011)),
`lgsm_markers` (genetic and physical map), and `lgsm_pedigree` and
`lgsm_A` (the F3 relationship matrix, treating the F2 parents as
unrelated founders because the parental strains are inbred and the F1
generation is uniformly heterozygous).

[`examples/gwas.R`](https://github.com/diogro/indri/blob/main/examples/gwas.R)
demonstrates the full workflow on simulated sibships in under a minute,
including four simulated causal SNPs, permutation testing, and summary
plots.

## Caveats

- **Intervals are per entry.** Draws are assembled from overlapping,
  dependent blocks and therefore provide marginal intervals for
  individual covariances and correlations rather than joint draws for
  whole-matrix functions such as eigenvalues or integration. At the
  nominal 95% level, empirical coverage was 0.96-0.98 for the REML
  engines and about 0.95 for `stanimal`.
- **Strong correlations are shrunk.** Because subset estimates exhibit
  slight shrinkage, integration measures are biased downward: in
  35-trait simulations, the eigenvalue variance of `corrG` was
  approximately 75-85% of the true value.
- **Default blocks are small.** Subsets contain up to four traits,
  covering each pair in at least one block for the REML engines and in
  three distinct blocks for `stanimal`. Larger blocks increased
  shrinkage in `stanimal` and did not improve accuracy for the REML
  engines.
- **ASReml licensing.** The `"asreml"` engine requires one licence seat
  per worker and launches two workers by default (matching a standard
  two-process licence). Set `cores = 1` when only one seat is available.
- **Units.** `G` has been returned in the units of `Y` since version
  0.2.0; objects saved with 0.1.0 store a standardised `G`.
- **Association scans.** Scans condition on point estimates of `G` and
  `E` without propagating their estimation uncertainty. Fits created
  before `E` assembly was added must be refitted before running
  multi-trait scans. Genotypes must be supplied as matrices (PLINK files
  are not read directly).

## Vignettes

Six precomputed vignettes analyse the LG/SM F3 dataset (`lgsm_f3`). Five
use the nine weekly weight gains and one uses the organ weights; the
rendered articles are hosted at <https://diogro.github.io/indri/>:

- [**Estimating G for many traits: engines and
  priors**](https://diogro.github.io/indri/articles/indri-G.html): reml,
  asreml and stanimal on the same data, the nurse as a random effect,
  reading a fit, the prior of the stanimal blocks, and `G` against `P`.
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
- [**Epistasis**](https://diogro.github.io/indri/articles/indri-epistasis.html):
  interactions between pairs of loci, a genome-wide threshold from
  simulated traits, and false signals between linked markers.
- [**Multivariate genotype-phenotype
  mapping**](https://diogro.github.io/indri/articles/indri-mgp.html):
  [`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
  applied to organ and body weights, reproducing the analyses of
  Mitteroecker, Cheverud and Pavlicev (2016).

`browseVignettes("indri")` lists the vignettes when the package is
installed with them. The pkgdown site is stored in `docs/` with this
README as its home page and can be rebuilt with
`Rscript pkgdown/build_site.R` after running `precompute.R`.

## Repository map

- [`AGENTS.md`](https://diogro.github.io/indri/AGENTS.md): interface
  guide summarising function calls, outputs, and benchmark accuracy.
- [`DEVELOPMENT.md`](https://diogro.github.io/indri/DEVELOPMENT.md):
  package layout, design decisions, engine contract, simulation results,
  and open issues.
- [`examples/`](https://github.com/diogro/indri/blob/main/examples/README.md):
  worked examples, including the simulated genome scan in `gwas.R`.

## Scope

In scope are the estimation of `G` and `E` from a phenotype matrix `Y`,
a design matrix `X`, and a known relationship matrix `A`, together with
association scans that use those estimates. Currently out of scope are
`P` and `h2` reporting, breeding value prediction, imputation, and
formal model comparison.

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
