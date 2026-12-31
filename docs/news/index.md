# Changelog

## indri 1.7.0

- `random` in
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
  now works with `dominance`, `gxe`, permutations and `fdr`, and with a
  background from
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md),
  which takes `random` too.
- The vignettes include the nurse of each mouse as a random effect. In
  the LG/SM cross, where many pups were cross-fostered, leaving it out
  raised the estimated heritability of all nine weight gains, by up to
  0.35.

## indri 1.6.0

- New
  [`indri_epistasis()`](https://diogro.github.io/indri/reference/indri_epistasis.md)
  (experimental) scans pairs of SNPs for epistasis over many traits. It
  tests additive by additive, additive by dominance, dominance by
  additive and dominance by dominance interactions, together and one by
  one, given the additive and dominance effects of both SNPs. It takes
  all pairs, chosen SNPs against the genome, or a list of pairs. Scans
  of more than 200,000 pairs are screened with a fast approximate test,
  and the candidates are fitted exactly. Extra random effects, such as
  litter or nurse, are passed in `random` as in
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).

## indri 1.5.0

- The `"stanimal"` engine now uses `stanimal`’s default prior for its
  blocks: `prior_basis = "phenotypic"` with `lkj_prior = 2`
  (`stanimal >= 0.10.0`). The earlier default was an LKJ(1) prior on the
  traits. In 70 simulated populations the new prior had a lower error of
  `G` in 56 and coverage of 0.95, and association scans were unchanged.
  It is less accurate when a strong axis is present in `E` but not in
  `G`: compare with `engine_args = list(prior_basis = "traits")`, which
  uses `lkj_prior = 1`. The measurements are in `DEVELOPMENT.md`.
- indri 1.4.0 with `stanimal` 0.10 used a third combination, the
  phenotypic basis with `lkj_prior = 1`, because it inherited the new
  basis. The prior is now always set explicitly. Pass
  `engine_args = list(prior_basis = "phenotypic", lkj_prior = 1)` to
  reproduce those fits.
- `fit_G_env(engine = "stanimal")` works again with `stanimal` 0.10.
  Blocks with traits that are never observed together use priors on the
  traits.

## indri 1.4.0

- Association scans are now compiled in C++:
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
  (multi-trait and single-trait, dominance, `gxe`, extra random effects,
  and permutations),
  [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md),
  [`indri_gwas_local()`](https://diogro.github.io/indri/reference/indri_gwas_local.md),
  [`indri_gls()`](https://diogro.github.io/indri/reference/indri_gls.md),
  and the permutations of
  [`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md).
  On one core, a multi-trait scan of 10,000 SNPs for 100 traits in 2000
  individuals runs in 4 seconds instead of 66, and most other scan modes
  are 10 to 30 times faster. Scans using a
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  fit show a smaller gain (3x) because covariance decomposition
  dominates runtime. Results match earlier versions to within the
  tolerance of the `delta` search.
- `cores` in
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
  now controls thread count for the scan itself, and
  [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
  gained the same argument. Results are independent of `cores`.
- A SNP or haplotype term that is collinear with the covariates in `X`
  now returns `NA` instead of an arbitrary p-value arising from rounding
  error.
- Repeated fits and scans reuse cached eigendecompositions of `A`.
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) (with
  `"reml"` or `"stanimal"`),
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
  and related built-in scans, and
  [`indri_a_forms()`](https://diogro.github.io/indri/reference/indri_a_forms.md)
  cache up to five decompositions per session and reuse them whenever
  `A` has identical values in the same order, leaving results unchanged.
  For 2000 individuals and 100 traits, a repeated fit drops from 16 to 7
  seconds, and a subsequent scan saves 10 seconds. The cache limit
  defaults to 1024 MB and can be adjusted via
  `options(indri.eigen_cache = )` (`0` disables caching).

## indri 1.3.0

The built-in REML engine is now compiled, speeding up
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) by up to
30x (and roughly 2x at 1000 individuals, where eigendecomposition of `A`
dominates runtime).

- The `"reml"` engine is implemented in C++ with Eigen. A four-trait
  block on 300 individuals runs in 0.2 ms (down from 22 ms), one with 30
  nurses in 6 ms (down from 127 ms), and one with 3% missing values in 2
  ms (down from 72 ms), producing equivalent estimates. Blocks within a
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) call
  share a single data rotation, initialise from moment estimates, and
  take Newton steps directly in covariance space (roughly three per
  complete block), certifying singular `G` or `E` blocks more reliably.
  Installing from source now requires a C++ compiler and `RcppEigen`.
- Overhead around subset fitting in
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) is
  reduced by vectorising the PSD projection of `G`, correlation draws,
  and draw mixing. On one core with the default engine, 24 traits run in
  0.4 s (down from 13 s) and 100 traits (2475 blocks) in 5.5 s.

## indri 1.2.0

Added a built-in REML engine and made it the default for
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md).

- **[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) now
  defaults to `"reml"`** instead of `"stanimal"`. By default, calls
  return REML estimates with uncertainty drawn from the block sampling
  covariance and require one covering block per trait pair (rather than
  three) with no external package dependencies. In simulated scans of
  300 individuals, `"reml"` estimates were calibrated and yielded
  slightly higher power than `stanimal` (`DEVELOPMENT.md`). Pass
  `engine = "stanimal"` to retain the previous behaviour. Traits never
  jointly observed require another engine, and
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  continues to default to `"sommer"`.
  [`indri_engine()`](https://diogro.github.io/indri/reference/indri_engine.md)
  defaults to `"reml"`, which
  [`indri_engines()`](https://diogro.github.io/indri/reference/indri_engine.md)
  now lists first.
- `fit_G(engine = "reml")`: built-in REML engine requiring no additional
  packages. It rotates the data by the eigenvectors of `A` to
  decorrelate individuals and matches `sommer` and `asreml` estimates
  and standard errors (12-trait fits took 1-3 s versus 13-29 s for
  `sommer`). All blocks in those runs were certified converged,
  including singular cases. Extra random effects (`random`) and missing
  values in `Y` are handled exactly. A four-trait model on 2133 mice
  with a genomic `A`, 219 nurses, and 247 missing cells took 43 s and
  matched `asreml` covariances to `1e-5`.
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  rejects `"reml"`.

## indri 1.1.0

Added experimental window variance-component scans.

- [`indri_gwas_local()`](https://diogro.github.io/indri/reference/indri_gwas_local.md)
  (experimental) tests sequentially across windows whether local
  haplotype sharing explains trait variance beyond the polygenic
  background (combined linkage-disequilibrium and linkage analysis,
  cLDLA) in single- or multi-trait linear mixed models. Constraining the
  window term to share the trait covariance shape of `G` yields a single
  variance-ratio parameter per test. It supports restricted
  likelihood-ratio tests (with `delta` fixed or refitted) and
  variance-component score tests, accepting phased haplotypes
  (`kernel = "identical"` or `"match"`), multi-parent founder dosages
  (`founders`, rotating each chromosome once), or external loadings
  (`windows`). Extra random effects (`random`) are supported under fixed
  null `delta`. Outputs include each window’s estimated variance share
  (`share`), with dedicated
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.

## indri 1.0.0

Genotype-by-environment scans remain experimental.

- [`plot.indri_mgp()`](https://diogro.github.io/indri/reference/plot.indri_mgp.md)
  now returns a `ggplot2` object (scree plot, phenotypic coefficients
  faceted by dimension, and genetic coefficients along the genome),
  matching
  [`plot.indri_gwas()`](https://diogro.github.io/indri/reference/plot.indri_gwas.md).
- Updated figures in the MGP vignette to `ggplot2` at higher resolution,
  splitting Figure 6 into phenotypic and genetic panels and placing
  labels in the genetic-space plot with `ggrepel` (added to `Suggests`).

## indri 0.10.0

Added multivariate genotype-phenotype mapping (Mitteroecker, Cheverud
and Pavlicev 2016, *Genetics* 202, 1345-1363).

- `indri_mgp(Y, genotypes)` extracts pairs of latent variables (genotype
  score combinations and trait combinations) with maximal association
  via SVD of the marker-by-trait association matrix. `approach` selects
  the criterion: genetic effect, genetic variance (default; reduced-rank
  regression), heritability (canonical correlation), or covariance
  (partial least squares).
- Covariates in `X` are partialled out of traits and genotypes;
  `dominance = TRUE` adds heterozygote indicators; `n_components` or
  `ridge` regularises `(Z'Z)^-1` when markers are collinear or outnumber
  individuals (Appendix B); and `A` enables the generalised
  least-squares variant.
- Each dimension is tested sequentially by permutation
  (`n_permutations`, optionally within `strata`) after projecting out
  earlier trait directions. The paper’s test comparing the `k`-th
  observed and permuted singular values rejected a null second dimension
  in 21% of simulations at 0.05 (versus 3% sequentially) and is omitted.
  `cv` (folds or `"loo"`) computes out-of-sample variance explained per
  dimension, and `G_markers` returns the marker-implied genetic
  covariance (Eq. B2). [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods are
  provided.
- Verified against matrices from the paper, Figure S1, Appendix B
  invariance properties, and
  [`stats::cancor()`](https://rdrr.io/r/stats/cancor.html)
  (`test-mgp.R`).
- Added the *Multivariate genotype-phenotype mapping* vignette
  reproducing the paper’s analyses on the organ and body weights of
  `lgsm_f3` with within-family permutations (excluding the original
  Dryad deposit due to misaligned weight and tail-length columns; see
  `DEVELOPMENT.md`).

## indri 0.9.1

- Moved the package from `package/` to the repository root so it
  installs via `remotes::install_github("diogro/indri")` without
  `subdir`. No functional changes.

## indri 0.9.0

Added association scans with extra random effects.

- `indri_gwas(random = , random_cov = )` and
  `indri_gwas_haplotypes(random = , random_cov = )` support covariance
  models including extra random effects alongside the polygenic term:
  `V = G (x) A + sum_r C_r (x) Z_r Z_r' + delta E (x) I` (for example
  litter, nurse, cage, or batch, with covariances from `fit$random` or
  supplied directly). Supported in both multi-trait and single-trait
  modes for SNPs and founder haplotypes, with `delta` estimated by REML
  under the null.
- Random terms are incorporated as a low-rank Woodbury update on top of
  the eigendecomposition of `A` without forming the `NP x NP` covariance
  matrix; a term with `L` levels adds `O(N P L)` operations per marker
  column. Matches the base rotation path exactly when random covariances
  are zero and dense GLS otherwise (`test-gwas-random.R`).
- Modelling shared environments as random effects avoids the biases of
  the alternatives: when each level coincides with a single family,
  fixed dummies absorb family means and restrict tests to within-family
  segregation, while omitting the term confounds shared environment with
  relatedness and biases `G` (`examples/gwas_random_calibration.R`).
- Added
  [`indri_gls()`](https://diogro.github.io/indri/reference/indri_gls.md)
  for generalised least-squares estimation of joint multi-locus models
  under the same covariance structure (with or without `random`),
  returning coefficients, covariance matrix, and REML `delta`.
- Not yet compatible with `dominance`, `gxe`, permutations, `fdr`, or
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md).

## indri 0.8.0

Extra random effects in
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md).

- `fit_G(random = list(nurse = ..., dam = ...))` adds extra random
  effects (each a factor over individuals with its own unstructured
  trait covariance) alongside `G` and the residual term under the
  `sommer` and `asreml` engines. Covariances are assembled across
  blocks, returned in `random` in the units of `Y`, and subtracted from
  `E` to accommodate maternal, litter, or cage effects.

## indri 0.7.0

Added `G` calculation from multi-allelic founder haplotype effects.

- [`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md)
  now accepts multi-allelic founder effects (a
  loci-by-founders-by-traits array or an
  [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
  scan) with founder dosages (`haplotypes`) or frequencies (`p`, loci by
  founders). Each locus contributes `beta' Cov(h) beta`
  (`2 sum_f p_f (beta_f - beta.)(beta_f - beta.)'` under Hardy-Weinberg,
  reducing to `2 p q alpha alpha'` for two alleles), with LD estimated
  from dosage cross-covariances.
- [`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md)
  now also returns the genic and LD components (`genic`, `ld`),
  per-locus contributions (`contributions`, traits by traits by loci),
  and locus selection via `loci`.
- Previously, passing an
  [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
  scan used the range of founder effects as a biallelic effect; it now
  uses the full founder effects.

## indri 0.6.0

Added founder haplotype association scans.

- [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
  jointly tests founder dosages from multi-parent crosses (advanced
  intercrosses, Diversity Outbred, MAGIC, heterogeneous stocks) at each
  position using the multi-trait or single-trait LMM of
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md),
  sharing its rotation, REML variance ratio, and fixed `G` and `E`
  (`F - 1` degrees of freedom per trait for `F` founders). Returns an
  `indri_gwas` object with founder effects centred on the unweighted
  mean and per-trait effect ranges, compatible with
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html).
  Verified against dense GLS reference implementations.
- [`summary()`](https://rdrr.io/r/base/summary.html) for scans now uses
  each test’s actual degrees of freedom when computing genomic
  inflation.

## indri 0.5.0

Added R wrapper for GEMMA.

- [`indri_gemma()`](https://diogro.github.io/indri/reference/indri_gemma.md)
  executes GEMMA linear mixed-model tests from R (multi-trait or
  single-trait, using Wald, LRT, or score statistics, with optional
  leave-one-chromosome-out relationship matrices). Each run writes to an
  isolated directory for safe parallel execution. Results are returned
  as an `indri_gwas` object (with GEMMA’s null-model REML `Vg` and
  `Ve`), compatible with
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html), and
  [`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md).
  Locate the executable via `options(indri.gemma = <path>)`,
  `gemma = <path>`, or `PATH`.
- [`indri_gemma_kinship()`](https://diogro.github.io/indri/reference/indri_gemma_kinship.md)
  computes GEMMA’s centred genomic relationship matrix (`-gk 1`) and
  exact LOCO matrices from per-chromosome components.

## indri 0.4.0

Added experimental genotype-by-environment scans and covariance
estimation, a WOMBAT engine, and four LG/SM F3 vignettes.

- Added a fourth block engine, `"wombat"`, calling Karin Meyer’s
  standalone WOMBAT REML program (Linux and Windows) per subset. Matches
  `sommer` on `G`, `E`, standard errors, and `vcov` to roughly `1e-5`,
  handles covariates and missing values in `Y`, and holds unidentifiable
  cross-environment residual covariances at zero. Locate the binary via
  `options(indri.wombat = <path>)`,
  `engine_args = list(wombat = <path>)`, or `PATH`. Supports
  reduced-rank `G` via `engine_args = list(wombat_rank = q)` for
  boundary cases.
- [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  now uses trait-paired subsets by default (one block per trait pair
  containing both traits in every environment). Under the standard
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) subset
  design, PSD projection pulled scarce cross-environment entries toward
  zero; in simulations (10 and 30 traits), trait-paired blocks raised
  mean cross-sex genetic correlations from 0.67-0.77 to 0.84-0.85 (true
  1.  and from 0.38-0.45 to 0.49-0.50 (true 0.5) using half as many
      blocks. Specify `subsets`, `s`, or `min_cooccurrence` to override.
- Added citation for the LG/SM datasets: Melo, Marroig and Wolf (2019),
  *Journal of Heredity* 110, 479-493, `doi:10.1093/jhered/esz011`.
- Added four precomputed vignettes on the LG/SM F3 growth traits
  (`vignettes/*.Rmd.orig`, `vignettes/precompute.R`): `G` estimation and
  LKJ prior selection, additive and dominance genome scans,
  locus-implied `G`, and genotype-by-sex scans.
- Extended `lgsm_f3` to all nine weekly weight gains (`growth12` through
  `growth910`, indexed under `lgsm_traits$growth`); original analyses
  used the first seven.
- [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  (experimental) estimates genetic covariances within and between levels
  of a discrete environment using a character-state model fitted via
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)
  (defaulting to `"sommer"`). Returns state-level `G`, block-diagonal
  `E`, and cross-environment correlations `corr_between`. Passing the
  result as `fit` to
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
  applies an environment-specific background covariance using a
  generalised eigendecomposition per connected component of `A`,
  eliminating inflation from polygenic G×E at the cost of mild
  conservatism due to downward bias in estimated cross-environment
  correlations.
- `indri_gwas(gxe = )` adds SNP-by-environment interactions with named
  columns of `X`, returning joint tests in `pvalues`, conditional
  interaction tests in `pvalues_gxe`, and interaction effects in `gxe`
  (SNPs by traits by environments). Compatible with multi-trait and
  single-trait scans, LMM and LM, dominance (as a main effect), and
  permutations; non-estimable SNPs are flagged in `gxe_estimable`.
  Visualised via `plot(scan, which = "gxe")`.
- [`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md)
  computes implied additive (`G`) and dominance (`D`) covariance
  matrices from per-locus additive and dominance effects, allele
  frequencies, and linkage disequilibrium (Melo, Marroig and Wolf 2019,
  Eqs. 7-14). Accepts
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
  outputs or external effect tables (with locus names, optional
  `traits_in = "rows"`, and validation checks for 0/1/2 coding and
  transposed inputs).

## indri 0.3.0

Added association scans, residual covariance `E`, and the LG/SM F3
intercross datasets.

### New features

- [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
  runs genome-wide association scans using the assembled covariances,
  performing either a joint multi-trait test per SNP or separate
  single-trait tests in an LMM (with `A`) or LM. Diagonalising the
  covariance once reduces runtime to one `N x N` genotype rotation plus
  `O(N P)` per SNP. All tests are likelihood ratios with the overall
  variance scale profiled.
  - Multi-trait LMMs use `G` and `E` for covariance shape and
    re-estimate the variance ratio `delta` once by REML under the null
    (returned as `delta`, or fixed via `delta =`).
  - Single-trait LMMs fit each trait’s variance ratio by REML or inherit
    it from `fit` via `single_trait_variance = "fit"`.
  - Multi-trait LMs use the residual covariance of `Y` after removing
    `X`.
  - `dominance = TRUE` adds heterozygote indicators, returning joint
    tests in `pvalues`, conditional dominance tests in
    `pvalues_dominance`, and effects in `a` and `d`
    (`dominance_estimable` flags SNPs with only two observed classes).
  - `adjust = "bonferroni"` or `"effective"` adjusts single-trait
    p-values across traits.
  - Rows are matched by name across `Y`, `genotypes`, `A`, and `X`;
    missing genotypes are mean-imputed, and monomorphic SNPs return
    `NA`.
  - `n_permutations` computes `pvalues_empirical` and permutation-based
    FDR estimates (`qvalues_empirical`), with `fdr` returning
    `fdr_threshold` (estimating the FDR directly rather than taking the
    `fdr`-quantile of permuted p-values as in LiMMBo).
  - Added [`print()`](https://rdrr.io/r/base/print.html),
    [`summary()`](https://rdrr.io/r/base/summary.html),
    [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html), and
    `ggplot2`-based Manhattan/QQ
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods,
    carrying `snp_info` metadata into outputs.
  - Verified against dense GLS references and LiMMBo test outputs.
- [`indri_effective_tests()`](https://diogro.github.io/indri/reference/indri_effective_tests.md)
  computes Galwey’s (2009) effective number of independent traits,
  optionally on residuals after removing `X`.
- [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) now
  returns `E` in the units of `Y`, computed as the residual covariance
  after `X` minus the relatedness-scaled assembled `G`, with eigenvalues
  floored at `1e-3` of the largest. `E_bar` retains the plain block
  residual average for reference; it is excluded from scanning because
  at 30 traits it was strongly indefinite, causing a 66x false-positive
  inflation at `1e-4`. Earlier fits lacking `E` must be refitted for
  multi-trait scans.
- Added `examples/gwas.R`, demonstrating the complete pipeline on
  simulated sibships.
- Added LG/SM F3 intercross datasets: `lgsm_f3` (1611 mice with
  pedigree, rearing covariates, weekly gains, raw weights, mandible
  areas, and necropsy weights; indexed by `lgsm_traits`),
  `lgsm_genotypes` (353 markers in `A`, `D`, and `I` codings for F3 and
  F2 mice), `lgsm_markers`, `lgsm_pedigree`, and `lgsm_A` (treating F2
  parents as unrelated founders; four missing sires were inferred via
  Mendelian exclusion and flagged in `sire_inferred`).

## indri 0.2.0

### Breaking changes

- `G`, `G_bar`, `G_draws`, and `sigma_G` are now returned in the units
  of `Y`. Objects saved under 0.1.0 store standardised `G`.

### New features

- REML engines (`sommer`, `asreml`) now provide uncertainty via normal
  draws from each block’s sampling covariance, assembled alongside
  `stanimal` draws.
- `spread = "mixture"` is now the default draw-assembly method, and
  `corrG_draws` mixes each block’s correlation draws directly, restoring
  empirical coverage from 40% (under averaging) to near-nominal at 95%.
- Non-converged REML blocks are reported in `fit$diagnostics`.
- REML engines now accept starting values and single-trait blocks.
- `stanimal` blocks share a single eigendecomposition of `A` (requires
  `stanimal >= 0.8.0`).

### Defaults

- Default subset size `s = 3` (up to four traits) for all engines, with
  minimum pair coverage 3 for `stanimal` and 1 for REML engines.
- `stanimal` blocks default to `lkj_prior = 1`.
- `asreml` defaults to two workers (matching standard two-seat
  licences).

### Bug fixes

- Fixed trait ordering in `sommer`, which previously returned blocks
  sorted alphabetically rather than in the column order of `Y`.

## indri 0.1.0

- First version: trait subsets with guaranteed pair coverage
  ([`indri_subsets()`](https://diogro.github.io/indri/reference/indri_subsets.md)),
  block assembly
  ([`indri_assemble()`](https://diogro.github.io/indri/reference/indri_assemble.md),
  [`indri_assemble_draws()`](https://diogro.github.io/indri/reference/indri_assemble_draws.md)),
  a least-squares projection onto the PSD cone
  ([`indri_project_psd()`](https://diogro.github.io/indri/reference/indri_project_psd.md)),
  pluggable block engines (stanimal, sommer, asreml) and
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md).
