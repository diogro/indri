# Changelog

## indri 1.3.0

The built-in REML engine is compiled, and
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) is up to
30 times faster (2 times with 1000 individuals, where decomposing `A`
takes most of the time).

- The `"reml"` engine is compiled (C++ with Eigen). A four-trait block
  of 300 individuals takes 0.2 ms instead of 22, one with 30 nurses 6 ms
  instead of 127, and one with 3% of the values missing 2 ms instead
  of 72. The estimates are the same. The blocks of a
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) call
  share one rotation of the data, start from moment estimates, and take
  Newton steps in the covariances themselves, about three per complete
  block. Blocks at a singular `G` or `E` are certified as converged more
  often. Installing indri from source now needs a C++ compiler and the
  RcppEigen package.
- [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) is
  faster around the block fits: the projection of `G`, the correlation
  draws and the mixing of draws no longer loop over blocks or draws
  entry by entry. With the default engine on one core, 24 traits take
  0.4 seconds instead of 13, and 100 traits (2475 blocks) 5.5.

## indri 1.2.0

A built-in REML engine, now the default of
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md).

- **[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) uses
  the new `"reml"` engine by default**, instead of `"stanimal"`. The
  same call now gives REML estimates, with intervals from their sampling
  distribution in place of posterior draws, and fits each pair of traits
  in at least one block instead of three. It needs no other package. In
  simulated scans of 300 individuals it was calibrated and had slightly
  more power than stanimal (DEVELOPMENT.md). `engine = "stanimal"` gives
  the previous behaviour. Traits never observed in the same individual
  need another engine.
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  keeps `"sommer"`.
  [`indri_engine()`](https://diogro.github.io/indri/reference/indri_engine.md)
  without a name returns the `"reml"` engine too, and
  [`indri_engines()`](https://diogro.github.io/indri/reference/indri_engine.md)
  lists it first.
- `fit_G(engine = "reml")`: a built-in REML engine that needs no other
  package. It rotates the data by the eigenvectors of `A`, which makes
  the individuals independent, and gives the estimates and standard
  errors of sommer and asreml: whole fits of 12 traits took 1 to 3
  seconds against 13 to 29 with sommer. Every block of those fits was
  certified as converged, singular ones included. Extra random effects
  (`random`, a nurse or litter) and gaps in `Y` are handled exactly. A
  four-trait model of 2133 mice with a genomic `A`, 219 nurses and 247
  gaps took 43 seconds, and matched asreml’s covariances to 1e-5.
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  refuses the engine.

## indri 1.1.0

Window variance-component scans (experimental).

- [`indri_gwas_local()`](https://diogro.github.io/indri/reference/indri_gwas_local.md)
  (experimental) tests, window by window, whether the local relationship
  of the individuals (their sharing of haplotypes in a window of phased
  markers) explains variance beyond the polygenic background: the test
  of combined linkage-disequilibrium and linkage analysis (cLDLA), in
  indri’s linear mixed models, for one trait or all traits at once. The
  window term has the trait covariance shape of `G`, so each test has
  one parameter. A restricted likelihood-ratio test (with `delta` held
  at its null value or refitted) or a variance-component score test;
  windows from phased haplotypes (`kernel = "identical"` or `"match"`),
  from founder dosages of a multi-parent cross (`founders`, windows of
  weighted positions, the dosages of each chromosome rotated once), or
  as loadings from another program (`windows`). Extra random effects
  (`random`, a litter or nurse) are supported with the null `delta` held
  fixed. `share` gives each window’s share of the trait variances;
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) have methods
  for window scans.

## indri 1.0.0

The genotype-by-environment scans remain experimental.

- [`plot.indri_mgp()`](https://diogro.github.io/indri/reference/plot.indri_mgp.md)
  returns a ggplot2 object (scree, phenotypic coefficients faceted by
  dimension, genetic coefficients along the genome), like
  [`plot.indri_gwas()`](https://diogro.github.io/indri/reference/plot.indri_gwas.md).
- The MGP vignette’s figures are drawn with ggplot2 at higher
  resolution; Figure 6 is split into its phenotypic and genetic panels,
  and the genetic-space labels are placed with ggrepel (now in
  Suggests).

## indri 0.10.0

Multivariate genotype-phenotype mapping (Mitteroecker, Cheverud and
Pavlicev 2016, Genetics 202, 1345-1363).

- `indri_mgp(Y, genotypes)` finds pairs of latent variables, a
  combination of genotype scores and a combination of traits, with
  maximal association, by a singular value decomposition of the
  markers-by-traits association matrix. `approach` picks what is
  maximised: the genetic effect, the genetic variance (default;
  reduced-rank regression), the heritability (canonical correlation) or
  the covariance (partial least squares).
- Covariates in `X` are partialled out of traits and genotypes;
  `dominance = TRUE` adds heterozygote columns; `n_components` or
  `ridge` regularise `(Z'Z)^-1` when markers are collinear or outnumber
  the individuals (Appendix B), and `A` gives the generalised
  least-squares variant.
- Each dimension is tested as a whole by permuting the traits
  (`n_permutations`, optionally within `strata`), sequentially: the
  earlier dimensions are removed before permuting. The paper’s test (the
  `k`-th permuted singular value) rejected a null second dimension in
  21% of simulations at 0.05, the sequential one in 3%; it is not
  offered. `cv` (folds or `"loo"`) gives the out-of-sample share of each
  phenotypic latent variable explained. `G_markers` is the
  marker-implied genetic covariance (Eq. B2).
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) (scree,
  phenotypic and genetic coefficients) work on the result.
- Tested against the paper’s matrices, its Figure S1, the invariance of
  Appendix B and
  [`stats::cancor()`](https://rdrr.io/r/stats/cancor.html)
  (`test-mgp.R`).
- New vignette, *Multivariate genotype-phenotype mapping*: the paper’s
  analyses, one by one, on the organ weights and body weight of the
  LG/SM F3 (`lgsm_f3`), with permutations within families. The paper’s
  own Dryad deposit is not used: its weight and tail-length columns are
  not in the order of the mice (see `DEVELOPMENT.md`).

## indri 0.9.1

- The package moved from `package/` to the repository root, so it
  installs with `remotes::install_github("diogro/indri")`, without
  `subdir`. No change to any estimator or scan.

## indri 0.9.0

Association scans with extra random effects.

- `indri_gwas(random = , random_cov = )` and
  `indri_gwas_haplotypes(random = , random_cov = )` scan with a
  covariance that has random terms next to the polygenic one,
  `V = G (x) A + sum_r C_r (x) Z_r Z_r' + delta E (x) I`: a litter,
  nurse, cage or batch, with its own trait covariance `C_r` (from
  `fit$random` of `fit_G(random = )`, or given). Multi- and single-trait
  modes, SNPs and founder haplotypes; `delta` is fitted by REML under
  the null as before.
- The scan keeps the rotation by the eigenvectors of `A` and adds the
  random terms as a low-rank update through the Woodbury identity, so it
  never forms the `NP x NP` covariance; a term with `L` levels adds
  `O(N P L)` per marker column. It reproduces the rotation path exactly
  when the random covariances are zero, and dense GLS otherwise
  (`test-gwas-random.R`).
- Why: entering a shared environment as fixed dummies can discard much
  of the information. When every level is one family (whole litters
  fostered, or kept with their mother), the dummies absorb the family
  means and the scan only uses segregation within families; leaving the
  term out instead lets it pass for relatedness, and biases `G`.
  `examples/gwas_random_calibration.R` compares the three.
- [`indri_gls()`](https://diogro.github.io/indri/reference/indri_gls.md):
  generalised least squares under the same covariance (with or without
  `random`), for models with many marker terms at once, such as the
  founder effects of all QTL estimated jointly; returns the effects,
  their covariance and the REML `delta`.
- Not yet with `dominance`, `gxe`, permutations, `fdr` or
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md).

## indri 0.8.0

Extra random effects in
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md).

- `fit_G(random = list(nurse = ..., dam = ...))` fits extra random
  effects, each a factor over the individuals with its own unstructured
  trait covariance, next to `G` and the residual (sommer and asreml
  engines). The covariances are assembled from the blocks and returned
  in `random`, in the units of `Y`; `E` has them removed. For maternal
  effects in cross-fostered designs (birth mother and nurse), litters,
  cages.

## indri 0.7.0

G from founder haplotype effects.

- [`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md)
  takes multi-allelic loci: founder effects (an array, loci by founders
  by traits, or an
  [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
  scan) with the founder dosages (`haplotypes`) or frequencies (`p`,
  loci by founders). A locus contributes `beta' Cov(h) beta`, \`2 sum_f
  p_f (beta_f - beta.)(beta_f
  - beta.)‘`under Hardy-Weinberg, which reduces to`2 p q alpha alpha’\`
    for two alleles; LD between loci comes from the cross-covariances of
    the dosages.
- [`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md)
  also returns the genic and LD parts of `G` (`genic`, `ld`) and each
  locus’s contribution (`contributions`, traits by traits by loci), and
  selects loci by name with `loci`.
- Before, passing an
  [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
  scan used the spread of the founder effects as if it were a biallelic
  effect; it now uses the founder effects.

## indri 0.6.0

Founder haplotype scans.

- [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
  tests the founder dosages of multi-parent crosses (advanced
  intercrosses, Diversity Outbred, MAGIC, heterogeneous stocks) at each
  position jointly, in the multi-trait or single-trait LMM of
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md):
  same rotation, REML variance ratio and fixed `G` and `E`, with `F - 1`
  degrees of freedom per trait for `F` founders. It returns an
  `indri_gwas` scan with the founder effects (centred on the mean
  founder) and their spread per trait, so
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) work on
  it. Checked against dense GLS references.

- [`summary()`](https://rdrr.io/r/base/summary.html) of a scan uses the
  degrees of freedom of its test for the genomic inflation factor.

## indri 0.5.0

GEMMA from R.

- [`indri_gemma()`](https://diogro.github.io/indri/reference/indri_gemma.md)
  runs GEMMA’s linear mixed model association tests from R: multi-trait
  (one joint test per SNP) or per trait, with the Wald, likelihood ratio
  or score test, and optionally with leave-one-chromosome-out (LOCO)
  relationship matrices. Each run writes its own files, so runs in
  parallel cannot read each other’s results. The scan is returned as an
  `indri_gwas` object, so
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) and
  [`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md)
  work on it, with GEMMA’s null-model REML `Vg` and `Ve` for each run.
  Point indri at the program with `options(indri.gemma = <path>)`,
  `gemma = <path>` or the PATH. It replaces the GEMMA wrappers of the
  AtchleyMice package.

- [`indri_gemma_kinship()`](https://diogro.github.io/indri/reference/indri_gemma_kinship.md)
  gives GEMMA’s centred genomic relationship matrix (`-gk 1`) and the
  exact LOCO matrices, computed once from per-chromosome parts.

## indri 0.4.0

Genotype-by-environment scans, environment-specific genetic covariance
(experimental), a WOMBAT engine, four vignettes on the LG/SM F3 mice.

- A fourth block engine, `"wombat"`, runs Karin Meyer’s WOMBAT REML
  program (Linux and Windows, free for academic use) on each subset. It
  matches the sommer engine on G, E, standard errors and `vcov` to about
  1e-5, takes covariates and gaps in `Y`, and holds residual covariances
  between traits that no individual has together (character states in
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md))
  at zero instead of estimating them. Point indri at the binary with
  `options(indri.wombat = <path>)`,
  `engine_args = list(wombat = <path>)` or the PATH.
  `engine_args = list(wombat_rank = q)` fits G at reduced rank (WOMBAT’s
  principal-component analysis), for blocks whose full-rank estimate
  sits on the positive-definite boundary.

- [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  fits trait-paired subsets by default: one block per pair of traits,
  holding both traits in every environment. With
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)’s usual
  subsets most blocks held a trait in one environment only, and the
  projection onto a positive semi-definite `G` pulled the
  cross-environment covariances towards zero. In simulations (10 and 30
  traits) the mean cross-sex genetic correlation rose from 0.67-0.77 to
  0.84-0.85 for a true 1 and from 0.38-0.45 to 0.49-0.50 for a true 0.5,
  with half the blocks. Pass `subsets`, `s` or `min_cooccurrence` for
  the old design.

- The LG/SM data sets cite their source: Melo, Marroig and Wolf (2019),
  Journal of Heredity 110, 479-493, <doi:10.1093/jhered/esz011>.

- Four vignettes on the growth traits of the LG/SM F3 mice: G estimation
  with the three engines and the choice of LKJ prior, genome scans for
  additive and dominance effects, G from locus effects, and
  genotype-by-sex scans. They are precomputed (`vignettes/*.Rmd.orig`,
  `vignettes/precompute.R`).

- `lgsm_f3` has all nine weekly gains (`growth12` to `growth910`, the
  `growth` class of `lgsm_traits`); the original analyses used the first
  seven.

- [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  (experimental) estimates the genetic covariance of traits within and
  between the groups of a discrete environment (sex, diet, site),
  fitting each trait in each environment as its own “character state”
  with [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)
  (sommer by default). `G` holds the within-environment blocks and the
  genetic covariance between environments (`corr_between`: each trait’s
  cross-environment genetic correlation); `E` is block diagonal, as no
  individual is observed in two environments. The first step towards
  modelling polygenic GxE in the association scans: pass the result to
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
  as `fit` and the scan uses an environment-specific background
  covariance (each pair of individuals’ genetic covariance depends on
  both their environments). The scan rotates by a generalized
  eigendecomposition per connected component of `A`, so it stays fast
  for family data; it matches a dense GLS, and reduces to the usual scan
  when the background has no GxE. With it, the interaction tests are no
  longer inflated by polygenic GxE, but they are conservative:
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  underestimates cross-environment genetic correlations (0.67-0.77 for a
  true 1 in simulations).

- `indri_gwas(gxe = )` fits genotype-by-environment interactions: each
  SNP’s dosage also enters multiplied by the named columns of `X` (sex,
  diet, a covariate), whose main effects are in the model already.
  `pvalues` is the joint test of the SNP’s main effect and interactions,
  `pvalues_gxe` the interactions given the main effect, with the
  interaction effects in `gxe` (SNPs by traits by environments). Works
  for multi- and single-trait scans, LMM or LM, with dominance (as a
  main effect) and permutations; SNPs whose interactions cannot be
  estimated keep the main-effect test (`gxe_estimable`).
  `plot(scan, which = "gxe")` draws the interaction tests. GxE in the
  background covariance is not modelled.

- [`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md)
  builds the additive (`G`) and dominance (`D`) covariance matrices
  implied by per-locus additive and dominance effects, allele
  frequencies and linkage disequilibrium (Melo, Marroig and Wolf 2019,
  Eqs. 7-14). It takes
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)’s
  `a` and `d` directly, with frequencies and composite LD from the
  genotypes, or effects from other software: a data frame with a column
  of locus names, traits in rows or in columns (`traits_in`), loci
  matched to the genotypes (and to `d`, `p`, `lambda`) by name, and
  errors for 0/1/2 codings and transposed effects. The help page sets
  out the effect-allele, dominance and unit conventions the effects must
  follow.

## indri 0.3.0

Association scans, the residual covariance, and data from an LG/SM
intercross. `fit$E` is new; see below for how it is computed.

### New features

- [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
  runs genome-wide association scans with the covariances indri
  estimates: one multi-trait “any effect” test per SNP across all the
  traits, or one test per SNP and trait, in a linear mixed model with
  the relationship matrix `A` or in a linear model. The covariance is
  diagonalised once, so a scan costs one `N x N` rotation of the
  genotypes plus `O(N P)` per SNP. Every test is a likelihood ratio with
  the overall scale profiled.
  - The multi-trait mixed model uses `G` and `E` as the shape of the
    covariance and re-fits one ratio `delta` between them by REML under
    the null, so the test stays calibrated if they are off in scale.
    `delta` is returned (near 1 when `G` and `E` describe the data) and
    can be fixed with `delta =`.
  - Single-trait mixed models fit each trait’s variance ratio by REML,
    or take it from the fit with `single_trait_variance = "fit"`.
  - The multi-trait linear model uses the residual covariance of `Y`
    after `X`.
  - `dominance = TRUE` adds a heterozygote indicator for each SNP:
    `pvalues` becomes the joint additive + dominance test,
    `pvalues_dominance` tests dominance given the additive effect, and
    `a` and `d` hold the two effects. SNPs seen in only two genotype
    classes keep the additive test (`dominance_estimable`).
  - `adjust = "bonferroni"` or `"effective"` corrects single-trait
    p-values for the number of traits.
  - Samples are matched by row name across `Y`, `genotypes`, `A` and
    `X`; missing genotypes are mean-imputed; monomorphic SNPs get `NA`.
  - `n_permutations` reruns the scan with permuted genotypes:
    `pvalues_empirical`, and `qvalues_empirical`, a permutation estimate
    of the false discovery rate; `fdr` gives the p-value threshold at
    that rate (`fdr_threshold`). LiMMBo’s “empirical FDR” was the
    `fdr`-quantile of the permuted p-values, an uncorrected threshold;
    indri estimates the FDR.
  - [`print()`](https://rdrr.io/r/base/print.html),
    [`summary()`](https://rdrr.io/r/base/summary.html) (top SNPs,
    genomic inflation),
    [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html), and
    ggplot2 Manhattan and QQ plots
    ([`plot()`](https://rdrr.io/r/graphics/plot.default.html));
    `snp_info` carries SNP positions into the results.
  - Checked against dense GLS and against LiMMBo’s results on its own
    test data.
- [`indri_effective_tests()`](https://diogro.github.io/indri/reference/indri_effective_tests.md)
  gives Galwey’s (2009) effective number of independent traits, from the
  residuals after `X` when a design is given.
- [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) returns
  `E`, the residual covariance in the units of `Y`: the covariance of
  the residuals of `Y` on `X` minus the assembled `G` (scaled for the
  relatedness in `A`), with eigenvalues floored at 1e-3 of the largest.
  `E_bar` is the average of the block residual covariances. The block
  average is not used for `E`: at 30 traits it was strongly indefinite,
  its projection had eigenvalues near zero, and the multi-trait test ran
  at 66 times its nominal rate at 1e-4. Fits made by earlier versions
  have no `E` and cannot drive the multi-trait scan.
- `examples/gwas.R` runs the whole pipeline on simulated sibs in
  seconds.
- Data from an F3 intercross of the LG/J and SM/J mouse strains:
  `lgsm_f3` (1611 mice with pedigree, rearing, and four trait classes:
  weekly weight gains, raw weekly weights, mandible areas and necropsy
  weights; `lgsm_traits` lists them), `lgsm_genotypes` (353 markers in
  the additive, dominance and imprinting design, for the F3 mice and
  their F2 parents), `lgsm_markers` (the map), `lgsm_pedigree` and
  `lgsm_A` (the F3 relationship matrix, with the F2 parents as unrelated
  founders: the P strains are inbred and the F1 all heterozygous). The
  four sires missing in the source were inferred from the markers by
  Mendelian exclusion (`sire_inferred`). Provenance still to be
  documented.

## indri 0.2.0

### Breaking changes

- `G`, `G_bar`, `G_draws` and `sigma_G` are returned in the units of
  `Y`. Fits saved by 0.1.0 hold a standardised `G`.

### New features

- The REML engines (sommer, asreml) report uncertainty: normal draws
  from each block’s sampling covariance, assembled like stanimal’s
  posterior draws.
- `spread = "mixture"` is the default way to assemble draws, and
  `corrG_draws` mixes each block’s own correlation draws. Averaging the
  block draws had covered the true correlations 40% of the time at
  nominal 95%; the mixture brought that to nominal.
- Non-converged REML blocks are reported in `fit$diagnostics` instead of
  trusting a single convergence flag.
- REML engines take starting values and fit single-trait blocks.
- stanimal blocks share one eigendecomposition of `A` (needs stanimal
  \>= 0.8.0).

### Defaults

- Subsets of up to four traits (`s = 3`) for every engine; each pair in
  3 distinct blocks for stanimal and in at least 1 for the REML engines.
- The stanimal engine fits blocks with `lkj_prior = 1`.
- asreml runs two workers by default (one licence seat each).

### Bug fixes

- sommer returned blocks in alphabetical trait order, which put
  variances and covariances on the wrong traits; blocks now follow the
  columns of `Y`.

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
