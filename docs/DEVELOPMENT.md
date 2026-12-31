# Developing indri

This guide documents the repository layout, build and test commands,
design rationale, empirical benchmarks, and open issues for maintaining
`indri`. For usage guidance, see `AGENTS.md`.

## Layout

- The R package sits at the repository root. `README.md`, `AGENTS.md`,
  `DEVELOPMENT.md`, `examples/`, `results/` and `docs/` share the root
  with it and are listed in `.Rbuildignore`, so they are not in the
  built tarball.

| path | role |
|----|----|
| `R/fit_G.R` | [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md): standardisation, defaults, parallel blocks, REML draws, assembly, units, diagnostics, progress bar, extra random effects (`random`) |
| `R/fit_G_env.R` | [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md): character-state `G` within and between environments, trait-paired subsets |
| `R/subsets.R` | [`indri_subsets()`](https://diogro.github.io/indri/reference/indri_subsets.md): set cover, greedy top-up, distinct subsets |
| `R/assemble.R` | [`indri_assemble()`](https://diogro.github.io/indri/reference/indri_assemble.md), [`indri_assemble_draws()`](https://diogro.github.io/indri/reference/indri_assemble_draws.md) (`"mixture"` / `"average"`), weights |
| `R/project_psd.R` | [`indri_project_psd()`](https://diogro.github.io/indri/reference/indri_project_psd.md): least-squares PSD fit, analytic gradient |
| `R/a_forms.R` | forms of `A`: dense, inverse, sparse inverse, eigen |
| `R/engines.R` | registry, `init` checks, normal draws from `vcov` |
| `R/engine-stanimal.R`, `engine-sommer.R`, `engine-asreml.R`, `engine-wombat.R`, `engine-reml.R` | the engines |
| `src/reml.cpp` | the fit of a `reml` block: likelihood, derivatives and optimiser |
| `src/scan.cpp`, `src/scan_random.cpp`, `src/scan_local.cpp`, `src/scan_pairs.cpp`, `src/mgp.cpp` | the scans: rotation, REML `delta` and nested tests; the same with extra random effects; the window tests; the screen of SNP pairs; the permutations of [`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md) |
| `src/common.h`, `src/regression.h`, `src/indri.h`, `src/init.cpp` | shared helpers (conversions, errors, threads, Brent’s minimiser), the small regressions of the scans, declarations and registration. C++ with the Eigen headers of RcppEigen, called through `.Call` |
| `R/methods.R` | `print`, `summary`, `plot` for fits |
| `R/gwas.R` | [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md): rotation, REML `delta`, dominance, GxE, permutations and q-values; [`indri_effective_tests()`](https://diogro.github.io/indri/reference/indri_effective_tests.md) |
| `R/gwas-methods.R` | [`plot()`](https://rdrr.io/r/graphics/plot.default.html) (ggplot2 Manhattan/QQ) and [`summary()`](https://rdrr.io/r/base/summary.html) for scans |
| `R/gwas-haplotypes.R` | [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md): founder dosages tested jointly per position, reusing the scan rotation and nested fits of `gwas.R` |
| `R/gwas-random.R` | scans with extra random effects (`random =` of [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md) and [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)) and [`indri_gls()`](https://diogro.github.io/indri/reference/indri_gls.md): the rotation plus a low-rank (Woodbury) update for `C_r (x) Z_r Z_r'`, REML `delta`, nested GLS tests |
| `R/gwas-local.R` | [`indri_gwas_local()`](https://diogro.github.io/indri/reference/indri_gwas_local.md) (experimental): window variance-component scans (cLDLA), window loadings from phased haplotypes, the Woodbury REML per window, the LRT and the score test |
| `R/epistasis.R` | [`indri_epistasis()`](https://diogro.github.io/indri/reference/indri_epistasis.md) (experimental): interactions between pairs of SNPs, orthogonal coding, exact tests through the nested fits of `gwas.R`, and the refit of the pairs that the screen keeps |
| `R/gemma.R` | [`indri_gemma()`](https://diogro.github.io/indri/reference/indri_gemma.md): GEMMA LMM scans from R (BIMBAM files per run, LOCO), returned as `indri_gwas`; [`indri_gemma_kinship()`](https://diogro.github.io/indri/reference/indri_gemma_kinship.md) |
| `R/mgp.R` | [`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md): multivariate genotype-phenotype mapping (Mitteroecker, Cheverud and Pavlicev 2016), the four SVD approaches with a truncated-PC or ridge inverse, GLS on `A`, permutations per dimension, k-fold and leave-one-out cross-validation |
| `R/locus_G.R` | [`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md): G and D from per-locus effects, frequencies and LD (Melo, Marroig and Wolf 2019), biallelic or founder haplotypes |
| `R/data.R`, `data-raw/lgsm.R` | the LG/SM F3 data sets and the script that builds them from `../mouseGrowthQTLs` |
| `tests/testthat/` | the spec; `fixtures/limmbo/` holds limmbo’s association results on its test data, with the script that made them |
| `examples/` | studies and worked examples; see `examples/README.md` |
| `results/` | study outputs; only the summary tables named in `.gitignore` are tracked |

- `vignettes/` holds five worked analyses of the LG/SM growth data and a
  reproduction of the paper behind
  [`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
  (`indri-mgp`). They are **precomputed**: each `*.Rmd.orig` is the
  source, and `precompute.R` knits it into the `*.Rmd` that ships, with
  its output and figures (`vignettes/figures/`) in place, because the
  fits take up to half an hour. Edit the `.Rmd.orig`, never the `.Rmd`,
  then rerun `(cd vignettes && Rscript precompute.R <name>)` with the
  current package installed and BLAS capped (rule 9), and commit the
  `.Rmd` and figures with it. The vignettes reuse earlier ones’ fits
  through `vignettes/cache/` (ignored), so run them in order: `indri-G`,
  `indri-gwas`, `indri-locus-G`, `indri-gxe`, `indri-epistasis` (40
  minutes on 8 cores, most of it the simulated scans); `indri-mgp`
  stands alone (about 10 minutes on 8 cores, most of it the
  leave-one-out fits).
- `docs/` is the pkgdown site served by GitHub Pages (from `main`,
  `/docs`). It is generated: configure it in `_pkgdown.yml` and rebuild
  with `Rscript pkgdown/build_site.R` (`--lazy` for changed pages only).
  The home page is the repository `README.md`, copied to the generated
  `pkgdown/index.md` without its own copy of the logo and with links to
  repository files pointed at GitHub, so edit the README, not that file.
  `pkgdown/build_site.R` and `extra.scss` are shared with the sibling
  packages’ sites; keep the copies identical. A new exported function
  must be added to the reference index in `_pkgdown.yml`, or the build
  stops. Rebuild when the README, the vignettes, the Rd files or the
  NEWS change, and commit the result.

## Commands

``` sh
R CMD INSTALL .                              # install
Rscript -e 'devtools::document()'            # regenerate man/ after roxygen edits
Rscript -e 'devtools::test()'                # the suite
```

Run from the repository root. The suite is the spec: subsets, assembly,
projection, the four engines, parallelism, scale and units, uncertainty,
diagnostics, progress, association scans and the shipped data. The
asreml tests skip without a licence, the wombat fit tests on macOS and
the GEMMA tests without the program. **Reinstall before running tests
that use parallel blocks**: PSOCK workers load the installed package.

## Design

Scope decision of record: `G` (and the `E` required by association
scans) from `Y`, `X`, and a known `A`, fitted through interchangeable
block engines, together with association scans built on those estimates.
Out of scope: reporting `P` or `h2`, uncertainty on `E`, breeding
values, imputation, model comparison, and CLI parity with `limmbo`.

`indri` draws on two existing packages. **LiMMBo** (Python, `../limmbo`)
fits REML on overlapping trait subsets and reassembles them into one
matrix without uncertainty estimates. **stanimal** (`../stanimal`) fits
full Bayesian animal models in Stan, providing posterior draws at high
computational cost in the number of traits. `indri` combines LiMMBo’s
subsetting architecture with interchangeable Bayesian and REML block
engines.

### Why the estimator must be two-stage

This constraint holds independently of the chosen engine.

LiMMBo’s runtime advantage comes from **decentralising `E`**: each
subset fits its own small residual covariance and optimisation problem,
yielding total cost `b * O(N s^4 + s^5)` for small fixed `s`.

The alternative—maintaining one global `E` while evaluating the
likelihood on subsets (a composite likelihood)—does not reduce
complexity. Covering all pairs requires `b ~ K^2 / s^2` subsets, giving
total cost `sum_j O(N s^2 + s^3) ~ O(N K^2)`, matching the full model
while introducing a noisier objective over the same parameters.

A faithful implementation therefore decentralises `E` as well, enforcing
a two-stage structure:

    stage 1   b independent small fits (any engine)   ->  G_j, E_j, + uncertainty
    stage 2   assemble the blocks into one K x K       ->  G, corrG, draws

Stage 2 (averaging, PSD projection, and draw assembly) belongs to
`indri`; stage 1 is delegated to the selected engine.

**Output interpretation.** `G` is a least-squares PSD fit to the subset
estimates, targeting LiMMBo’s estimand. Because subsets share traits and
data, `G_draws` and `corrG_draws` represent an *assembled* marginal
spread rather than a joint posterior over the full matrix; their
empirical coverage is evaluated via simulation below.

### The pipeline

    Y, X, A
      |  standardise each trait once (all observed values)      -> Y_std, y_sd
      |  prepare A once: dense, inverse, sparse inverse, eigen  -> a_forms
      +-> indri_subsets(K, s, c)        distinct subsets, every pair in >= c of them
      +-> block fits, parallel over blocks (one engine per fit)
      |     engine$fit(Y_std[, I_j], X, a_forms)  -> G_j, E_j, draws | se + vcov
      +-> REML only: normal draws of each block's G from its vcov
      +-> assembly, on the standardised scale
      |     weighted average                    -> G_bar
      |     least-squares PSD projection        -> G
      |     mixture of block draws              -> G_draws, corrG_draws
      +-> G, G_bar, G_draws, sigma_G to the units of Y (entry i,j times y_sd_i y_sd_j)
      +-> E: residual covariance after X, minus c G (and the random terms), floored

Properties the design relies on:

1.  **A common scale, by construction.** Engines treat scale differently
    (stanimal standardises internally; sommer and asreml do not), so
    indri standardises once, globally, before subsetting, and every
    engine sees the same numbers. Fitting, weights, averaging, the
    projection and every draw run on that scale. Only the assembled
    covariances are converted to the units of `Y` at the end, and not
    re-projected: the unweighted projection objective depends on the
    units. `corrG` is scale-free; raw `blocks` stay standardised.
2.  **A is prepared once.** Each engine declares the form it needs
    (`dense`, `inverse`, `sparse_inverse`, `eigen`), and each form is
    built once per call, not per block. The stanimal engine shares one
    eigendecomposition of `A` across all blocks. Eigendecompositions are
    also kept between calls (`.indri_eigen_A()`), for repeated fits and
    for the scans after a fit: the last five, up to
    `options(indri.eigen_cache)` megabytes, matched by
    [`identical()`](https://rdrr.io/r/base/identical.html) on the values
    of `A`, not by a hash.
3.  **`cores` is a budget, not a worker count.** A stanimal block brings
    its own chains, so
    `per_block_cores = engine_args$cores %||% min(chains, cores)` and
    `blocks_in_parallel = floor(cores / per_block_cores)`. `chains` is a
    statistical setting and is never changed. Blocks run in PSOCK
    workers.
4.  **Average linearly, project once.** The point estimate projects the
    average of the block means; draws are never projected one by one.

### Subsets

`indri_subsets(K, s, min_cooccurrence)` is LiMMBo’s set-cover
construction (`multiple_set_covers_all`): trait pairs are put in a
seeded random order and covered in windows of `s - 1` pairs, so a subset
holds up to `2 (s - 1)` traits (four at `s = 3`), not `s`. Three
deliberate departures from LiMMBo:

- **Seeded and reproducible**, and the caller’s random state is restored
  (LiMMBo draws its order from numpy’s global generator).
- **The coverage guarantee holds.** LiMMBo’s passes cover each pair only
  `ceiling(c / 2)` times and leave the rest to chance; indri tops up
  with greedily built subsets until every pair reaches `c`. Keep the
  test that sweeps seeds: a single seed once passed while the guarantee
  was broken.
- **Distinct contexts.** A subset is never repeated, and `c` counts
  distinct subsets: a pair estimated twice in the same trait context
  adds nothing (for a REML engine it is the same number). `c` is capped
  at the number of distinct subsets of that width containing a pair
  (one, for pairs).

[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
uses **trait-paired subsets** instead: one block per trait pair, with
both traits in every environment, so each cross-environment covariance
is estimated next to its own within-environment variances (the
measurement behind this is under “Genotype-by-environment tests”).

### The engine contract

An engine is a list with a `name`, `capabilities` and
`fit(Y, X, a_forms, control)`:

``` r

engine$fit(Y, X, a_forms, control) -> list(
  G, E,          # s x s, required; on the standardised scale, in column order
  draws,         # s x s x D posterior draws (stanimal) or NULL
  se,            # s x s standard errors (REML) or NULL
  vcov,          # joint sampling covariance of the lower-triangle G entries
                 #   (REML), in (1,1), (2,1), (2,2), (3,1), ... order, or NULL
  random,        # named list of s x s covariances, with fit_G(random = )
  converged,     # TRUE/FALSE (REML) or max Rhat (stanimal)
  loglik, time   # where available
)
```

An engine can also have `prepare(Y, X, a_forms, control)`, for work that
all the blocks share, and `fit_prepared(shared, cols, control)`, which
fits the traits `cols` from what it returned.
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) then uses
these in place of `fit()` (the `reml` engine: the rotation by the
eigenvectors of `A`).

`capabilities`: `draws`, `se`, `vcov` (logical), `a_form` (`"dense"`,
`"inverse"`, `"sparse_inverse"`, `"eigen"`), `missing` (whether it
handles gaps in `Y`), `random` (extra random effects; reml, sommer and
asreml), and optionally `default_s`, `default_cooccurrence`,
`default_cores` and `default_chains`. **Capabilities are decided in the
main process**, not in `fit()`: PSOCK workers load the installed package
and may not have new helpers.

| engine | estimator | uncertainty | A form | gaps in Y | cost per block |
|----|----|----|----|----|----|
| `stanimal` | posterior mean (NUTS), phenotypic basis, `lkj_prior = 2` | posterior draws | eigendecomposition (shared) | modelled | highest |
| `sommer` | REML (`mmes`, AI with EM recovery) | `vcov` from its natural-scale parameters | dense `A^-1` | missing records skipped | low |
| `asreml` | REML (AI) | `vcov` = inverse AI matrix | sparse `A^-1` | partly observed rows kept | lowest; licence seats |
| `wombat` | REML (PX-EM then AI, WOMBAT program) | `vcov` = inverse AI matrix (`AvInfoCovs`) | sparse `A^-1` (`.gin` file) | missing records skipped; unidentified residual covariances held at zero | low; Linux/Windows binary |
| `reml` | REML (trust-region Newton, built in) | `vcov` = inverse AI matrix | eigendecomposition (shared) | exact, one column per gap | lowest, rising with gaps and random levels |

Rules:

1.  **One engine per fit.** The estimands differ (posterior mean under a
    prior vs REML), so blocks from different engines are never averaged
    together.
2.  **Output in the column order of `Y`.** An engine that returns
    matrices in another order (sommer sorts factor levels
    alphabetically) silently puts variances and covariances on the wrong
    traits.
3.  **One design for every engine.** `X` must have full column rank and
    be able to represent a constant (an intercept, or the indicators of
    every level of a factor), as stanimal requires: the responses are
    centred, and without a constant the REML engines would fit different
    models (`.indri_check_design()`).
4.  **Gaps are handled by every engine.** stanimal integrates them out;
    in sommer’s long format a gap is one missing record
    (`naMethodY = "exclude"` drops that row only), and asreml keeps
    partly observed rows (`na.method(y = "include")`), so an individual
    contributes every trait it has. The two REML engines agree exactly
    on gapped data. `missing = "model"` (default) passes gaps through;
    `"complete_block"` drops incomplete individuals once, before
    subsetting, and costs information (15% of values missing at random
    left 311 of 500 individuals and 29% wider standard errors, against
    7% when the gaps are kept).

Adding an engine: one `engine-*.R`, a registry entry in `engines.R`, a
test file (with trait names that do not sort in column order), and a
`Suggests:` line. Never load an engine at package load; check with
[`requireNamespace()`](https://rdrr.io/r/base/ns-load.html) in `fit()`.

### Engine specifics

- **stanimal** calls `lmm_animal()` with the prior chosen by
  `.indri_stanimal_prior()` unless `engine_args` says otherwise:
  `prior_basis = "phenotypic"` with `lkj_prior = 2`, or `"traits"` with
  `lkj_prior = 1` where the phenotypic basis does not exist (stanimal
  before 0.10.0, models other than the unstructured one, and blocks with
  a pair of traits observed together in fewer than two individuals, so
  all of
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)).
  Both are always passed by name: stanimal 0.10.0 changed its default
  basis and indri’s estimates changed with it, unnoticed. It also passes
  one eigendecomposition of `A` as `eigen_A` (stanimal \>= 0.8.0 takes
  `Q` and `lambda` as data; older versions decompose `A` themselves).
  Ascending eigenvalue order keeps a block bit-identical to a direct
  `lmm_animal()` fit. Each block writes CmdStan output to its own
  directory, deleted after the draws are read.
- **sommer** fits `mmes()` in long format:
  `value ~ 0 + trait (+ trait:x)`,
  `random = ~ vsm(usm(trait), ism(id), Gu = Ainv)`,
  `rcov = ~ vsm(usm(trait), ism(record))`, with bare `vsm`/`usm`/`ism`
  bound in the formula environment, trait levels in column order,
  `OMP_NUM_THREADS = 1`, and `covmatrix_mmes()` for G and E. `vcov`
  comes from `attr(fit$covParNative, "vcov")`, matched to traits by
  parameter name. Starting values go through `usm(trait, theta =)`.
- **asreml** fits in wide format, `cbind(...) ~ trait (+ trait:x)`,
  `random = ~ vm(id, Ainv):us(trait, init =)`,
  `rcov = ~ units:us(trait)`, then
  [`update()`](https://rdrr.io/r/stats/update.html); G and E are read
  from `summary(fit)$varcomp` (`"^vm\\("`, `"^units.*trait!trait"`),
  `vcov` from `fit$ai`. `engine_args` takes `init`, `maxit` (50) and
  `updates` (up to 5, only while unconverged): asreml’s own 13
  iterations stopped far from the optimum once `X` had covariates. Every
  process needs a licence seat.
- **wombat** writes `data.dat` (trait number, individual, `mu`,
  covariables, response; one record per observed trait, sorted by
  individual then trait), `animal.gin` (lower triangle of `A^-1` as
  column \<= row, after a line with log \|A\|) with `animal.codes`, and
  `indri.par` (`FIX mu`, `COV x(1)` for the columns of `X` beyond the
  constant, `RAN animal GIN`, `SUBJ animal`), runs
  `wombat --batch --threadsN` in a temporary directory per block, and
  reads `BestPoint` (header, then E and G as upper triangles),
  `AvInfoCovs` (information for E then G, inverted and reordered to vech
  order) and `Iterates` (its “seems to have converged” verdict). A
  covariance whose starting value is zero stays at zero, so identified
  covariances start at `0.25 / s` and residual covariances of traits
  never observed together start, and stay, at zero. WOMBAT runs under
  `ulimit -s unlimited` (the Linux build segfaults entering AI-REML at
  about 20 traits with an 8 MB stack), a non-zero exit is an error even
  when a `BestPoint` from an EM round exists, and `OVER MAXTRAIT` /
  `OVER MAXCOV` lines lift the compiled limits (42 traits, 19
  covariables). `engine_args$wombat_rank = q` fits G at reduced rank
  (`ANAL MUV PC`, `VAR animal s q`); that also needs `animal.matrix` (A
  itself, inverted from the sparse inverse), and its log L depends on
  log \|A\| once per component, which is why the GIN header carries the
  true value.
- **reml** rotates `Y` and `X` by the eigenvectors of `A`, so that
  record `i` has covariance `lambda_i G + E`, and diagonalises `G`
  against `E`, which leaves a diagonal covariance `D`. Everything else
  is a column of a matrix `U` next to it: the fixed effects, one fixed
  effect per missing cell (the restricted likelihood is then exactly
  that of the observed records), and for each random term its levels
  times the traits, with a unit penalty and loadings from the Cholesky
  factor of its covariance. An evaluation factorises
  `H = U'D^-1 U + penalty`, and no `N x N` matrix. The parameters are
  the Cholesky factors of `G`, the random covariances and `E`;
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) gets the exact
  gradient, and for the Hessian the average information plus the
  curvature of `L L'`. `E` has a floor of 1e-6 (the traits have unit
  variance), so a singular estimate can still be factorised. A block is
  certified when a Newton step would gain less than 1e-6 log-likelihood
  units and the derivatives with respect to `G` and the random
  covariances have no direction in which more variance helps. The second
  condition matters because `L L'` is stationary at a singular `L`
  whatever the likelihood does; a fit that fails it restarts from a step
  in that direction. [`nlminb()`](https://rdrr.io/r/stats/nlminb.html)’s
  own code is ignored: it can report false convergence at a singular
  covariance. Certified means a stationary point rather than a
  guaranteed global maximum. A pair of traits never observed together is
  refused (WOMBAT holds that residual covariance at zero), which rules
  out
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md).
  `engine_args` takes `init` and `max_iter`.
- **Single-trait blocks** are fitted by sommer and asreml with formulas
  that drop the `trait` factor; `init = list(G =, E =)` sets starting
  covariances for both.

### Assembly, projection and uncertainty

- **Average**: each entry is the (optionally inverse-variance weighted)
  mean over the subsets that contain both traits. The average of
  overlapping blocks is generally not PSD.
- **Projection** (`assembly = "ls"`, default): the PSD matrix `C = L L'`
  closest to all blocks at once,
  `sum_j || W_j * (C[I_j, I_j] - G_j) ||^2`, over the free entries of
  `L` by L-BFGS-B with an **analytic gradient**. `assembly = "average"`
  keeps the average, nudged onto the PSD cone.
- **Weights**: `"inverse_variance"` weights both averaging and
  projection by `se` (REML) or posterior variance (stanimal). Because it
  showed no clear advantage over equal weighting in benchmarks, equal
  weights remain the default.
- **Draws.** Every engine yields per-block draws: posterior draws for
  `stanimal`, and `n_draws` (1000) joint normal draws from each block’s
  `vcov` for REML engines. Normal draws are generated in the main
  process using a seed derived from `seed`, keeping results independent
  of worker count.
- **Assemble by mixture rather than average.** Because blocks are fitted
  to the same individuals, their estimation errors are strongly
  correlated while their Monte Carlo draws are independent. Averaging
  draw `d` across `c` covering blocks narrows interval width by roughly
  `sqrt(c)` (measured: 40% coverage at nominal 95%). Under
  `spread = "mixture"` (the default), each entry of each draw is sampled
  from a single covering block chosen at random. `corrG_draws` mixes
  each block’s correlation draws directly so all entries lie in
  `[-1, 1]`. Mixed draws are pointwise and need not be PSD.
- **`E` is computed directly from residuals rather than block
  averages.** The average of block residual covariances is strongly
  indefinite at high trait counts (smallest eigenvalue `-2.9` at 30
  traits), its PSD projection has near-zero eigenvalues, and multi-trait
  scans using it ran at 66x the nominal false-positive rate at `1e-4`.
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)
  therefore computes `E` as the residual covariance after `X` minus
  `c G` (`c = tr(M A) / (n - J)`) and minus random-term covariances,
  floored at `1e-3` of the largest eigenvalue; `E_bar` retains the block
  average for reference.

### The scan computation

For `N` individuals, `P` traits and one SNP `g`, with
`vec(U) ~ N(0, G (x) A)` and `vec(Eps) ~ N(0, E (x) I)`, the covariance
diagonalises once for the whole scan:

1.  `A = Q diag(lambda) Q'`, decomposed once (the `"eigen"` A form).
2.  `E = L L'`, and `L^-1 G L^-T = W diag(d) W'`. Let `T = L^-T W`.
3.  Rotate `Y* = Q' Y T`, `X* = Q' X` and the genotypes. Entry `(i, k)`
    of `Y*` is then independent, with variance `lambda_i d_k + delta`.
4.  The fixed effects stay free under the rotation, so the any-effect
    test splits into `P` independent weighted regressions, residualised
    on `X*` once per column (Frisch-Waugh). The rotation of the
    genotypes, `O(N^2 M)`, dominates; it runs in chunks of SNPs.
5.  **`G` and `E` are shapes, not literal covariances.** The covariance
    is `sigma^2 (G (x) A + delta E (x) I)`: `delta` is fitted once under
    the null by REML (unless given) and held fixed for every SNP, as in
    EMMAX/P3D, and `sigma^2` is profiled under each model. The statistic
    is the likelihood ratio `NP log(q0 / q1)`. Re-fitting `delta` keeps
    the test calibrated when `G` and `E` are off scale; with indri’s own
    fit it is near 1.

**The compiled scans.** Everything that runs per marker, window,
permutation or evaluation of `delta` is C++ (`src/scan*.cpp`,
`src/mgp.cpp`); R checks the input, whitens the traits, decomposes `A`
and collects the results.

- **Products use Eigen, never the BLAS.** On one core Eigen multiplies
  matrices about 15 times faster than the reference BLAS that R comes
  with on macOS (6 times on a Linux server). The eigendecompositions of
  `A` and of the environment scan stay in R’s
  [`eigen()`](https://rdrr.io/r/base/eigen.html): Eigen’s was at most
  twice as fast.
- **Threads:** `cores` is the number of `std::thread`s of a scan. Each
  block of markers is computed alone and written to its own place, so
  the results are identical for any number. Inside forked processes
  (permutations, windows) the kernels get one thread. No R function is
  called from a thread.
- **Collinear markers:** every term is first projected off `X` without
  weights. A marker with less than 1e-12 of its sum of squares left lies
  in the span of `X` and gets `NA`. The R version divided two rounding
  errors there and returned an arbitrary p-value.
- **`delta`:** `minimise()` in `common.h` takes the same steps as R’s
  [`optimize()`](https://rdrr.io/r/stats/optimize.html), so the
  estimates agree to the tolerance of the search.
- **Not compiled:**
  [`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md)
  (a few loci),
  [`indri_gemma()`](https://diogro.github.io/indri/reference/indri_gemma.md)
  (an external program) and the cross-validation of
  [`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
  (LAPACK’s SVD).

The single-trait LMM is the same rotation with `P = 1`. In single-trait
mode with `random`, `delta` is the multiplier of `E` (not `E / G`), so
that `single_trait_variance = "fit"` means `delta = 1`.

**Extra random effects in scans** (0.9.0, `R/gwas-random.R`) use a
low-rank update on top of the rotation, with variance components held
fixed:

- **Rationale for random rather than fixed effects:** a third covariance
  term (litter, nurse, or cage) breaks the single Kronecker rotation, so
  earlier scans entered it as fixed dummies. Under whole-litter
  cross-fostering, however, each nurse level coincides with a full-sib
  family, so dummies absorb family means (52% of genotype variance in
  Atchley F5/F6) and leave only within-family variation.
- **Rationale against dense whitening:** dense whitening of the
  `NP x NP` covariance (one Cholesky per chromosome) scales as
  `O((NP)^3)` time and `O((NP)^2)` memory (460 MB at `NP = 7572`), which
  is slow under R’s reference BLAS.
- **Implementation:** random terms form a low-rank matrix of width
  `P sum_r L_r`. Applying the Woodbury identity preserves the rotation
  and adjusts quadratic forms via one Cholesky factor of that width,
  keeping REML evaluation of `delta` inexpensive. Marker tests compute
  `F S^-1 F'` rather than factoring directly (`src/scan_random.h`),
  reducing per-term cost from `O(P^2 l^2)` to `O(P l^2)` for `l` levels.
  `G`, `C_r`, and `E` remain fixed at their null-model estimates while
  `delta` is refitted.

**Window variance-component scans** (`R/gwas-local.R`, experimental)
test a variance, not a fixed effect: the variance explained by local
haplotype sharing in a window of markers, beyond the polygenic
background, as in combined linkage-disequilibrium and linkage analysis
(cLDLA; the Popgen48 `cldla` Nextflow pipeline runs it with blupf90+ or
asreml, one trait and one full refit per window).

- **The model:** `G (x) A + tau G (x) K_w + delta E (x) I`. The window
  term has the trait covariance shape of `G`, so every test has one
  parameter and the whitened traits stay independent:
  `V_c = diag(lambda d_c + delta) + tau d_c Lt Lt'`, with `K_w = L L'`
  low rank and `Lt = Q' L`. One `r x r` tridiagonalisation per trait
  then makes each REML evaluation in `tau` cost `O(P r J^2)`, without
  eigenvectors. A free window covariance would add `P(P+1)/2` parameters
  per window; not tried.
- **Parametrisation:** the search is over the window variance relative
  to the residual one (`tau d / delta`, bounded), not over `tau`. With a
  trait whose polygenic variance is near zero, `delta` and `tau` both
  run off to infinity while their ratio stays finite; the first version
  bounded `tau` and lost the signal on such traits.
- **Centring is free:** REML sees `V` only through error contrasts, so
  terms with `X` on either side do not change it. The loadings are
  projected off `X` before use; `test-gwas-local.R` checks the result
  against a dense REML with the uncentred `K_w`. The projection runs
  through `X` in rotated space, `Lt - Xs (Xs'Xs)^-1 Xs' Lt`
  (`O(N k r)`), not through an `N x N` hat matrix (`O(N^2 r)` per
  window).
- **Founder windows:** with `founders` (an individuals x founders x
  positions array) a window is `sum_m w_m D_m D_m'` over the positions
  of the window. The dosages of a chromosome are rotated by `Q'` once,
  in one matrix product, and each window takes its weighted columns from
  the rotated block, as
  [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
  does; rotating each window’s loadings separately repeats that product
  window-size times.
- **Kernels:** `"identical"` (a random effect of the distinct haplotypes
  of the window) and `"match"` (the proportion of matching alleles,
  weighted towards the middle; positive semi-definite by construction,
  rank at most window + 1). Neither is the IBD probability of cLDLA
  (Meuwissen and Goddard’s, computed by `cldla_snp`, a closed binary);
  such matrices enter through `windows` as loadings.
- **Extra random effects:** with a nurse or litter term the null
  covariance `V0 = D + W W'` couples the whitened traits, so the window
  update is applied by a second Woodbury step on `V0`, through the null
  fit of `src/scan_random.h`; `M = Lw' V0^-1 Lw` (`Pr x Pr`) is reduced
  once per window. Fixed background only. Checked against a dense REML
  with the nurse term in `test-gwas-local.R`.
- **Tests:** a restricted LRT referred to the 50:50 mixture of 0 and
  chi-square(1), with `delta` held (`"fixed"`) or refitted (`"refit"`,
  which for one trait is cLDLA’s full refit); and a variance-component
  score test with Liu, Tang and Zhang’s (2009) moment matching.

**Scans for epistasis** (`R/epistasis.R`, experimental) test the
products of two SNPs’ additive and dominance terms, given the four main
effects.

- **Orthogonal coding:** within each SNP, `d` is the heterozygote
  indicator minus its regression on the dosage, and both terms are
  centred (Alvarez-Castro and Carlborg 2007). The joint test does not
  depend on the coding, but the test of one interaction does: with
  dosages and heterozygote indicators, one type of interaction shows up
  as another. In linkage equilibrium these terms are uncorrelated.
- **Exact tests:** SNP 1 is absorbed into the fixed effects once for all
  its partners, and the partners go through `indri_scan_nested`. The
  products must be rotated, `O(N^2)` each and four per pair, so this is
  for thousands to hundreds of thousands of pairs.
- **The screen** (`src/scan_pairs.cpp`): the numerators of a score test
  need no rotation. With `R = Q (W o r0)`,
  `(x o y)' R_c = x' diag(R_c) y` is an entry of a matrix product. The
  denominators are taken as `gamma_c z'z`, with `gamma_c` averaged over
  300 sampled pairs, and every `z'z` follows from the nine genotype
  counts. The products are in single precision. Pairs within 10 times
  the p-value threshold are fitted exactly, so reported p-values are
  always exact, while `lambda` comes from the screen.
- **Rare cells:** `usable()` in C++ and `.indri_epi_usable()` in R hold
  the same `min_count` rule. Change both.
- **Extra random effects** reuse `src/scan_random.cpp`. The exact fits
  hold all eight terms in one system per pair and solve its submatrices
  for the reduced models. For the screen the whitened traits are
  correlated, so the mean denominator is a matrix over traits,
  `Gamma = L L'`, and the residuals are multiplied by `L^-T`, which
  makes it the identity.
- **No epistatic kernel:** an unmodelled additive by additive background
  did not inflate the test (measured below), unlike polygenic GxE.

The limmbo parity tests pass LIMIX’s fitted `delta` (`log_delta.csv`):
LIMIX grid-searches it (refined for the multi-trait test, not for the
single-trait one), indri fits it by REML. They check the scan, not the
optimiser; `test-gwas-dense.R` checks indri’s `delta` against dense
REML. LIMIX stays out of user documentation.

## Defaults and decisions

| setting | default | evidence (below) |
|----|----|----|
| engine | `"reml"` (was `"stanimal"` up to 1.1.0) | scans with its `G` and `E` were calibrated and had at least the power of stanimal’s, in seconds instead of hours; stanimal had the smaller error only where the genetic correlations are weak |
| block size `s` | `min(floor(sqrt(K)), 3)`: blocks of up to four traits | at K = 35, 6-trait stanimal blocks shrank correlations and undercovered; REML gained nothing from larger blocks |
| `min_cooccurrence` | 3 (stanimal), 1 (REML) | for REML, three distinct contexts matched one in accuracy and coverage at twice the blocks |
| stanimal prior | `prior_basis = "phenotypic"`, `lkj_prior = 2` (stanimal’s defaults); LKJ 1 on the traits up to 1.4.0 | lower error of `G` in 56 of 70 populations, coverage 0.947, fewer unconverged blocks; scans unchanged |
| stanimal prior on the traits basis | `lkj_prior = 1` | LKJ 2 there shrank correlations, undercovered and understated integration more |
| `spread` | `"mixture"` | averaging is overconfident by about `sqrt(c)` |
| `weights` | `"none"` | inverse-variance weighting showed no advantage over equal weights |
| `assembly` | `"ls"` | guarantees a PSD `G`; no measured alternative is better on every metric |
| asreml workers | 2, or 1 if asreml is already loaded | the licence allows two processes on one machine |
| non-converged REML blocks | reported, not refitted | they are uncertified optima, as accurate as the rest; no refit helped |
| [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md) subsets | trait-paired | the usual subsets gave cross-environment correlations of 0.67-0.77 where the truth was 1 |

Defaults come from the engine (`.indri_engine_defaults()`,
`.indri_default_s()`, `.indri_default_cores()`). Change them only with a
new measurement. A method that understates integration is preferred to
one that overstates it.

Also decided: engines are `Suggests:`, checked at call time; `G` is in
the units of `Y` since 0.2.0 (fits saved by 0.1.0, at or before
`4e8a719`, hold a standardised `G`); a REML full model as reference was
dropped, because full multi-trait REML fits are too slow and rarely
converge without curated starting values; the licence is GPL (\>= 3), to
match stanimal.

## Hard-won rules

Each of these cost real debugging time; several are invisible in the
code.

1.  **Never `mclapply()` around cmdstanr.** Forked children conflict
    with its `processx` supervisor and the run dies silently. Blocks use
    PSOCK workers. (Forking is fine for pure-R post-processing.)
2.  **`X` is a trap as an argument name** in `lapply`/`parLapply`
    workers (their first formal); the block worker uses `design`.
3.  **Keep the projection’s analytic gradient.** A numerical gradient
    costs `K (K + 1) / 2` evaluations per step and looked like an engine
    hang at K = 30.
4.  **Engine output follows the column order of `Y`.** sommer returned
    blocks in alphabetical order
    ([`factor()`](https://rdrr.io/r/base/factor.html) sorts levels),
    which put variances and covariances on the wrong traits in any run
    with 10 or more traits; trait levels follow the columns and the
    output is reordered by name.
5.  **sommer**: `OMP_NUM_THREADS = 1` (set before R starts, or in the
    script before sommer loads); bare `vsm`/`usm`/`ism` bound in the
    formula environment; `Gu` dimnames matching the `id` levels; filter
    the injected `cores` out of `mmes_control()`. Single traits use
    formulas without `trait`.
6.  **asreml**: `vm()` matches `A^-1` through a `rowNames` attribute; G
    and E come from `summary(fit)$varcomp` by name, `vcov` from
    `fit$ai`; two passes (`asreml()`, then
    [`update()`](https://rdrr.io/r/stats/update.html)), with a budget of
    `maxit = 50` and up to 5 updates while unconverged
    (`test-engine-asreml.R` checks it against sommer). Every process
    needs a licence seat: two on one machine at a time, and loading
    asreml takes one, so never load it in a main process that then
    starts two workers (check installation with
    `system.file(package = "asreml")`). A local asreml run locks out a
    remote one.
7.  **stanimal**: cmdstanr names output files from the minute, the PID
    and one [`runif()`](https://rdrr.io/r/stats/Uniform.html), so fits
    from the same random state collide; hence one directory per block,
    deleted after reading.
8.  **wombat**: a covariance whose starting value is zero is held at
    zero (a bivariate residual covariance stayed 0 until started at
    0.05). A GIN effect does not identify the subject (`SUBJ animal`),
    `--batch` stops WOMBAT pausing for keyboard input after a warning,
    and `BestPoint` begins with a three-number header. Read
    `control[["wombat"]]`, never `control$wombat`: `$` partially matches
    `wombat_dir`. Options do not reach PSOCK workers, so the engine
    reads `getOption("indri.wombat")` when it is built.
9.  **Cap BLAS threads before R starts** for anything forked or
    parallel:
    `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`.
    Setting them inside R is too late for BLAS; 80 forked study workers
    once ran 28,000 threads. Count cores as processes x threads (`nlwp`
    in `ps`).
10. **A `\%` in markdown roxygen** becomes `\\%` in Rd, whose `%`
    comments out the rest of the line; `R CMD INSTALL` only warns.
    `test-docs.R` parses every man page.

Behaviour of
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) to
preserve:

- **Convergence reporting.** `diagnostics$converged` is `NA`, not
  `TRUE`, when no block can tell; unconverged blocks are listed by
  trait. stanimal blocks with rank-normalised split-Rhat \>= 1.05 on G
  or with divergent transitions warn, naming the diagnostic and
  suggesting a larger `lkj_prior` (longer chains did not help on
  ratones); `options(indri.warn_rhat = FALSE)` silences it, and the test
  helper sets it.
- **Progress bar**:
  `progress = getOption("indri.progress", interactive())`; with parallel
  blocks it sends load-balanced rounds, without it one `parLapply()`.

## What has been measured

The vignettes, the man pages and `AGENTS.md` cite this section for their
numbers. Unless stated, studies simulate a known G with
`stanimal::random_covariance(method = "partial")` on a sibship design
(families of five, N = 300) and score `corrG` against the truth. The
study scripts named in parentheses that are no longer in `examples/`
were removed once their decisions were made; they are in git history at
`7b67eab` (`git show 7b67eab:examples/uncertainty_coverage.R`), and the
tracked outputs are in `results/`.

### Accuracy against the full model (M1 gate)

12 traits, s = 4, three seeds (`validation_12_traits.R`): indri’s median
per-entry error was 0.0895 against 0.0964 for the full 12-trait model
(ratio 0.93), better on q90 (0.213 vs 0.248) and relative Frobenius
error (0.236 vs 0.283), at 4.6x the wall clock. The full model’s LKJ
prior shrinks harder in 12 dimensions than in a block, so part of that
edge is the prior.

### Engines compared (`compare_engines.R`, seed 1)

| K   | stanimal | sommer | asreml | median abs error (stanimal / sommer / asreml) |
|-----|----------|--------|--------|-----------------------------------------------|
| 10  | 0.963    | 0.942  | 0.932  | 0.069 / 0.122 / 0.129                         |
| 16  | 0.966    | 0.938  | 0.937  | 0.103 / 0.103 / 0.093                         |
| 30  | 0.951    | 0.931  | 0.930  | 0.106 / 0.100 / 0.101                         |

Correlation of correlations with the truth (REML at s = 3). stanimal has
the best overall agreement and the smallest q90 at every K; the REML
engines match or beat it on the median at 16 and 30 traits, and agree
with each other.

### The built-in REML engine (`engine_reml.R`)

Whole [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)
runs of `reml` and sommer on the same 12 simulated traits and subsets
(32-33 blocks, families of five), one core of an Apple laptop,
single-threaded BLAS:

(The `reml` timings in this section are of the first, pure R version of
the engine; see *The compiled engine* below.)

| N, h2 | seed | seconds (reml / sommer) | uncertified blocks | largest difference in `corrG` |
|----|----|----|----|----|
| 300, 0.4 | 1 | 1.3 / 12.9 | 0 / 8 | 0.002 |
| 300, 0.4 | 2 | 1.5 / 14.4 | 0 / 9 | 0.0003 |
| 300, 0.2 | 1 | 1.4 / 24.6 | 0 / 19 | 0.003 |
| 300, 0.2 | 2 | 1.5 / 29.4 | 0 / 24 | 0.003 |
| 1000, 0.4 | 1 | 3.4 / 25.3 | 0 / 2 | 0.0001 |

Median errors against the truth agreed to 0.0001 and interval widths to
1%. **Random terms and gaps.** Single four-trait blocks, one core,
seconds (reml / sommer). “Genomic” is a dense `A` from simulated
markers, “families” one of independent sib groups of five, whose inverse
is sparse:

| N    | levels | gaps                         | genomic   | families   |
|------|--------|------------------------------|-----------|------------|
| 300  | 0      | 0                            | 0.09 / 11 | 0.11 / 0.8 |
| 300  | 30     | 0                            | 0.17 / 13 | 0.20 / 0.9 |
| 300  | 30     | 60 (genomic), 120 (families) | 0.34 / 13 | 0.82 / 0.9 |
| 300  | 100    | 120                          |           | 6.2 / 2.0  |
| 600  | 0      | 0                            | 0.12 / 95 |            |
| 600  | 60     | 0                            | 0.49 / 94 |            |
| 600  | 60     | 120                          | 1.5 / 105 |            |
| 1000 | 100    | 0                            |           | 1.3 / 1.5  |
| 1000 | 0      | 200                          |           | 1.8 / 0.9  |
| 1000 | 100    | 200                          |           | 5.5 / 1.3  |

Covariances agreed to 1e-4. On the Atchley F5/F6 growth traits (2133
mice, four traits, genomic `A`, 219 nurses, 247 gaps) the full model
took 43 s, 15 of them for the eigendecomposition, and matched the asreml
fit of the same model (38 minutes) to 1e-5 on `G`, the nurse covariance
and `E`, and to 3e-6 on the standard errors of `G`. With the birth
mother as a second random term (229 levels, nearly confounded with the
nurse) it took 4 minutes.

The engines share an estimand, so the accuracy and coverage measured for
sommer below carry over; they were not measured again. In single blocks
with a singular `G`, one of twelve differed from sommer by 0.04 in a
covariance; the `reml` optimum was 1.0 log-likelihood units above
sommer’s estimate (projected onto the positive semi-definite cone).

**The compiled engine.** Milliseconds per block, one core of an Apple M1
Pro, mean of 12 blocks (4 in the last row), genomic `A` unless noted.
The new timings leave out the shared rotation, which the R version
repeated per block:

| block | R version | compiled | iterations (R / compiled) |
|----|----|----|----|
| 4 traits, N 300 | 22.5 | 0.23 | 15.8 / 3.0 |
| 4 traits, N 1500 | 45 | 0.44 | 5.2 / 2.0 |
| 4 traits, N 300, families of ten | 10.8 | 0.18 | 6.8 / 2.5 |
| 2 traits, N 300 | 4.1 | 0.10 | 8.5 / 2.9 |
| 6 traits, N 300 | 121 | 0.78 | 23.8 / 3.3 |
| 4 traits, N 300, 3% gaps | 72 | 1.9 | 17.2 / 4.6 |
| 4 traits, N 300, 30 nurses | 127 | 6.0 | 14.9 / 6.4 |
| 4 traits, N 300, 30 nurses, 5% gaps | 378 | 15 | 15.0 / 6.6 |
| 4 traits, N 600, 15% gaps | 3686 | 121 | 7.0 / 5.8 |

What made the difference, and should be kept:

- *Rotate once.* `engine$prepare()` and `engine$fit_prepared()` are
  optional parts of the engine contract: work the blocks share, and a
  fit from it.
- *Moment starting values* (`.indri_reml_moments()`), a step of Fisher
  scoring for all traits at once.
- *Steps in the covariances, not in their Cholesky factors.* The
  likelihood is nearly quadratic in the former, singular or not. The
  quadratic model is minimised over positive semi-definite matrices
  without touching the data.
- *The observed information*, exact for complete blocks. With gaps or
  random terms the average information is corrected by symmetric
  rank-one updates.

On 2161 random blocks (1 to 6 traits, 40 to 300 individuals, sibs,
clones or genomic `A`, gaps, one or two random terms, singular `G` and
`E`) the two versions ended within 1e-6 log-likelihood units of each
other in all but 25. The compiled one was better in 17 and worse in 8,
all of these 40 clones with gaps or a random term and a vanishing
residual variance. It left 7 blocks uncertified, the R version 127.

[`devtools::load_all()`](https://devtools.r-lib.org/reference/load_all.html)
and
[`devtools::document()`](https://devtools.r-lib.org/reference/document.html)
compile without optimisation and leave the object files in `src/`, where
`R CMD INSTALL .` picks them up. Install with
`R CMD INSTALL --preclean .` after them, or the engine is slow.

### Uncertainty (`uncertainty_coverage.R`)

95% coverage of the true correlations, mean band width, slope of
estimate on truth (1 = no shrinkage) and median error:

| K, N | method | coverage | width | slope | median err |
|----|----|----|----|----|----|
| 35, 300 | sommer, s = 3, c = 1 | 0.964 | 0.719 | 0.933 | 0.102 |
| 35, 300 | **stanimal, s = 3, LKJ 1 (its default)** | **0.959** | 0.574 | 0.848 | **0.096** |
| 35, 300 | stanimal, s = 3, LKJ 2 | 0.937 | 0.554 | 0.808 | 0.104 |
| 35, 300 | stanimal, s = 4, LKJ 1 | 0.935 | 0.549 | 0.809 | 0.101 |
| 35, 300 | stanimal, s = 4, LKJ 2 (its old default) | 0.899 | 0.533 | 0.774 | 0.109 |
| 30, 1000 | sommer / asreml, s = 3, c = 1 | 0.969 / 0.971 | 0.34 |  | 0.049 |
| 12, 300 | sommer / asreml, s = 3, c = 3 | 0.970 / 0.977 | 0.69 / 0.74 |  | 0.103 / 0.106 |
| 12, 300 | sommer / asreml, pairs | 0.957 / 0.960 | 0.69 |  | 0.107 |
| 12, 300 | stanimal, s = 3, LKJ 1 | 0.952 | 0.55 | 0.879 | 0.092 |
| 12, 300 | stanimal, s = 4, LKJ 2, mixture | 0.894 | 0.52 | 0.795 | 0.098 |
| 12, 300 | stanimal, s = 4, LKJ 2, *averaged draws* | 0.404 | 0.16 |  |  |
| 12, 300 | full stanimal model | 0.801 | 0.49 |  |  |

- **Averaging block draws is overconfident** by about `sqrt(coverage)`
  (blocks share the data, their chains do not); the mixture fixes it.
- **The REML bands are slightly conservative** (0.96-0.98): the estimate
  averages several contexts and is less noisy than one block, while the
  band carries one block’s sampling variance.
- **stanimal’s undercoverage was shrinkage** (every miss had the truth
  further from zero than the band); 4-trait blocks and LKJ 1 bring it to
  nominal.
- c = 3 and c = 1 give the same REML coverage, width and accuracy; a
  recentred mixture was no better (REML) or worse (stanimal).
- The full 35-trait stanimal model was dropped as a reference: two of
  its six chains were still in warmup after 71 minutes.

### The default engine (`gwas_engines.R`)

`reml` against stanimal, each at its defaults, on the same simulated
populations of 300 sibs in families of five: 20 populations with 10
traits and strong genetic correlations (“partial”), 20 with weak ones
(“lkj”), and 10 with 30 traits (partial). Means over populations:

| traits, G | engine | seconds | cor. with truth | median error | coverage | lambda | type-I at 0.01 | at 0.001 |
|----|----|----|----|----|----|----|----|----|
| 10, partial | reml | 2.3 | 0.921 | 0.117 | 0.958 | 0.990 | 0.0077 | 0.0006 |
|  | stanimal | 5337 | 0.922 | 0.122 | 0.956 | 0.959 | 0.0060 | 0.0005 |
|  | true G, E |  |  |  |  | 1.010 | 0.0107 | 0.0009 |
| 10, lkj | reml | 2.1 | 0.781 | 0.143 | 0.946 | 1.007 | 0.0091 | 0.0008 |
|  | stanimal | 5271 | 0.794 | 0.119 | 0.961 | 0.983 | 0.0076 | 0.0006 |
|  | true G, E |  |  |  |  | 1.011 | 0.0108 | 0.0010 |
| 30, partial | reml | 39 | 0.922 | 0.116 | 0.963 | 0.963 | 0.0039 | 0.0003 |
|  | stanimal | 8307 | 0.922 | 0.124 | 0.954 | 0.916 | 0.0022 | 0.0001 |
|  | true G, E |  |  |  |  | 1.006 | 0.0117 | 0.0013 |

Correlation, error and coverage are of the genetic correlations; lambda
and type-I are of the multi-trait test on 5000 null SNPs per population.
stanimal used one core at 10 traits and eight at 30, `reml` always one,
on a shared machine.

Power at 1e-5 with 10 traits, over four effect patterns (one trait,
three, all with one sign, all at random; 800 causal SNPs per cell):

| G       | share of variance | reml  | stanimal | true G, E |
|---------|-------------------|-------|----------|-----------|
| partial | 0.005             | 0.472 | 0.427    | 0.468     |
| partial | 0.01              | 0.880 | 0.863    | 0.866     |
| lkj     | 0.005             | 0.237 | 0.215    | 0.216     |
| lkj     | 0.01              | 0.724 | 0.710    | 0.682     |

- **For scans `reml` is no worse, and slightly better:** power 0.031 (se
  0.004) and 0.018 (se 0.006) higher than with stanimal, and both tests
  conservative, stanimal’s more so.
- **For `G` itself it depends on the structure.** With strong
  correlations the engines are equally accurate; with weak ones
  stanimal’s median error is smaller (0.119 against 0.143, in 17 of 20
  populations): the prior pulls towards zero, where the truth is.
- Every `reml` block was certified. Of stanimal’s, 27%, 13% and 28% did
  not converge by its Rhat.
- Not settled: at 30 traits every causal SNP was found with either
  engine, so power there needs smaller effects; samples below 300 were
  not run; and `G` and `E` were fitted before the causal SNP was added,
  as in `gwas_power.R`, which is why an estimate can beat the true
  values; results in `results/gwas_engines_P*.csv`.

### The prior of the stanimal blocks (`stanimal_priors.R`)

stanimal 0.10.0 moved the scale and LKJ priors of its unstructured model
from the traits to the principal axes of the phenotypic covariance
(`prior_basis = "phenotypic"`), with the heritabilities of the axes
pooled. Measured 2026-12-30 through
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) with
stanimal 0.10.1: 10 traits, 300 sibs in families of five, 14 populations
of each of five designs, four chains of 1500 iterations. `size_E` was
built against the phenotypic basis (a size axis in `E` only) and `size`
in its favour (the same axis in `G` and `E`). Means:

| design | prior | rel. error of G | rms error of r | bias of r | coverage | rms error of h2 | integration | blocks not converged |
|----|----|----|----|----|----|----|----|----|
| partial | phenotypic, LKJ 2 | 0.387 | 0.171 | 0.00 | 0.941 | 0.091 | 0.74 | 19% |
|  | phenotypic, LKJ 1 | 0.403 | 0.171 | 0.01 | 0.959 | 0.104 | 0.80 | 22% |
|  | traits, LKJ 1 | 0.444 | 0.172 | 0.01 | 0.954 | 0.135 | 0.84 | 25% |
|  | reml | 0.457 | 0.185 | 0.01 | 0.956 | 0.111 | 1.09 | 0 |
| lkj | phenotypic, LKJ 2 | 0.479 | 0.165 | 0.00 | 0.954 | 0.094 | 1.00 | 8% |
|  | phenotypic, LKJ 1 | 0.515 | 0.172 | 0.00 | 0.959 | 0.107 | 1.12 | 9% |
|  | traits, LKJ 1 | 0.571 | 0.183 | 0.00 | 0.957 | 0.130 | 1.24 | 12% |
|  | reml | 0.583 | 0.215 | 0.00 | 0.940 | 0.106 | 1.66 | 0 |
| size | phenotypic, LKJ 2 | 0.261 | 0.065 | 0.01 | 0.986 | 0.091 | 1.02 | 13% |
|  | phenotypic, LKJ 1 | 0.285 | 0.072 | 0.01 | 0.981 | 0.101 | 1.03 | 18% |
|  | traits, LKJ 1 | 0.483 | 0.166 | -0.09 | 0.933 | 0.156 | 0.82 | 14% |
|  | reml | 0.371 | 0.131 | 0.00 | 0.941 | 0.118 | 1.04 | 0 |
| size_E | phenotypic, LKJ 2 | 0.634 | 0.226 | 0.15 | 0.903 | 0.105 | 1.33 | 7% |
|  | phenotypic, LKJ 1 | 0.654 | 0.226 | 0.13 | 0.914 | 0.117 | 1.40 | 10% |
|  | traits, LKJ 1 | 0.509 | 0.190 | 0.04 | 0.963 | 0.106 | 1.11 | 9% |
|  | reml | 0.537 | 0.215 | 0.01 | 0.956 | 0.102 | 1.50 | 0 |
| modules | phenotypic, LKJ 2 | 0.507 | 0.236 | -0.12 | 0.952 | 0.078 | 0.56 | 10% |
|  | phenotypic, LKJ 1 | 0.526 | 0.238 | -0.11 | 0.967 | 0.084 | 0.64 | 15% |
|  | traits, LKJ 1 | 0.629 | 0.253 | -0.13 | 0.963 | 0.120 | 0.65 | 25% |
|  | reml | 0.611 | 0.266 | -0.06 | 0.984 | 0.099 | 1.11 | 0 |

- **The phenotypic basis wins, except in the design built against it.**
  With LKJ 1 on both, its error of `G` was lower in 54 of 70 populations
  and its error of h2 in 62. In `size_E` it was worse in 14 of 14: it
  takes part of the residual axis for a genetic one.
- **On that basis LKJ 2 is better than LKJ 1:** lower error of `G` in 67
  of 70, of h2 in all, fewer unconverged blocks and 10% less time. The
  cost is coverage 0.947 against 0.956, and integration understated a
  little more, the preferred direction.
- **The scans do not care:** type-I error at 0.01 was 0.0071, 0.0071 and
  0.0070 (phenotypic LKJ 2, LKJ 1, traits) and power at 1e-5 0.514,
  0.516 and 0.511. `reml` had 0.0084 and 0.539, so it stays the default
  engine.
- **On the ratones** (35 traits, 329 mice, 599 blocks, 3000 iterations;
  `ratones_G.R`) blocks not converged fell from 204 (traits, LKJ 1) to
  172 (phenotypic, LKJ 1) and 151 (phenotypic, LKJ 2), and the mean
  interval width from 1.05 to 0.96 and 0.88. The assembled correlations
  hardly moved: 0.98 between the first and the last, median difference
  0.037. They moved towards `P`, as the prior intends (correlation with
  `corrP` 0.71 to 0.81).
- Not measured: more than 10 traits with a known `G`, other sample
  sizes, and LKJ 2 on the traits basis with the current stanimal.

### Integration (K = 35)

Eigenvalue variance
([`evolqg::CalcEigenVar()`](https://rdrr.io/pkg/evolqg/man/CalcEigenVar.html))
of `corrG` over that of the true correlation matrix (0.23): sommer 0.83,
stanimal 0.74, stanimal s = 4, LKJ 2 0.64. Every estimate understates
integration, in step with the shrinkage of the strongest correlations;
noise alone would overstate it.

Where it is lost, on the saved fits (slope at blocks / average /
projection): sommer 0.972 / 0.973 / 0.933, stanimal 0.872 / 0.859 /
0.848. stanimal’s loss is in the blocks (the prior). For REML the
projection moves a strongly indefinite average (smallest eigenvalue
-0.52) onto the PSD cone. Alternatives to the projection, scored on the
same fits:

| sommer, K = 35 | slope | integration | median err | err, strongest 10% |
|----|----|----|----|----|
| least squares (current) | 0.933 | 0.83 | 0.102 | 0.053 |
| least squares, inverse-variance | 0.926 | 0.83 | 0.102 | 0.056 |
| nearest correlation (Higham) | 0.944 | 0.80 | 0.102 | 0.048 |
| eigenvalue clipping | 0.890 | 0.90 | 0.103 | 0.079 |

None is better on every measure (clipping raises integration by
distorting the strongest correlations), and the projection inflates the
variances by under 2%. **The current projection stays.** Understating
integration is the preferred direction of error.

### REML block size (`block_size_sweep.R`)

Paired within seed against pairs (c = 1): sommer s = 3 cut the median
error by 0.007 at K = 16 (5 of 6 seeds) at the same cost, s = 4 and 5 a
little more at 2-5x the time; at K = 30 the differences were
0.001-0.003. asreml s = 3: -0.011 at K = 16 (2 seeds), level at K = 30,
0.6x the time. Larger blocks certify convergence less often (asreml K =
30: 99% / 80% / 28% at s = 2 / 3 / 4) without losing accuracy.

### Non-converged REML pairs (`reml_convergence.R`)

2.4% of sommer pairs and 3.8% of asreml pairs report no convergence.
They are as accurate as the rest (asreml median error 0.099 vs 0.107;
sommer 0.115 vs 0.098, same q90), sommer reaches the same optimum from
every start (the log-likelihood moves by ~1e-6 when it stops), and no
refit (more iterations, restart, h2 = 0.5 or univariate starts, a
3-trait block) improves accuracy; the larger block makes it worse. They
are uncertified optima of hard pairs (strong true correlations,
boundaries), and are reported in `fit$diagnostics`.

### Weights

12 traits, seed 1: inverse-variance (median error 0.0894, q90 0.209)
versus equal weights (0.0866, 0.213) performed comparably; equal weights
remain the default.

### Shared eigendecomposition of A (`eigen_A_timing.R`)

One six-trait block, four chains, reference BLAS: 107 s per block at N =
4000 with stanimal decomposing `A` in each chain, 50 s with indri’s
shared decomposition; 7 s saved at N = 2000, nothing below 1000. The
models and their draws are unchanged.

### Association scans (measured 2026-11-08)

[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
on simulated sibs (100 families of 5, N = 500), G from
`random_covariance(method = "partial")`, E LKJ(2), sex in `X`,
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) with
sommer; 20 replicates. Results in `results/gwas_calibration_P*.csv` and
`results/gwas_power_P*.csv` (`gwas_calibration.R`, `gwas_power.R`).

**Calibration** (5000 null SNPs per replicate):

| P | test | lambda_gc | type-I 1e-2 / 1e-3 / 1e-4 | delta |
|----|----|----|----|----|
| 10 | multi-trait LMM, indri G and E | 0.986 | 0.0076 / 0.00065 / 0.00007 | 1.04 |
| 10 | multi-trait LMM, true G and E | 1.005 | 0.0101 / 0.0010 / 0.00013 | 0.99 |
| 10 | single-trait LMM | 1.006 | 0.0104 / 0.0011 / 0.00012 |  |
| 10 | multi-trait LM | 1.358 | 0.076 / 0.018 / 0.0044 |  |
| 10 | single-trait LM | 1.501 | 0.035 / 0.0074 / 0.0015 |  |
| 30 | multi-trait LMM, indri G and E | 0.976 | 0.0058 / 0.00048 / 0.00005 | 1.06 |
| 30 | multi-trait LMM, true G and E | 1.004 | 0.0110 / 0.0011 / 0.00010 | 1.00 |
| 30 | single-trait LMM | 1.008 | 0.0103 / 0.0010 / 0.00011 |  |
| 30 | multi-trait LM | 1.233 | 0.080 / 0.017 / 0.0035 |  |

- The mixed models are calibrated (indri’s `G` and `E` slightly
  conservative); the linear models are inflated by the relatedness they
  ignore. The worst replicate of the multi-trait LMM had 2-3 of 5000
  null SNPs at 1e-4 (0.5 expected).
- **The first run found `E` broken at 30 traits.** With `E` assembled
  from the blocks, the multi-trait LMM ran at 0.0066 at 1e-4 (66x
  nominal), worst replicate 0.051, with `delta` 0.30-0.94. The block
  average of `E` was strongly indefinite (smallest eigenvalue -2.9 on
  seed 4) and its projection had eigenvalues near 5e-6 against a truth
  of 0.006-0.08; true `G` with that `E` failed, fitted `G` with true `E`
  was calibrated.
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)’s `E`
  is now the residual covariance after `X` minus `c G` (floored at 1e-3
  of the largest eigenvalue), which gives the table above; on a balanced
  sibship it equals the full-model REML `E` to 5e-4. 10 traits were fine
  either way.

**Power** at alpha = 1e-5, effect `h` = share of `trace(G + E)`
explained by the SNP, 200 causal SNPs per cell (multi-trait LMM / best
single-trait LMM with the effective-tests adjustment):

| pattern | P = 10, h = 0.25% | P = 10, h = 0.5% | P = 30, h = 0.1% | P = 30, h = 0.25% |
|----|----|----|----|----|
| one trait | 0.28 / 0.06 | 0.81 / 0.43 | 0.86 / 0.08 | 1.00 / 0.77 |
| three traits | 0.30 / 0 | 0.79 / 0.05 | 0.72 / 0 | 1.00 / 0.12 |
| all, same sign | 0.36 / 0 | 0.75 / 0.01 | 0.81 / 0 | 1.00 / 0 |
| all, random signs | 0.33 / 0 | 0.77 / 0.05 | 0.79 / 0 | 1.00 / 0.01 |
| against the phenotypic correlation | 0.98 / 0 | 1.00 / 0.08 | 1.00 / 0 | 1.00 / 0.01 |
| dominance (dominance test) | 0.27 | 0.68 | 0.61 | 0.97 |

- The joint test is the more powerful one in every pattern here, even
  for an effect on a single trait, and most against the correlation.
  **That edge is inflated by the simulation:**
  `random_covariance(method = "partial")` gives a nearly singular `G` at
  these sizes (smallest eigenvalue ~1e-8 at 30 traits), so each trait’s
  genetic value is almost determined by the others and conditioning on
  them removes most of its noise. The phenotypic correlations are
  moderate (median \|r\| 0.16 at 30 traits).
- Bonferroni and effective-tests adjustment gave nearly the same power.
- The dominance test finds overdominant SNPs that the additive tests
  miss (multi-trait additive 0.02-0.32 in the same cells).

**Second round** (LKJ(2) G, well conditioned; 20 replicates unless
stated):

| P, N | test | lambda_gc | type-I 1e-2 / 1e-3 / 1e-4 | delta |
|----|----|----|----|----|
| 30, 500 | multi-trait LMM, indri G and E | 0.993 | 0.0067 / 0.00044 / 0.00004 | 1.13 |
| 30, 500 | same, E from a Schafer-Strimmer shrunk residual covariance | 0.993 | 0.0075 / 0.00051 / 0.00003 | 1.03 |
| 100, 300 | multi-trait LMM, indri G and E | 0.902 | 0.00011 / 0.00001 / 0 | 1.49 |
| 100, 300 | same, shrunk E | 0.883 | 0.00025 / 0.00001 / 0 | 0.96 |
| 100, 300 | multi-trait LMM, true G and E | 1.006 | 0.0116 / 0.0013 / 0.0001 | 0.99 |

- **Shrinking `E` does not resolve conservatism at high `K / N`.** At 30
  traits both are calibrated; at 100 traits and 300 individuals both are
  very conservative (1% of the nominal rate at `1e-2`) while the true
  `G` and `E` are calibrated, indicating that the conservatism stems
  from estimation noise in `G` (below).
- Power with the LKJ `G`: the joint test still leads in every pattern,
  by less for a single trait (30 traits, h = 0.25%: 0.87 against 0.675;
  100 traits, h = 0.1%: 0.66 against 0.38), and keeps its power at 100
  traits despite being conservative there. `h` is a share of
  `trace(G + E)`, so the same `h` is a larger effect per trait at more
  traits: compare tests within a column, not across trait counts.

**Shrinking the assembled genetic correlations** (`shrinkage_G.R`,
sommer, N = 300; Ledoit-Wolf intensity from the per-entry variance of
`corrG_draws`; scores against the true genetic correlations):

| G, K | method | lambda | median err | strongest 10% err | slope | rel. Frobenius | integration |
|----|----|----|----|----|----|----|----|
| partial, 35 | none |  | **0.120** | **0.090** | 0.94 | **0.41** | 1.05 |
| partial, 35 | towards zero | 0.27 | 0.149 | 0.267 | 0.69 | 0.44 | 0.57 |
| partial, 35 | towards phenotypic | 0.78 | 0.164 | 0.352 | 0.58 | 0.49 | 0.41 |
| LKJ, 35 | none |  | 0.137 | **0.153** | 0.86 | 1.23 | 2.24 |
| LKJ, 35 | towards phenotypic | 1.00 | **0.093** | 0.178 | 0.47 | **0.84** | 0.65 |
| LKJ, 100 | none |  | 0.121 | 0.140 | 0.84 | 1.79 | 3.90 |
| LKJ, 100 | towards phenotypic | 1.00 | **0.065** | **0.114** | 0.48 | **0.98** | 0.92 |

(Towards the mean correlation behaved like towards zero.)

- **With a strong genetic structure, shrinkage only hurts.** The
  intensity from the draws is too large there (the REML bands are
  conservative, 0.96-0.98 coverage), and the strongest correlations are
  pulled in by a factor of 3.
- **With a weak structure the estimate is mostly noise.** The relative
  error of the unshrunk `corrG` exceeds 1, and it *overstates*
  integration 2.2x (35 traits) to 3.9x (100 traits): the opposite of the
  strong-`G` case above (“Integration”, 0.75-0.85). The intensity goes
  to 1 for every target, so “shrinkage” is replacement, and the
  phenotypic correlations beat the assembled `G` on median and Frobenius
  error at these sample sizes (though `P` remains a different estimand).
- **No shrinkage option for now.** A useful one would need an intensity
  that is not overconservative for strong structure, and a check of what
  it does to the association tests at K close to N.

### The compiled scans (measured 2026-12-30)

Seconds on an Apple M1 Pro, one thread, R’s reference BLAS. Each row is
one simulated data set and one run, with several processes running at
once, so read the ratios as approximate.

| scan | R version | compiled |
|----|----|----|
| multi-trait, 100 traits | 5.4 | 0.29 |
| single-trait, 100 traits | 5.2 | 0.30 |
| dominance, 20 traits | 3.2 | 0.23 |
| `gxe`, 20 traits | 1.2 | 0.07 |
| permutations, 20 traits | 16.1 | 1.2 |
| [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md) fit, 4 traits | 13.9 | 4.8 |
| haplotypes, 10 traits | 2.0 | 0.17 |
| nurse term, 10 traits | 12.0 | 0.66 |
| nurse term, single-trait | 7.2 | 0.25 |
| [`indri_gls()`](https://diogro.github.io/indri/reference/indri_gls.md), 10 traits | 9.9 | 0.69 |
| windows, LRT | 6.5 | 0.51 |
| windows, LRT with `"refit"` | 23.5 | 1.1 |
| windows, score test | 5.6 | 0.49 |

- p-values differ from the R version’s by less than 1e-5 in log10 in all
  of them. The differences come from the search for `delta`.
- [`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
  with 500 individuals, 1000 loci and 50 traits: 100 permutations take
  about 0.6 s instead of 10. The cross-validation did not change.
- Mapping eQTLs for two groups of 100 traits, 10,000 SNPs,
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)
  included:

| N    | scan, R | scan, compiled | both groups, R | both groups, compiled |
|------|---------|----------------|----------------|-----------------------|
| 1000 | 23      | 1.3            | 59             | 16                    |
| 2000 | 66      | 4              | 155            | 32                    |

The fits now take most of the time. The type I error at 0.01 is 0.0064
to 0.0067, the same as before. - Threads, N = 2000, 100 traits, 10,000
SNPs: 3.2, 1.9, 1.2 and 1.1 s with 1, 2, 4 and 8.

### Genotype-by-environment tests (`gwas_gxe_calibration.R`, 2026-11-09)

Null SNPs, sex as the environment (`gxe = "sex"`), LKJ `G`, N = 500, 20
replicates,
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) with
sommer on each scenario’s phenotypes; the scan’s covariance has no
background GxE. Interaction test (`pvalues_gxe`):

| background | P | multi-trait lambda / type-I 1e-4 | single-trait lambda / type-I 1e-4 |
|----|----|----|----|
| none | 10 | 1.008 / 0.00005 | 1.016 / 0.00011 |
| none | 30 | 0.996 / 0.00005 | 1.015 / 0.00010 |
| residual variance 2x in males | 10 | 1.001 / 0.00007 | 1.003 / 0.00009 |
| residual variance 2x in males | 30 | 0.998 / 0.00007 | 1.009 / 0.00011 |
| polygenic G x sex (cross-sex r_G = 0.5) | 10 | **1.152 / 0.00035** | **1.137 / 0.00026** |
| polygenic G x sex (cross-sex r_G = 0.5) | 30 | **1.138 / 0.00062** | **1.147 / 0.00029** |

- Without background GxE the interaction tests are calibrated, and a
  residual variance that differs between the sexes does no harm here
  (balanced sexes, genotypes independent of sex).
- **Unmodelled polygenic G×E inflates the interaction test** (`lambda`
  ~1.15, 3-6x nominal at `1e-4`), and inflates the joint test to a
  lesser degree (`lambda` 1.06-1.08), because markers tagging
  relatedness absorb residual background G×E variance.

**With the environment-specific background**
([`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
on each scenario’s phenotypes, then
`indri_gwas(fit = fit_env, gxe = "sex")`; same replicates):

| background | P | multi-trait, usual / env-specific: lambda | type-I 1e-4 | mean cross-sex r_G estimated (truth) |
|----|----|----|----|----|
| none | 10 | 1.008 / 0.928 | 0.00005 / 0 | 0.77 (1) |
| none | 30 | 0.996 / 0.884 | 0.00005 / 0 | 0.67 (1) |
| residual 2x in males | 10 | 1.001 / 0.925 | 0.00007 / 0.00002 | 0.73 (1) |
| residual 2x in males | 30 | 0.998 / 0.894 | 0.00007 / 0 | 0.61 (1) |
| polygenic, r_G 0.5 | 10 | 1.152 / **0.976** | 0.00035 / **0.00003** | 0.45 (0.5) |
| polygenic, r_G 0.5 | 30 | 1.138 / **0.942** | 0.00062 / **0** | 0.36 (0.5) |

Single-trait env-specific scans: lambda 0.93-0.99 everywhere.

- **The environment-specific background removes the inflation** that
  polygenic G x sex causes.
- **It is conservative everywhere**, most for the multi-trait test at 30
  traits (type-I 0.0013 at 1e-2), because
  [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
  **underestimates the cross-environment genetic correlation**:
  0.67-0.77 where the truth is 1, 0.36-0.45 where it is 0.5, worse with
  more traits. The background then claims GxE the data do not have, and
  the interaction test loses power (but never runs above its nominal
  rate). Diagnosis below; trait-paired subsets (now the default) fix
  most of it.

### Why `fit_G_env()` underestimated cross-environment correlations (2026-11-13)

Same populations and scenarios (20 seeds, “none” = cross-sex r_G 1,
“polygenic” = 0.5), multi-trait interaction test.

- **Not the engine.** WOMBAT blocks, which hold the unidentified
  cross-environment residual covariance at zero, give the same block
  estimates as sommer. One full 2P-state fit does not help either:
  AI-REML stalls on the boundary at 20 states (warm starts included),
  and reduced-rank fits (`wombat_rank`) trade the bias for overshoot
  (rank 8 of 20: r_G 0.87 for 1, 0.53 for 0.5) and the likelihood-ratio
  test picks a rank below the polygenic truth.
- **The oracle is calibrated.** Scanning with the true `G` and `E` gives
  lambda 1.00 and type-I 0.0099-0.0101 at 1e-2 (P = 10 and 30). The bias
  is all in the estimate.
- **The block entries are nearly unbiased; the projection is not.**
  Slope of block averages on the truth for same-trait cross-sex entries:
  0.90-0.91 (r_G 1), 0.98-1.00 (r_G 0.5); after the PSD projection
  0.78/0.88 at P = 10 and 0.66/0.76 at P = 30. With the usual subsets
  most blocks hold a trait in one sex only: variances appear in ~6x more
  blocks than cross-sex pairs, and the unweighted least-squares
  projection of an indefinite average (smallest eigenvalue -0.5 at P =
  10, -1.1 at P = 30) gives the scarce cross-sex entries way. Other
  assemblies (inverse-variance weights, eigenvalue clipping, nearest
  correlation) were no better (r_G 0.73-0.78 at P = 10).
- **Trait-paired subsets** (one block per trait pair, both traits in
  both sexes; P(P-1)/2 blocks, half the usual number) estimate every
  cross-sex covariance next to its own within-sex variances:

| P | variant | r_G est. (1) | lambda / type-I 1e-2 | r_G est. (0.5) | lambda / type-I 1e-2 |
|----|----|----|----|----|----|
| 10 | usual subsets | 0.77 | 0.927 / 0.0045 | 0.45 | 0.97 / - |
| 10 | paired, projected (default) | 0.85 | 0.945 / 0.0052 | 0.50 | 0.985 / 0.0082 |
| 10 | paired, block average | 0.89 | 0.943 / - | 0.53 | 0.969 / - |
| 30 | usual subsets | 0.67 | 0.88 / 0.0013 | 0.38 | 0.94 / - |
| 30 | paired, projected (default) | 0.84 | 0.907 / 0.0020 | 0.49 | 0.956 / 0.0038 |
| 30 | paired, block average | 0.89 | 0.872 / 0.0012 | 0.52 | 0.906 / 0.0020 |

The block average recovers r_G best but is indefinite (smallest
eigenvalue -0.8 to -1.0), and the scan does worse with it. - **What
remains.** Oracle with the true `G` shrunk where the paired estimate
falls short (factor 0.85), interaction lambda (r_G 1 / 0.5):

| P | true G | within-sex covariances x0.85 | cross-sex block x0.85 | both |
|----|----|----|----|----|
| 10 | 1.002 / 0.999 | 1.001 / 0.990 | 0.956 / 0.986 | 0.949 / 0.976 |
| 30 | 1.002 / 1.002 | 1.002 / 0.990 | 0.957 / 0.989 | 0.949 / 0.977 |

At P = 10 the remaining cross-sex shortfall (about 0.85, a boundary loss
within the blocks) explains the paired estimate’s lambda fully. At P =
30 it explains 0.95 / 0.98 of the observed 0.91 / 0.96: the rest is
estimation noise in a 60-state `G`, not bias.

### Scans with a litter effect (`gwas_random_calibration.R`, 2026-11-23)

20 seeds, 150 litters of 6 in families related across two generations,
litter covariance with correlation -0.56, 2000 null SNPs, a QTL of 0.35
SD per allele; `G` and the litter covariance by
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) (sommer)
for each model (`results/gwas_random_calibration.csv`):

| litter | lambda_GC | rate 0.05 | rate 0.001 | QTL -log10 p | rG (true 0.37) | G\[1,1\] (true 0.60) |
|----|----|----|----|----|----|----|
| random | 1.00 | 0.051 | 0.0009 | 7.72 | 0.36 | 0.73 |
| ignored | 1.00 | 0.051 | 0.0010 | 7.66 | -0.17 | 1.90 |
| fixed | 1.19 | 0.083 | 0.0031 | 7.14 | 0.14 | 0.78 |

The random term is calibrated, has the most power and recovers the
genetic correlation. Ignoring the litter keeps the test calibrated here
(the litter variance passes into `G`, whose structure resembles it in
families of sibs) but makes `G` three times too large and its
correlation negative. Litter dummies inflate the test (lambda 1.19) and
still lose power: the within-family `G` they leave is poorly estimated
(rG 0.14).

### Scans for epistasis (`epistasis_study.R`, 2026-12-31)

LG/SM F3 genotypes (1548 mice, 353 markers), 10 simulated traits, `G`
and `E` by
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md), 20
seeds, exact tests (`results/epistasis_study.csv`). Rates at 0.05 /
0.001:

| scenario | pairs | joint | `aa` | `dd` |
|----|----|----|----|----|
| no epistasis | unlinked | 0.052 / 0.0010 | 0.051 / 0.0010 | 0.051 / 0.0010 |
| polygenic additive by additive background, 20% | unlinked | 0.051 / 0.0010 | 0.052 / 0.0010 | 0.050 / 0.0010 |
| six additive + dominant QTL | unlinked | 0.057 / 0.0012 | 0.054 / 0.0011 | 0.053 / 0.0011 |
| the same | around a QTL, 10-20 cM apart | 0.180 / 0.033 | 0.232 / 0.058 | 0.117 / 0.015 |
| the same | around a QTL, 20-40 cM apart | **0.449 / 0.125** | **0.667 / 0.303** | 0.116 / 0.011 |
| QTL chromosomes, nothing in `X` | linked | 0.130 / 0.018 | 0.173 / 0.043 | 0.067 / 0.003 |
| QTL chromosomes, nearest markers in `X` | linked | 0.064 / 0.0019 | 0.063 / 0.0021 | 0.059 / 0.0015 |
| QTL chromosomes, QTL in `X` | linked | 0.050 / 0.0007 | 0.047 / 0.0007 | 0.051 / 0.0005 |

- **Linked pairs are not safe**, so `snp_info` leaves out pairs on the
  same chromosome. The cause is the dominance of the QTL: with a purely
  additive QTL the `aa` rate at 0.05 is 0.054, with a purely dominant
  one 0.15 on average and up to 0.87 (100 data sets each, in the
  `indri-epistasis` vignette).
- **`r2` is not a usable filter.** In a separate run (20 seeds, script
  not kept), the `aa` rate at 0.05 on the QTL chromosomes was 0.14 for
  pairs with `r2` below 0.01, peaked at 0.28 for `r2` 0.05-0.1, and was
  0.056 above 0.7. An `r2` argument was tried and removed.
- **Each interaction is found as itself.** With one pair at 1% of the
  variance of every trait, the multi-trait test of the simulated type
  passed Bonferroni over all pairs in 20 of 20 seeds for each type, and
  the other three tests never did. Single-trait tests (corrected for the
  10 traits) passed in 35-65%. The effects had random signs across
  correlated traits, which favours the multi-trait test.
- **Speed**, N = 2000 and 100 traits: the screen takes 69 s per million
  pairs on one core and 27 s on six, the exact tests 2087 s on one.

### Window variance-component scans (`local_vc_study.R`, 2026-12-07)

16 founder haplotypes on two chromosomes of 400 markers, 10 generations
of random mating (300 individuals), then 125 full-sib families of 4 (N =
500); three traits; A the genomic relationship of all markers, the true
`G` and `E` in the scans; windows of 20 markers moved by 5 (154 windows,
against 780 SNPs). The QTL is not a marker: each founder haplotype has
its own effect (“multi”) or the founders fall into two classes (“bi”);
its share of the first trait’s variance is H. 100 seeds per scenario;
power is the share of seeds whose smallest p-value near the QTL passes
the genome-wide 5% threshold of the null seeds
(`results/local_vc_study_H*.csv`):

| method | rate 0.05 | rate 0.001 | power H 0.10 multi / bi | power H 0.20 multi / bi | s per scan |
|----|----|----|----|----|----|
| window LRT, identical | 0.039 | 0.0004 | 0.43 / 0.44 | 0.92 / 0.92 | 12.5 |
| window score, identical | 0.041 | 0.0006 | 0.37 / 0.34 | 0.88 / 0.88 | 11.6 |
| window LRT, match | 0.038 | 0.0005 | 0.39 / 0.36 | 0.86 / 0.89 | 3.5 |
| window LRT, match, refit | 0.041 | 0.0008 | (H 0.04 only) |  | 18.8 |
| window score, match | 0.045 | 0.0006 | 0.38 / 0.30 | 0.69 / 0.77 | 3.0 |
| SNP scan ([`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)) | 0.050 | 0.0011 | 0.20 / 0.19 | 0.59 / 0.56 | 0.4 |

At H = 0.04 no method rose above the null (power 0.02-0.08). The window
tests are slightly conservative (the mixture null, and windows that are
part of `A`) and have about twice the SNP scan’s power at matched
genome-wide error, for the multi-allelic and the two-class QTL alike:
the SNP scan has the smaller p-values at the QTL (median -log10 p 3.2
against 2.7 at H 0.10) but five times as many tests. Refitting `delta`
changed little at H 0.04. The “identical” windows were close to full
rank here (recombinant haplotypes are mostly distinct over 20 markers),
so the low-rank update buys nothing and they cost four times “match”; a
refitted “identical” scan took about five minutes. Caveats: few founders
(favourable to haplotype tests), true `G` and `E`, and thresholds from
100 null scans.

### Window scans on the Atchley F5/F6 growth data (2026-12-08)

The four 2-week growth gains of 1891 F5/F6 mice, set up as the
AntagonisticPleiotropy scans: LOCO GEMMA kinships, the nurse as a random
effect, `G`, `E` and the nurse covariance from an asreml fit, windows of
expected founder-haplotype sharing (six founders, `founders`, weights
1-2-3-2-1 for five positions) centred on the 3,680 founder-probability
positions (3,600 for five positions, which have no centre at the two
positions at each end of a chromosome; `ail/scan_growth_local.R` in that
repository). Peaks are 20 cM clumps at FDR 5%, family-wise p \< 0.05 /
523.

| scan | FDR peaks | family-wise | founder-scan peaks recovered |
|----|----|----|----|
| founder scan ([`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)) | 32 | 16 |  |
| window LRT, one position | 29 | 18 | 25 / 32 (15 / 16) |
| window LRT, five positions | 28 | 18 | 24 / 32 (15 / 16) |
| window score, five positions | 29 | 20 | 24 / 32 (15 / 16) |

The window LRT’s `-log10 p` correlates at 0.97 with the founder scan’s
along the genome: with six founders, the variance-component test and the
5-df fixed test produce closely aligned results. Null traits drawn from
the fitted model (`G` on the genome-wide kinship, nurse, `E`; no QTL),
four draws:

| kinship in the scan | test | rate 0.05 | rate 0.001 | family-wise peaks per draw |
|----|----|----|----|----|
| genome-wide | founder scan | 0.040 | 0.0004 | 0 |
| genome-wide | window LRT | 0.032 | 0.0007 | 0 |
| genome-wide | window score | 0.043 | 0.0019 | 0 |
| LOCO | founder scan | 0.54 | 0.20 | 12-20 |
| LOCO | window LRT | 0.57 | 0.26 | 13-19 |

With the kinship that generated the traits the tests are calibrated (the
score test slightly liberal in the far tail). Under LOCO the scanned
chromosome’s polygenic variance is signal, and every scan finds it; the
window LRT a little more readily than the founder test. The help page
says so.

Timing (one core each, BLAS single-threaded, minutes of scanning after
the kinships; the founder dosages passed as `founders`):

| scan | chromosomes 1, 10, 19, before | after | whole genome, after |
|----|----|----|----|
| founder scan ([`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)) |  | 1.4 | 8.3 |
| window LRT, one position | 1.7 | 1.5 | 8.8 |
| window LRT, five positions | 3.8 | 2.2 | 14.1 (8.9 on 8 cores) |

“Before” built each window’s loadings and rotated them one by one, and
centred them with an `N x N` hat matrix; “after” rotates a chromosome’s
dosages once and centres through `X`. The statistics agree to 1e-11.
With one position per window the scan costs what the founder scan costs;
five positions cost about 1.6 times as much. Most of the whole-genome
time is per chromosome and serial (the LOCO kinship’s eigendecomposition
and the null fit, about 25 s per chromosome at N = 1891, shared with the
founder scan): eight cores took the five-position scan from 14.1 to 8.9
minutes.

### Real data: ratones (`ratones_G.R`, 2026-11-07)

35 skull traits, 329 mice, AGE + SEX + LIN. sommer and stanimal (LKJ 1,
1000 iterations) agree on the structure (`corrG` correlation 0.96), with
the correlations stronger than P’s (mean \|r\| 0.385 REML, 0.300
stanimal, 0.238 P) and G more integrated than P. But the data constrain
G poorly: `corrG` has 17 (REML) and 9 (stanimal) zero eigenvalues of 35,
30% of sommer blocks are uncertified and 213 of 599 stanimal blocks had
Rhat \>= 1.05. **Longer chains do not fix it**: at 3000 iterations 215
of 599 blocks still have Rhat \>= 1.05 (max 1.28), with the same 9 zero
eigenvalues, so those block posteriors are poorly identified under LKJ
1, not under-sampled. This dataset seems to benefit from LKJ 2’s
regularisation (confirmed on the phenotypic basis, see *The prior of the
stanimal blocks*). Results in `results/ratones_*` (tags `_sommer`,
`_stanimal_iter3000`; untagged is LKJ 1 at 1000 iterations).

### Multivariate genotype-phenotype mapping on LG/SM (2026-11-29)

[`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
on the five necropsy weights and week-10 body weight of 1521 F3 mice of
`lgsm_f3` (standardised; sex, cohort and both litter sizes in `X`; 353
markers, additive and dominance), approach ii; the vignette
*Multivariate genotype-phenotype mapping* has the full analysis.

| components | genotype variance held | fraction, dim 1 | r2 dim 1 | r2_cv dims 1 / 2 (10 folds) | cos b1 with 80 |
|----|----|----|----|----|----|
| 20 | 39% | 0.75 | 0.24 | 0.21 / 0.09 | 0.990 |
| 40 | 56% | 0.68 | 0.29 | 0.24 / 0.14 | 0.998 |
| 80 | 75% | 0.67 | 0.39 | 0.31 / 0.17 | 1 |
| 160 | 89% | 0.65 | 0.45 | 0.31 / 0.11 | 1 |
| 320 | 97% | 0.61 | 0.54 | 0.25 / -0.01 | 0.998 |

- Dimension 1 is general size (every trait positive, body weight
  largest). Its `b` vector remains stable across component counts; its
  `a` vector varies (correlation 0.41-1 with the 80-component one). Past
  80-160 components `r2` continues rising while `r2_cv` declines,
  reflecting the overfitting described in the paper’s Appendix B.
  Leave-one-out `r2` at 80: 0.32 / 0.16 / 0.05 / 0.10 for dimensions
  1-4.
- Approaches i and iv found the same first two `b` (cosines \>= 0.99);
  iii departed most (0.91), as the paper found.
- GLS on `lgsm_A` lowered dimension 1’s fraction to 0.56 (`A + I`: 0.60)
  and kept the directions (cosines \>= 0.97).

**The permutation test.** The paper compares the `k`-th singular value
with the `k`-th of permuted data. Simulated with one real dimension and
noise beyond (600 individuals, 100 markers, 6 traits, 100 replicates,
199 permutations), dimension 2 had p \<= 0.05 in 21% of replicates and
dimension 3 in 9%; removing the earlier dimensions’ trait directions
before permuting (the sequential test, the only one
[`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
offers) gave 3% and 0%. On the F3 weights every dimension was
significant by both tests and within families (p \<= 3e-4 with 9999
permutations).

**Why the vignette does not use the paper’s data** (2026-11-29). The
paper’s Dryad deposit (<doi:10.5061/dryad.fc55k>: 2060 F2 and F3 mice,
353 SNPs, 11 traits) was built into a data set and then dropped. Its
four long bones are aligned with the mice: in the F3, femur length had a
cross-validated `r2` of 0.42 on the markers. Its seven other columns
(body and organ weights, tail length) are not: they correlate with each
other as expected (body weight with liver 0.67) but not with the markers
(`r2_cv` -0.02 to -0.04) nor with the long bones of the same rows
(0.02), while `lgsm_f3`’s weights of the same F3 mice reach `r2_cv`
0.17-0.31. No simple reordering (IDs sorted as text, reversed, shifted
by up to five rows) realigned them. The traits are residuals plus the
mean (no sex or generation differences, a negative fat pad weight).
Rerun on the deposit,
[`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
reproduced the paper’s Table 2 to within 0.1, so the published weight
dimension probably comes from the same misaligned columns. Two smaller
faults: the chromosome 10 sheet gives seven mice the next ID up (their
calls match `lgsm_genotypes` for that ID), and five marker abbreviations
of the map are shared by two chromosomes.

## Open

1.  **Missing data across the assembly.** Every engine handles gaps
    within a block (the REML engines agree exactly on gapped data);
    still unmeasured: coverage and accuracy of the assembled G when
    traits have unequal gaps, and stanimal’s imputation against REML on
    the same gapped data. A trait with many gaps is weakly estimated in
    every block it enters, and pair coverage does not see it.

2.  **A strong axis in `E` only with the `stanimal` default prior.** The
    phenotypic basis pulls `G` towards that axis (design `size_E`
    above). There is no check yet that tells a user their data are in
    that situation; the size of the disagreement with
    `prior_basis = "traits"` or `reml` is a candidate.

3.  **Large-N overhead.** With the decomposition shared, about 12 s per
    block remains at N = 4000, probably CmdStan reading the N x N `Q` as
    JSON per block. Measure before optimising.

4.  **The multi-trait test at K close to N** (100 traits, N = 300) is
    very conservative with indri’s `G` (1% of the nominal rate at 1e-2):
    the assembled `G` is noise-dominated there. Try a regularised `G` in
    the scan (shrunk towards the phenotypic correlations, or a factor
    `G`) and score calibration and power; and record when
    [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)’s `G`
    should be trusted (per-entry draw variance against the spread of the
    estimate).

5.  **Shrinkage intensity.** The Ledoit-Wolf intensity from the REML
    draws overshrinks a strong `G`; a cross-validated or bootstrap
    intensity, or stanimal’s posterior draws, may do better. Bending
    (Hayes and Hill 1981; Meyer and Kirkpatrick 2010) remains the
    quantitative-genetics framing.

6.  **[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
    is still conservative.** Trait-paired subsets removed most of the
    bias in the cross-environment correlations; what remains is a
    boundary loss within the blocks (about 0.85 of the truth) and, at 30
    traits, estimation noise in a 60-state `G`. The other options
    considered for polygenic GxE in a scan were a G x E random effect
    (an extra kernel per environment term, which needs a second variance
    component) and a genomic-control-style correction of the interaction
    test by its own lambda.

7.  **stanimal blocks that do not mix on the LG/SM growth data.** In the
    G vignette, six of 33 four-trait blocks (1548 mice, nine gains) have
    split-Rhat 1.06-1.15 at LKJ 1, and six still do at LKJ 2 and 4: not
    a prior problem. Check longer chains on those blocks, and whether
    the litter variance the stanimal engine cannot model makes them hard
    to identify.

8.  **Extra random effects are partial.** `fit_G(random = )` needs the
    reml, sommer or asreml engine, and scans with `random` do not take
    `dominance`, `gxe`, permutations, `fdr` or a
    [`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
    fit.

9.  **A factor (horseshoe) prior for stanimal blocks** changes what G is
    estimated; not exposed.

10. **Window scans
    ([`indri_gwas_local()`](https://diogro.github.io/indri/reference/indri_gwas_local.md))
    are experimental.** Still to do: agreement with the `cldla` pipeline
    on shared data and the same IBD matrices (single trait, `"refit"`);
    calibration and power with many founders or an outbred population,
    at realistic marker density, and with
    [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)’s
    `G`; a window covariance free of `G`’s shape; permutation or
    simulation thresholds (the mixture null is conservative); `"refit"`
    with random terms; a null for peak calling under LOCO, where a
    polygenic background alone gives family-wise peaks (above);
    ARG-based window relationships (local genealogies); the cost of
    rotating each window’s loadings from phased haplotypes (`O(N^2 r)`;
    founder windows rotate a chromosome once) at large N.

## Running studies

The studies fit many models; run them on a machine with spare cores,
synced through git (commit and push, then fast-forward the remote
checkout). Scripts document their settings in their headers as `INDRI_*`
environment variables; see `examples/README.md`. `*_CORES` is a process
budget for
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md), not a
worker count; run one seed per process.

``` sh
# one run per process, detached, BLAS capped
for k in 10 16 30; do
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    INDRI_ENGINE_K=$k INDRI_ENGINE_CORES=48 \
    nohup Rscript examples/compare_engines.R > results/compare_k$k.log 2>&1 &
done

# a removed study: restore it from git history first
git show 7b67eab:examples/uncertainty_coverage.R > examples/uncertainty_coverage.R
```

Traps:

- **Thread caps** (rule 9); the GWAS and shrinkage studies warn when the
  BLAS cap is missing.
- **Never wait on, or kill by, a process-name pattern from inside
  `ssh '...'`.** `pgrep -f`, `ps | grep "[x]yz"` and `pkill -f` match
  the remote shell running the command, whose command line contains the
  pattern: wait loops never end and `pkill` kills its own session. Wait
  for output files (newer than a marker written at launch) and kill by
  PID. `Rscript` re-execs as `R --file=...`, so match
  `file=examples/...`.
- **More than ~125 parallel blocks** needs
  `Rscript --max-connections=1024` (R allows 128 connections; each PSOCK
  worker holds one). If `makeCluster()` fails with “port … cannot be
  opened”, another service owns a port in R’s random range
  (11000-11999): set `R_PARALLEL_PORT`.
- **Write stdout and data streams separately**: anything a remote
  command prints corrupts a `ssh host 'tar cf - ...' | tar xf -`
  transfer. Batch transfers into one connection; many connections can
  trip SSH rate limits.
- **Results**: summary tables listed in `.gitignore` are tracked; all
  other files under `results/` are ignored. After remote runs, copy
  summary tables back and commit locally, then discard remote copies
  before the next fast-forward. Rename steps should verify that source
  files exist so a failed run cannot silently retain a stale output
  file.

## Conventions

- Keep changes surgical; regenerate `man/` when roxygen changes.
- Add a test for anything that failed or that encodes a gotcha.
- Update this file when a design decision changes or a study is
  measured, `AGENTS.md` when what a user should do changes, and
  `NEWS.md` with every version.
- Commit messages: a plain-English line, a body when needed.

## References

- LiMMBo: Meyer, Casale, Stegle and Birney (2018),
  <https://www.biorxiv.org/content/10.1101/255497v1>; source in
  `../limmbo` (fork `diogro/limmbo`, branch `indri-session-fixes`:
  pipeline fixes and a pixi environment, reference only).
- stanimal: `../stanimal`, interface guide `../stanimal/AGENTS.md`; call
  forms for every engine in `../stanimal/examples/package_comparison.R`.
- LKJ prior: Lewandowski, Kurowicka and Joe (2009).
- Nearest correlation matrix: Higham (2002).
- Regularized horseshoe: Piironen and Vehtari (2017).
