# Estimate the additive genetic covariance matrix

Fits a multivariate animal model across many overlapping trait subsets
and reassembles the subset estimates into a single positive
semi-definite matrix. Following LiMMBo, computational efficiency arises
from allowing each subset its own small nuisance residual covariance
matrix rather than fitting one global covariance across all traits
simultaneously.

## Usage

``` r
fit_G(
  Y,
  X = NULL,
  A,
  s = NULL,
  min_cooccurrence = NULL,
  subsets = NULL,
  engine = "reml",
  engine_args = list(),
  random = NULL,
  assembly = c("ls", "average"),
  weights = c("none", "inverse_variance"),
  missing = c("model", "complete_block"),
  spread = c("mixture", "average"),
  cores = NULL,
  n_draws = 1000L,
  seed = NULL,
  progress = getOption("indri.progress", interactive())
)
```

## Arguments

- Y:

  Phenotype matrix with individuals in rows and traits in columns.
  Missing values (`NA`) are permitted with every engine; see `missing`.

- X:

  Fixed-effect design matrix with one row per individual, defaulting to
  an intercept. It must have full column rank and be able to represent a
  constant (via an intercept column or all levels of a factor).
  [`stanimal::animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.html)
  builds `Y`, `X`, and `A` from a formula, data frame, and pedigree.

- A:

  Relationship matrix with individuals ordered to match `Y` (matched by
  row name when both are named). The `"reml"` and `"stanimal"` engines
  reuse cached eigendecompositions of `A` across repeated fits and
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
  scans within the same session (see
  [`indri_a_forms()`](https://diogro.github.io/indri/reference/indri_a_forms.md)).

- s:

  Subset size parameter controlling how many trait pairs each subset
  covers (see
  [`indri_subsets()`](https://diogro.github.io/indri/reference/indri_subsets.md)).
  Defaults to `min(floor(sqrt(K)), 3)`, floored at 2 and bounded so no
  single block contains all traits (at most four traits per block). In
  simulations, larger blocks increased shrinkage and lowered coverage
  for `stanimal` without improving accuracy for REML engines.

- min_cooccurrence:

  Minimum number of distinct subsets in which every trait pair must
  appear. Defaults to 1 for REML engines and 3 for `"stanimal"`; for
  REML, increasing coverage from 1 to 3 produced similar accuracy and
  interval coverage at higher runtime. Because identical subsets are
  never repeated, this value is capped at the maximum distinct subsets
  of the chosen width containing a pair (1 for two-trait blocks).

- subsets:

  Optional precomputed subset matrix returned by
  [`indri_subsets()`](https://diogro.github.io/indri/reference/indri_subsets.md).

- engine:

  Fitting engine name (see
  [`indri_engine()`](https://diogro.github.io/indri/reference/indri_engine.md)).
  The built-in default `"reml"` uses REML and draws uncertainty from
  each block's sampling covariance; `"sommer"`, `"asreml"`, and
  `"wombat"` optimise the same REML criterion via external software.
  `"stanimal"` fits a Bayesian model via CmdStan and returns posterior
  draws, requiring substantially more runtime and suiting smaller
  samples or analyses focused on `G` itself. Its blocks use `stanimal`'s
  default prior (stanimal 0.10.0 or later), which acts on the principal
  axes of the phenotypic covariance and shrinks `G` toward the shape of
  `P`. If you expect `G` and `P` to differ in shape, for example because
  the traits share a strong environmental axis, compare with
  `engine_args = list(prior_basis = "traits")`, which shrinks the
  genetic correlations toward zero.

- engine_args:

  List of additional arguments passed to the engine's fit function.

- random:

  Optional extra random effects specified as a named list of factors (or
  vectors coerced to factors) aligned with the rows of `Y`, such as
  `list(nurse = nurse_id, dam = mother_id)`. Each term receives its own
  unstructured trait covariance `C_r (x) Z_r Z_r'` alongside `G (x) A`
  and the residual term. Missing levels are treated as unshared
  singleton levels. Supported by the `"reml"`, `"sommer"`, and
  `"asreml"` engines.

- assembly:

  `"ls"` projects subset estimates jointly onto the closest positive
  semi-definite matrix; `"average"` takes the entrywise mean and nudges
  it onto the positive semi-definite cone.

- weights:

  `"none"` for equal weights (as in LiMMBo), or `"inverse_variance"` to
  weight entries in both averaging and projection by inverse uncertainty
  (squared standard errors for REML engines, or posterior variance
  across draws for `stanimal`).

- missing:

  Handling of missing values (`NA`) in `Y`. Under `"model"` (the
  default), all observed records are retained: `stanimal` integrates
  missing values out, while REML engines omit only the missing records
  rather than whole individuals. Runtime of a `"reml"` block scales with
  the cube of its missing cells, so `"sommer"` may be faster when
  thousands of values are missing. `"reml"` also requires every trait
  pair within a block to be jointly observed in at least one individual.
  `"complete_block"` drops any incomplete individual before subsetting,
  discarding information (in simulations with 15% missing values at
  random, roughly one-third of individuals were lost and standard errors
  widened by about 20%).

- spread:

  Method for combining block draws into `G_draws` and `corrG_draws`.
  `"mixture"` (the default) samples each entry of each draw from one
  covering block at random; `"average"` averages draw `d` across
  covering blocks. Because subsets share the same individuals, averaging
  independent draws understates uncertainty by roughly the square root
  of pair coverage (yielding ~40% empirical coverage at nominal 95% in
  simulations, compared with 95-97% for `"mixture"`). See
  [`indri_assemble_draws()`](https://diogro.github.io/indri/reference/indri_assemble_draws.md).

- cores:

  Total concurrent process budget for the fit. Defaults to 1, except for
  `"asreml"`, which defaults to 2 because each worker checks out a
  separate licence seat (a standard licence allows two concurrent
  processes on one host). If `asreml` is already loaded in the main
  session, the default drops to 1 and fitting runs in-session; use
  `cores = 1` with a single-seat licence. REML blocks consume one
  process each, so `cores = 4` runs four blocks concurrently. For
  `"stanimal"`, each block allocates one process per chain (four by
  default), so `cores = 4` runs one block at a time across four chains,
  or four single-chain blocks with `engine_args = list(chains = 1)`.
  `chains` itself is never altered.

- n_draws:

  Number of normal draws per block generated from each REML block's
  joint sampling covariance (the inverse average-information matrix).
  Ignored for `"stanimal"`.

- seed:

  Optional seed for subset construction. Sampler seeds for `stanimal`
  should be passed inside `engine_args`.

- progress:

  Logical controlling display of a console progress bar showing
  completed blocks, elapsed time, and estimated time remaining. Defaults
  to `getOption("indri.progress", interactive())`. In parallel runs,
  updates occur after load-balanced batches of roughly four blocks per
  worker. Engine messages (such as CmdStan progress) remain visible
  unless silenced via
  `engine_args = list(refresh = 0, show_messages = FALSE)`.

## Value

An object of class `indri_fit` containing:

- `G`, `corrG`, `G_bar`, `sigma_G`: assembled genetic covariance,
  genetic correlation matrix, pre-projection average, and genetic
  standard deviations (`G`, `G_bar`, and `sigma_G` in the units of `Y`).

- `E`, `E_bar`: residual covariance matrix for
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md),
  computed as the residual covariance of `Y` after `X` minus the
  assembled `G` (scaled for relatedness in `A`) with eigenvalues floored
  at `1e-3` of the largest, alongside the plain block residual average
  `E_bar` (retained for reference; at higher trait counts it can be
  strongly indefinite and miscalibrate association tests).

- `random`: when extra random terms are supplied, a named list of their
  assembled trait covariances (projected onto the PSD cone, in the units
  of `Y`); these covariances are also subtracted from `E`.

- `blocks`: raw subset fits on the internal standardised scale.

- `G_draws`, `corrG_draws`: traits-by-traits-by-draws arrays carrying
  block-level uncertainty (posterior draws for `"stanimal"`, or normal
  sampling draws for REML engines). Use `corrG_draws` for correlation
  intervals so draws remain within `[-1, 1]`. Because entries are
  sampled independently across blocks, draws are pointwise rather than
  joint PSD realisations and support marginal per-entry intervals only.

## Details

Traits are standardised once across all observed values before
subsetting so that every engine operates on the same scale regardless of
its internal conventions; fixed effects in `X` are accounted for inside
each subset fit. Assembly and positive semi-definite projection run on
this standardised scale, after which the assembled covariances (`G`,
`G_bar`, `G_draws`, and `sigma_G`) are rescaled back to the original
units of `Y`. Raw subset fits in `blocks` remain on the standardised
scale and can be converted using `y_sd`.

## References

Meyer, H. V., Casale, F. P., Stegle, O., and Birney, E. (2018). LiMMBo:
a simple, scalable approach for linear mixed models in high-dimensional
genetic association studies. bioRxiv, preprint.
[doi:10.1101/255497](https://doi.org/10.1101/255497)

## Examples

``` r
set.seed(1)
K <- 4L
N <- 300L
# Sixty families of five full siblings.
A <- kronecker(diag(60), matrix(0.5, 5, 5))
diag(A) <- 1
G_true <- matrix(0.2, K, K)
diag(G_true) <- 0.8
E_true <- diag(0.6, K)
X <- cbind(intercept = 1, group = rep(c(0, 1), length.out = N))
genetic <- t(chol(A)) %*% matrix(rnorm(N * K), N, K) %*% chol(G_true)
residual <- matrix(rnorm(N * K), N, K) %*% chol(E_true)
Y <- genetic + residual + X[, "group"] %o% c(0.2, -0.2, 0.1, 0)
colnames(Y) <- paste0("trait", seq_len(K))

fit <- fit_G(Y, X = X, A = A, seed = 1)
fit$corrG
#>             trait1    trait2      trait3     trait4
#> trait1  1.00000000 0.2808532 -0.01023113 -0.1706020
#> trait2  0.28085321 1.0000000  0.49095356  0.3467919
#> trait3 -0.01023113 0.4909536  1.00000000  0.5952412
#> trait4 -0.17060205 0.3467919  0.59524124  1.0000000
fit$coverage
#>        trait1 trait2 trait3 trait4
#> trait1      3      1      1      1
#> trait2      1      3      1      1
#> trait3      1      1      3      1
#> trait4      1      1      1      3
fit$diagnostics$converged
#> [1] TRUE

# G is in the units of Y; the standardised-scale estimate, if needed:
G_std <- diag(1 / fit$y_sd) %*% fit$G %*% diag(1 / fit$y_sd)
fit$sigma_G
#>    trait1    trait2    trait3    trait4 
#> 0.8009532 0.7918515 1.0072894 0.7211957 

# Pointwise correlation spread, not a joint interval.
quantile(fit$corrG_draws[1, 2, ], c(0.025, 0.975))
#>       2.5%      97.5% 
#> -0.2451124  0.7509088 

if (FALSE) { # \dontrun{
# A posterior instead: needs stanimal and CmdStan, and takes minutes.
bayes <- fit_G(Y, X = X, A = A, engine = "stanimal", cores = 4, seed = 1)
} # }
```
