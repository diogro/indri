# Estimate the additive genetic covariance matrix

Fits a multivariate animal model on many small trait subsets and
reassembles the subset estimates into one positive semi-definite matrix.
The estimator is LiMMBo's: the speed comes from giving each subset its
own nuisance residual covariance, so the many small fits replace one
large one.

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

  Phenotype matrix, individuals in rows and traits in columns. Gaps
  (`NA`) are allowed with every engine; see `missing`.

- X:

  Fixed-effect design, one row per individual. Defaults to an intercept.
  It must have full column rank and be able to represent a constant (an
  intercept, or the indicators of every level of a factor).
  [`stanimal::animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.html)
  builds `Y`, `X` and `A` from a formula, a data frame and a pedigree:
  `d <- animal_design(cbind(t1, t2) ~ sex + age, dat, pedigree = ped); fit_G(d$Y, d$X, d$A)`.

- A:

  Relationship matrix, individuals in the same order as `Y`. When both
  have row names they are matched by name.

- s:

  Subset size parameter. Controls how many trait pairs each subset
  covers, not the number of traits in a subset; see
  [`indri_subsets()`](https://diogro.github.io/indri/reference/indri_subsets.md).
  Defaults to `min(floor(sqrt(K)), 3)`, at least 2 and kept narrow
  enough that a block never covers every trait: blocks of up to four
  traits. Larger blocks shrank the stanimal correlations more (and
  undercovered) and gave the REML engines nothing for their extra cost.

- min_cooccurrence:

  Minimum number of distinct subsets every trait pair must appear in.
  The default depends on the engine: 1 for the REML engines and 3 for
  `"stanimal"`. For REML, three distinct contexts per pair measured no
  better than one (same accuracy and interval coverage at half the
  cost). Identical subsets are never repeated, since a pair estimated
  twice in the same trait context adds nothing, so the value is capped
  at what the block width allows (1 for two-trait blocks).

- subsets:

  Optional precomputed subset matrix, from
  [`indri_subsets()`](https://diogro.github.io/indri/reference/indri_subsets.md).

- engine:

  Block engine. `"reml"` (the default) is built in: REML, with
  uncertainty from each block's sampling covariance. `"sommer"`,
  `"asreml"` and `"wombat"` (an external program) maximise the same
  likelihood with other software. `"stanimal"` is Bayesian and gives
  posterior draws; it needs CmdStan and takes much longer, and suits
  small samples or a `G` that is itself the result. See
  [`indri_engine()`](https://diogro.github.io/indri/reference/indri_engine.md).

- engine_args:

  List of arguments passed to the engine's fit function.

- random:

  Optional extra random effects: a named list of factors (or vectors
  coerced to factors), one value per individual in the order of `Y`,
  such as `list(nurse = nurse_id, dam = mother_id)`. Each term gets its
  own unstructured trait covariance, `C_r (x) Z_r Z_r'`, next to
  `G (x) A` and the residual. Missing levels count as unshared (one
  level per individual). Needs the `"reml"`, `"sommer"` or `"asreml"`
  engine.

- assembly:

  `"ls"` fits the closest positive semi-definite matrix to all the
  subset estimates; `"average"` keeps the plain average, nudged onto the
  positive semi-definite cone.

- weights:

  `"none"` for LiMMBo's equal weights, or `"inverse_variance"` to weight
  each subset estimate by its reported uncertainty (per-entry standard
  error for REML engines, per-entry posterior variance for the
  draws-based stanimal engine). Weights apply to both the average and
  the projection.

- missing:

  What to do with gaps in `Y`. `"model"` (the default) keeps every
  observed value and lets the engine handle the gaps: stanimal
  integrates them out, and the REML engines use each individual's
  observed traits (a missing value is one missing record, not a missing
  individual). The time of a `"reml"` block grows with the cube of its
  number of gaps: with thousands of them, try `"sommer"`. It also
  refuses traits never observed in the same individual (a trait of each
  sex, say), which the other engines fit. `"complete_block"` drops
  incomplete individuals once, before subsetting; it discards
  information (with 15% of values missing at random, a third of the
  individuals and about 20% wider standard errors).

- spread:

  How `G_draws` and `corrG_draws` combine the block posteriors.
  `"mixture"` (the default) takes each entry of each draw from one
  covering block at random; `"average"` averages draw `d` across the
  covering blocks. Blocks are fitted to the same individuals, so
  averaging their independent chains is overconfident by roughly the
  square root of a pair's coverage (40% coverage of the true
  correlations at nominal 95%, against 95-97% for the mixture at the
  default settings). See
  [`indri_assemble_draws()`](https://diogro.github.io/indri/reference/indri_assemble_draws.md).

- cores:

  Total number of concurrent processes for the whole fit, not the number
  of subsets to run at once. Defaults to 1, except for `"asreml"`, which
  defaults to 2: every worker checks out its own ASReml licence seat,
  and a standard licence allows two at once, on one machine at a time.
  When asreml is already loaded in the session (which usually holds a
  seat) the default drops to 1 and the blocks are fitted in-session. Use
  `cores = 1` with a single-seat licence; more workers than free seats
  stop with a licence error. The budget is divided between blocks and
  chains: a REML block uses one process, so `cores = 4` fits four blocks
  at once. A `"stanimal"` block uses one per chain (four by default), so
  `cores = 4` runs one block at a time with four chains in parallel, or
  four blocks at once with `engine_args = list(chains = 1)`. `chains` is
  never changed here; only how many run concurrently.

- n_draws:

  Number of draws per block for the REML engines, which report a joint
  sampling covariance of each block's G entries (the inverse
  average-information matrix) instead of posterior draws: indri draws
  from that normal approximation and assembles the draws like
  stanimal's. Ignored for `"stanimal"`.

- seed:

  Optional seed for the subset construction. The engine's sampler seed
  is passed through `engine_args`.

- progress:

  Show a progress bar of the block fits (blocks done, elapsed time, an
  estimate of the time left) on the console. Defaults to
  `getOption("indri.progress", interactive())`: on in an interactive
  session, off under `Rscript`. With parallel blocks the bar updates
  after each load-balanced round of about four blocks per worker. Engine
  output (for example CmdStan's own progress) is printed as before;
  silence it with
  `engine_args = list(refresh = 0, show_messages = FALSE)` for stanimal.

## Value

An object of class `indri_fit`. The estimate is `G`, in the units of
`Y`, with `corrG` its correlation matrix; `G_bar` (the average before
projection) and `sigma_G` are in the units of `Y` too. `E` is the
residual covariance, for
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md):
the covariance of the residuals of `Y` on `X` minus the assembled `G`
(scaled for the relatedness in `A`), with eigenvalues floored at 1e-3 of
the largest. `E_bar` is the average of the block residual covariances,
for reference: at many traits it is not a covariance matrix, and a
projection of it miscalibrates the association tests. With `random`, `E`
also has each random term's covariance removed, and `random` holds those
covariances (traits x traits, units of `Y`, assembled from the blocks
like `E_bar` and projected onto the positive semi-definite cone).
`blocks` holds the raw standardised-scale block fits. `G_draws` and
`corrG_draws` (traits x traits x draws) carry the assembled block
uncertainty, from the posterior draws of `"stanimal"` blocks or from the
normal sampling approximation of the REML blocks (see `n_draws`); use
`corrG_draws` for intervals on correlations, since it mixes each block's
own correlation draws and stays within \[-1, 1\]. Mixed draws are
pointwise: their entries are drawn independently, so a single draw need
not be positive semi-definite, and they support per-entry intervals, not
functions of the whole matrix. Neither is a posterior over the joint
matrix.

## Details

Traits are standardised once, using every observed value, before the
subsets are drawn. Every engine therefore sees the same numbers and
estimates the same matrix on the same scale, whatever it does
internally; the fixed effects in `X` are handled inside each block fit.
Assembly and the positive semi-definite projection also run on that
scale, and the assembled covariances (`G`, `G_bar`, `G_draws`,
`sigma_G`) are then returned in the units of `Y`. The raw block fits in
`blocks` stay on the standardised scale: do not combine them directly
with the assembled outputs (`y_sd` converts between the two).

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
