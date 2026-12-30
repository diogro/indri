# Assemble block draws into one array

Combines per-block draws (posterior draws from `stanimal`, or normal
draws from REML sampling covariances) into a `K` by `K` by `D` array.
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) defaults
to `"mixture"`; `"average"` remains the default here solely for backward
compatibility. Because overlapping subsets share traits and individuals,
the assembled array reflects block-level uncertainty rather than a joint
posterior over the full matrix. See `DEVELOPMENT.md` in the repository
for empirical coverage results.

## Usage

``` r
indri_assemble_draws(
  draws,
  subsets,
  K = NULL,
  method = c("average", "mixture"),
  seed = NULL
)
```

## Arguments

- draws:

  List of `s` by `s` by `D` arrays, one per subset.

- subsets:

  Integer matrix of trait indices with one subset per row.

- K:

  Number of traits; inferred from `subsets` when `NULL`, which is
  accurate only if at least one subset contains the last trait.

- method:

  `"average"` or `"mixture"`. Use `"mixture"` for interval estimation,
  because `"average"` understates uncertainty.

- seed:

  Optional seed for selecting blocks under `"mixture"`. The caller's
  random state is restored afterwards.

## Value

A `K` by `K` by `D` array. Uncovered entries are `0` under `"average"`
and `NA` under `"mixture"`.

## Details

Under `method = "average"`, draw `d` is averaged across all blocks
covering each entry. Because independent block draws have uncorrelated
Monte Carlo variation while the underlying block estimates share the
same data and therefore have correlated estimation errors, averaging
shrinks interval widths by roughly `1 / sqrt(c)` for coverage count `c`,
yielding under-covering intervals that narrow further as coverage
increases.

Under `method = "mixture"`, each entry of draw `d` is sampled from a
single covering block chosen at random, producing a mixture of the
covering block distributions whose variance equals the average
within-block variance plus the between-block variance. Because entries
are sampled independently, a single mixed covariance draw need not be
positive semi-definite; pass per-block correlation draws to obtain
correlation intervals bounded in `[-1, 1]`.

## Examples

``` r
# Illustrative draws for the same two-trait subset from two block fits.
subsets <- rbind(c(1, 2), c(1, 2))
make_draws <- function(correlations) {
  array(unlist(lapply(correlations, function(r)
    matrix(c(1, r, r, 1), 2))), dim = c(2, 2, length(correlations)))
}
draws <- list(make_draws(c(0.1, 0.2, 0.3, 0.4)),
              make_draws(c(0.5, 0.6, 0.7, 0.8)))
averaged <- indri_assemble_draws(draws, subsets)
mixed <- indri_assemble_draws(draws, subsets, method = "mixture")
averaged[1, 2, ]
#> [1] 0.3 0.4 0.5 0.6
mixed[1, 2, ]
#> [1] 0.5 0.6 0.7 0.4
# Mixture entries are pointwise draws, not a joint PSD matrix posterior.
```
