# Generalised least squares with the scan covariance

Fits the fixed effects `B` of `Y = X B + U + Eps` by generalised least
squares under the covariance of the multi-trait scans,
`V = G (x) A + sum_r C_r (x) Z_r Z_r' + delta E (x) I` (see
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md),
sections Models and Extra random effects), with `delta` fitted by REML.
Useful for models with many marker terms at once, such as the founder
effects of all QTL estimated jointly, where the scan's
one-marker-at-a-time tests do not apply. It uses the same rotation and
low-rank update as the scans, so it never forms the `NP x NP`
covariance.

## Usage

``` r
indri_gls(
  Y,
  X,
  G = NULL,
  E = NULL,
  A,
  fit = NULL,
  random = NULL,
  random_cov = NULL,
  delta = NULL
)
```

## Arguments

- Y:

  Numeric matrix, individuals by traits, with no missing values.

- X:

  Fixed-effects design (individuals by effects), full column rank.

- G, E:

  Genetic and residual covariances of the traits, in the units of `Y`
  (or `fit`).

- A:

  Relationship matrix of the individuals.

- fit:

  Optional `indri_fit` supplying `G`, `E` and `random_cov`.

- random, random_cov:

  Optional extra random effects, as in
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).

- delta:

  Optional fixed multiplier of `E`; by default fitted by REML.

## Value

A list: `coefficients` (effects by traits, in the units of `Y`), `vcov`
(the covariance of `c(coefficients)`, which stacks the traits), `se`
(effects by traits), `delta`, `sigma2` (the profiled scale; the
covariance is `vcov` for `sigma2 = 1`, as the scans assume), `reml` (the
REML criterion at `delta`, half of minus twice the restricted
log-likelihood up to a constant) and `n`.

## See also

[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md),
[`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
