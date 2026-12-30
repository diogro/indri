# Generalised least squares with the scan covariance

Fits the fixed-effect matrix `B` in `Y = X B + U + Eps` by generalised
least squares under the multi-trait scan covariance
`V = G (x) A + sum_r C_r (x) Z_r Z_r' + delta E (x) I` (see the Models
and Extra random effects sections of
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)),
estimating `delta` by REML. This supports joint multi-locus models (such
as estimating founder effects across all mapped QTLs simultaneously)
using the same rotation and low-rank Woodbury update as the scans,
without forming the full `NP x NP` covariance matrix.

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

  Numeric matrix with individuals in rows and traits in columns,
  containing no missing values.

- X:

  Full-rank fixed-effects design matrix (individuals by effects).

- G, E:

  Genetic and residual trait covariance matrices in the units of `Y` (or
  supplied via `fit`).

- A:

  Relationship matrix of the individuals.

- fit:

  Optional `indri_fit` object supplying `G`, `E`, and `random`.

- random, random_cov:

  Optional extra random effects, as in
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).

- delta:

  Optional fixed multiplier for `E`; fitted by REML by default.

## Value

A list containing `coefficients` (effects by traits, in the units of
`Y`), `vcov` (covariance matrix of `c(coefficients)`, stacked by trait),
`se` (effects by traits), `delta`, `sigma2` (profiled variance scale;
`vcov` is scaled to `sigma2 = 1`), `reml` (the REML criterion at
`delta`, equal to minus the restricted log-likelihood up to a constant),
and `n`.

## See also

[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md),
[`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
