# Effective number of independent traits

Computes Galwey's (2009) effective number of tests from the eigenvalues
`lambda` of the Spearman correlation matrix of the traits:
`(sum(sqrt(lambda)))^2 / sum(lambda)`. The value equals 1 for perfectly
correlated traits and `ncol(Y)` for independent traits, and is used as
the multiplier when `adjust = "effective"` in
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).

## Usage

``` r
indri_effective_tests(Y, X = NULL)
```

## Arguments

- Y:

  Numeric matrix with individuals in rows and traits in columns.

- X:

  Optional fixed-effects design matrix, as in
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).

## Value

Numeric scalar between 1 and `ncol(Y)`.

## Details

When a design matrix `X` is supplied, correlations are computed from the
residuals of `Y` after removing `X`, matching the scale seen by the
single-trait tests and avoiding artificial correlation induced by shared
covariates such as sex, age, or line.

## References

Galwey, N. W. (2009). A new measure of the effective number of tests, a
practical tool for comparing families of non-independent significance
tests. Genetic Epidemiology 33, 559-568.
[doi:10.1002/gepi.20408](https://doi.org/10.1002/gepi.20408)
