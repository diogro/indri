# Summarise a window variance-component scan

The windows with the smallest p-values, and for the likelihood-ratio
test the share of tests whose estimate is on the boundary (`tau = 0`;
about half under the null). Genomic inflation (`lambda_gc`) is not
reported: the p-values of a variance on its boundary are not chi-square,
and more than half are exactly one under the null.

## Usage

``` r
# S3 method for class 'indri_gwas_local'
summary(object, n = 10L, ...)
```

## Arguments

- object:

  An `indri_gwas_local` scan.

- n:

  Number of windows to show.

- ...:

  Unused.

## Value

An object of class `summary.indri_gwas_local`: `top` (a data frame),
`n_tested`, `boundary` (share of tests with `tau = 0`, or `NA` for the
score test) and the scan's description.

## See also

[`indri_gwas_local()`](https://diogro.github.io/indri/reference/indri_gwas_local.md)
