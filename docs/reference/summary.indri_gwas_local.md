# Summarise a window variance-component scan

Reports the windows with the smallest p-values and, for likelihood-ratio
tests, the proportion of windows estimated on the lower boundary
(`tau = 0`, expected to be roughly 0.5 under the null). Genomic
inflation (`lambda_gc`) is omitted because boundary-variance p-values
follow a mixture distribution rather than a chi-square distribution.

## Usage

``` r
# S3 method for class 'indri_gwas_local'
summary(object, n = 10L, ...)
```

## Arguments

- object:

  An `indri_gwas_local` object.

- n:

  Number of top windows to display.

- ...:

  Unused.

## Value

An object of class `summary.indri_gwas_local` containing `top` (a data
frame), `n_tested`, `boundary` (proportion of tests with `tau = 0`, or
`NA` for the score test), and the scan metadata.

## See also

[`indri_gwas_local()`](https://diogro.github.io/indri/reference/indri_gwas_local.md)
