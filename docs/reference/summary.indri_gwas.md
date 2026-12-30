# Summarise an association scan

Reports the SNPs with the smallest p-values alongside the genomic
inflation factor `lambda_gc` (the ratio of the median test statistic to
its null expectation, which is near 1 for a calibrated scan dominated by
null SNPs).

## Usage

``` r
# S3 method for class 'indri_gwas'
summary(object, n = 10L, ...)
```

## Arguments

- object:

  An `indri_gwas` object.

- n:

  Number of top SNPs (or SNP-trait pairs) to list.

- ...:

  Unused.

## Value

An object of class `summary.indri_gwas` containing `top` (a data frame),
`lambda_gc` (scalar, or one per trait for single-trait scans),
`n_tested`, and the scan metadata.
