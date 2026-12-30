# Plot an association scan

Creates a Manhattan plot (`-log10(p)` along the genome) or a QQ plot
(observed versus expected `-log10(p)` under the null) using `ggplot2`,
returning a `ggplot` object that can be printed, saved, or modified.

## Usage

``` r
# S3 method for class 'indri_gwas'
plot(
  x,
  type = c("manhattan", "qq"),
  which = c("joint", "dominance", "gxe", "empirical"),
  trait = NULL,
  threshold = NULL,
  highlight = NULL,
  ...
)
```

## Arguments

- x:

  An `indri_gwas` object.

- type:

  `"manhattan"` or `"qq"`.

- which:

  Which p-values to plot: `"joint"` (`pvalues`, the default),
  `"dominance"` (`pvalues_dominance`), `"gxe"` (`pvalues_gxe`), or
  `"empirical"` (`pvalues_empirical`).

- trait:

  For single-trait scans, the trait to display; `NULL` (the default)
  plots each SNP's smallest p-value across traits (adjusted when
  available in `pvalues_adjust`). QQ plots of single-trait scans pool
  all SNP-trait pairs when `trait` is `NULL`.

- threshold:

  Significance line on the Manhattan plot (as a p-value), defaulting to
  Bonferroni over plotted SNPs (`0.05 / M`). Set to `NA` to omit.

- highlight:

  Names of SNPs to highlight and label.

- ...:

  Unused.

## Value

A `ggplot` object.

## Details

When `snp_info` contains both `chrom` and `pos`, the Manhattan plot
arranges chromosomes end to end; otherwise SNPs are plotted in column
order. SNPs with `NA` p-values (such as monomorphic SNPs or SNPs lacking
estimable dominance effects) are omitted.

## See also

[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
