# Plot a multivariate genotype-phenotype map

Plots dimensions from an
[`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
object using `ggplot2` and returns a `ggplot` object that can be
printed, saved, or modified.

## Usage

``` r
# S3 method for class 'indri_mgp'
plot(
  x,
  type = c("scree", "phenotypic", "genetic"),
  dims = seq_len(min(3L, nrow(x$dims))),
  ...
)
```

## Arguments

- x:

  An `indri_mgp` object returned by
  [`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md).

- type:

  `"scree"` (fraction of association per dimension), `"phenotypic"`
  (trait coefficients `b` faceted by dimension), or `"genetic"` (SNP
  coefficients along the genome, including dominance when present,
  faceted by dimension).

- dims:

  Integer vector of dimensions to plot for `"phenotypic"` and
  `"genetic"`.

- ...:

  Unused.

## Value

A `ggplot` object.

## Details

When `snp_info` contains `chrom`, the genetic plot orders chromosomes
end to end using `pos`, `cM`, `bp`, or within-chromosome order
(whichever is available first); otherwise SNPs are plotted in column
order.
