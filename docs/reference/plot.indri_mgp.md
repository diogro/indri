# Plot a multivariate genotype-phenotype map

Draws the dimensions of an
[`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
fit with ggplot2 and returns a `ggplot` object to print, save or extend.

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

  An `indri_mgp` from
  [`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md).

- type:

  `"scree"` (the fraction of the association per dimension),
  `"phenotypic"` (the trait coefficients `b`, one panel per dimension in
  `dims`) or `"genetic"` (the SNP coefficients along the genome,
  additive and, with dominance, dominance, one panel per dimension).

- dims:

  Dimensions to show, for `"phenotypic"` and `"genetic"`.

- ...:

  Unused.

## Value

A `ggplot` object.

## Details

The genetic plot places SNPs by `chrom` and a position from `snp_info`
(`pos`, else `cM`, else `bp`, else the order within the chromosome),
chromosomes end to end; without `chrom`, in column order.
