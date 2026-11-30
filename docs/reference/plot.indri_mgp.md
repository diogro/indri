# Plot a multivariate genotype-phenotype map

Plot a multivariate genotype-phenotype map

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
  `"phenotypic"` (the trait coefficients `b` of each dimension in
  `dims`) or `"genetic"` (the SNP coefficients along the genome,
  additive in blue and dominance in red, with chromosome boundaries when
  `snp_info` has a `chrom` column).

- dims:

  Dimensions to show, for `"phenotypic"` and `"genetic"`.

- ...:

  Passed to the base graphics call.

## Value

`x`, invisibly.
