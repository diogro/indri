# Scan pairs of SNPs for epistasis

Tests the interactions between pairs of SNPs for many traits, given the
additive and dominance effects of both SNPs, with the mixed model of
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).
The scan covers all pairs, chosen SNPs against the genome, or a list of
pairs. Experimental.

## Usage

``` r
indri_epistasis(
  Y,
  genotypes,
  fit = NULL,
  G = NULL,
  E = NULL,
  A,
  X = NULL,
  snps = NULL,
  pairs = NULL,
  interactions = c("aa", "ad", "da", "dd"),
  dominance = TRUE,
  mode = c("multi_trait", "single_trait"),
  delta = NULL,
  p_threshold = NULL,
  min_count = 5,
  snp_info = NULL,
  min_distance = NULL,
  method = c("auto", "exact", "screen"),
  cores = 1L,
  chunk_size = 1000L,
  random = NULL,
  random_cov = NULL
)
```

## Arguments

- Y, fit, G, E, A, X, delta, cores:

  As in
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).
  `Y` must be complete.

- genotypes:

  Individuals by SNPs matrix of genotypes 0, 1 and 2, which may have
  missing values. Other dosages are accepted with `interactions = "aa"`
  and `dominance = FALSE`.

- snps:

  Names or column numbers of SNPs to test against all others, for
  example the hits of an
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
  scan. The default tests all pairs.

- pairs:

  Matrix or data frame with two columns, the names or column numbers of
  the SNPs of each pair. Use it instead of `snps`.

- interactions:

  Interactions to test: any of `"aa"` (additive by additive), `"ad"`
  (additive effect of the first SNP by dominance of the second), `"da"`
  and `"dd"`.

- dominance:

  Include the dominance effects of both SNPs in the model? Without them,
  the dominance of a QTL appears as epistasis between the linked SNPs
  around it. Needed for the interactions that involve dominance.

- mode:

  `"multi_trait"` tests each interaction on all traits together;
  `"single_trait"` tests each trait on its own.

- p_threshold:

  Pairs are returned when any of their p-values is at or below this
  value. The default is `10 / (number of pairs)`, which returns about
  ten pairs per test in a scan without epistasis, and 1 (all pairs) when
  `pairs` is given.

- min_count:

  Smallest number of individuals in any cell of the two-locus genotype
  table that an interaction needs. See Details.

- snp_info:

  Data frame with one row per column of `genotypes`, and columns `chrom`
  and, for a finite `min_distance`, `pos`.

- min_distance:

  Pairs of SNPs on the same chromosome closer than this distance (in the
  units of `snp_info$pos`) are left out of the scan. The default, `Inf`,
  leaves out all pairs on the same chromosome when `snp_info` is given.
  Without `snp_info`, and for `pairs` unless you set it, no pair is left
  out. See Details.

- method:

  `"exact"` fits every pair. `"screen"` finds candidate pairs with an
  approximate test and fits those exactly; it is available for all pairs
  of SNPs. `"auto"` screens when there are more than 200,000 pairs.

- chunk_size:

  Number of partner SNPs handled at a time.

- random, random_cov:

  Extra random effects, such as litter or nurse, as in
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md):
  a named list of factors, and the trait covariance of each, by default
  those of `fit` (from `fit_G(random = )`).

## Value

An object of class `indri_epistasis`, a list with

- `pairs`:

  data frame of the reported pairs, by increasing joint p-value: `snp1`,
  `snp2`, `trait` (single-trait mode), `r2`, `min_cell` (individuals in
  the smallest of the nine cells), `n_terms`, `p_joint`, and one p-value
  per interaction.

- `effects`:

  their coefficients in the units of `Y`: an array of pairs by traits by
  terms, or a matrix of pairs by terms in single-trait mode.

- `n_pairs`, `n_untested`:

  pairs tested, and pairs where no interaction could be tested.

- `lambda`:

  the genomic inflation factor of each test over all tested pairs
  (approximate statistics if screened).

and `delta`, `p_threshold`, `method`, `mode`, `traits` and `call`.

## Details

**Tests.** The joint p-value tests all interactions of the pair (`4 P`
degrees of freedom for `P` traits, or 4 in single-trait mode). The
p-values `p_aa` to `p_dd` test one interaction given the others. A pair
is reported for any of the five, so correct for that as well as for the
number of pairs.

**Coding.** Within each SNP the additive term is the centred dosage, and
the dominance term is the heterozygote indicator after removing its
regression on the dosage. Interactions are products of these terms. In
linkage equilibrium they are uncorrelated, so that an interaction of one
type does not appear as another. The additive coefficients are therefore
average effects in the sample, and not half the difference between
homozygotes.

**Rare genotypes.** An interaction carried by a few individuals has no
reliable p-value. `"aa"` needs `min_count` individuals in each cell of
the table of carriers by carriers (a carrier has any allele of the rarer
homozygote), `"ad"` and `"da"` in the table of carriers by genotypes,
and `"dd"` in all nine cells. Interactions that fail are left out of the
pair's model, and `n_terms` counts the ones that remain. With rare
alleles most pairs are tested for `"aa"` only.

**Linked SNPs.** A QTL with dominance makes the SNPs on its two sides
look epistatic when it acts alone, because the terms of the two SNPs
capture its heterozygotes only in part and the `"aa"` product picks up
some of the rest. In simulations on the LG/SM F3, up to 85% of the
`"aa"` tests of SNPs around a dominant QTL had p \< 0.05, and 5% around
an additive one (see
[`vignette("indri-epistasis")`](https://diogro.github.io/indri/articles/indri-epistasis.md)).
In an outbred population additive QTL can do the same (Wood et al.
2014). Give `snp_info` so that pairs on the same chromosome are left
out. Where linkage disequilibrium is short, a finite `min_distance` may
be enough. The column `r2`, the squared correlation of the dosages, does
not tell which pairs are safe.

To test linked SNPs, put the dosage and the heterozygote indicator of
the known QTL of that chromosome in `X`. This removes the false signal
when the QTL itself is genotyped, and most of it with the nearest
marker. A SNP that is in `X` cannot be tested itself.

## References

Alvarez-Castro, J. M., and Carlborg, O. (2007). A unified model for
functional and statistical epistasis and its application in quantitative
trait loci analysis. Genetics 176, 1151-1167.
[doi:10.1534/genetics.106.067348](https://doi.org/10.1534/genetics.106.067348)

Wood, A. R., et al. (2014). Another explanation for apparent epistasis.
Nature 514, E3-E5.
[doi:10.1038/nature13691](https://doi.org/10.1038/nature13691)

## See also

[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md),
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)

## Examples

``` r
set.seed(1)
N <- 200
A <- diag(N)
geno <- matrix(rbinom(N * 12, 2, 0.5), N,
               dimnames = list(NULL, paste0("snp", 1:12)))
Y <- matrix(rnorm(N * 3), N, dimnames = list(NULL, c("t1", "t2", "t3")))
Y <- Y + outer((geno[, 2] - 1) * (geno[, 7] - 1), c(1, 0.5, 0))
scan <- indri_epistasis(Y, geno, G = diag(0.1, 3), E = diag(3), A = A)
scan
#> indri scan for epistasis: multi-trait (exact) 
#>   66 pairs tested, 3 traits, 200 individuals
#>   linked SNPs are included: a QTL between them can look epistatic
#>   genomic inflation: joint 0.913, aa 1.370, ad 0.892, da 1.036, dd 0.947 
#>   36 with a p-value <= 0.152; Bonferroni for one test: 0.000758
#> 
#>   snp1  snp2       r2 min_cell n_terms  p_joint     p_aa   p_ad   p_da    p_dd
#>   snp2  snp7 0.003899        8       4 2.31e-10 3.44e-14 0.7030 0.7274 0.52552
#>   snp2  snp9 0.004931       11       4 1.49e-02 2.15e-02 0.1388 0.2796 0.07965
#>  snp10 snp12 0.008739       10       4 1.79e-02 1.80e-01 0.1604 0.4590 0.00597
#>   snp1 snp10 0.002472       11       4 5.36e-02 4.76e-01 0.2426 0.6768 0.00587
#>   snp3  snp4 0.000840        8       4 5.76e-02 2.13e-02 0.4679 0.3389 0.09808
#>  snp11 snp12 0.000771       11       4 7.40e-02 9.95e-01 0.0383 0.0383 0.38576
#>   snp8 snp10 0.002910       12       4 8.64e-02 3.10e-01 0.8589 0.2306 0.01485
#>   snp4  snp7 0.007449       10       4 9.38e-02 2.25e-01 0.1368 0.2732 0.09038
#>   snp9 snp11 0.002295       11       4 1.02e-01 2.10e-01 0.1108 0.0969 0.60334
#>   snp3 snp12 0.003646       10       4 1.10e-01 2.44e-02 0.7307 0.1314 0.45893
#>   ... 26 more
```
