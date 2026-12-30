# Genetic covariance matrices from locus effects

Computes the additive (`G`) and dominance (`D`) genetic covariance
matrices implied by per-locus additive and dominance effects, allele
frequencies, and linkage disequilibrium (Melo, Marroig and Wolf 2019,
Eqs. 7-14). Summing each locus's pleiotropic contribution quantifies how
loci mapped by
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
or external tools construct the trait covariance matrices.

## Usage

``` r
indri_locus_G(
  a,
  d = NULL,
  genotypes = NULL,
  p = NULL,
  lambda = NULL,
  ld = TRUE,
  traits_in = c("columns", "rows"),
  haplotypes = NULL,
  loci = NULL
)
```

## Arguments

- a:

  Additive effects: a loci-by-traits matrix (or data frame, with an
  optional non-numeric locus-name column; a vector for a single trait),
  or an `indri_gwas` object (using `a`, plus `d` when
  `dominance = TRUE`). For multi-allelic loci, a
  loci-by-founders-by-traits array or an
  [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
  object (using `effects`). Loci with missing estimates are dropped.

- d:

  Optional dominance effects using the same layout as `a`.

- genotypes:

  Numeric matrix (individuals by loci) of 0/1/2 dosages of the effect
  allele, used to estimate allele frequencies and composite LD. May
  include additional loci beyond those in `a`.

- p:

  Optional allele frequencies (one per locus) supplied instead of
  `genotypes`, or founder frequencies (loci by founders) for
  multi-allelic loci supplied instead of `haplotypes` (omitting LD).

- lambda:

  Optional loci-by-loci linkage disequilibrium matrix (diagonal
  ignored), replacing the estimate from `genotypes`.

- ld:

  Logical; if `FALSE`, omits pairwise linkage-disequilibrium terms.

- traits_in:

  Orientation of `a` and `d`: `"columns"` (default, loci by traits) or
  `"rows"` (traits by loci).

- haplotypes:

  For multi-allelic loci, founder dosage array (individuals by founders
  by loci, matching
  [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md))
  used to estimate founder frequencies and LD. May include additional
  loci beyond the effect array.

- loci:

  Optional character vector restricting the calculation to a subset of
  locus names (for example, peak QTL markers).

## Value

A list containing `G` and `D` (traits by traits), `genic` and `ld` (the
additive decomposition of `G`), `contributions` (traits by traits by
loci, holding each locus's genic term `C_j`), `p`, `loci`, and either
`alpha` (average effects, loci by traits) for biallelic loci or
`effects` (loci by founders by traits) for multi-allelic loci.

## Details

For locus `j` with frequency `p_j` for the allele counted by the 0/1/2
dosage (`q_j = 1 - p_j`), additive effect vector `a_j`, and dominance
effect vector `d_j`, the average effect of allele substitution is
`alpha_j = a_j + (q_j - p_j) d_j` (Eq. 7), giving

- `G = sum_j 2 p_j q_j alpha_j alpha_j' + sum_{j != x} 2 lambda_jx alpha_j alpha_x'`
  (Eqs. 9-10),

- `D = sum_j (2 p_j q_j)^2 d_j d_j' + sum_{j != x} 4 lambda_jx^2 d_j d_x'`
  (Eqs. 11-12),

where `lambda_jx` denotes the linkage disequilibrium between loci `j`
and `x`. From an unphased dosage matrix, this is computed as the
composite estimate `lambda_jx = Cov(g_j, g_x) / 2`.

The first sum represents the genic component of `G` (returned as
`genic`, with individual locus terms `C_j = 2 p_j q_j alpha_j alpha_j'`
stored in `contributions`), and the second sum represents the
linkage-disequilibrium component (`ld`).

## Multi-allelic loci (founder haplotypes)

For loci with more than two alleles, such as founder haplotypes in a
multi-parent cross, supply effects as a loci-by-founders-by-traits array
(`beta_jf`, the effect of one copy of founder `f`'s haplotype at locus
`j`) or directly as an
[`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
scan, together with founder dosages (`haplotypes`, individuals by
founders by loci) or founder frequencies (`p`, loci by founders).
Writing `h_j` for the dosage vector at locus `j`,

- `G = sum_j beta_j' Cov(h_j) beta_j + sum_{j != x} beta_j' Cov(h_j, h_x) beta_x`.

The genic term uses the Hardy-Weinberg dosage covariance
`Cov(h_j) = 2 (diag(p_j) - p_j p_j')`, so locus `j` contributes
`C_j = 2 sum_f p_jf (beta_jf - beta_j.)(beta_jf - beta_j.)'`, where
`beta_j. = sum_f p_jf beta_jf` is the frequency-weighted mean effect
(reducing to `2 p q alpha alpha'` in the biallelic case). The LD term
uses the sample cross-covariances `Cov(h_j, h_x)` estimated from
`haplotypes`. Because adding a constant across all founders leaves
`beta_jf - beta_j.` unchanged, any effect centring yields identical
results. Each locus contributes at most `F - 1` dimensions of variance.
Dominance is not implemented for multi-allelic loci.

## Conventions for effects from other software

Input effects from external mapping software must follow the conventions
below to avoid silent bias in `G` and `D`:

- **Effect allele.** `a` must represent the effect of one copy of the
  allele counted by the 0/1/2 dosages (half the difference between
  homozygotes), and `p` must be that allele's frequency. Because
  external tools name the effect allele differently (`A1` in PLINK 2
  `--glm`, `ALLELE1` in regenie, `allele1` in GEMMA), verify alignment
  per locus and negate `a` where the counted allele is reversed.

- **Dominance coding.** `d` must represent the heterozygote deviation
  from the homozygote midpoint, as estimated by regressing on additive
  dosage plus a heterozygote indicator (1 for genotype 1, 0 otherwise;
  used in
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
  and in the `A`/`D` coding of
  [lgsm_genotypes](https://diogro.github.io/indri/reference/lgsm_genotypes.md)).
  Orthogonal or frequency-centred codings (such as Cockerham's) define
  different parameters and require conversion beforehand. Leave
  `d = NULL` when dominance effects are unavailable.

- **Units.** Effects in the original trait units yield `G` and `D` in
  those units squared; standardised effects yield standardised matrices.

- **Shape.** Effects are arranged as loci by traits by default; pass
  `traits_in = "rows"` if traits occupy rows. A data frame may include a
  single non-numeric column of locus names.

When both sides carry names, loci are matched by name to the columns of
`genotypes` and to `d`, `p`, and `lambda`. Positional matching warns
when names are absent on one or both sides.

## References

Melo, D., Marroig, G. and Wolf, J. B. (2019). Genomic perspective on
multivariate variation, pleiotropy, and evolution. Journal of Heredity
110, 479-493.
[doi:10.1093/jhered/esz011](https://doi.org/10.1093/jhered/esz011)

## See also

[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)

## Examples

``` r
# one locus with effects on three traits
indri_locus_G(matrix(c(0.5, -0.2, 0.1), 1), d = matrix(c(0.3, 0, 0), 1),
              p = 0.4)$G
#>           [,1]     [,2]     [,3]
#> [1,]  0.150528 -0.05376  0.02688
#> [2,] -0.053760  0.01920 -0.00960
#> [3,]  0.026880 -0.00960  0.00480
# a locus with three founder alleles and two traits: founder 1 raises
# trait 1, founder 3 lowers trait 2
b <- array(c(1, 0, 0, 0, 0, -1), c(1, 3, 2))
indri_locus_G(b, p = matrix(c(0.2, 0.5, 0.3), 1))$G
#>      [,1] [,2]
#> [1,] 0.32 0.12
#> [2,] 0.12 0.42
```
