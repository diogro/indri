# LG/SM F3 intercross: relationship matrix

Additive relationship matrix for the 1611 F3 mice of
[lgsm_f3](https://diogro.github.io/indri/reference/lgsm_f3.md), derived
from
[lgsm_pedigree](https://diogro.github.io/indri/reference/lgsm_pedigree.md)
treating the F2 parents as unrelated, non-inbred founders: 1 on the
diagonal, 1/2 between full sibs, 1/4 between half sibs (sires mated to
more than one dam), and 0 otherwise. The four missing sires were
inferred from markers (`lgsm_f3$sire_inferred`).

## Usage

``` r
lgsm_A
```

## Format

A positive-definite 1611 x 1611 numeric matrix (minimum eigenvalue 1/2)
with character F3 IDs as row and column names in the order of
`lgsm_f3$ID`. Subset rows and columns to the individuals included in an
analysis; [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)
and
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
align matrices by name.

## Source

Built by `data-raw/lgsm.R` from
[lgsm_pedigree](https://diogro.github.io/indri/reference/lgsm_pedigree.md).

## Examples

``` r
table(lgsm_A[upper.tri(lgsm_A)])
#> 
#>       0    0.25     0.5 
#> 1289838     752    6265 
```
