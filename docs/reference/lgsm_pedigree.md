# LG/SM F3 intercross: pedigree

Pedigree linking the F3 mice of
[lgsm_f3](https://diogro.github.io/indri/reference/lgsm_f3.md) to their
F2 parents. Because the parental strains are fully inbred and F1
individuals are uniformly heterozygous, the F2 generation is treated as
unrelated founders with no recorded parents.

## Usage

``` r
lgsm_pedigree
```

## Format

A data frame with columns `ID`, `Sire`, `Dam` (`NA` for the 391 F2
founders), `generation` (`"F2"` or `"F3"`), and `sire_inferred`
(flagging the four sires inferred from markers; see
[lgsm_f3](https://diogro.github.io/indri/reference/lgsm_f3.md)).

## Source

Built by `data-raw/lgsm.R` from
[lgsm_f3](https://diogro.github.io/indri/reference/lgsm_f3.md).

## See also

[lgsm_A](https://diogro.github.io/indri/reference/lgsm_A.md)
