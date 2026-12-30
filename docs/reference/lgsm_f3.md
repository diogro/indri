# LG/SM F3 intercross: phenotypes

Phenotypes for 1611 mice from the F3 generation of an intercross between
the inbred LG/J and SM/J strains, together with pedigree and rearing
covariates. Traits fall into four classes indexed by
[lgsm_traits](https://diogro.github.io/indri/reference/lgsm_traits.md):
growth (weekly weight gains), weight (raw weekly body weights), area
(mandible areas), and necropsy (organ and fat pad weights). Genotypes
are stored in
[lgsm_genotypes](https://diogro.github.io/indri/reference/lgsm_genotypes.md),
marker positions in
[lgsm_markers](https://diogro.github.io/indri/reference/lgsm_markers.md),
and the relationship matrix in
[lgsm_A](https://diogro.github.io/indri/reference/lgsm_A.md).

## Usage

``` r
lgsm_f3
```

## Format

A data frame with one row per mouse:

- ID:

  mouse identifier matching row names of
  [lgsm_genotypes](https://diogro.github.io/indri/reference/lgsm_genotypes.md)
  matrices and
  [lgsm_A](https://diogro.github.io/indri/reference/lgsm_A.md) (as
  character).

- FAMILY:

  full-sib family.

- Sire:

  father (an F2 mouse genotyped in
  [lgsm_genotypes](https://diogro.github.io/indri/reference/lgsm_genotypes.md));
  four missing entries were inferred from marker genotypes (see
  `sire_inferred`).

- Dam:

  mother (an F2 mouse).

- NURSE:

  dam that reared the mouse (see `xfostpair` for cross-fostering).

- SEX:

  `"F"` or `"M"`.

- LSB:

  litter size at birth.

- LSW:

  litter size at weaning.

- COHORT:

  rearing cohort.

- xfostpair:

  cross-fostering indicator from the source file.

- growth12:

  weight gain from week 1 to week 2, `WEEK2 - WEEK1` (growth).

- growth23:

  weight gain from week 2 to week 3, `WEEK3 - WEEK2` (growth).

- growth34:

  weight gain from week 3 to week 4, `WEEK4 - WEEK3` (growth).

- growth45:

  weight gain from week 4 to week 5, `WEEK5 - WEEK4` (growth).

- growth56:

  weight gain from week 5 to week 6, `WEEK6 - WEEK5` (growth).

- growth67:

  weight gain from week 6 to week 7, `WEEK7 - WEEK6` (growth).

- growth78:

  weight gain from week 7 to week 8, `WEEK8 - WEEK7` (growth).

- growth89:

  weight gain from week 8 to week 9, `WEEK9 - WEEK8` (growth).

- growth910:

  weight gain from week 9 to week 10, `WEEK10 - WEEK9` (growth).

- WEEK1:

  body weight at week 1 (weight).

- WEEK2:

  body weight at week 2 (weight).

- WEEK3:

  body weight at week 3 (weight).

- WEEK4:

  body weight at week 4 (weight).

- WEEK5:

  body weight at week 5 (weight).

- WEEK6:

  body weight at week 6 (weight).

- WEEK7:

  body weight at week 7 (weight).

- WEEK8:

  body weight at week 8 (weight).

- WEEK9:

  body weight at week 9 (weight).

- WEEK10:

  body weight at week 10 (weight).

- FATPAD:

  fat pad weight at necropsy (necropsy); contains a few missing values.

- HEART:

  heart weight at necropsy (necropsy); contains a few missing values.

- KIDNEY:

  kidney weight at necropsy (necropsy); contains a few missing values.

- SPLEEN:

  spleen weight at necropsy (necropsy); contains a few missing values.

- LIVER:

  liver weight at necropsy (necropsy); contains a few missing values.

- area1:

  mandible area 1 (area); `NA` for the 95 mice without mandible
  measurements.

- area2:

  mandible area 2 (area); `NA` for the 95 mice without mandible
  measurements.

- area3:

  mandible area 3 (area); `NA` for the 95 mice without mandible
  measurements.

- area4:

  mandible area 4 (area); `NA` for the 95 mice without mandible
  measurements.

- area5:

  mandible area 5 (area); `NA` for the 95 mice without mandible
  measurements.

- area6:

  mandible area 6 (area); `NA` for the 95 mice without mandible
  measurements.

- area7:

  mandible area 7 (area); `NA` for the 95 mice without mandible
  measurements.

- sire_inferred:

  `TRUE` for the four mice whose missing sire was inferred by Mendelian
  exclusion: 1133, 1139, and 1140 (family 199, dam 135) are assigned to
  sire 165, and 1109 (dam 207) to sire 229. Each assigned sire shows
  zero marker incompatibilities, whereas the next closest candidate
  fails at 12 or more markers (matching the separation observed for
  recorded sires).

Except for the derived weekly weight gains, all trait values are
untransformed and unadjusted for rearing covariates, matching the source
files.

## Source

Melo, D., Marroig, G. and Wolf, J. B. (2019). Genomic perspective on
multivariate variation, pleiotropy, and evolution. Journal of Heredity
110, 479-493.
[doi:10.1093/jhered/esz011](https://doi.org/10.1093/jhered/esz011) .
Built by `data-raw/lgsm.R` from that study's analysis files.

## Details

Because the parental (P) strains are fully inbred and the F1 generation
is uniformly heterozygous, the F2 parents of these F3 mice are treated
as unrelated founders in
[lgsm_pedigree](https://diogro.github.io/indri/reference/lgsm_pedigree.md).

## See also

[lgsm_traits](https://diogro.github.io/indri/reference/lgsm_traits.md),
[lgsm_genotypes](https://diogro.github.io/indri/reference/lgsm_genotypes.md),
[lgsm_markers](https://diogro.github.io/indri/reference/lgsm_markers.md)
