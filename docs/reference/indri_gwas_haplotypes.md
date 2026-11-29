# Association scan with founder haplotypes

Tests each position for an association between the traits in `Y` and the
founder haplotypes of the individuals (multi-parent crosses: advanced
intercrosses, the Diversity Outbred, MAGIC, heterogeneous stocks), in
the same linear mixed models as
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).
At each position the dosages of the founders (expected copies of each
founder's haplotype, for example from
[`qtl2::genoprob_to_alleleprob()`](https://rdrr.io/pkg/qtl2/man/genoprob_to_alleleprob.html)
times 2) enter together, so the test has `F - 1` degrees of freedom per
trait for `F` founders.

## Usage

``` r
indri_gwas_haplotypes(
  Y,
  haplotypes,
  fit = NULL,
  G = NULL,
  E = NULL,
  A = NULL,
  X = NULL,
  snp_info = NULL,
  mode = c("multi_trait", "single_trait"),
  model = c("lmm", "lm"),
  single_trait_variance = c("reml", "fit"),
  delta = NULL,
  baseline = NULL,
  chunk_size = 500L,
  random = NULL,
  random_cov = NULL
)
```

## Arguments

- Y:

  Numeric matrix, individuals by traits, with no missing values.

- haplotypes:

  Numeric array, individuals by founders by positions, of founder
  dosages (each individual's dosages sum to 2 at every position). The
  founder and position names are carried into the results.

- fit, G, E, A, X, mode, model, single_trait_variance, delta, random,
  random_cov:

  As for
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md);
  with `random`, see its Extra random effects section (a litter or nurse
  term, for instance).

- snp_info:

  Optional data frame with one row per position (for example `snp`,
  `chrom`, `pos`), carried into the results.

- baseline:

  Founder whose dosage is left out of the model (dosages sum to 2, so
  one is redundant with the intercept); by default the founder with the
  largest mean dosage. Effects are reported for every founder, centred
  on their mean, so the choice does not change them or the test.

- chunk_size:

  Number of positions rotated at a time.

## Value

An object of class `indri_gwas`, so that
[`plot()`](https://rdrr.io/r/graphics/plot.default.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) work on
it: `pvalues` (a vector over positions, or positions by traits),
`effects` (positions by founders by traits: founder effects on each
trait, in the units of `Y` per copy of the founder's haplotype, centred
on the mean founder), `a` (positions by traits: the spread of the
founder effects, largest minus smallest), `df` (degrees of freedom of
each test), `delta`, `snp_info`, `mode`, `model`, `founders`,
`baseline`, `traits`, `n_individuals`, `haplotypes = TRUE` and `call`,
and with `random`, `random_terms`.

## Details

The model is that of
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
with the single dosage replaced by the `F - 1` founder dosages: for the
multi-trait LMM,
`vec(Y - X B - H Beta) ~ N(0, sigma^2 (G (x) A + delta E (x) I))`, and a
likelihood-ratio test of `Beta = 0` with `P (F - 1)` degrees of freedom.
The variance ratio `delta` is fitted once under the null by REML and
held fixed, as in
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).
A position where the founder dosages are collinear in some rotated
column (a founder absent, or two founders never told apart) gets `NA`.

## See also

[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
for SNP scans,
[`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md).
