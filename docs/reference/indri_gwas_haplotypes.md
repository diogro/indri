# Association scan with founder haplotypes

Tests each genomic position for association between the traits in `Y`
and founder haplotype dosages in multi-parent crosses (such as advanced
intercrosses, Diversity Outbred, MAGIC, or heterogeneous stocks) using
the same linear mixed models as
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).
At each position, all founder dosages (expected copies of each founder's
haplotype, such as `2 * qtl2::genoprob_to_alleleprob()`) enter jointly,
giving `F - 1` degrees of freedom per trait for `F` founders.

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
  random_cov = NULL,
  cores = 1L
)
```

## Arguments

- Y:

  Numeric matrix with individuals in rows and traits in columns,
  containing no missing values.

- haplotypes:

  Numeric array of founder dosages with dimensions individuals by
  founders by positions (dosages per individual sum to 2 at each
  position). Founder and position names are carried into the output.

- fit, G, E, A, X, mode, model, single_trait_variance, delta, random,
  random_cov:

  As for
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).
  When using `random`, see the Extra random effects section of
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).

- snp_info:

  Optional data frame with one row per position (for example `snp`,
  `chrom`, `pos`), carried into the output object.

- baseline:

  Founder whose dosage is omitted from the design matrix because dosages
  sum to 2 and are therefore collinear with the intercept; defaults to
  the founder with the highest mean dosage. Returned effects are centred
  on the unweighted founder mean and are therefore invariant to this
  choice.

- chunk_size:

  Number of positions rotated per batch.

- cores:

  Number of threads. Results are independent of `cores`.

## Value

An object of class `indri_gwas` compatible with
[`plot()`](https://rdrr.io/r/graphics/plot.default.html),
[`summary()`](https://rdrr.io/r/base/summary.html), and
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html),
containing `pvalues` (vector over positions, or matrix of positions by
traits), `effects` (positions by founders by traits, in the units of `Y`
per copy of each founder's haplotype, centred on the founder mean), `a`
(positions by traits, giving the range of founder effects), `df`
(degrees of freedom per test), `delta`, `snp_info`, `mode`, `model`,
`founders`, `baseline`, `traits`, `n_individuals`, `haplotypes = TRUE`,
`call`, and (when `random` is set) `random_terms`.

## Details

This function uses the same mixed-model formulation as
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md),
replacing the single SNP dosage with the `F - 1` founder dosages: in the
multi-trait LMM,
`vec(Y - X B - H Beta) ~ N(0, sigma^2 (G (x) A + delta E (x) I))`,
tested via a likelihood-ratio test of `Beta = 0` with `P (F - 1)`
degrees of freedom. The null variance ratio `delta` is estimated once by
REML and held fixed across positions. Positions with collinear rotated
founder columns (for example, an absent founder or indistinguishable
founder pairs) return `NA`.

## See also

[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
for SNP scans,
[`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md).
