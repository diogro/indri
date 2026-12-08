# Window variance-component scan (experimental)

Tests, window by window along the genome, whether the local relationship
of the individuals (their sharing of haplotypes in the window) explains
variance in the traits beyond the genome-wide polygenic background. This
is the test of combined linkage-disequilibrium and linkage analysis
(cLDLA), run in the linear mixed models of
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md):
a random-effects counterpart of
[`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
for populations without known founders.

## Usage

``` r
indri_gwas_local(
  Y,
  haplotypes = NULL,
  windows = NULL,
  window_info = NULL,
  founders = NULL,
  weights = NULL,
  fit = NULL,
  G = NULL,
  E = NULL,
  A,
  X = NULL,
  snp_info = NULL,
  window = 40L,
  step = 1L,
  kernel = c("identical", "match"),
  mode = c("multi_trait", "single_trait"),
  test = c("lrt", "score"),
  background = c("fixed", "refit"),
  single_trait_variance = c("reml", "fit"),
  delta = NULL,
  random = NULL,
  random_cov = NULL,
  cores = 1L
)
```

## Arguments

- Y:

  Numeric matrix, individuals by traits, with no missing values.

- haplotypes:

  Phased haplotypes: an array, individuals by 2 by markers, of allele
  codes (0/1, or any codes compared for equality). Windows of `window`
  consecutive markers, moved by `step`, are built within each chromosome
  of `snp_info$chrom`.

- windows:

  Instead of `haplotypes`, a list of window loadings: matrices with one
  row per individual such that `L %*% t(L)` is the local relationship of
  the window (for example a factor of an IBD matrix from another
  program). `window_info`, a data frame with one row per window, is
  carried into the results.

- window_info:

  See `windows`.

- founders:

  Instead of `haplotypes` or `windows`, expected founder dosages of a
  multi-parent cross: an array, individuals by founders by positions, as
  for
  [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md).
  A window's local relationship is the weighted expected sharing of
  founder haplotypes, `sum_m w_m D_m D_m'` over its positions (`D_m` the
  dosages at position `m`); `window = 1` tests each position alone. The
  dosages are rotated once per chromosome and the windows built from the
  rotated columns, which is much faster than passing the same loadings
  as `windows`.

- weights:

  With `founders`, the relative weights of the positions of a window
  (length `window`); by default they rise linearly to the middle
  (1-2-3-2-1 for five positions).

- fit, G, E, A, X:

  As for
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).
  `A` is required.

- snp_info:

  Data frame with one row per marker of `haplotypes` (`snp`, `chrom`,
  `pos`); windows are reported at their middle marker.

- window, step:

  Window width and step, in markers (in positions with `founders`).

- kernel:

  How haplotypes are compared within a window: `"identical"` (two
  haplotypes share an effect when identical at every marker of the
  window, so the window term is a random effect of the distinct
  haplotypes) or `"match"` (the share is the proportion of matching
  alleles, weighted towards the middle of the window).

- mode:

  `"multi_trait"` (one test per window, all traits) or `"single_trait"`
  (one test per window and trait).

- test:

  `"lrt"`, a restricted likelihood-ratio test of `tau = 0`, or
  `"score"`, a variance-component score test (no fit per window).

- background:

  `"fixed"` holds the null `delta` for every window; `"refit"` fits
  `delta` again with the window term (with `"lrt"` only). For one trait,
  `"refit"` refits every variance component, as cLDLA does.

- single_trait_variance, delta:

  As for
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).

- random, random_cov:

  Extra random effects (a litter, nurse or cage), as in
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md):
  named lists of factors and of their trait covariances (or
  `fit$random`). Only with `background = "fixed"`. The window term is
  then tested against
  `V = G (x) A + sum_r C_r (x) Z_r Z_r' + delta E (x) I`.

- cores:

  Number of forked processes over windows (not on Windows).

## Value

An object of class `c("indri_gwas_local", "indri_gwas")`: `pvalues`
(windows, or windows by traits), `stat` (the likelihood-ratio or score
statistic), `tau` (the window variance relative to the polygenic one,
per unit of the window's mean local relationship; `NA` for the score
test; it grows without bound when a trait has little polygenic
variance), `share` (windows by traits: the window's share of each
trait's variance at the estimate, the readable version of `tau`),
`delta` (the null `delta`, or per window with `"refit"`), `rank` and
`n_haplotypes` per window, `snp_info` (one row per window: middle
marker, `start`, `end`), and the scan's settings.

## Details

The model for window `w` is
`vec(Y) ~ N(vec(X B), sigma^2 (G (x) A + tau G (x) K_w + delta E (x) I))`,
with `K_w` the local relationship of the window scaled to a mean
diagonal of one. The window term has the trait covariance shape of the
polygenic term, so every test has one parameter. `G` and `E` set the
shapes and are held fixed; `delta` is fitted once by REML under the
null, or again in every window with `background = "refit"`.

The likelihood-ratio p-value uses the 50:50 mixture of a point mass at
zero and a chi-square with one degree of freedom, the large-sample null
of a variance on its boundary. The score statistic is referred to its
weighted chi-square null by the moment matching of Liu, Tang and Zhang
(2009). Both are approximations whose calibration in a given design
should be checked, by permutation or simulation, before trusting small
p-values.

**Relationship matrices.** The window test asks whether the window
explains variance that `A` does not. With a leave-one-chromosome-out `A`
(as from
[`indri_gemma_kinship()`](https://diogro.github.io/indri/reference/indri_gemma_kinship.md)),
the scanned chromosome's own polygenic variance is not in `A`, so a
window test picks it up wherever the window tags it, as a SNP or founder
scan does, and somewhat more readily: in traits drawn from a fitted
polygenic model with no QTL in a mouse intercross, LOCO scans had about
a quarter of the windows at p \< 0.001, and the scans with the
genome-wide `A` that generated the traits were calibrated. Read windows
that pass a threshold under LOCO as regions with genetic variance, not
necessarily single QTL.

Each window costs an SVD of its loadings, their rotation by the
eigenvectors of `A` (`O(N^2 r)` for rank `r`), and, with the fixed
background, one eigendecomposition of an r-by-r matrix per trait.

## References

Liu H, Tang Y, Zhang HH (2009). A new chi-square approximation to the
distribution of non-negative definite quadratic forms in non-central
normal variables. *Computational Statistics & Data Analysis* 53,
853-856.

## See also

[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md),
[`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
