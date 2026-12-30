# Window variance-component scan (experimental)

Tests sequentially across genomic windows whether local haplotype
sharing explains trait variance beyond the genome-wide polygenic
background. This implements combined linkage-disequilibrium and linkage
analysis (cLDLA) within the linear mixed-model framework of
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md),
providing a random-effects counterpart to
[`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
when founder identities are unknown.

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

  Numeric matrix with individuals in rows and traits in columns,
  containing no missing values.

- haplotypes:

  Phased haplotype array (individuals by 2 by markers) of allele codes
  (0/1 or any values compared for equality). Sliding windows of `window`
  consecutive markers advancing by `step` are constructed within each
  chromosome defined by `snp_info$chrom`.

- windows:

  Alternative to `haplotypes`: a list of window loading matrices with
  one row per individual such that `L %*% t(L)` equals the local
  relationship matrix (for example, factors of externally computed IBD
  matrices). `window_info` is a data frame with one row per window
  carried into the results.

- window_info:

  See `windows`.

- founders:

  Alternative to `haplotypes` and `windows`: expected founder dosages
  from a multi-parent cross (individuals by founders by positions), as
  in
  [`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md).
  Local sharing in a window is computed as the weighted cross-product
  `sum_m w_m D_m D_m'` across positions (`window = 1` tests each
  position individually). Dosages are rotated once per chromosome before
  forming windows, which is substantially faster than supplying
  precomputed loadings via `windows`.

- weights:

  Relative weights across positions within each founder window (length
  `window`); defaults to symmetric linear weights peaking at the centre
  (for example 1-2-3-2-1 for five positions).

- fit, G, E, A, X:

  As for
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).
  `A` is required.

- snp_info:

  Data frame with one row per marker of `haplotypes` (`snp`, `chrom`,
  `pos`); windows are indexed by their middle marker.

- window, step:

  Window width and step size, measured in markers (or positions when
  using `founders`).

- kernel:

  Haplotype similarity kernel within a window: `"identical"` treats
  distinct haplotypes as independent levels of a random effect, whereas
  `"match"` computes the proportion of matching alleles weighted toward
  the window centre.

- mode:

  `"multi_trait"` (one joint test per window) or `"single_trait"`
  (separate tests per window and trait).

- test:

  `"lrt"` for a restricted likelihood-ratio test of `tau = 0`, or
  `"score"` for a variance-component score test that avoids per-window
  optimisation.

- background:

  `"fixed"` holds the null `delta` constant across windows, whereas
  `"refit"` re-estimates `delta` jointly with the window component
  (supported with `"lrt"` only; for a single trait this refits all
  variance components, matching cLDLA).

- single_trait_variance, delta:

  As for
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).

- random, random_cov:

  Optional extra random effects (such as litter, nurse, or cage), as in
  [`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md),
  supported with `background = "fixed"` only. The window term is tested
  against `V = G (x) A + sum_r C_r (x) Z_r Z_r' + delta E (x) I`.

- cores:

  Number of forked processes across windows (single-threaded on
  Windows).

## Value

An object of class `c("indri_gwas_local", "indri_gwas")` containing
`pvalues` (windows, or windows by traits), `stat` (LRT or score
statistic), `tau` (window variance relative to polygenic variance per
unit mean local relationship; `NA` for the score test, and potentially
large when a trait has near-zero polygenic variance), `share` (windows
by traits, giving each window's estimated share of total trait
variance), `delta` (null scalar, or per window under `"refit"`), `rank`
and `n_haplotypes` per window, `snp_info` (one row per window with
middle marker, `start`, and `end`), and scan metadata.

## Details

For window `w`, the model is
`vec(Y) ~ N(vec(X B), sigma^2 (G (x) A + tau G (x) K_w + delta E (x) I))`,
where `K_w` is the window's local relationship matrix scaled to unit
mean diagonal. Constraining the window term to share the trait
covariance shape of `G` yields a single variance-ratio parameter `tau`
per window. `G` and `E` are held fixed; `delta` is estimated once under
the null or re-fitted per window when `background = "refit"`.

Likelihood-ratio p-values are computed from the asymptotic 50:50 mixture
of a point mass at zero and a chi-square(1) distribution, corresponding
to a variance component tested on its lower boundary. Score-test
p-values use the weighted chi-square moment-matching approximation of
Liu, Tang and Zhang (2009). Both approximations should be checked via
permutation or simulation for a given study design before interpreting
extreme p-values.

**Relationship matrices.** Window tests detect variance not captured by
`A`. Under a leave-one-chromosome-out (LOCO) relationship matrix (such
as from
[`indri_gemma_kinship()`](https://diogro.github.io/indri/reference/indri_gemma_kinship.md)),
the scanned chromosome's polygenic variance is absent from `A` and
therefore registers as window signal. In null traits simulated from a
fitted polygenic model in a mouse intercross, LOCO scans produced
`p < 0.001` at roughly one quarter of windows, whereas scans using the
full genome-wide `A` remained calibrated. Significant windows under LOCO
should therefore be interpreted as regions carrying genetic variance
rather than necessarily isolated QTLs.

Computational cost per window consists of an SVD of its loadings,
rotation by the eigenvectors of `A` (`O(N^2 r)` for rank `r`), and under
the fixed background one `r`-by-`r` eigendecomposition per trait.

## References

Liu H, Tang Y, Zhang HH (2009). A new chi-square approximation to the
distribution of non-negative definite quadratic forms in non-central
normal variables. *Computational Statistics & Data Analysis* 53,
853-856.

## See also

[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md),
[`indri_gwas_haplotypes()`](https://diogro.github.io/indri/reference/indri_gwas_haplotypes.md)
