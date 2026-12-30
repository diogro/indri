# Association scan with GEMMA

Calls GEMMA's linear mixed-model association tests (Zhou and Stephens
2012, 2014) from R and returns the output as an `indri_gwas` object
compatible with
[`plot()`](https://rdrr.io/r/graphics/plot.default.html),
[`summary()`](https://rdrr.io/r/base/summary.html), and
[`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md).
GEMMA estimates the genetic and residual covariances internally by REML
under the null model for each relationship matrix, so no prior
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) call is
needed.

## Usage

``` r
indri_gemma(
  Y,
  genotypes,
  A = NULL,
  X = NULL,
  snp_info = NULL,
  mode = c("multi_trait", "single_trait"),
  test = c("wald", "lrt", "score"),
  loco = FALSE,
  maf = 0.01,
  miss = 0.05,
  gemma = NULL,
  cores = 1L,
  keep_dir = NULL
)
```

## Arguments

- Y:

  Numeric matrix with individuals in rows and traits in columns,
  containing no missing values.

- genotypes:

  Numeric matrix of SNP dosages (0 to 2, individuals by SNPs) counting
  the effect allele. GEMMA imputes missing values with the SNP mean.

- A:

  Relationship matrix of the individuals ordered to match `Y`, or a
  chromosome-named list of matrices when `loco = TRUE`. When `NULL`,
  GEMMA's centred genomic relationship matrix (`-gk 1`, \\Z Z' / M\\) is
  computed from `genotypes` (or one per chromosome excluding that
  chromosome's SNPs when `loco = TRUE`).

- X:

  Full-rank fixed-effects design matrix including an intercept (GEMMA
  omits an automatic intercept when covariates are supplied); defaults
  to an intercept.

- snp_info:

  Data frame with one row per column of `genotypes` containing `snp`,
  `chrom`, and `pos`; required when `loco = TRUE`.

- mode:

  `"multi_trait"` for GEMMA's multivariate LMM (one joint test per SNP
  across all traits), or `"single_trait"` for univariate LMMs per trait.

- test:

  GEMMA test statistic: `"wald"` (`-lmm 1`), `"lrt"` (`-lmm 2`), or
  `"score"` (`-lmm 3`).

- loco:

  Logical; if `TRUE`, tests each chromosome using a relationship matrix
  constructed without that chromosome's SNPs.

- maf, miss:

  GEMMA's minimum minor allele frequency and maximum missingness
  thresholds. Filtered SNPs return `NA`.

- gemma:

  Path to the GEMMA executable; defaults to `getOption("indri.gemma")`,
  then `gemma` on `PATH`.

- cores:

  Number of concurrent GEMMA runs (forked; forced to 1 on Windows).

- keep_dir:

  Optional directory to retain GEMMA input and output files (one
  subdirectory per run); by default temporary directories are removed
  after reading.

## Value

An object of class `indri_gwas` containing `pvalues` (vector over SNPs,
or matrix of SNPs by traits), `a` (effects in the units of `Y` per copy
of the counted allele), `snp_info`, `mode`, `model` (`"lmm"`), `traits`,
`n_individuals`, `call`, `engine = "gemma"`, `test`, `se` (standard
errors of `a`), and `null` (list of GEMMA's null-model REML estimates
`Vg` and `Ve` per run).

## Details

Each run (one per chromosome under `loco = TRUE`, or one per trait in
single-trait mode) writes BIMBAM input and output files into an isolated
subdirectory so parallel runs do not collide. Effects correspond to one
copy of the allele counted in `genotypes`, which is designated as the
effect allele in the BIMBAM files.

## References

Zhou X, Stephens M (2012) Genome-wide efficient mixed-model analysis for
association studies. Nature Genetics 44: 821-824. Zhou X, Stephens M
(2014) Efficient multivariate linear mixed model algorithms for
genome-wide association studies. Nature Methods 11: 407-409.

## See also

[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
for the same tests with the background covariances from
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md);
[`indri_gemma_kinship()`](https://diogro.github.io/indri/reference/indri_gemma_kinship.md)
for the relationship matrices.
