# Association scan with GEMMA

Runs the linear mixed model association tests of GEMMA (Zhou and
Stephens 2012, 2014) from R and returns them as an `indri_gwas` scan, so
that the [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md)
methods work on its results as on those of
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md).
GEMMA fits the genetic and residual covariances itself, by REML under
the null model, for each relationship matrix; no
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) is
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

  Numeric matrix, individuals by traits, with no missing values.

- genotypes:

  Numeric matrix, individuals by SNPs: dosages (0 to 2) of the allele
  the effects refer to. GEMMA replaces missing values by the SNP's mean.

- A:

  Relationship matrix of the individuals (in the row order of `Y`), or,
  with `loco = TRUE`, a list of them named by chromosome. `NULL` (the
  default) computes GEMMA's centred genomic relationship matrix from
  `genotypes`, \\Z Z' / M\\ with each SNP centred on its mean (`-gk 1`);
  with `loco = TRUE`, one per chromosome from the SNPs on the other
  chromosomes.

- X:

  Fixed-effects design with full column rank, including the intercept
  (GEMMA adds none when covariates are given); defaults to an intercept.

- snp_info:

  Data frame with one row per column of `genotypes` and columns `snp`,
  `chrom` and `pos`; required for `loco = TRUE`.

- mode:

  `"multi_trait"` for GEMMA's multivariate LMM (one joint test of all
  traits per SNP), `"single_trait"` for a univariate LMM per trait.

- test:

  GEMMA's test: `"wald"` (`-lmm 1`), `"lrt"` (`-lmm 2`) or `"score"`
  (`-lmm 3`).

- loco:

  If `TRUE`, test the SNPs of each chromosome with a relationship matrix
  that leaves that chromosome out.

- maf, miss:

  GEMMA's SNP filters: minimum minor allele frequency and maximum
  missingness. SNPs that fail them get `NA`.

- gemma:

  Path to the GEMMA executable; by default `getOption("indri.gemma")`,
  then `gemma` on the PATH.

- cores:

  Number of GEMMA runs at a time (forked; one on Windows).

- keep_dir:

  Directory in which to keep GEMMA's input and output files, one
  subdirectory per run; by default they are written to a temporary
  directory and removed.

## Value

An object of class `indri_gwas`, as from
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md):
`pvalues` (a vector over SNPs, or SNPs by traits), `a` (the effects,
SNPs by traits, in the units of `Y` per copy of the allele `genotypes`
counts), `snp_info`, `mode`, `model` (`"lmm"`), `traits`,
`n_individuals` and `call`; and from GEMMA, `engine = "gemma"`, `test`,
`se` (standard errors of `a`) and `null`, GEMMA's REML estimates of the
genetic (`Vg`) and residual (`Ve`) covariances under the null model, one
per run.

## Details

Each run (one per chromosome with `loco = TRUE`, one per trait in
single-trait mode) writes its own BIMBAM files to its own directory, so
runs in parallel cannot read each other's results. Effects are per copy
of the allele that `genotypes` counts: the BIMBAM files list it as
GEMMA's effect allele.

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
