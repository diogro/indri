# Multivariate genotype-phenotype mapping

Extracts orthogonal pairs of latent variables (a linear combination of
genotype scores `Za` and a linear combination of traits `Yb`) maximising
their association via a singular value decomposition (SVD) of a
marker-by-trait association matrix (Mitteroecker, Cheverud and Pavlicev
2016). Rather than testing each SNP and trait individually, this
summarises the genotype-phenotype map in a small number of dimensions
that can each be tested sequentially by permutation.

## Usage

``` r
indri_mgp(
  Y,
  genotypes,
  X = NULL,
  A = NULL,
  approach = c("variance", "effect", "heritability", "covariance"),
  dominance = FALSE,
  n_components = NULL,
  ridge = NULL,
  n_components_Y = NULL,
  n_dim = NULL,
  scale = FALSE,
  n_permutations = 0L,
  strata = NULL,
  cv = NULL,
  seed = NULL,
  cores = 1L,
  snp_info = NULL
)
```

## Arguments

- Y:

  Numeric matrix with individuals in rows and traits in columns,
  containing no missing values.

- genotypes:

  Numeric matrix of genotype scores with individuals in rows and markers
  in columns (0/1/2 dosages, founder probabilities, or imputed values).
  Missing entries are imputed with the column mean; columns with no
  residual variance after `X` receive `NA` coefficients.

- X:

  Full-rank covariate design matrix able to represent a constant, as in
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md),
  partialled out of both `Y` and `genotypes`; defaults to an intercept.

- A:

  Optional positive-definite relationship matrix for the GLS variant;
  see the Relatedness section.

- approach:

  Criterion to maximise; see the Approaches section. Defaults to
  `"variance"` (reduced-rank regression).

- dominance:

  Logical; if `TRUE`, adds a heterozygote indicator (1 for genotype 1, 0
  for homozygotes) for each SNP and returns separate additive (`a`) and
  dominance (`d`) coefficients. Requires 0/1/2 coding.

- n_components:

  Optional number of genotype principal components retained in
  `(Z'Z)^-1` and `(Z'Z)^-1/2`.

- ridge:

  Optional ridge penalty `gamma >= 0` added to the eigenvalues of `Z'Z`.

- n_components_Y:

  Optional number of trait principal components retained in `(Y'Y)^-1/2`
  for `approach = "heritability"`.

- n_dim:

  Number of dimensions to return (all by default). `fraction` is always
  normalised over all dimensions.

- scale:

  Logical; if `TRUE`, standardises each trait by its residual standard
  deviation after `X`. `b`, scores, and summaries in `dims` reflect the
  standardised scale, while `G_markers` is always returned in the units
  of `Y`.

- n_permutations:

  Number of permutations for sequential dimension tests (`0` by
  default).

- strata:

  Optional factor aligned with rows of `Y` restricting permutations
  within levels.

- cv:

  Cross-validation scheme: `NULL` (none), integer number of folds, or
  `"loo"` for leave-one-out.

- seed:

  Optional seed for permutations and cross-validation folds; the
  caller's random state is restored afterwards.

- cores:

  Number of forked processes used for permutations and cross-validation
  (forced to 1 on Windows).

- snp_info:

  Optional data frame with one row per column of `genotypes` (for
  example `snp`, `chrom`, `pos`), carried into the output and used by
  `plot(type = "genetic")`.

## Value

An object of class `indri_mgp` containing:

- `dims`: data frame with one row per dimension, holding
  `singular_value`, the approach-specific criterion (`effect`,
  `genetic_variance`, `heritability`, or `covariance`), `fraction`
  (`lambda^2` divided by the sum over all dimensions),
  `phenotypic_variance` (`Var(Yb)`), `r2` (`Cor(Za, Yb)^2`), and (when
  requested) `p_value` and `r2_cv`;

- `b`: traits-by-dimensions matrix of phenotypic coefficients;

- `a`, `d`: SNPs-by-dimensions matrices of additive (and dominance)
  coefficients in units of the phenotypic latent variable per unit of
  genotype score;

- `scores_genetic`, `scores_phenotypic`: individuals-by-dimensions
  matrices of `Za` and `Yb` on the residualised (and whitened) scale;

- `G_markers`: under `"variance"`, the marker-implied genetic covariance
  matrix in the units of `Y`;

- `n_components`, `component_variance` (proportion of genotype variation
  captured by retained components), `ridge`, `df`, `y_sd` (when
  `scale = TRUE`), `permuted_values` (permutations-by-dimensions matrix
  of test statistics), `snp_info`, `approach`, `dominance`, `traits`,
  `n_individuals`, and `call`.

Dimension signs are arbitrary and oriented so the largest-magnitude
phenotypic coefficient in each dimension is positive.

## Approaches

Let `Z` denote the genotype scores (additive 0/1/2 dosages, plus
heterozygote indicators when `dominance = TRUE`) and `Y` the traits,
both after partialling out the covariates in `X`. Each approach
decomposes its association matrix as `U Lambda V'`, maximising a
distinct association criterion between `Za` and `Yb`:

|  |  |  |  |  |
|----|----|----|----|----|
| `approach` | maximises | matrix | `a`, `b` | quantity |
| `"effect"` (i) | slope `Cov(Za, Yb) / Var(Za)` | `(Z'Z)^-1 Z'Y` | `u`, `v` | `lambda` |
| `"variance"` (ii) | `Cov(Za, Yb)^2 / Var(Za)` | `(Z'Z)^-1/2 Z'Y` | `(Z'Z)^-1/2 u`, `v` | `lambda^2 / df` |
| `"heritability"` (iii) | `Cor(Za, Yb)^2` | `(Z'Z)^-1/2 Z'Y (Y'Y)^-1/2` | `(Z'Z)^-1/2 u`, `(Y'Y)^-1/2 v` | `lambda^2` |
| `"covariance"` (iv) | `Cov(Za, Yb)` | `Z'Y` | `u`, `v` | `lambda / df` |

Here `df` equals the number of individuals minus `ncol(X)` (`n - 1` when
only an intercept is fitted). Subsequent dimensions correspond to
successive singular pairs. `"variance"` corresponds to reduced-rank
regression, whose criterion equals the genetic variance of `Yb`
(additive, or additive plus dominance when `dominance = TRUE`),
decomposing the marker-implied genetic covariance
`G_markers = Y'Z(Z'Z)^-1 Z'Y / df` (Eq. B2 of the paper).
`"heritability"` corresponds to canonical correlation analysis and
`"covariance"` to partial least squares.

Because `"effect"`, `"variance"`, and `"covariance"` constrain `b` to
unit length, traits should be placed on commensurate scales (set
`scale = TRUE` when units differ). `"heritability"` is scale-invariant
with respect to `Y`. When no genotype components are truncated, singular
values and `b` under `"variance"` and `"heritability"` are invariant to
linear transformations of `Z` (such as allele recoding or collinearity).

## More markers than individuals

Approaches i-iii invert `Z'Z`, which is singular when markers are
collinear or outnumber individuals. Setting `n_components` retains the
first principal components of `Z` (a truncated Moore-Penrose inverse, as
in the paper's 80-component analysis), while `ridge = gamma` substitutes
`Z'Z + gamma I`. By default all non-null components are retained, giving
the ordinary least-squares solution for full-rank `Z` and the
minimum-norm solution otherwise. When retained components span all `df`
residual degrees of freedom, the in-sample fit is trivially exact and a
warning is issued. Because estimates depend on regularisation strength,
the paper recommends evaluating stability across component counts and
checking overfitting with cross-validation (`cv`). `"covariance"`
requires no inversion and ignores both arguments. For `"heritability"`,
`n_components_Y` similarly truncates `(Y'Y)^-1/2`.

## Relatedness

Supplying `A` applies the paper's generalised least-squares (GLS)
formulation by premultiplying `Y`, `Z`, and `X` by `L^-1`, where
`A = L L'`, replacing `Z'Z` with `Z' A^-1 Z` (Appendix B). Because `A`
is used directly as `Omega`, pass `A + delta I` to reflect phenotypic
covariance among relatives rather than purely genetic covariance.
Permutations and cross-validation operate on the whitened rows.

## Testing and cross-validation

These methods are exploratory and test each dimension as a whole rather
than marker by marker. When `n_permutations > 0`, rows of the
residualised traits are permuted and singular values recomputed
sequentially: for dimension `k`, trait directions from dimensions
`1, ..., k - 1` are projected out of both observed and permuted
association matrices, and the test statistic is the leading singular
value of the remainder (equal to `lambda_k` for the observed data).
`p_value` is
`(1 + #{permuted statistic >= lambda_k}) / (n_permutations + 1)`,
testing association beyond the first `k - 1` dimensions.

This sequential procedure differs from the paper's comparison of
`lambda_k` against the `k`-th permuted singular value. Following a
strong leading dimension, the observed `lambda_2` behaves like the
largest remaining noise singular value whereas the permuted `lambda_2`
is only the second largest, inflating false positives (in 100 simulated
replicates with one true dimension, 600 individuals, 100 markers, and 6
traits, dimension 2 yielded `p <= 0.05` in 21% of replicates under the
paper's test versus 3% under the sequential test).

Because unrestricted permutation assumes exchangeable individuals,
`strata` (such as family) restricts permutations within strata as
recommended for structured pedigrees, holding family means constant and
testing within-family segregation.

When `cv` is specified, held-out individuals in each fold are predicted
from parameters estimated on the remaining folds: `(y - mean) b` is
compared against `slope * (z - mean) a` with signs aligned to the full
fit, and `r2_cv = 1 - PRESS / SS` gives the out-of-sample analogue of
`r2`. `cv = "loo"` performs leave-one-out cross-validation by refitting
once per individual.

## References

Mitteroecker, P., Cheverud, J. M. and Pavlicev, M. (2016). Multivariate
analysis of genotype-phenotype association. Genetics 202, 1345-1363.
[doi:10.1534/genetics.115.181339](https://doi.org/10.1534/genetics.115.181339)

## See also

[`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md)
for the genetic covariance implied by mapped loci,
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
for scans per SNP.

## Examples

``` r
set.seed(1)
N <- 300; M <- 40
geno <- matrix(stats::rbinom(N * M, 2, 0.5), N, M,
               dimnames = list(NULL, paste0("snp", 1:M)))
b_true <- c(1, 1, 1, 0, 0) / sqrt(3)
Y <- (geno[, 1:5] %*% rep(0.3, 5)) %*% t(b_true) +
  matrix(stats::rnorm(N * 5), N, 5)
colnames(Y) <- paste0("t", 1:5)
mgp <- indri_mgp(Y, geno, n_permutations = 99, seed = 1)
mgp
#> <indri multivariate genotype-phenotype map>
#>   approach:      variance (genetic variance, reduced-rank regression)
#>   individuals:   300
#>   traits:        5
#>   SNPs:          40
#>   components:    40 (100% of the genotype variation)
#>   permutations:  99 (sequential)
#> 
#>  dim singular_value genetic_variance fraction phenotypic_variance     r2
#>    1          11.30           0.4270   0.4550               1.440 0.2970
#>    2           7.00           0.1640   0.1750               0.993 0.1650
#>    3           6.61           0.1460   0.1560               0.954 0.1530
#>    4           5.72           0.1100   0.1170               1.140 0.0959
#>    5           5.24           0.0918   0.0978               0.958 0.0958
#>  p_value
#>     0.01
#>     0.93
#>     0.93
#>     0.99
#>     0.92
round(mgp$b[, 1], 2)
#>    t1    t2    t3    t4    t5 
#>  0.59  0.64  0.46  0.15 -0.01 
```
