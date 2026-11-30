# Multivariate genotype-phenotype mapping

Finds pairs of latent variables, a combination of genotype scores `Za`
and a combination of traits `Yb`, with maximal association, by a
singular value decomposition of a markers-by-traits association matrix
(Mitteroecker, Cheverud and Pavlicev 2016). Instead of one test per SNP
and trait, the genotype-phenotype map is summarised by a few dimensions,
each of which can be tested as a whole by permutation.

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

  Numeric matrix, individuals by traits, with no missing values.

- genotypes:

  Numeric matrix, individuals by SNPs (0/1/2 dosages, or any numeric
  scores, such as founder probabilities or imputed loci). Missing values
  are replaced by the column mean; columns with no variation left after
  `X` get `NA` coefficients.

- X:

  Covariates partialled out of both `Y` and the genotype scores, with
  full column rank and able to represent a constant, as for
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md);
  defaults to an intercept. The coefficients are then conditional on
  them.

- A:

  Optional relationship matrix of the individuals, for the generalised
  least-squares variant; see the Relatedness section. Must be positive
  definite.

- approach:

  Which association to maximise; see the Approaches section.
  `"variance"` (the default) is the one the paper used.

- dominance:

  If `TRUE`, each SNP also enters as a heterozygote indicator (1 for
  genotype 1, 0 for both homozygotes), and the coefficients are split
  into additive (`a`) and dominance (`d`) parts. Needs genotypes coded
  0, 1 and 2.

- n_components:

  Optional number of principal components of the genotype scores kept in
  `(Z'Z)^-1` and `(Z'Z)^-1/2`.

- ridge:

  Optional ridge constant `gamma >= 0` added to the eigenvalues of
  `Z'Z`.

- n_components_Y:

  Optional number of principal components of `Y` kept in `(Y'Y)^-1/2`,
  for `approach = "heritability"`.

- n_dim:

  Number of dimensions returned; all of them by default. `fraction`
  always refers to all of them.

- scale:

  If `TRUE`, each trait is divided by its residual standard deviation
  after `X` before the analysis. `b`, the scores and the quantities in
  `dims` then refer to the standardised traits; `G_markers` is returned
  in the units of `Y` either way.

- n_permutations:

  Number of permutations for the test of each dimension (`0`, the
  default, for none).

- strata:

  Optional factor (one value per individual) within whose levels the
  permutations are restricted.

- cv:

  `NULL` (no cross-validation), a number of folds, or `"loo"` for
  leave-one-out.

- seed:

  Optional seed for the permutations and folds; the caller's random
  stream is restored afterwards.

- cores:

  Number of processes for permutations and folds (forked; one on
  Windows).

- snp_info:

  Optional data frame with one row per column of `genotypes` (for
  example `snp`, `chrom`, `pos`), carried into the result and used by
  `plot(type = "genetic")`.

## Value

An object of class `indri_mgp`:

- `dims`: one row per dimension, with `singular_value`, the approach's
  quantity (`effect`, `genetic_variance`, `heritability` or
  `covariance`), `fraction` (`lambda^2` over the sum over all
  dimensions, as in the paper's scree plots), `phenotypic_variance`
  (`Var(Yb)`), `r2` (`Cor(Za, Yb)^2`, the share of `Var(Yb)` the genetic
  latent variable explains), and with the options `p_value` and `r2_cv`;

- `b`: traits by dimensions, the phenotypic coefficients;

- `a`, `d`: SNPs by dimensions, the genetic (additive, and dominance)
  coefficients, in units of the phenotypic latent variable per unit of
  the genotype score;

- `scores_genetic`, `scores_phenotypic`: individuals by dimensions, `Za`
  and `Yb` on the residualised (and whitened) scale;

- `G_markers`: for `"variance"`, the marker-implied genetic covariance
  of the traits, in the units of `Y`;

- `n_components`, `component_variance` (the share of the variation in
  the genotype scores the retained components hold), `ridge`, `df`,
  `y_sd` (with `scale`), `permuted_values` (with permutations: the
  permuted statistic, permutations by dimensions), `snp_info`,
  `approach`, `dominance`, `traits`, `n_individuals`, `call`.

The signs of a dimension are arbitrary; each is set so that the largest
phenotypic coefficient is positive.

## Approaches

With `Z` the genotype scores (additive 0/1/2 dosages, and with
`dominance = TRUE` also heterozygote indicators) and `Y` the traits,
both with the covariates in `X` partialled out, each approach maximises
one measure of association between `Za` and `Yb`, through the singular
value decomposition `U Lambda V'` of its matrix:

|  |  |  |  |  |
|----|----|----|----|----|
| `approach` | maximises | matrix | `a`, `b` | quantity |
| `"effect"` (i) | slope `Cov(Za, Yb) / Var(Za)` | `(Z'Z)^-1 Z'Y` | `u`, `v` | `lambda` |
| `"variance"` (ii) | `Cov(Za, Yb)^2 / Var(Za)` | `(Z'Z)^-1/2 Z'Y` | `(Z'Z)^-1/2 u`, `v` | `lambda^2 / df` |
| `"heritability"` (iii) | `Cor(Za, Yb)^2` | `(Z'Z)^-1/2 Z'Y (Y'Y)^-1/2` | `(Z'Z)^-1/2 u`, `(Y'Y)^-1/2 v` | `lambda^2` |
| `"covariance"` (iv) | `Cov(Za, Yb)` | `Z'Y` | `u`, `v` | `lambda / df` |

`df` is the number of individuals minus the columns of `X` (`n - 1` in
the paper, whose only covariate is the mean). Each later dimension is
the next singular pair. `"variance"` is reduced-rank regression; its
quantity is the genetic variance of `Yb` (additive, or additive plus
dominance with `dominance = TRUE`), and its dimensions decompose the
marker-implied genetic covariance `G_markers = Y'Z(Z'Z)^-1 Z'Y / df`
(the paper's Eq. B2). `"heritability"` is canonical correlation analysis
and `"covariance"` partial least squares.

`"effect"`, `"variance"` and `"covariance"` constrain `b` to unit
length, so they need traits on commensurate scales: use `scale = TRUE`
for traits in different units (the paper standardised its traits).
`"heritability"` is invariant to the scale of the traits, and
`"variance"` and `"heritability"` are invariant (in their singular
values and `b`) to linear transformations of the genotype scores, so
allele coding and linkage disequilibrium do not change them (as long as
no components are dropped).

## More markers than individuals

Approaches i-iii invert `Z'Z`, which is singular when markers are
collinear or outnumber the individuals. `n_components` keeps the first
principal components of `Z` (a truncated Moore-Penrose inverse, as the
paper did with 80 components), and `ridge = gamma` replaces `Z'Z` by
`Z'Z + gamma I`. By default every non-null component is kept: the exact
least-squares solution when `Z` has full column rank, the minimum-norm
one otherwise. When the retained components span all `df` residual
dimensions, every trait combination is "explained" perfectly and the
function warns. The results depend on this choice; the paper suggests
looking for a range of components over which they are stable, and
cross-validation (`cv`) to check for overfitting. `"covariance"` needs
no inverse and ignores both. With `"heritability"`, `n_components_Y`
does the same for `(Y'Y)^-1/2` (the paper used four of 11 trait
components).

## Relatedness

With `A`, the analysis is the paper's generalised least-squares variant:
`Y`, `Z` and `X` are premultiplied by `L^-1`, with `A = L L'`, so that
every `Z'Z` above becomes `Z' A^-1 Z` (Appendix B). `A` is used as given
(as the paper's `Omega`): pass `A + delta I` for a phenotypic rather
than a genetic covariance between individuals. Permutations and
cross-validation then act on the whitened rows.

## Testing and cross-validation

The approaches are exploratory: the paper argues against tests per
marker and tests each dimension as a whole. With `n_permutations`, the
rows of the (residualised) traits are permuted and the singular values
recomputed. The test is sequential: for dimension `k`, the trait
directions of dimensions `1, ..., k - 1` are removed from the
association matrix, observed and permuted, and the statistic is the
first singular value of what is left (for the observed data,
`lambda_k`). `p_value` is
`(1 + #{permuted statistic >= lambda_k}) / (n_permutations + 1)`: the
test of association beyond the first `k - 1` dimensions.

This departs from the paper, which compared `lambda_k` with the `k`-th
singular value of the permuted data. After a strong dimension, the
observed `lambda_2` is the largest of the remaining noise while the
permuted `lambda_2` is only the second largest, so that test rejects too
often: with one true dimension and noise beyond it (600 individuals, 100
markers, 6 traits, 100 replicates), dimension 2 had p \<= 0.05 in 21% of
them, against 3% for the sequential test.

Permuting across relatives treats them as exchangeable; `strata` (for
example the family) restricts the permutations to within its levels, the
restricted permutation the paper recommends for structured pedigrees.
Within families the null keeps every association with the family means,
so it tests segregation within families.

With `cv`, each fold's individuals are predicted from coefficients
computed without them: the held-out phenotypic latent variable
`(y - mean) b` against its prediction `slope * (z - mean) a`, with `a`,
`b` and the slope from the other folds, signs matched to the full fit.
`r2_cv` is `1 - PRESS / SS` of those predictions per dimension, the
out-of-sample counterpart of `r2`. `cv = "loo"` is the paper's
leave-one-out; it refits once per individual.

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
