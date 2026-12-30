# Relationship matrices formatted for the fitting engines

Each engine expects the relationship matrix in a specific
representation: `stanimal` and the built-in `"reml"` engine accept a
dense matrix or its eigendecomposition, `sommer` requires its dense
inverse with matching attributes, and ASReml requires a sparse
three-column inverse. Constructing these forms once per run avoids
repeating matrix inversions or decompositions across trait subsets.

## Usage

``` r
indri_a_forms(A, need = c("dense", "inverse", "sparse_inverse", "eigen"))
```

## Arguments

- A:

  Square relationship matrix.

- need:

  Character vector specifying which representations to compute.
  `"dense"` is always returned.

## Value

A list containing any requested entries among `dense`, `inverse`,
`sparse_inverse`, and `eigen`. `eigen` is `list(Q, lambda)`, giving the
eigenvectors and eigenvalues of `A` in ascending order as expected by
`stanimal::lmm_animal(eigen_A = )`, producing identical block fits to
passing `A` directly.

## Saved decompositions

Because eigendecomposition dominates runtime when `N` is in the
thousands, `indri` caches up to five decompositions for the duration of
the R session and reuses them across
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md),
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md),
and related functions whenever `A` has identical values in the same
order. Cached results are numerically identical to fresh decompositions.
Each cached entry occupies `16 N^2` bytes (64 MB for 2000 individuals),
with a total default limit of 1024 MB, so matrices larger than roughly
8000 individuals are not stored. Set
`options(indri.eigen_cache = <megabytes>)` to adjust this limit; `0`
disables caching and clears saved entries on the next decomposition.

## Examples

``` r
# A relationship matrix for two pairs of full siblings.
A <- kronecker(diag(2), matrix(c(1, 0.5, 0.5, 1), 2))
forms <- indri_a_forms(A, need = c("inverse", "eigen"))
forms$inverse
#>            [,1]       [,2]       [,3]       [,4]
#> [1,]  1.3333333 -0.6666667  0.0000000  0.0000000
#> [2,] -0.6666667  1.3333333  0.0000000  0.0000000
#> [3,]  0.0000000  0.0000000  1.3333333 -0.6666667
#> [4,]  0.0000000  0.0000000 -0.6666667  1.3333333
#> attr(,"inverse")
#> [1] TRUE
forms$eigen$lambda
#> [1] 0.5 0.5 1.5 1.5

# Reconstruct A from the shared eigendecomposition.
Q <- forms$eigen$Q
Q %*% diag(forms$eigen$lambda) %*% t(Q)
#>      [,1] [,2] [,3] [,4]
#> [1,]  1.0  0.5  0.0  0.0
#> [2,]  0.5  1.0  0.0  0.0
#> [3,]  0.0  0.0  1.0  0.5
#> [4,]  0.0  0.0  0.5  1.0
```
