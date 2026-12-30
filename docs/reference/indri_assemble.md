# Average subset estimates into a single matrix

Each entry of the assembled matrix is a weighted mean across all subsets
containing both corresponding traits. With `weights = "none"` (as in
LiMMBo), all subsets receive equal weight. With
`weights = "inverse_variance"`, each estimate is weighted by the inverse
of its reported variance: squared standard errors for REML engines, or
posterior variance across draws for `stanimal`.

## Usage

``` r
indri_assemble(
  blocks,
  subsets,
  K = NULL,
  weights = c("none", "inverse_variance")
)
```

## Arguments

- blocks:

  List of subset fits, each containing a `G` matrix and optionally a
  `se` matrix of the same dimensions.

- subsets:

  Integer matrix of trait indices with one subset per row.

- K:

  Number of traits; inferred from `subsets` when `NULL`.

- weights:

  `"none"` or `"inverse_variance"`. The latter requires each block to
  provide a `se` matrix or a `draws` array (used when `se` is absent);
  blocks lacking both receive weight 1.

## Value

A list containing `G` (the averaged matrix) and `counts` (the number of
subsets contributing to each entry).

## Details

Because the average of overlapping subset matrices is generally
indefinite,
[`indri_project_psd()`](https://diogro.github.io/indri/reference/indri_project_psd.md)
is used subsequently to obtain a valid positive semi-definite covariance
matrix.

## Examples

``` r
# Two estimates of traits 1 and 2, plus blocks covering trait 3.
subsets <- rbind(c(1, 2), c(1, 2), c(1, 3), c(2, 3))
blocks <- list(
  list(G = matrix(c(1, 0.8, 0.8, 1), 2), se = matrix(0.1, 2, 2)),
  list(G = matrix(c(1, 0.2, 0.2, 1), 2), se = matrix(0.4, 2, 2)),
  list(G = matrix(c(1, 0.3, 0.3, 1), 2), se = matrix(0.2, 2, 2)),
  list(G = matrix(c(1, 0.4, 0.4, 1), 2), se = matrix(0.2, 2, 2))
)
equal <- indri_assemble(blocks, subsets, K = 3)
weighted <- indri_assemble(blocks, subsets, K = 3,
                           weights = "inverse_variance")
equal$G
#>      [,1] [,2] [,3]
#> [1,]  1.0  0.5  0.3
#> [2,]  0.5  1.0  0.4
#> [3,]  0.3  0.4  1.0
equal$counts
#>      [,1] [,2] [,3]
#> [1,]    3    2    1
#> [2,]    2    3    1
#> [3,]    1    1    2
weighted$G[1, 2]  # Closer to the more precise first block.
#> [1] 0.7647059
```
