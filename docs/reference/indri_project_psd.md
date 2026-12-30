# Fit the assembled blocks to the closest positive semi-definite matrix

Because the entrywise average of overlapping subset estimates need not
be positive semi-definite, this function finds the full positive
semi-definite matrix that minimises the weighted squared discrepancy
across all subsets:

## Usage

``` r
indri_project_psd(
  blocks,
  subsets,
  K = NULL,
  init = NULL,
  weights = c("none", "inverse_variance"),
  control = list()
)
```

## Arguments

- blocks:

  List of subset fits, each containing a `G` matrix and, when
  `weights = "inverse_variance"`, a `se` matrix or `draws` array.

- subsets:

  Integer matrix of trait indices with one subset per row.

- K:

  Number of traits; inferred from `subsets` when `NULL`.

- init:

  Starting matrix. Defaults to the average of the blocks.

- weights:

  `"none"` for equal weights (as in LiMMBo), or `"inverse_variance"` to
  weight entries by their inverse uncertainty.

- control:

  Optional list of control parameters passed to
  [`stats::optim()`](https://rdrr.io/r/stats/optim.html).

## Value

A list containing `matrix` (the fitted PSD matrix), `convergence`,
`value`, and the raw `optim` output.

## Details

`C* = argmin over C >= 0 of sum_j || W_j * (C[I_j, I_j] - G_j) ||_F^2`

Parameterising `C = L L'` with lower-triangular `L` enforces positive
semi-definiteness by construction, and the `K (K + 1) / 2` free entries
of `L` are optimised with L-BFGS-B starting from the subset average.
Weights `W_j` equal 1 unless `weights = "inverse_variance"`, in which
case they are derived from each block's `se` or `draws` (see
[`indri_assemble()`](https://diogro.github.io/indri/reference/indri_assemble.md)).

## Examples

``` r
# Three pairwise estimates can imply an indefinite full matrix.
subsets <- t(utils::combn(3, 2))
blocks <- list(
  list(G = matrix(c(1, 0.9, 0.9, 1), 2)),
  list(G = matrix(c(1, -0.9, -0.9, 1), 2)),
  list(G = matrix(c(1, 0.9, 0.9, 1), 2))
)
average <- indri_assemble(blocks, subsets)$G
eigen(average, symmetric = TRUE)$values
#> [1]  1.9  1.9 -0.8
fit <- indri_project_psd(blocks, subsets)
fit$matrix
#>            [,1]      [,2]       [,3]
#> [1,]  1.1599995 0.5799982 -0.5799998
#> [2,]  0.5799982 1.1599979  0.5800003
#> [3,] -0.5799998 0.5800003  1.1599990
fit$convergence
#> [1] 0
eigen(fit$matrix, symmetric = TRUE)$values
#> [1] 1.740000e+00 1.739997e+00 7.683854e-12
```
