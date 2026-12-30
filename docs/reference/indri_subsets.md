# Trait subsets for the block estimator

Generates the trait subsets used for the small animal-model fits,
following the set-cover construction introduced in LiMMBo 1.0. Each
subset is formed from a window of trait pairs, and subsets are added
until every pair appears in at least `min_cooccurrence` subsets.

## Usage

``` r
indri_subsets(K, s, min_cooccurrence = 3L, seed = NULL)
```

## Arguments

- K:

  Number of traits.

- s:

  Subset size parameter (at least 2), controlling how many trait pairs
  each subset covers.

- min_cooccurrence:

  Minimum number of distinct subsets in which every trait pair must
  appear.

- seed:

  Optional seed for subset construction. The caller's random state is
  restored afterwards.

## Value

An integer matrix with one distinct subset per row containing 1-based
trait indices. Every pair appears in at least `min_cooccurrence`
distinct subsets, capped at the number of distinct subsets of this width
containing that pair (1 for two-trait subsets). The attained minimum
coverage is stored in the `min_cooccurrence` attribute and the pairwise
counts in the `coverage` attribute.

## Details

The implementation differs from LiMMBo's in three respects. First, the
pair ordering is seeded explicitly (leaving the caller's random state
unchanged) for reproducibility, whereas LiMMBo draws from the global
NumPy generator. Second, coverage is enforced deterministically: because
LiMMBo's passes cover each pair only `ceiling(min_cooccurrence / 2)`
times by construction and rely on random overlap for the remainder,
`indri` appends greedy subsets of the same width until every pair
reaches `min_cooccurrence`. Third, coverage counts distinct subsets
only, avoiding duplicate subsets that add no new trait context.

Each subset spans `s - 1` trait pairs, which can contain up to
`2 * (s - 1)` distinct traits. Consequently, `ncol(subsets)` typically
exceeds `s`.

## Examples

``` r
subsets <- indri_subsets(K = 6, s = 3, min_cooccurrence = 3)
subsets
#>       [,1] [,2] [,3] [,4]
#>  [1,]    2    3    5    6
#>  [2,]    2    3    4    6
#>  [3,]    1    2    5    6
#>  [4,]    1    2    3    6
#>  [5,]    1    2    3    4
#>  [6,]    2    3    4    5
#>  [7,]    1    2    3    5
#>  [8,]    3    4    5    6
#>  [9,]    1    2    4    6
#> [10,]    1    3    4    5
#> attr(,"coverage")
#>      [,1] [,2] [,3] [,4] [,5] [,6]
#> [1,]    6    5    4    3    3    3
#> [2,]    5    8    6    4    4    5
#> [3,]    4    6    8    5    5    4
#> [4,]    3    4    5    6    3    3
#> [5,]    3    4    5    3    6    3
#> [6,]    3    5    4    3    3    6
#> attr(,"min_cooccurrence")
#> [1] 3
ncol(subsets)  # Actual block width; it can be larger than s.
#> [1] 4
coverage <- attr(subsets, "coverage")
coverage
#>      [,1] [,2] [,3] [,4] [,5] [,6]
#> [1,]    6    5    4    3    3    3
#> [2,]    5    8    6    4    4    5
#> [3,]    4    6    8    5    5    4
#> [4,]    3    4    5    6    3    3
#> [5,]    3    4    5    3    6    3
#> [6,]    3    5    4    3    3    6
min(coverage[upper.tri(coverage)])
#> [1] 3
```
