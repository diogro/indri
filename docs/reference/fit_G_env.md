# Environment-specific genetic covariance (experimental)

Estimates the genetic covariance of a set of traits within and between
the levels of a discrete environment (such as sex, diet, or site) using
a character-state formulation in which each trait-by-environment
combination is treated as a separate trait. Because each individual is
observed in only one environment, cross-environment genetic covariances
are identified solely through relatives observed across environments,
and cross-environment residual covariances are fixed to zero by
construction.

## Usage

``` r
fit_G_env(Y, env, X = NULL, A, engine = "sommer", ...)
```

## Arguments

- Y:

  Numeric matrix with individuals in rows and traits in columns.

- env:

  Environment assignment for each individual: a vector or factor of
  length `nrow(Y)` with at least two levels, or the name of a column in
  `X`.

- X, A:

  Passed to
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md).

- engine:

  Block engine, defaulting to `"sommer"` (using `"stanimal"` is
  considerably slower because it imputes all unobserved character
  states). `"wombat"` fixes the unidentifiable cross-environment
  residual covariances at zero rather than estimating them. `"reml"`
  requires every pair of traits to be jointly observed and is therefore
  rejected.

- ...:

  Additional arguments passed to
  [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md), such
  as `random` for extra random effects (engines `"sommer"` and
  `"asreml"`).

## Value

An object of class `indri_fit_env` containing `G` and `E` (character
states by character states, in the units of `Y`), `corr_between` (traits
by environment pairs, giving each trait's cross-environment genetic
correlation), `levels`, `traits`, `states`, `env` (named vector of
assignments), `random` (with extra random effects, the covariance of the
character states for each), and `fit` (the underlying
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) object).
Pass this object to
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
as `fit` to scan under an environment-specific background covariance.

## Details

The phenotype matrix is reshaped into one column per trait-environment
state (`"trait:level"`), observed only in individuals from that
environment, and fitted via
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md). Unless
`subsets`, `s`, or `min_cooccurrence` is supplied explicitly,
`fit_G_env()` uses trait-paired subsets: one block per pair of traits
containing both traits in every environment (`P (P - 1) / 2` blocks of
`2 L` states for `P` traits across `L` environments; fewer than three
traits fall back to the standard subset design of
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)).
Estimating each cross-environment covariance alongside the corresponding
within-environment variances avoids under-weighting those entries during
assembly. `G` is the assembled covariance across character states, with
diagonal blocks giving within-environment genetic covariances and
off-diagonal blocks giving cross-environment genetic covariances (a
correlation below 1 indicates polygenic genotype-by-environment
interaction). `E` is block diagonal, with each within-environment block
computed as the residual covariance after `X` minus that environment's
`G` block (scaled for within-environment relatedness) and
eigenvalue-floored like
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)'s `E`.

Because environment main effects are absorbed into the state-specific
intercepts, any column of `X` named by `env` is dropped; all remaining
columns of `X` must vary within each environment.

This function is experimental. In simulations (900 sibs of both sexes,
10 and 30 traits; `DEVELOPMENT.md`), the standard subset design of
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)
underestimated cross-environment genetic correlations (0.67-0.77 for a
true correlation of 1, and 0.38-0.45 for 0.5) because most blocks
contained a trait in only one environment and PSD projection pulled the
scarce cross-environment entries toward zero. Trait-paired subsets
raised those estimates to 0.84-0.85 and 0.49-0.50, respectively.
Interaction scans using this covariance via
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
remain mildly conservative (genomic inflation 0.91-0.99).

## See also

[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md),
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md)
