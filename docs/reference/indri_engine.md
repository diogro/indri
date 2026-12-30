# Block engines

Per-subset model fitting is delegated to an interchangeable engine
object containing a `name`, a `capabilities` list, and a
`fit(Y, X, a_forms, control)` function. `fit()` returns at least `G` and
`E` on the standardised scale in the column order of `Y`, together with
either posterior `draws` (an `s` by `s` by `D` array, for `stanimal`) or
`se` and `vcov` (the joint sampling covariance of the lower-triangle
entries of `G`, used by
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) to
generate normal draws for REML engines).

## Usage

``` r
indri_engine(name = "reml")

indri_engines()
```

## Arguments

- name:

  Engine name.

## Value

An engine list.

`indri_engines()` returns the names of the implemented engines.

## Details

Whereas LiMMBo delegates subset fits solely to limix, `indri` provides a
built-in `"reml"` engine (the default) alongside interfaces to
`stanimal`, `sommer`, ASReml-R, and WOMBAT, accommodating different
relationship-matrix structures and inferential goals. WOMBAT is a
standalone REML program for Linux and Windows (free for academic use).
The `"wombat"` engine locates the executable via
`engine_args = list(wombat = <path>)`, `options(indri.wombat = <path>)`,
or `PATH`; `wombat_dir` retains temporary files for inspection, and
`wombat_rank = q` fits `G` at reduced rank `q` while keeping the
residual covariance full rank.

The built-in `"reml"` engine rotates the data by the eigenvectors of `A`
to decorrelate individuals and matches the estimates and standard errors
of `sommer` and `asreml` at substantially lower runtime in most
dense-`A` settings. Missing values in `Y` and extra `random` terms are
handled exactly as additional columns alongside the rotated model; cost
scales with the cube of missing cells plus traits times total
random-effect levels, remaining fast when those dimensions are small
relative to the number of records. Singular `A` matrices are supported,
provided every pair of traits in a block is observed together in at
least one individual. `engine_args` accepts `init` and `max_iter`
(default 200).

## Examples

``` r
# Inspect the registry without fitting a model or loading an engine.
indri_engines()
#> [1] "reml"     "stanimal" "sommer"   "asreml"   "wombat"  
engine <- indri_engine("sommer")
engine$name
#> [1] "sommer"
engine$capabilities
#> $draws
#> [1] FALSE
#> 
#> $se
#> [1] TRUE
#> 
#> $vcov
#> [1] TRUE
#> 
#> $a_form
#> [1] "inverse"
#> 
#> $missing
#> [1] TRUE
#> 
#> $default_s
#> [1] 3
#> 
#> $default_cooccurrence
#> [1] 1
#> 
#> $random
#> [1] TRUE
#> 
```
