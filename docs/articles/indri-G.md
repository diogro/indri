# Estimating G for many traits: engines and priors

This vignette estimates the additive genetic covariance matrix **G** of
nine growth traits in mice using three of indri’s engines, explains how
to inspect the resulting fit, and discusses the prior of the Bayesian
engine. Because the Bayesian fits take several minutes to run, the
results shown here are precomputed.

## How indri estimates G

Fitting a single multivariate animal model becomes costly as trait count
increases, because the number of covariance parameters grows
quadratically with the number of traits and numerical optimisation often
becomes unstable. Following LiMMBo (Meyer et al. 2018), `indri` fits
many small animal models on overlapping subsets of traits chosen so that
every pair of traits appears in at least one subset. It then averages
the subset estimates for each entry and projects the resulting matrix
onto the cone of positive semi-definite matrices so that the assembled
`G` is a valid covariance matrix. The subset fits are performed by a
pluggable engine: `"reml"` (the built-in default), `"sommer"`,
`"asreml"`, or `"wombat"` (all REML engines maximising the same
likelihood), or `"stanimal"` (a Bayesian sampler). This vignette
compares `reml`, `asreml`, and `stanimal`.

## The data

The package includes data from an F3 intercross of two inbred mouse
strains selected for large (LG/J) and small (SM/J) body size. Because
the parental strains are fully inbred and the F1 generation is uniformly
heterozygous, the F2 parents are treated as unrelated founders. F3
individuals are therefore related as full sibs (coefficient 1/2) or, for
nine sires mated to two dams, as half sibs (coefficient 1/4); `lgsm_A`
stores this relationship matrix. The traits analysed here are the nine
weekly weight gains (`growth12`, the gain from week 1 to week 2, through
`growth910`). Following the original analyses, the fixed effects are
sex, rearing cohort, and litter size at birth and at weaning.

``` r

# The data every vignette uses: the nine weekly weight gains of the LG/SM F3
# mice, with the fixed effects of the original analyses and the female that
# nursed each mouse.
library(indri)
traits <- lgsm_traits$growth
d <- lgsm_f3[lgsm_f3$ID %in% rownames(lgsm_genotypes$A), ]
d <- d[stats::complete.cases(d[c(traits, "LSB", "LSW")]), ]
Y <- as.matrix(d[traits])
rownames(Y) <- d$ID
X <- stats::model.matrix(~ SEX + factor(COHORT) + LSB + LSW, d)
rownames(X) <- d$ID
nurse <- as.character(d$NURSE)
A <- lgsm_A[rownames(Y), rownames(Y)]
dosage <- lgsm_genotypes$A[rownames(Y), ] + 1
info <- transform(lgsm_markers, pos = cM)
cores <- as.integer(Sys.getenv("INDRI_VIGNETTE_CORES", "2"))
dir.create("cache", showWarnings = FALSE)
```

``` r

dim(Y)
#> [1] 1548    9
round(colMeans(Y), 2)
#>  growth12  growth23  growth34  growth45  growth56  growth67  growth78  growth89 
#>      3.06      3.83      6.14      4.45      1.81      1.41      1.34      1.19 
#> growth910 
#>      1.02
```

Full sibs share a mother and a nest as well as genes, and a model with
only the additive effect would attribute all of their resemblance to
`G`. Cross-fostering helps to separate these sources, because many pups
were raised by a female other than their mother:

``` r

split <- tapply(nurse, d$FAMILY, function(n) length(unique(n)) > 1)
c(nurses = length(unique(nurse)), families = length(split),
  `families with two or more nurses` = sum(split),
  `fostered pups (%)` = round(100 * mean(nurse != as.character(d$Dam)), 1))
#>                           nurses                         families 
#>                            198.0                            195.0 
#> families with two or more nurses                fostered pups (%) 
#>                            166.0                             39.5
```

We therefore fit the nurse as a second random effect, with its own
covariance among the traits (`random = list(nurse = nurse)`).
Resemblance caused by the mother before birth, or by dominance, is not
modelled and can still contribute to `G`.

## Three engines on the same data

The engines share the same interface, differing only in the `engine`
argument. The REML engines finish in seconds:

``` r

time_reml <- system.time(
  fit_reml <- fit_G(Y, X = X, A = A, engine = "reml", cores = cores,
                    random = list(nurse = nurse), seed = 1L, progress = FALSE))
fit_reml
#> <indri fit>
#>   traits:            9
#>   individuals:       1548
#>   engine:            reml
#>   subsets:           16 of up to 4 traits
#>   assembly:          ls (none weights)
#>   pair coverage:     1 to 4
#>   min eigenvalue:    1.078e-07
#> 
#> G (first entries):
#>          growth12 growth23 growth34 growth45
#> growth12    0.117    0.030    0.045    0.067
#> growth23    0.030    0.496    0.256   -0.124
#> growth34    0.045    0.256    0.542    0.157
#> growth45    0.067   -0.124    0.157    0.603
```

``` r

has_asreml <- nzchar(system.file(package = "asreml"))
if (has_asreml) {
  time_asreml <- system.time(
    fit_asreml <- fit_G(Y, X = X, A = A, engine = "asreml", cores = 2L,
                        random = list(nurse = nurse), seed = 1L,
                        progress = FALSE))
}
```

`asreml` requires one licence seat per worker process. A standard
licence permits two concurrent processes on one machine, so `cores = 2L`
is used here.

The `stanimal` engine samples each subset’s posterior via CmdStan. It
runs substantially more slowly than REML and returns posterior draws
rather than a normal approximation. It does not take extra random
effects, so we fit it without the nurse and compare it with a REML fit
of that same model. With four chains per block, a budget of `cores`
processes runs `cores / 4` blocks concurrently:

``` r

fit_no_nurse <- fit_G(Y, X = X, A = A, engine = "reml", cores = cores,
                      seed = 1L, progress = FALSE)
stan_args <- list(chains = 4L, iter = 2000L, refresh = 0,
                  show_messages = FALSE)
time_stanimal <- system.time(
  fit_stanimal <- fit_G(Y, X = X, A = A, engine = "stanimal",
                        engine_args = stan_args, cores = cores, seed = 1L,
                        progress = FALSE))
#> Warning: Several blocks failed to converge: 4 of 33 have rank-normalised
#> split-Rhat >= 1.05 on G (max 1.14). The likelihood may not identify the genetic
#> correlations strongly enough with these data. Consider increasing the LKJ prior
#> parameter, e.g. `engine_args = list(lkj_prior = 3)` (this fit used 2), which
#> regularises the block correlations; longer chains do not help when block
#> posteriors are poorly identified. See `fit$diagnostics$unconverged`.
```

``` r

fits <- list(asreml = if (has_asreml) fit_asreml, stanimal = fit_stanimal)
fits <- Filter(Negate(is.null), fits)
reference <- list(asreml = fit_reml, stanimal = fit_no_nurse)
times <- c(asreml = if (has_asreml) time_asreml[["elapsed"]],
           stanimal = time_stanimal[["elapsed"]])
upper <- function(m) m[upper.tri(m)]
agree <- vapply(names(fits), function(e)
  cor(upper(fits[[e]]$corrG), upper(reference[[e]]$corrG)), numeric(1))
data.frame(
  engine = c("reml", names(fits)),
  seconds = round(c(time_reml[["elapsed"]], times[names(fits)])),
  blocks = c(nrow(fit_reml$subsets),
             vapply(fits, function(f) nrow(f$subsets), integer(1))),
  nurse = c(TRUE, names(fits) != "stanimal"),
  corr_with_reml = c(NA, round(agree, 4)),
  row.names = NULL)
#>     engine seconds blocks nurse corr_with_reml
#> 1     reml       6     16  TRUE             NA
#> 2   asreml      13     16  TRUE         1.0000
#> 3 stanimal     344     33 FALSE         0.9963
```

``` r

library(ggplot2)
pairs <- do.call(rbind, lapply(names(fits), function(e)
  data.frame(engine = paste0(e, if (e == "stanimal") " (without nurse)"),
             reml = upper(reference[[e]]$corrG),
             other = upper(fits[[e]]$corrG))))
ggplot(pairs, aes(reml, other)) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  geom_point() + facet_wrap(~ engine) + coord_equal() +
  labs(x = "genetic correlation, reml (same model)",
       y = "genetic correlation, other engine") +
  theme_minimal()
```

![plot of chunk engine-figure](figures/indri-G-engine-figure-1.png)

plot of chunk engine-figure

The two REML engines optimise the same likelihood criterion and agree
closely (correlation 1 between their estimated genetic correlations).
Estimates from `stanimal` also agree closely with REML on the same model
(0.996), requiring 6 minutes compared with seconds for REML because each
trait pair is fitted in three distinct blocks (33 blocks in total,
versus 16 for REML) using four chains per block. The `stanimal`
correlations are slightly closer to zero due to prior shrinkage, which
is examined below.

### What the nurse changes

`fit$random$nurse` holds the covariance among mice raised by the same
female. Dividing its diagonal by the total variance gives the share of
each trait’s variance due to the nurse, which we compare with the
heritability estimated with and without it:

``` r

nurse_G <- fit_reml$random$nurse
total <- diag(fit_reml$G) + diag(nurse_G) + diag(fit_reml$E)
h2_without <- diag(fit_no_nurse$G) / (diag(fit_no_nurse$G) + diag(fit_no_nurse$E))
shares <- rbind(`heritability, without nurse` = h2_without,
                `heritability, with nurse` = diag(fit_reml$G) / total,
                `nurse share` = diag(nurse_G) / total)
round(shares, 2)
#>                             growth12 growth23 growth34 growth45 growth56
#> heritability, without nurse     0.57     0.97     0.48     0.79     0.43
#> heritability, with nurse        0.24     0.63     0.40     0.48     0.30
#> nurse share                     0.38     0.27     0.08     0.21     0.10
#>                             growth67 growth78 growth89 growth910
#> heritability, without nurse     0.48     0.36     0.36      0.31
#> heritability, with nurse        0.34     0.17     0.21      0.24
#> nurse share                     0.10     0.13     0.10      0.05
change <- abs(upper(fit_reml$corrG) - upper(fit_no_nurse$corrG))
round(c(mean_change_corrG = mean(change), largest = max(change)), 2)
#> mean_change_corrG           largest 
#>              0.19              0.65
```

The nurse accounts for 5 to 38% of the variance, and leaving it out
raises the estimated heritability of every trait, by up to 0.35. The
genetic correlations also change. A litter, nurse or cage that groups
relatives should therefore be in the model whenever it is recorded.

### Comparing REML and stanimal

Although `stanimal` is substantially slower, it differs from the REML
engines in four practical respects:

1.  Its uncertainty comes from posterior draws rather than a normal
    approximation to the sampling distribution. Normal approximations
    fit poorly near parameter boundaries (variances near zero or
    correlations near ±1), whereas every `stanimal` draw satisfies the
    correlation bounds.
2.  In simulations of 35 traits on 300 individuals (see
    `DEVELOPMENT.md`), 95% intervals from `stanimal` (with the earlier
    default, LKJ(1) on the traits) and `sommer` both achieved 96%
    empirical coverage for genetic correlations, while `stanimal`
    produced intervals roughly 20% narrower (mean width 0.57 versus
    0.72) and a slightly lower median error (0.096 versus 0.102).
3.  The prior regularises weakly identified subsets where REML may stop
    on a boundary or fail to certify an optimum, an effect that is more
    pronounced when sample sizes are small relative to the number of
    traits.
4.  MCMC diagnostics (`split-Rhat` and divergent transitions) flag
    subsets whose posteriors are poorly identified, as illustrated
    below.

At larger sample sizes such as this dataset, the REML engines run
quickly and closely match `stanimal`, and they can include the nurse.
`stanimal` is most advantageous for smaller samples or when full
posterior characterisation of individual entries in `G` is needed.

## Reading a fit

``` r

round(fit_reml$corrG, 2)
#>           growth12 growth23 growth34 growth45 growth56 growth67 growth78
#> growth12      1.00     0.12     0.18     0.25     0.27     0.17     0.09
#> growth23      0.12     1.00     0.49    -0.23     0.10     0.04    -0.15
#> growth34      0.18     0.49     1.00     0.27     0.46     0.06     0.42
#> growth45      0.25    -0.23     0.27     1.00     0.68     0.59     0.56
#> growth56      0.27     0.10     0.46     0.68     1.00     0.65     0.54
#> growth67      0.17     0.04     0.06     0.59     0.65     1.00     0.67
#> growth78      0.09    -0.15     0.42     0.56     0.54     0.67     1.00
#> growth89      0.32     0.03     0.10     0.27     0.60     0.84     0.72
#> growth910     0.29     0.29     0.23     0.07     0.59     0.29     0.23
#>           growth89 growth910
#> growth12      0.32      0.29
#> growth23      0.03      0.29
#> growth34      0.10      0.23
#> growth45      0.27      0.07
#> growth56      0.60      0.59
#> growth67      0.84      0.29
#> growth78      0.72      0.23
#> growth89      1.00      0.50
#> growth910     0.50      1.00
round(sqrt(diag(fit_reml$G)), 2)     # genetic standard deviations, in grams
#>  growth12  growth23  growth34  growth45  growth56  growth67  growth78  growth89 
#>      0.34      0.70      0.74      0.78      0.53      0.52      0.37      0.42 
#> growth910 
#>      0.48
summary(fit_reml)$min_eigenvalue
#> [1] 1.07834e-07
fit_reml$diagnostics$n_unconverged
#> [1] 0
```

`G` and `sigma_G` are returned in the original trait units (grams
squared and grams, respectively), while `corrG` holds the genetic
correlations. Every pair of traits is estimated in one or more distinct
subsets (`fit$coverage`). `G_bar` is the unweighted average across
subsets, and `G` is its projection onto the cone of positive
semi-definite matrices. The maximum absolute difference between them
indicates how large an adjustment the projection required:

``` r

round(max(abs(fit_reml$G - fit_reml$G_bar)), 3)
#> [1] 0.011
```

Uncertainty intervals are computed from `corrG_draws`, which pools draws
across the overlapping blocks (posterior draws for `stanimal`, normal
draws for the REML engines). Because blocks share both traits and data,
these provide marginal intervals for individual entries rather than
joint draws of the full matrix:

``` r

lo <- apply(fit_reml$corrG_draws, 1:2, quantile, 0.025)
hi <- apply(fit_reml$corrG_draws, 1:2, quantile, 0.975)
data.frame(pair = c("growth12-growth23", "growth34-growth45", "growth12-growth910"),
           estimate = round(c(fit_reml$corrG[1, 2], fit_reml$corrG[3, 4],
                              fit_reml$corrG[1, 9]), 2),
           lower = round(c(lo[1, 2], lo[3, 4], lo[1, 9]), 2),
           upper = round(c(hi[1, 2], hi[3, 4], hi[1, 9]), 2))
#>                 pair estimate lower upper
#> 1  growth12-growth23     0.12 -0.17  0.41
#> 2  growth34-growth45     0.27  0.01  0.55
#> 3 growth12-growth910     0.29 -0.07  0.66
```

The `diagnostics` component lists any subsets that did not converge. For
the REML engines, these represent optima that could not be certified
numerically (in simulations they showed accuracy comparable to certified
blocks). For `stanimal`, they represent blocks with rank-normalised
`split-Rhat` at or above 1.05 or divergent transitions, which should be
inspected. Finally, `E` is the residual covariance (residual covariance
of `Y` after `X`, minus `G` and the nurse covariance) used by the
association scans in the subsequent vignettes.

## The prior of the stanimal blocks

`stanimal` places a scale prior and an LKJ prior on the `G` and `E` of
each subset, and two settings decide what they shrink the estimates
toward. Both go in `engine_args`:

- `prior_basis = "phenotypic"` (the default) applies the priors on the
  principal axes of the phenotypic covariance `P` of the subset, so `G`
  is shrunk toward the shape of `P`. `prior_basis = "traits"` applies
  them on the traits themselves, so the genetic correlations are shrunk
  toward zero.
- `lkj_prior` sets how strong that shrinkage is. The default is 2 on the
  phenotypic basis and 1 (uniform over correlation matrices) on the
  traits.

We compared these priors on 70 simulated populations of 10 traits and
300 individuals (`DEVELOPMENT.md`). The default had a lower error of `G`
than LKJ(1) on the traits in 56 of them, and its 95% intervals covered
the true genetic correlations 95% of the time. It was the worse choice
when a strong axis was present in `E` but not in `G`: it then took part
of the residual correlation for a genetic one, and coverage fell to 90%.
Traits that share an environmental or technical factor may be in this
situation.

The growth traits show how much the choice matters on real data. The
same model, without the nurse, is fitted with the default prior, with a
stronger one, and with LKJ(1) on the traits:

``` r

settings <- list(
  `phenotypic, LKJ 4` = list(prior_basis = "phenotypic", lkj_prior = 4),
  `traits, LKJ 1` = list(prior_basis = "traits", lkj_prior = 1))
prior_fits <- c(
  list(`phenotypic, LKJ 2` = fit_stanimal),
  lapply(settings, function(prior) suppressWarnings(fit_G(
    Y, X = X, A = A, engine = "stanimal", engine_args = c(stan_args, prior),
    cores = cores, seed = 1L, progress = FALSE))))
```

``` r

width <- function(f) mean(upper(apply(f$corrG_draws, 1:2, quantile, 0.975) -
                                  apply(f$corrG_draws, 1:2, quantile, 0.025)))
slope <- function(f) unname(coef(lm(upper(f$corrG) ~ upper(fit_no_nurse$corrG)))[2])
data.frame(
  prior = names(prior_fits),
  blocks_not_mixing = vapply(prior_fits, function(f) f$diagnostics$n_unconverged, numeric(1)),
  max_rhat = round(vapply(prior_fits, function(f) f$diagnostics$max_rhat, numeric(1)), 3),
  mean_abs_corrG = round(vapply(prior_fits, function(f) mean(abs(upper(f$corrG))), numeric(1)), 3),
  slope_on_reml = round(vapply(prior_fits, slope, numeric(1)), 2),
  interval_width = round(vapply(prior_fits, width, numeric(1)), 2),
  row.names = NULL)
#>               prior blocks_not_mixing max_rhat mean_abs_corrG slope_on_reml
#> 1 phenotypic, LKJ 2                 4    1.144          0.160          0.88
#> 2 phenotypic, LKJ 4                 4    1.135          0.156          0.87
#> 3     traits, LKJ 1                 5    1.158          0.176          0.93
#>   interval_width
#> 1           0.39
#> 2           0.38
#> 3           0.39
```

``` r

prior_pairs <- do.call(rbind, lapply(names(prior_fits), function(p)
  data.frame(prior = p, reml = upper(fit_no_nurse$corrG),
             stanimal = upper(prior_fits[[p]]$corrG))))
prior_pairs$prior <- factor(prior_pairs$prior, names(prior_fits))
ggplot(prior_pairs, aes(reml, stanimal)) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  geom_point() + facet_wrap(~ prior) + coord_equal() +
  labs(x = "genetic correlation, reml (without nurse)",
       y = "genetic correlation, stanimal") +
  theme_minimal()
```

![plot of chunk lkj-figure](figures/indri-G-lkj-figure-1.png)

plot of chunk lkj-figure

A regression slope below 1 relative to the REML estimates reflects
shrinkage from the prior. With 1548 mice, the likelihood dominates: the
slope is 0.88 under the default prior, 0.87 with the stronger one and
0.93 with LKJ(1) on the traits, and the mean interval widths are nearly
the same. Some blocks fail to mix under every prior; under the default
they are:

``` r

fit_stanimal$diagnostics$unconverged
#>   block                                  traits     rhat divergences
#> 1    11  growth12, growth34, growth45, growth56 1.076042           0
#> 2    16  growth23, growth45, growth56, growth89 1.144400           0
#> 3    30  growth45, growth67, growth78, growth89 1.097136           0
#> 4    33 growth23, growth45, growth67, growth910 1.124113           0
```

A stronger prior does not reduce their number here, so those blocks
require longer chains, or the REML estimates can be used for those
pairs.

In practice, the following workflow works well with `stanimal`:

1.  Start with the default prior.
2.  Inspect `diagnostics`. If blocks show `split-Rhat` \>= 1.05 or
    divergent transitions, refit with a larger `lkj_prior` or longer
    chains, and check whether mixing improves and how much the estimates
    shift.
3.  Refit with `prior_basis = "traits"`, or compare with the default
    REML engine, which takes seconds. If the genetic correlations change
    by more than their intervals suggest, `G` depends on the prior and
    the data do not settle whether it has the shape of `P`.

## G against the phenotypic covariance

``` r

options(rgl.useNULL = TRUE)
suppressPackageStartupMessages(library(evolqg))
resid <- lm.fit(X, Y)$residuals
P <- crossprod(resid) / (nrow(Y) - ncol(X))
G <- fit_reml$G
data.frame(
  comparison = c("random skewers", "Krzanowski (first 4 PCs)", "Mantel (correlations)"),
  similarity = round(c(RandomSkewers(G, P)[[1]],
                       KrzCor(G, P, ret.dim = 4),
                       MantelCor(cov2cor(G), cov2cor(P), permutations = 999)[[1]]), 2))
#>                 comparison similarity
#> 1           random skewers       0.80
#> 2 Krzanowski (first 4 PCs)       0.64
#> 3    Mantel (correlations)       0.48
integration <- c(G = CalcEigenVar(cov2cor(G)), P = CalcEigenVar(cov2cor(P)))
integration
#>          G          P 
#> 0.16752011 0.01478441
```

`G` and the phenotypic covariance `P` show high similarity in predicted
selection response (random skewers correlation 0.8). However, `G` is
more strongly integrated, with its variance concentrated into fewer
directions (relative eigenvalue variance 0.168 versus 0.015 for `P`),
because residual variation adds variance across more dimensions than the
genetic component alone.

## Reference

Meyer, H. V., Casale, F. P., Stegle, O. and Birney, E. (2018). LiMMBo: a
simple, scalable approach for linear mixed models in high-dimensional
genetic association studies. *bioRxiv*. <https://doi.org/10.1101/255497>
