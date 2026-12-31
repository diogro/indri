# Genotype-by-environment scans: loci acting differently in each sex

This vignette examines whether genetic loci affect mouse growth
differently in males and females. Treating sex as the environment, it
estimates the genetic covariance of growth within and between sexes and
runs genotype-by-sex interaction scans under two background covariance
models. It builds on *Estimating G for many traits* and *Genome scans
for many traits*, and the results shown here are precomputed.

**Experimental status.** Both
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
and environment-specific interaction scans are currently experimental.
In simulations,
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
underestimates cross-environment genetic correlations when the true
correlation is high (producing estimates near 0.85 when the truth is 1,
while remaining approximately unbiased near 0.5). Interaction scans
using this estimate are correspondingly mildly conservative, with
slightly reduced power under a null background without G×E.

## Setup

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

fit <- if (file.exists("cache/fit_reml.rds")) readRDS("cache/fit_reml.rds") else
  fit_G(Y, X = X, A = A, engine = "reml", cores = cores, seed = 1L,
        progress = FALSE, random = list(nurse = nurse))
table(d$SEX)
#> 
#>   F   M 
#> 739 809
table(tapply(d$SEX, d$FAMILY, function(s) length(unique(s))))
#> 
#>   1   2 
#>   8 187
```

Nearly all families contain mice of both sexes, providing the cross-sex
relatives required to estimate genetic covariances between males and
females.

## Genetic covariance within and between the sexes

[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
uses a character-state formulation in which each trait-by-sex
combination is treated as a distinct trait (`growth12:F` is observed
only in females and `growth12:M` only in males). The resulting `G`
matrix contains genetic covariances both within and between sexes.
Because sex differences in means are absorbed into the state-specific
intercepts, the sex column is dropped from `X`. No individual is
observed in both sexes, a missing-data pattern not yet supported by the
default `"reml"` engine, so
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
uses `sommer`. The nurse enters as in
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md), with a
covariance over the same eighteen states, because a female’s litter
includes both sexes:

``` r

X_env <- X[, colnames(X) != "SEXM"]
fit_env <- fit_G_env(Y, env = d$SEX, X = X_env, A = A, cores = cores,
                     random = list(nurse = nurse), seed = 1L, progress = FALSE)
fit_env
#> indri environment-specific G (experimental): 9 traits in 2 environments ( F, M )
#> genetic correlation of each trait between environments:
#>             F-M
#> growth12  0.812
#> growth23  0.967
#> growth34  0.625
#> growth45  0.924
#> growth56  0.583
#> growth67  0.870
#> growth78  0.411
#> growth89  0.544
#> growth910 0.782
```

Like [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md),
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
fits overlapping subsets and reassembles them, but uses trait-paired
blocks: one block per pair of traits, containing both traits in both
sexes. For nine traits, this produces 36 four-state blocks:

``` r

dim(fit_env$fit$subsets)
#> [1] 36  4
fit_env$states[fit_env$fit$subsets[1, ]]
#> [1] "growth12:F" "growth23:F" "growth12:M" "growth23:M"
```

Under this design, every cross-sex covariance is estimated in every
block containing that trait, alongside the trait’s variance in each sex.
The standard subset design of
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) (selected
with `min_cooccurrence = 1`) mixes the eighteen states indiscriminately,
so most blocks contain a trait in only one sex. As a result, the
relatively few cross-sex covariance estimates are outnumbered during
assembly and pulled toward zero by the positive semi-definite
projection. In simulations (`DEVELOPMENT.md`), the standard subset
design produced cross-sex correlations of 0.67-0.77 when the true
correlation was 1, compared with 0.84-0.85 for trait-paired blocks.
Comparing both designs on the mouse growth data yields:

``` r

fit_usual_subsets <- fit_G_env(Y, env = d$SEX, X = X_env, A = A,
                               min_cooccurrence = 1L, cores = cores,
                               random = list(nurse = nurse), seed = 1L, progress = FALSE)
round(cbind(paired = fit_env$corr_between[, 1],
            usual = fit_usual_subsets$corr_between[, 1]), 2)
#>           paired usual
#> growth12    0.81  0.58
#> growth23    0.97  0.91
#> growth34    0.63  0.61
#> growth45    0.92  0.91
#> growth56    0.58  0.57
#> growth67    0.87  0.78
#> growth78    0.41  0.33
#> growth89    0.54  0.40
#> growth910   0.78  0.61
```

The trait-paired estimates are higher for all nine traits, by up to
0.23, in the direction expected from the simulations. Because the
downward bias of the standard design increases with trait count in
simulations (0.77 at 10 traits and 0.67 at 30 traits for a true
correlation of 1), trait-paired blocking becomes increasingly important
for larger trait sets.

`corr_between` reports each trait’s genetic correlation between the
sexes. A value of 1 indicates identical genetic effects in males and
females, whereas values below 1 indicate genotype-by-sex interaction in
the polygenic background. Estimates here range from 0.41 to 0.97.
Accounting for the downward bias of roughly 15% near a true correlation
of 1, values around 0.85 remain compatible with no interaction, while
the lowest estimates provide stronger evidence of sex-specific genetic
architecture.

``` r

round(sqrt(diag(fit_env$G)), 2)
#>  growth12:F  growth23:F  growth34:F  growth45:F  growth56:F  growth67:F 
#>        0.32        0.72        0.80        0.65        0.34        0.44 
#>  growth78:F  growth89:F growth910:F  growth12:M  growth23:M  growth34:M 
#>        0.46        0.59        0.44        0.39        0.73        0.82 
#>  growth45:M  growth56:M  growth67:M  growth78:M  growth89:M growth910:M 
#>        0.94        0.83        0.63        0.39        0.40        0.55
```

## Why the background matters for an interaction scan

An interaction scan tests whether each marker’s effect differs between
sexes. If the polygenic background itself contains genotype-by-sex
interaction that is omitted from the scan’s covariance matrix, markers
tagging relatedness absorb part of that background variance, inflating
the interaction test statistic. In simulations (`DEVELOPMENT.md`), a
true cross-sex genetic correlation of 0.5 raised the genomic inflation
factor of the interaction test to roughly 1.14 under the standard
covariance model, whereas using the environment-specific covariance from
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
lowered inflation to 0.96-0.99 across 10 and 30 traits. When the
simulated background had no interaction, the environment-specific scan
yielded inflation factors of 0.91-0.95, reflecting mild conservatism
caused by the slight downward bias in cross-sex correlations and
estimation noise in `G` at larger trait counts. Scans using the true
covariance matrix were calibrated in both scenarios.

## Two scans

The code below compares the standard background (`G`, the nurse
covariance and `E` from
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md)) with the
environment-specific background from
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md),
setting `gxe = "SEXM"` so each marker’s dosage interacts with the male
indicator. Note that if `dominance = TRUE` is also requested, dominance
enters these scans as a main effect only.

``` r

usual <- indri_gwas(Y, dosage, fit = fit, A = A, X = X, snp_info = info,
                    random = list(nurse = nurse), gxe = "SEXM", cores = cores)
time_env <- system.time(
  by_sex <- indri_gwas(Y, dosage, fit = fit_env, A = A, X = X,
                       snp_info = info, random = list(nurse = nurse),
                       gxe = "SEXM", cores = cores))
lambda <- function(p, df) qchisq(median(p, na.rm = TRUE), df, lower.tail = FALSE) /
  qchisq(0.5, df, lower.tail = FALSE)
data.frame(background = c("usual", "environment-specific"),
           lambda_interaction = round(c(lambda(usual$pvalues_gxe, ncol(Y)),
                                        lambda(by_sex$pvalues_gxe, ncol(Y))), 3),
           delta = round(c(usual$delta, by_sex$delta), 2))
#>             background lambda_interaction delta
#> 1                usual              1.468  0.99
#> 2 environment-specific              1.147  1.01
time_env[["elapsed"]]
#> [1] 6.945
```

`pvalues_gxe` tests the interaction conditional on the marker’s main
effect with nine degrees of freedom (one per trait), while `pvalues`
tests the main effect and interaction jointly.

``` r

threshold <- 0.05 / ncol(dosage)
plot(by_sex, which = "gxe", threshold = threshold)
```

![plot of chunk gxe-plot](figures/indri-gxe-gxe-plot-1.png)

plot of chunk gxe-plot

``` r

gxe_hits <- c(usual = sum(usual$pvalues_gxe <= threshold, na.rm = TRUE),
              environment_specific = sum(by_sex$pvalues_gxe <= threshold,
                                         na.rm = TRUE))
gxe_hits
#>                usual environment_specific 
#>                    0                    0
```

The interaction test statistics show inflation under both backgrounds
(genomic inflation 1.47 with the standard background and 1.15 with the
environment-specific background), with the environment-specific model
removing part of the inflation as observed in simulations. Residual
inflation may reflect polygenic genotype-by-sex interaction distributed
across linked loci or unmodelled terms such as sex-specific maternal
effects. Neither scan produces any Bonferroni-significant markers (0 and
0), so these data provide no strong evidence for single loci with
sex-specific effects.

## Sex-specific effects

In this parameterisation, `a` gives a marker’s effect in the reference
group (`SEXM = 0`, females), and `a + gxe` gives its effect in males.
The plot below shows the two profiles at the marker with the smallest
(non-significant) interaction p-value:

``` r

j <- which.min(by_sex$pvalues_gxe)
effects <- rbind(
  data.frame(sex = "female", week = seq_along(traits), effect = by_sex$a[j, ]),
  data.frame(sex = "male", week = seq_along(traits),
             effect = by_sex$a[j, ] + by_sex$gxe[j, , "SEXM"]))
library(ggplot2)
ggplot(effects, aes(week, effect, colour = sex)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_line() + geom_point() +
  labs(title = paste0(info$snp[j], " (chromosome ", info$chrom[j], ")"),
       x = "growth interval (week k to k + 1)",
       y = "additive effect (grams)") +
  theme_minimal()
```

![plot of chunk sex-effects](figures/indri-gxe-sex-effects-1.png)

plot of chunk sex-effects

## Cost

Because the environment-specific covariance does not factor as a single
Kronecker product, the scan cannot reuse the single eigendecomposition
of the standard model. Instead, it computes a generalised
eigendecomposition once per connected group of mice that are related or
share a nurse. This remains fast for family-structured designs such as
the LG/SM cross (taking seconds here), but becomes substantially more
expensive for a dense genomic relationship matrix.
