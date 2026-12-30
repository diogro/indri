# Genome scans for many traits: additive and dominance effects

This vignette scans the genome of the LG/SM F3 mice for loci affecting
nine weekly weight gains using joint multi-trait tests, single-trait
tests, and dominance models. It reuses the `G` and `E` matrices
estimated in *Estimating G for many traits*, and the results shown here
are precomputed.

## Setup

``` r

# The data every vignette uses: the nine weekly weight gains of the LG/SM F3
# mice, with the fixed effects of the original analyses.
library(indri)
traits <- lgsm_traits$growth
d <- lgsm_f3[lgsm_f3$ID %in% rownames(lgsm_genotypes$A), ]
d <- d[stats::complete.cases(d[c(traits, "LSB", "LSW")]), ]
Y <- as.matrix(d[traits])
rownames(Y) <- d$ID
X <- stats::model.matrix(~ SEX + factor(COHORT) + LSB + LSW, d)
rownames(X) <- d$ID
A <- lgsm_A[rownames(Y), rownames(Y)]
dosage <- lgsm_genotypes$A[rownames(Y), ] + 1
info <- transform(lgsm_markers, pos = cM)
cores <- as.integer(Sys.getenv("INDRI_VIGNETTE_CORES", "2"))
dir.create("cache", showWarnings = FALSE)
```

``` r

fit <- if (file.exists("cache/fit_reml.rds")) readRDS("cache/fit_reml.rds") else
  fit_G(Y, X = X, A = A, engine = "reml", cores = cores, seed = 1L,
        progress = FALSE)
c(mice = nrow(Y), traits = ncol(Y), markers = ncol(dosage))
#>    mice  traits markers 
#>    1548       9     353
```

The genotype matrix equals the additive coding of `lgsm_genotypes` plus
one, representing 0, 1, and 2 copies of one parental allele. The `info`
data frame places the 353 markers on the genetic map in centimorgans
(cM).

## The multi-trait scan

Each marker is tested jointly against all nine traits in a linear mixed
model whose covariance matrix combines `G`, `E`, and the relationship
matrix `A`:

``` r

multi <- indri_gwas(Y, dosage, fit = fit, A = A, X = X, snp_info = info)
multi
#> indri association scan: multi-trait LMM 
#>   353 SNPs, 9 traits, 1548 individuals
#>   null variance ratio delta: 0.998
#>   smallest p-value: 5.09e-20
summary(multi, n = 8)
#> indri association scan: multi-trait LMM 
#>   353 SNPs tested
#>   genomic inflation (lambda_gc): 2.319
#> 
#> smallest p-values:
#>            snp chrom    cM        bp   pos    pvalue
#>      rs3683030     7 39.86  92968513 39.86 5.089e-20
#>     rs13479385     7 38.13  87009942 38.13 6.173e-19
#>      rs3722157     6 58.30 122444202 58.30 1.936e-18
#>      rs6199136     6 70.18 140483280 70.18 8.704e-18
#>     rs13479024     6 62.19 127614936 62.19 3.492e-17
#>      rs6339546     6 64.45 133981207 64.45 1.633e-16
#>  gnf07.056.997     7 27.70  56324216 27.70 5.486e-16
#>    mCV23042866     6 54.62 117194262 54.62 5.815e-16
```

`delta` is the variance ratio between `E` and `G` re-estimated under the
null model. Its value of 0.998 indicates that the `G` and `E` estimated
by [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) match
the covariance structure of the scanned data. The genomic inflation
factor `lambda_gc`, which compares the median test statistic with its
null expectation, is 2.32. In an F3 intercross between lines divergently
selected for body size, high inflation is expected because polygenic
differences span every chromosome and long-range linkage disequilibrium
links most markers to causal regions. Calibration of these tests on
simulated null markers is documented in `DEVELOPMENT.md`.

``` r

threshold <- 0.05 / ncol(dosage)
plot(multi, threshold = threshold)
```

![plot of chunk multi-plot](figures/indri-gwas-multi-plot-1.png)

plot of chunk multi-plot

The dashed line marks the Bonferroni threshold across 353 markers.
Because of extensive linkage disequilibrium in an F3 population, each
QTL produces a broad peak spanning multiple adjacent markers, so
associations correspond to genomic regions rather than isolated SNPs.

## Trait by trait

``` r

single <- indri_gwas(Y, dosage, A = A, X = X, snp_info = info,
                     mode = "single_trait", adjust = "effective")
single$n_tests
#> [1] 8.741756
plot(single, threshold = threshold)
```

![plot of chunk single](figures/indri-gwas-single-1.png)

plot of chunk single

Single-trait p-values are adjusted using the effective number of
independent traits (Galwey 2009), computed from the residual
correlations after accounting for the fixed effects. The Manhattan plot
shows each marker’s smallest adjusted p-value across the nine traits.

``` r

hits <- data.frame(
  multi_trait = sum(multi$pvalues <= threshold),
  single_trait = sum(apply(single$pvalues_adjust, 1, min) <= threshold),
  both = sum(multi$pvalues <= threshold &
               apply(single$pvalues_adjust, 1, min) <= threshold))
hits
#>   multi_trait single_trait both
#> 1          78           49   44
```

At the Bonferroni threshold, the joint test identifies 78 markers and
the adjusted single-trait tests identify 49, with 44 shared between
them. The joint test has higher power when a locus exerts modest effects
across multiple traits, whereas single-trait tests are favoured when an
effect is restricted to a single trait. In simulations reported in
`DEVELOPMENT.md`, the joint test was more powerful across most effect
patterns, with the largest advantage when locus effects oppose the
residual or genetic correlations among traits.

## Empirical thresholds

Permuting genotypes across mice yields empirical p-values and a
permutation-based estimate of the false discovery rate:

``` r

perm <- indri_gwas(Y, dosage, fit = fit, A = A, X = X, snp_info = info,
                   n_permutations = 999L, fdr = 0.05, seed = 1L, cores = cores)
perm$fdr_threshold
#> [1] 0.02617614
sum(perm$qvalues_empirical <= 0.05)
#> [1] 182
```

At a 5% false discovery rate, 182 of the 353 markers exceed the
threshold, again reflecting extensive linkage around QTLs in the F3
cross. Because permuting genotypes across individuals disrupts pedigree
relationships, empirical p-values should be treated as a diagnostic
reference alongside the mixed-model analytic p-values.

## Dominance

In an F3 cross, the three genotype classes occur at expected frequencies
of 1/4, 1/2, and 1/4 at every marker, making dominance estimable across
the genome:

``` r

dom <- indri_gwas(Y, dosage, fit = fit, A = A, X = X, snp_info = info,
                  dominance = TRUE)
c(estimable = sum(dom$dominance_estimable),
  dominance_hits = sum(dom$pvalues_dominance <= threshold, na.rm = TRUE))
#>      estimable dominance_hits 
#>            353              1
plot(dom, which = "dominance", threshold = threshold)
```

![plot of chunk dominance](figures/indri-gwas-dominance-1.png)

plot of chunk dominance

Only 1 marker passes the Bonferroni threshold for dominance conditional
on the additive effect. When `dominance = TRUE`, `pvalues` stores the
joint additive-plus-dominance test and `pvalues_dominance` tests the
dominance deviation given the additive effect. The additive effect `a`
is half the difference between homozygotes, and `d` is the deviation of
the heterozygote from the homozygote midpoint.

## Effects across the growth curve

The figure below shows the additive and dominance effect profiles across
all nine weekly intervals at the strongest marker on each chromosome
exceeding the Bonferroni threshold:

``` r

best <- tapply(seq_along(dom$pvalues), info$chrom, function(i)
  i[which.min(dom$pvalues[i])])
best <- best[dom$pvalues[best] <= threshold]
effects <- do.call(rbind, lapply(best, function(j) rbind(
  data.frame(marker = info$snp[j], chrom = info$chrom[j], effect = "a",
             week = seq_along(traits), value = dom$a[j, ]),
  data.frame(marker = info$snp[j], chrom = info$chrom[j], effect = "d",
             week = seq_along(traits), value = dom$d[j, ]))))
effects$label <- paste0("chr ", effects$chrom, " (", effects$marker, ")")
library(ggplot2)
ggplot(effects, aes(week, value, colour = effect)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_line() + geom_point(size = 1) +
  facet_wrap(~ label) +
  labs(x = "growth interval (week k to k + 1)", y = "effect (grams)") +
  theme_minimal()
```

![plot of chunk effects](figures/indri-gwas-effects-1.png)

plot of chunk effects

Some loci show additive effects concentrated in early weeks while others
act primarily in later weeks, matching the separation of early- and
late-growth QTLs reported for the first seven intervals by Melo, Marroig
and Wolf (2019).

## References

Galwey, N. W. (2009). A new measure of the effective number of tests.
*Genetic Epidemiology* 33, 559-568.

Melo, D., Marroig, G. and Wolf, J. B. (2019). Genomic perspective on
multivariate variation, pleiotropy, and evolution. *Journal of Heredity*
110, 479-493. <https://doi.org/10.1093/jhered/esz011>
