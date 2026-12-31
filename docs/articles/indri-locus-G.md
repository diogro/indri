# G from locus effects

[`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md)
maps the additive and dominance effects of QTLs to the genetic
covariance matrices they imply (Melo, Marroig and Wolf 2019), allowing
comparison between mapped-locus covariance and the total polygenic `G`.
This vignette applies the function to the loci identified in *Genome
scans for many traits* and compares the resulting matrix with the
polygenic `G` from *Estimating G for many traits*, both estimated with
the nurse as a random effect. The results shown here are precomputed.

## The idea

A locus with allele frequency `p` (`q = 1 - p`), additive effect vector
`a`, and dominance effect vector `d` across traits contributes
`2pq α α'` to the additive covariance matrix `G`, where
`α = a + (q - p) d` is the average effect of allele substitution, and
`(2pq)² d d'` to the dominance covariance matrix `D`. When loci are in
linkage disequilibrium, pairwise cross terms are added to the sum to
obtain the total implied `G` and `D`.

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
dom <- if (file.exists("cache/scan_dominance.rds")) readRDS("cache/scan_dominance.rds") else
  indri_gwas(Y, dosage, fit = fit, A = A, X = X, snp_info = info,
             random = list(nurse = nurse), dominance = TRUE)
```

## Choosing the loci

Because markers in an F3 cross are strongly linked, neighbouring
significant markers largely reflect the same QTL. Retaining every
significant marker would count each QTL multiple times; selecting the
single strongest marker on each chromosome with a Bonferroni-significant
signal avoids that duplication:

``` r

threshold <- 0.05 / ncol(dosage)
best <- tapply(seq_along(dom$pvalues), info$chrom, function(i)
  i[which.min(dom$pvalues[i])])
loci <- info$snp[best[dom$pvalues[best] <= threshold]]
loci
#>  [1] "rs3688042"   "mCV23002990" "rs13477831"  "rs6377710"   "rs3722157"  
#>  [6] "rs3683030"   "rs6410533"   "rs13480678"  "rs3661657"   "rs3679276"  
#> [11] "rs6352085"
```

## G and D from those loci

``` r

locus <- indri_locus_G(dom$a[loci, , drop = FALSE], dom$d[loci, , drop = FALSE], genotypes = dosage)
round(sqrt(diag(locus$G)), 3)
#>  growth12  growth23  growth34  growth45  growth56  growth67  growth78  growth89 
#>     0.137     0.241     0.408     0.359     0.251     0.232     0.139     0.168 
#> growth910 
#>     0.161
round(cov2cor(locus$G), 2)
#>           growth12 growth23 growth34 growth45 growth56 growth67 growth78
#> growth12      1.00     0.31     0.38    -0.06    -0.06    -0.18    -0.07
#> growth23      0.31     1.00     0.81     0.12     0.41     0.30     0.36
#> growth34      0.38     0.81     1.00     0.49     0.64     0.51     0.52
#> growth45     -0.06     0.12     0.49     1.00     0.85     0.62     0.46
#> growth56     -0.06     0.41     0.64     0.85     1.00     0.81     0.60
#> growth67     -0.18     0.30     0.51     0.62     0.81     1.00     0.89
#> growth78     -0.07     0.36     0.52     0.46     0.60     0.89     1.00
#> growth89      0.05     0.25     0.39     0.30     0.52     0.85     0.81
#> growth910    -0.23    -0.09    -0.12    -0.05     0.22     0.63     0.57
#>           growth89 growth910
#> growth12      0.05     -0.23
#> growth23      0.25     -0.09
#> growth34      0.39     -0.12
#> growth45      0.30     -0.05
#> growth56      0.52      0.22
#> growth67      0.85      0.63
#> growth78      0.81      0.57
#> growth89      1.00      0.80
#> growth910     0.80      1.00
```

Allele frequencies and pairwise linkage disequilibrium among the
selected loci are estimated directly from the genotype matrix
(`ld = TRUE`, the default), accounting for correlations between loci on
the same chromosome.

The diagonal ratios below show the share of each trait’s polygenic
genetic variance explained by these loci:

``` r

share <- diag(locus$G) / diag(fit$G)
round(share, 2)
#>  growth12  growth23  growth34  growth45  growth56  growth67  growth78  growth89 
#>      0.16      0.12      0.31      0.21      0.22      0.20      0.15      0.16 
#> growth910 
#>      0.11
```

Together, the 11 loci account for 11 to 31% of the genetic variance per
trait, leaving the remainder to smaller-effect loci below the mapping
threshold. Their genetic correlations are on average slightly higher
than the polygenic estimates (mean 0.38 against 0.32). They are
strongest between adjacent weeks, where the same loci act, and near zero
or negative between early and late growth.

## Comparing with the polygenic G

``` r

options(rgl.useNULL = TRUE)
suppressPackageStartupMessages(library(evolqg))
compare <- function(x, y) c(
  random_skewers = RandomSkewers(x, y)[[1]],
  krzanowski = unname(KrzCor(x, y, ret.dim = 4)),
  correlation_of_entries = cor(cov2cor(x)[upper.tri(x)], cov2cor(y)[upper.tri(y)]))
round(rbind(`loci G vs polygenic G` = compare(locus$G, fit$G),
            `loci D vs loci G` = compare(locus$D + diag(1e-8, nrow(locus$D)), locus$G)), 2)
#>                       random_skewers krzanowski correlation_of_entries
#> loci G vs polygenic G           0.87       0.74                   0.61
#> loci D vs loci G                0.53       0.56                   0.31
```

Random skewers measures the similarity in predicted responses to random
selection gradients, and Krzanowski’s statistic compares the subspaces
spanned by the first four principal components. The locus-based `G`
predicts selection responses similar to those of the polygenic `G`
(random skewers correlation 0.87), indicating that the mapped loci
capture the main directions of genetic covariance, although they explain
a small part of the genetic variance.

``` r

library(ggplot2)
entries <- data.frame(polygenic = cov2cor(fit$G)[upper.tri(fit$G)],
                      loci = cov2cor(locus$G)[upper.tri(locus$G)])
ggplot(entries, aes(polygenic, loci)) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  geom_point() + coord_equal() +
  labs(x = "genetic correlation, polygenic G (fit_G)",
       y = "genetic correlation implied by the loci") +
  theme_minimal()
```

![plot of chunk
compare-figure](figures/indri-locus-G-compare-figure-1.png)

plot of chunk compare-figure

## With and without linkage disequilibrium

``` r

no_ld <- indri_locus_G(dom$a[loci, , drop = FALSE], dom$d[loci, , drop = FALSE], genotypes = dosage, ld = FALSE)
round(c(with_ld = sum(diag(locus$G)), without_ld = sum(diag(no_ld$G))), 4)
#>    with_ld without_ld 
#>     0.5628     0.5383
```

Total additive genetic variance summed across the nine traits is 0.563
when linkage disequilibrium among the 11 loci is included, compared with
0.538 under linkage equilibrium, reflecting small net positive LD
covariances across the selected markers.

## Effects from other software

[`indri_locus_G()`](https://diogro.github.io/indri/reference/indri_locus_G.md)
accepts effect tables from any mapping tool, supplied as a matrix or a
data frame containing a marker-name column, with traits arranged in
columns or (using `traits_in = "rows"`) in rows. Effects must match the
conventions documented on the help page: the effect allele must be the
allele counted in `genotypes`, `d` must be the heterozygote deviation
from the homozygote midpoint, and effects must be expressed in the trait
units.

``` r

effects <- data.frame(marker = loci, dom$a[loci, , drop = FALSE])   # as another tool might give
other <- indri_locus_G(effects, genotypes = dosage)
all.equal(other$G, indri_locus_G(dom$a[loci, , drop = FALSE], genotypes = dosage)$G)
#> [1] TRUE
```

## Caveats

- Effect estimates from a single-marker scan are marginal and, when
  selected for statistical significance, biased upward (winner’s curse).
  Joint multi-locus models, as used in the original analysis, yield less
  biased estimates.
- Mapping captures primarily large-effect loci; the remaining polygenic
  variance arises from smaller-effect loci distributed across the
  genome.

## Reference

Melo, D., Marroig, G. and Wolf, J. B. (2019). Genomic perspective on
multivariate variation, pleiotropy, and evolution. *Journal of Heredity*
110, 479-493. <https://doi.org/10.1093/jhered/esz011>
