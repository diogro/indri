# Epistasis: interactions between pairs of loci

Two loci interact, or show epistasis, when the effect of a genotype at
one locus depends on the genotype at the other. In this vignette we scan
pairs of markers for interactions that affect nine weekly weight gains
in the LG/SM F3 mice, using
[`indri_epistasis()`](https://diogro.github.io/indri/reference/indri_epistasis.md).
We first test the main QTL against the rest of the genome and then test
all pairs of markers. We then simulate an interaction to show how a true
one appears in the results, and simulate the main source of false
positives, which is a QTL with dominance between two linked markers. The
vignette builds on *Genome scans for many traits*, and the results shown
here are precomputed.

**Experimental status.**
[`indri_epistasis()`](https://diogro.github.io/indri/reference/indri_epistasis.md)
is new and its arguments may change. It does not take fits from
[`fit_G_env()`](https://diogro.github.io/indri/reference/fit_G_env.md)
yet.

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

library(ggplot2)
fit <- if (file.exists("cache/fit_reml.rds")) readRDS("cache/fit_reml.rds") else
  fit_G(Y, X = X, A = A, engine = "reml", cores = cores, seed = 1L,
        progress = FALSE, random = list(nurse = nurse))
c(mice = nrow(Y), traits = ncol(Y), markers = ncol(dosage))
#>    mice  traits markers 
#>    1548       9     353
```

## Cross-fostering

Many pups of this cross were raised by a female other than their mother.

``` r

dam <- as.character(d$Dam)
split <- tapply(nurse, d$FAMILY, function(n) length(unique(n)) > 1)
c(nurses = length(unique(nurse)), families = length(split),
  `families with two or more nurses` = sum(split),
  `fostered pups (%)` = round(100 * mean(nurse != dam), 1))
#>                           nurses                         families 
#>                            198.0                            195.0 
#> families with two or more nurses                fostered pups (%) 
#>                            166.0                             39.5
```

Most families are divided between nurses, so the data can separate the
effect of the nurse from the genetic resemblance of full sibs. We
therefore include the nurse as a random effect with its own covariance
among the traits, both in
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md) and in
the scans. The next table compares this fit with one that ignores the
nurse.

``` r

ignored <- fit_G(Y, X = X, A = A, engine = "reml", cores = cores, seed = 1L,
                 progress = FALSE)
nurse_G <- fit$random$nurse
total <- diag(fit$G) + diag(nurse_G) + diag(fit$E)
round(rbind(
  `heritability, nurse ignored` = diag(ignored$G) / (diag(ignored$G) + diag(ignored$E)),
  heritability = diag(fit$G) / total,
  `nurse share` = diag(nurse_G) / total), 2)
#>                             growth12 growth23 growth34 growth45 growth56 growth67 growth78
#> heritability, nurse ignored     0.57     0.97     0.48     0.79     0.43     0.48     0.36
#> heritability                    0.24     0.63     0.40     0.48     0.30     0.34     0.17
#> nurse share                     0.38     0.27     0.08     0.21     0.10     0.10     0.13
#>                             growth89 growth910
#> heritability, nurse ignored     0.36      0.31
#> heritability                    0.21      0.24
#> nurse share                     0.10      0.05
```

The nurse accounts for 38% of the variance of the first weight gain and
for less in most later ones. Ignoring it raises the estimated
heritability of every trait, by up to 0.35, because littermates raised
by the same nurse resemble each other for both reasons.

## The model

For each pair of markers we fit the additive effects (`a1`, `a2`) and
the dominance effects (`d1`, `d2`) of both, and test the four products
of these terms.

| term | interaction                                                    |
|------|----------------------------------------------------------------|
| `aa` | additive by additive                                           |
| `ad` | additive effect of the first marker by dominance of the second |
| `da` | dominance of the first marker by additive effect of the second |
| `dd` | dominance by dominance                                         |

The joint test (`p_joint`) asks whether any of the four interactions
affects any of the traits, which gives it 4 degrees of freedom per
trait. The other four p-values test one interaction given the other
three, with one degree of freedom per trait. The background is the mixed
model of
[`indri_gwas()`](https://diogro.github.io/indri/reference/indri_gwas.md),
that is, the genetic covariance `G` among relatives, the covariance
among mice raised by the same nurse, and the residual covariance `E`,
all from [`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md).

The terms are coded so that they are uncorrelated when the two markers
are in linkage equilibrium (Álvarez-Castro and Carlborg 2007). The
additive term is the centred number of alleles, and the dominance term
is the heterozygote indicator after removing its regression on the
number of alleles. Without this coding, an interaction of one type would
also appear as another. As a consequence, the additive coefficients are
average effects of an allele in this sample, and they differ from the
`a` of `indri_gwas(dominance = TRUE)`, which is half the difference
between homozygotes.

## Known QTL against the genome

Testing a few loci against the genome needs far fewer tests than
scanning all pairs. We take the strongest marker on each chromosome that
passes the Bonferroni threshold of the single-locus scan.

``` r

single <- indri_gwas(Y, dosage, fit = fit, A = A, X = X, snp_info = info,
                     random = list(nurse = nurse), dominance = TRUE,
                     cores = cores)
best <- tapply(seq_along(single$pvalues), info$chrom, function(i)
  i[which.min(single$pvalues[i])])
hits <- info$snp[best[single$pvalues[best] <= 0.05 / ncol(dosage)]]
hits
#>  [1] "rs3688042"   "mCV23002990" "rs13477831"  "rs6377710"   "rs3722157"   "rs3683030"  
#>  [7] "rs6410533"   "rs13480678"  "rs3661657"   "rs3679276"   "rs6352085"
```

``` r

known <- indri_epistasis(Y, dosage, fit = fit, A = A, X = X, snps = hits,
                         snp_info = info, random = list(nurse = nurse),
                         cores = cores)
print(known, n = 5)
#> indri scan for epistasis: multi-trait (exact) 
#>   3,601 pairs tested, 9 traits, 1548 individuals
#>   extra random effects: nurse 
#>   left out: pairs on the same chromosome 
#>   genomic inflation: joint 1.024, aa 1.037, ad 1.036, da 1.004, dd 1.003 
#>   50 with a p-value <= 0.00278; Bonferroni for one test: 1.39e-05
#> 
#>        snp1           snp2       r2 min_cell n_terms  p_joint     p_aa     p_ad     p_da
#>   rs6352085      rs6263380 8.22e-05       79       4 0.000261 0.000416 0.407233 0.028068
#>  rs13480678      rs3661631 1.68e-03       72       4 0.000290 0.041673 0.829166 0.003520
#>   rs6352085 CEL-6_10519419 8.18e-03       73       4 0.000862 0.273317 0.000175 0.019249
#>   rs6410533     rs13478051 8.42e-05       85       4 0.001063 0.004686 0.098929 0.236609
#>   rs3722157     rs13477178 7.72e-05       81       4 0.001085 0.017152 0.233396 0.000117
#>     p_dd
#>  0.05806
#>  0.00177
#>  0.67872
#>  0.04134
#>  0.95068
#>   ... 45 more
```

Because we pass `snp_info`, pairs of markers on the same chromosome are
left out, for the reason given in the section on linked markers. By
default the scan returns the pairs in which any of the five p-values is
below 10 divided by the number of pairs, so a scan without any epistasis
still returns about ten pairs per test. **A returned pair is therefore
not a significant pair.**

The smallest joint p-value is 2.6 × 10⁻⁴, above the Bonferroni threshold
of 1.4 × 10⁻⁵ for 3,601 pairs. We find no evidence that the 11 main QTL
interact with other loci.

## All pairs of markers

Epistasis does not require either locus to have an effect of its own, so
we also test all pairs on different chromosomes.

``` r

all <- indri_epistasis(Y, dosage, fit = fit, A = A, X = X, snp_info = info,
                       random = list(nurse = nurse), cores = cores)
print(all, n = 5)
#> indri scan for epistasis: multi-trait (exact) 
#>   58,720 pairs tested, 9 traits, 1548 individuals
#>   extra random effects: nurse 
#>   left out: pairs on the same chromosome 
#>   genomic inflation: joint 1.033, aa 1.036, ad 1.012, da 1.009, dd 1.005 
#>   85 with a p-value <= 0.00017; Bonferroni for one test: 8.51e-07
#> 
#>        snp1       snp2       r2 min_cell n_terms  p_joint     p_aa     p_ad     p_da    p_dd
#>   rs6303304  rs3724116 2.73e-04       91       4 1.09e-05 6.92e-05 0.002530 0.797477 0.03920
#>  rs13476790  rs3724116 2.09e-03       87       4 1.14e-05 3.91e-06 0.037754 0.471852 0.08410
#>   rs3701696  rs3724116 2.82e-03       86       4 1.42e-05 5.56e-04 0.000227 0.692297 0.05959
#>   rs6199136 rs13479342 2.72e-04       83       4 1.67e-05 3.36e-01 0.000222 0.000635 0.28414
#>   rs6303304  rs3661631 8.62e-05       93       4 1.99e-05 3.79e-04 0.005661 0.831469 0.00769
#>   ... 80 more
```

The genomic inflation factors compare the median test statistic with its
expectation without epistasis. They are close to 1 for the five tests
(1.01 to 1.04), which indicates that the background model is adequate
for most pairs.

### A threshold from simulated traits

The Bonferroni threshold treats the 58,720 pairs as independent, but
neighbouring markers in an F3 are strongly correlated, so it could be
too strict. We check it with traits simulated under the fitted model,
that is, with the estimated `G`, nurse covariance and `E`, and no
epistasis. We scan each simulated data set and keep its smallest
p-values. Permuting the genotypes would not serve here, because it also
removes the main effects and the relationship between genotypes and
pedigree. The approximate screen (`method = "screen"`) makes this
affordable, and the p-values it returns are still exact.

``` r

R_A <- chol(A)
nurse_of <- match(nurse, unique(nurse))
# square root of a covariance matrix, which may be singular
root <- function(V) with(eigen(V, TRUE), t(vectors) * sqrt(pmax(values, 0)))
simulate_traits <- function() {
  noise <- function(n = nrow(Y)) matrix(rnorm(n * ncol(Y)), n)
  y <- t(R_A) %*% noise() %*% root(fit$G) + noise() %*% root(fit$E) +
    (noise(max(nurse_of)) %*% root(nurse_G))[nurse_of, ]
  dimnames(y) <- dimnames(Y)
  y
}
tests <- c("p_joint", "p_aa", "p_ad", "p_da", "p_dd")
smallest <- function(scan) sapply(scan$pairs[tests], min, na.rm = TRUE)
# n simulated data sets, in parallel processes, each with its own seed
replicates <- function(n, one) simplify2array(parallel::mclapply(
  seq_len(n), function(i) { set.seed(i); one() }, mc.cores = cores))
```

``` r

null <- replicates(500, function() smallest(
  indri_epistasis(simulate_traits(), dosage, fit = fit, A = A, X = X,
                  snp_info = info, random = list(nurse = nurse),
                  method = "screen")))
threshold <- apply(null, 1, quantile, 0.05)
genomewide <- data.frame(
  observed = smallest(all), threshold = threshold,
  p_genomewide = (rowSums(null <= smallest(all)) + 1) / (ncol(null) + 1))
signif(genomewide, 2)
#>         observed threshold p_genomewide
#> p_joint  1.1e-05   9.3e-07        0.410
#> p_aa     3.0e-06   1.3e-06        0.120
#> p_ad     9.5e-06   1.0e-06        0.320
#> p_da     8.9e-07   8.8e-07        0.054
#> p_dd     6.0e-06   1.2e-06        0.290
```

`threshold` is the p-value that 5% of the simulated scans reach anywhere
in the genome, and `p_genomewide` is the proportion of simulated scans
with a p-value as small as the one observed. The thresholds lie between
8.8 × 10⁻⁷ and 1.3 × 10⁻⁶, close to the Bonferroni threshold of 8.5 ×
10⁻⁷, so the correlation between markers makes little difference here.

No test reaches its threshold in the observed traits. The strongest `da`
signal comes very close, with a genome-wide p-value of 0.054, but it is
the best of five tests and a correction for having looked at all five
would raise it further. These data are therefore compatible with the
absence of epistasis between unlinked loci. They do not exclude
interactions that are too small to detect in 1548 mice.

## What an interaction looks like

To see what the scan reports when there is epistasis, we simulate traits
with the covariances estimated in the mice and add one additive by
additive interaction. It involves the middle markers of chromosomes 2
and 7 and affects the three weight gains from week 4 to week 7, by a
quarter of their standard deviation per unit of the product. Neither
marker has a main effect.

``` r

set.seed(2)
middle <- function(chrom) {
  on <- which(info$chrom == chrom)
  info$snp[on[which.min(abs(info$cM[on] - mean(range(info$cM[on]))))]]
}
pair <- c(middle(2), middle(7))
info[match(pair, info$snp), c("snp", "chrom", "cM")]
#>            snp chrom    cM
#> 43   rs6314788     2 48.92
#> 158 rs13479385     7 38.13
a <- scale(dosage[, pair], scale = FALSE)
sd_trait <- sqrt(total)
size <- 0.25 * sd_trait * (seq_along(traits) %in% 4:6)
Y_added <- simulate_traits() + outer(a[, 1] * a[, 2], size)
round(var(a[, 1] * a[, 2]) * max(size / sd_trait)^2, 3)
#> [1] 0.016
```

The last line gives the variance that the interaction adds to each of
the three traits, as a proportion of their variance without it. We
estimate the covariances from these traits, as one would with real data,
and scan all pairs.

``` r

fit_added <- fit_G(Y_added, X = X, A = A, engine = "reml", cores = cores,
                   seed = 1L, progress = FALSE, random = list(nurse = nurse))
added <- indri_epistasis(Y_added, dosage, fit = fit_added, A = A, X = X,
                         snp_info = info, random = list(nurse = nurse),
                         cores = cores)
print(added, n = 5)
#> indri scan for epistasis: multi-trait (exact) 
#>   58,720 pairs tested, 9 traits, 1548 individuals
#>   extra random effects: nurse 
#>   left out: pairs on the same chromosome 
#>   genomic inflation: joint 1.032, aa 1.030, ad 1.003, da 1.008, dd 1.022 
#>   150 with a p-value <= 0.00017; Bonferroni for one test: 8.51e-07
#> 
#>         snp1       snp2       r2 min_cell n_terms  p_joint     p_aa  p_ad   p_da  p_dd
#>    rs3713848 rs13479385 1.04e-05       75       4 7.08e-08 6.74e-11 0.573 0.0239 0.764
#>    rs6314788 rs13479385 3.82e-05       71       4 8.50e-08 1.80e-11 0.522 0.0701 0.892
#>    rs6252400 rs13479385 4.16e-06       70       4 1.72e-07 1.99e-11 0.593 0.0669 0.938
#>  mCV23002990 rs13479385 2.46e-05       72       4 3.83e-07 5.82e-11 0.659 0.0626 0.937
#>    rs6406705 rs13479385 2.07e-04       69       4 4.35e-07 2.57e-11 0.640 0.0969 0.965
#>   ... 145 more
```

The strongest pairs all lie in the two simulated regions, and the pair
that we simulated comes second, with a joint p-value of 8.5 × 10⁻⁸. Its
`aa` test is stronger (1.8 × 10⁻¹¹) because it spends 9 degrees of
freedom on the interaction that is present, whereas the joint test
spends 36 on the four. The `ad`, `da` and `dd` tests of this pair have
p-values above 0.05, so the scan also identifies the type of the
interaction.

``` r

chrom <- info$chrom[match(pair, info$snp)]
grid <- expand.grid(snp1 = info$snp[info$chrom == chrom[1]],
                    snp2 = info$snp[info$chrom == chrom[2]],
                    stringsAsFactors = FALSE)
peak <- indri_epistasis(Y_added, dosage, fit = fit_added, A = A, X = X,
                        pairs = grid, random = list(nurse = nurse),
                        cores = cores)$pairs
rank_of <- function(snp) {
  chrom <- info$chrom[match(snp, info$snp)][1]
  match(snp, info$snp[info$chrom == chrom])
}
at <- data.frame(x = rank_of(pair[1]), y = rank_of(pair[2]))
ggplot(peak, aes(rank_of(snp1), rank_of(snp2), fill = -log10(p_aa))) +
  geom_tile() +
  geom_point(data = at, aes(x, y), inherit.aes = FALSE, shape = 4, size = 3) +
  scale_fill_gradient(low = "grey95", high = "#8a4b0f") +
  labs(x = paste("marker along chromosome", chrom[1]),
       y = paste("marker along chromosome", chrom[2]),
       fill = expression(-log[10](p[aa]))) +
  theme_minimal()
```

![plot of chunk peak](figures/indri-epistasis-peak-1.png)

plot of chunk peak

The figure shows the `aa` test for all pairs of markers on the two
chromosomes, with a cross at the pair we used. Linkage spreads the
signal over the neighbours of both markers, so a peak marks two regions
and not two genes.

The coefficients of each pair are in `effects`, in the units of the
traits.

``` r

effect <- indri_epistasis(Y_added, dosage, fit = fit_added, A = A, X = X,
                          pairs = t(pair),
                          random = list(nurse = nurse))$effects[1, , ]
round(cbind(added = size, effect[, c("a1", "a2", "aa", "ad", "da", "dd")]), 3)
#>           added     a1     a2     aa     ad     da     dd
#> growth12  0.000 -0.010  0.014  0.004 -0.019  0.072  0.013
#> growth23  0.000 -0.069 -0.044 -0.068 -0.036 -0.047  0.037
#> growth34  0.000 -0.100 -0.030  0.019 -0.092 -0.098  0.111
#> growth45  0.280  0.039  0.068  0.326  0.125  0.107 -0.072
#> growth56  0.244 -0.024  0.047  0.229  0.025  0.105  0.093
#> growth67  0.221  0.015  0.009  0.166  0.042 -0.096  0.024
#> growth78  0.000 -0.046  0.011  0.042  0.025  0.053 -0.028
#> growth89  0.000  0.000 -0.002  0.011  0.057  0.034 -0.045
#> growth910 0.000  0.005  0.025  0.061  0.097  0.015  0.040
```

The `aa` coefficients of the three affected traits are 0.33, 0.23 and
0.17 grams, against simulated values of 0.28, 0.24 and 0.22, and those
of the other traits are at most 0.07 grams from zero. Estimates of the
strongest pairs of a scan tend to be too large, because pairs are chosen
for their estimates.

``` r

trait <- "growth56"
r <- lm.fit(X, Y_added)$residuals[, trait]
cells <- aggregate(list(mean = r), list(g1 = dosage[, pair[1]], g2 = dosage[, pair[2]]), mean)
cells$se <- aggregate(r, list(dosage[, pair[1]], dosage[, pair[2]]),
                      function(v) sd(v) / sqrt(length(v)))$x
ggplot(cells, aes(g1, mean, colour = factor(g2))) +
  geom_line() +
  geom_pointrange(aes(ymin = mean - se, ymax = mean + se), size = 0.3) +
  scale_x_continuous(breaks = 0:2) +
  scale_colour_manual(values = c("grey70", "#c98a4b", "#5c3006")) +
  labs(x = paste("alleles at", pair[1]), colour = paste("alleles at", pair[2]),
       y = paste(trait, "(grams, after fixed effects)")) +
  theme_minimal()
```

![plot of chunk means](figures/indri-epistasis-means-1.png)

plot of chunk means

The points are the means of the nine two-locus genotypes, with one
standard error on each side. Without epistasis the three lines would be
parallel. Here the effect of an allele at rs6314788 depends on the
genotype at rs13479385, which is why neither marker needs a detectable
effect of its own.

## Linked markers

A single QTL can make the markers around it look epistatic, without
interacting with anything. We simulate this with a QTL in the middle of
chromosome 1, which we remove from the markers that we scan. In half of
the simulated data sets the QTL is additive, and in the other half its
heterozygote differs from the mean of the homozygotes and the
homozygotes are equal. We test all pairs of the other markers of the
chromosome twice, first as they are and then with the QTL among the
fixed effects (`X`).

``` r

qtl <- match(middle(1), info$snp)
rest <- setdiff(which(info$chrom == 1), qtl)
linked <- t(combn(info$snp[rest], 2))
genotype <- cbind(additive = dosage[, qtl] - 1, dominant = dosage[, qtl] == 1)
X_qtl <- cbind(X, qtl_a = genotype[, 1], qtl_d = genotype[, 2])
one <- function(type) {
  y <- simulate_traits() +
    outer(genotype[, type], 0.3 * sd_trait * sample(c(-1, 1), ncol(Y), TRUE))
  fit <- fit_G(y, X = X, A = A, cores = 1, progress = FALSE,
               random = list(nurse = nurse))
  sapply(list(ignored = X, `in X` = X_qtl), function(X) {
    found <- indri_epistasis(y, dosage, fit = fit, A = A, X = X, pairs = linked,
                             random = list(nurse = nurse))$pairs
    order <- match(paste(linked[, 1], linked[, 2]), paste(found$snp1, found$snp2))
    found$p_aa[order] < 0.05
  })
}
false_rate <- do.call(rbind, lapply(colnames(genotype), function(type) {
  hits <- replicates(100, function() one(type))   # pair x model x data set
  rate <- apply(hits, 1:2, mean)
  data.frame(snp1 = linked[, 1], snp2 = linked[, 2],
             qtl = paste(type, "QTL"), model = rep(colnames(rate), each = nrow(rate)),
             rate = c(rate))
}))
aggregate(rate ~ model + qtl, false_rate, function(r)
  c(mean = mean(r), highest = max(r)))
#>     model          qtl  rate.mean rate.highest
#> 1 ignored additive QTL 0.05362150   0.16000000
#> 2    in X additive QTL 0.05175234   0.15000000
#> 3 ignored dominant QTL 0.14813084   0.85000000
#> 4    in X dominant QTL 0.05184579   0.14000000
```

``` r

cM <- function(snp) info$cM[match(snp, info$snp)]
false_rate$panel <- paste0(false_rate$qtl, ", ", false_rate$model)
ggplot(false_rate, aes(cM(snp1), cM(snp2), colour = rate)) +
  geom_point(size = 1.8) +
  geom_vline(xintercept = info$cM[qtl], linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = info$cM[qtl], linetype = "dashed", colour = "grey50") +
  facet_wrap(~ panel) +
  scale_colour_gradient(low = "grey88", high = "#8a4b0f", limits = c(0, 1)) +
  labs(x = "first marker (cM)", y = "second marker (cM)",
       colour = "false positive rate\nof aa at p < 0.05") +
  coord_equal() + theme_minimal()
```

![plot of chunk linked-plot](figures/indri-epistasis-linked-plot-1.png)

plot of chunk linked-plot

Each point is a pair of markers, the dashed lines mark the QTL, and the
colour is the proportion of 100 simulated data sets in which the `aa`
test had p \< 0.05. Dark grey points are pairs of markers too similar to
be tested.

The false signal comes from the dominance of the QTL. With an additive
QTL, 5% of the tests have p \< 0.05, as expected. With a dominant QTL
the average is 15%, and it reaches 85% for the markers on its two sides.
The dominance terms of the two markers do not capture the heterozygotes
at the QTL completely, and the product of their additive terms picks up
part of the remainder. With the QTL in `X` the rate returns to 5%.

We simulated an intercross, where linkage is the same in the two
directions of the cross. In outbred populations an additive QTL in
linkage disequilibrium with both markers can also produce apparent
epistasis (Wood et al. 2014).

The correlation between the two markers does not separate the safe pairs
from the others. In other simulations with these genotypes, false
signals remained between markers of the same chromosome with a squared
correlation below 0.01 (`DEVELOPMENT.md`).

This leads to three recommendations.

- Pass `snp_info`, so that pairs on the same chromosome are left out. In
  an outbred population, where linkage disequilibrium is short, a finite
  `min_distance` may be enough.
- To test linked markers, put the known QTL of the chromosome in `X`,
  both its number of alleles and its heterozygote indicator.
- Keep `dominance = TRUE`, because without the dominance effects of the
  markers this false signal is much stronger.

## Larger scans

With more than 200,000 pairs,
[`indri_epistasis()`](https://diogro.github.io/indri/reference/indri_epistasis.md)
first screens all pairs with an approximate test and then fits the
candidates exactly. With 2000 individuals and 100 traits, the screen
took about 70 seconds per million pairs on one core, against about 35
minutes for the exact tests. Threads (`cores`) shorten both. Extra
random effects such as the nurse make both slower.

When alleles are rare, many two-locus genotypes have few or no
individuals and cannot support a test. An interaction is tested only if
each cell of its genotype table has at least `min_count` individuals (5
by default), and `n_terms` gives the number of interactions tested for
each pair. In this F3 almost all pairs on different chromosomes support
the four, but with rare alleles most pairs are tested for `aa` only.

## References

Álvarez-Castro, J. M. and Carlborg, Ö. (2007). A unified model for
functional and statistical epistasis and its application in quantitative
trait loci analysis. *Genetics* 176, 1151-1167.
<https://doi.org/10.1534/genetics.106.067348>

Wood, A. R. et al. (2014). Another explanation for apparent epistasis.
*Nature* 514, E3-E5. <https://doi.org/10.1038/nature13691>
