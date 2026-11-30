# Multivariate genotype-phenotype mapping

A genome scan of 6 traits on 353 SNPs, with additive and dominance
effects, runs over four thousand tests and reports the loci one trait at
a time. Mitteroecker, Cheverud and Pavlicev (2016) instead look for the
few combinations of traits under the strongest genetic control, and the
combinations of loci behind them: one singular value decomposition of
the association between all markers and all traits, tested dimension by
dimension.
[`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
implements it. This vignette runs the paper’s analyses on the LG/SM F3
mice shipped with indri, and sets the results next to the paper’s. It
was precomputed.

## The method in brief

With `Z` the genotype scores and `Y` the traits, both centred, approach
ii of the paper (the default) finds the trait combination `Yb` and the
locus combination `Za` that maximise the genetic variance of `Yb`,
`Cov(Za, Yb)^2 / Var(Za)`. The solution is the singular value
decomposition of `(Z'Z)^-1/2 Z'Y`: `b` is a right singular vector,
`a = (Z'Z)^-1/2 u` maps the left one back to the loci, and
`lambda^2 / df` is the genetic variance. Further dimensions are the next
singular pairs, so the squared singular values split the genetic
variance of all traits into independent dimensions. Approaches i, iii
and iv maximise the genetic effect, the heritability (canonical
correlation) and the covariance (partial least squares) instead;
[`?indri_mgp`](https://diogro.github.io/indri/reference/indri_mgp.md)
has the four side by side.

## The data

The paper analysed 11 traits of the F2 and F3 of the LG/J x SM/J cross:
four long bones, tail length, body weight and five organ weights. Its
data are on Dryad, but in that deposit the columns of the weights and of
tail length are not in the order of the mice: they show no association
with the markers, or with the long bones of the same rows, while the
same weights of the same F3 mice in `lgsm_f3` do. So this vignette uses
`lgsm_f3`, which has the organ weights and body weight (at week 10) of
the F3, though not the bones or the tail, with the fixed effects of the
other vignettes (sex, litter size at birth and at weaning, cohort):

``` r

library(indri)
library(ggplot2)
cores <- as.integer(Sys.getenv("INDRI_VIGNETTE_CORES", "2"))
traits <- c("FATPAD", "HEART", "KIDNEY", "SPLEEN", "LIVER", "WEEK10")
d <- lgsm_f3[lgsm_f3$ID %in% rownames(lgsm_genotypes$A), ]
d <- d[stats::complete.cases(d[c(traits, "LSB", "LSW")]), ]
Y <- as.matrix(d[traits])
rownames(Y) <- d$ID
X <- stats::model.matrix(~ SEX + factor(COHORT) + LSB + LSW, d)
rownames(X) <- d$ID
dosage <- lgsm_genotypes$A[rownames(Y), ] + 1
info <- lgsm_markers
c(mice = nrow(Y), snps = ncol(dosage), families = length(unique(d$FAMILY)))
#>     mice     snps families 
#>     1521      353      195
```

`X` is partialled out of the traits and the genotypes, as the paper
corrected its traits for sex, litter size and age; the traits are then
standardised (`scale = TRUE`), as in the paper.

## Approach ii on the whole genome

Every locus enters as its additive score and its dominance score
(`dominance = TRUE`, 706 columns), and the inverse square root of `Z'Z`
uses the first 80 principal components of the genotype scores, as in the
paper:

``` r

fit <- indri_mgp(Y, dosage, X = X, dominance = TRUE, scale = TRUE,
                 n_components = 80, n_permutations = 9999, seed = 1,
                 cores = cores, snp_info = info)
fit
#> <indri multivariate genotype-phenotype map>
#>   approach:      variance (genetic variance, reduced-rank regression)
#>   individuals:   1521
#>   traits:        6 (standardised)
#>   SNPs:          353 (additive and dominance)
#>   components:    80 (74.9% of the genotype variation)
#>   permutations:  9999 (sequential)
#> 
#>  dim singular_value genetic_variance fraction phenotypic_variance    r2 p_value
#>    1          41.00           1.1100   0.6710               2.870 0.387   1e-04
#>    2          17.70           0.2080   0.1260               0.820 0.254   1e-04
#>    3          14.50           0.1400   0.0845               0.971 0.144   1e-04
#>    4          11.20           0.0835   0.0505               0.431 0.194   1e-04
#>    5          10.40           0.0711   0.0430               0.543 0.131   1e-04
#>    6           7.92           0.0414   0.0250               0.367 0.113   1e-04
```

The 80 components hold 75% of the variation in the genotype scores (76%
in the paper). The first dimension takes 67% of the genetic variance of
the six traits (72% of 11 traits in the paper), and the first three 88%
(87%).

### Testing the dimensions

[`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
tests each dimension sequentially: the trait directions of the earlier
dimensions are removed, and the first singular value of what is left is
compared with the same statistic on permuted traits. The paper instead
compared the `k`-th singular value with the `k`-th of the permuted data,
which rejects too often after a strong dimension: the observed second
value is the largest of the remaining noise, the permuted one only the
second largest
([`?indri_mgp`](https://diogro.github.io/indri/reference/indri_mgp.md)
has a simulation). And permuting traits across all mice breaks the link
between the markers and the polygenic background that sibs share; the
paper suggests a restricted permutation for structured pedigrees, and
`strata` keeps each permutation within families, where only segregation
among sibs remains:

``` r

within <- indri_mgp(Y, dosage, X = X, dominance = TRUE, scale = TRUE,
                    n_components = 80, n_permutations = 9999, seed = 1,
                    cores = cores, strata = d$FAMILY, n_dim = 6)
data.frame(dim = 1:6, fraction = round(fit$dims$fraction, 3),
           p_across = signif(fit$dims$p_value, 2),
           p_within = signif(within$dims$p_value, 2))
#>   dim fraction p_across p_within
#> 1   1    0.671    1e-04    1e-04
#> 2   2    0.126    1e-04    1e-04
#> 3   3    0.084    1e-04    1e-04
#> 4   4    0.051    1e-04    1e-04
#> 5   5    0.043    1e-04    1e-04
#> 6   6    0.025    1e-04    3e-04
```

Here all six dimensions pass both, within families included: with six
heritable traits and 1521 mice, there is genetic signal in every
direction of the trait space. Cross-validation (below) agrees for the
first four. The map is still dominated by one dimension, as in the
paper, but it is not otherwise low-dimensional.

### The scree plot (Figure 2A)

``` r

plot(fit)
```

![plot of chunk scree](figures/indri-mgp-scree-1.png)

plot of chunk scree

### The phenotypic latent variables (Figure 3)

``` r

plot(fit, type = "phenotypic", dims = 1:3)
```

![plot of chunk phenotypic](figures/indri-mgp-phenotypic-1.png)

plot of chunk phenotypic

Dimension 1 is general size: every trait positive, body weight the
largest, the organs following it. Dimension 2 contrasts the spleen with
the kidney and heart, and dimension 3 the fat pad with the organs. The
paper’s first dimension was limb length, which these data do not have;
its second was body and organ weight, the analogue of the first here.

### The genetic latent variable of the first dimension (Figure 4)

``` r

plot(fit, type = "genetic", dims = 1)
```

![plot of chunk genetic](figures/indri-mgp-genetic-1.png)

plot of chunk genetic

The additive (blue) and dominance (red) coefficients of the first
dimension are the partial effects of each locus on it. The chromosomes
of the 40 largest additive coefficients:

``` r

table(info$chrom[order(-abs(fit$a[, 1]))[1:40]])
#> 
#>  1  2  4  5  6  7  8  9 10 11 19 
#>  3  1  7  2  6  3  3  1  5  8  1
```

Chromosomes 4, 6, 10 and 11 hold most of them.

### The genetic covariance structure (Figure 5)

Because the `b` of approach ii are an orthonormal basis of the trait
space, `lambda_k b_k` places each trait in a “genetic” space: the
squared length of a trait’s vector over the first dimensions
approximates its genetic variance, and the angle between two traits
their genetic correlation. Over all dimensions this is `G_markers`, the
genetic covariance the markers imply (the paper’s Eq. B2):

``` r

S <- sweep(fit$b[, 1:3], 2L, sqrt(fit$dims$genetic_variance[1:3]), "*")
space <- do.call(rbind, lapply(2:3, function(k)
  data.frame(trait = rownames(S), x = S[, 1], y = S[, k],
             panel = paste("dimension 1 against", k))))
# points along each arrow with empty labels, so the labels avoid the shafts
shafts <- do.call(rbind, lapply(seq(0, 0.95, by = 0.05), function(t)
  transform(space, x = x * t, y = y * t, trait = "")))
ggplot(space, aes(x, y)) +
  geom_hline(yintercept = 0, colour = "grey85") +
  geom_vline(xintercept = 0, colour = "grey85") +
  geom_segment(aes(x = 0, y = 0, xend = x, yend = y),
               arrow = arrow(length = unit(0.12, "cm"))) +
  ggrepel::geom_text_repel(aes(label = trait), data = rbind(space, shafts),
                           size = 3, seed = 1, max.overlaps = Inf,
                           min.segment.length = Inf, box.padding = 0.3,
                           point.padding = 0.1) +
  facet_wrap(~panel) +
  coord_equal() +
  scale_x_continuous(expand = expansion(mult = 0.25)) +
  scale_y_continuous(expand = expansion(mult = 0.25)) +
  labs(x = "dimension 1", y = "dimension 2 or 3") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank())
```

![plot of chunk genetic-space](figures/indri-mgp-genetic-space-1.png)

plot of chunk genetic-space

``` r

round(stats::cov2cor(fit$G_markers), 2)
#>        FATPAD HEART KIDNEY SPLEEN LIVER WEEK10
#> FATPAD   1.00  0.46   0.52   0.40  0.58   0.76
#> HEART    0.46  1.00   0.66   0.29  0.65   0.59
#> KIDNEY   0.52  0.66   1.00   0.18  0.65   0.69
#> SPLEEN   0.40  0.29   0.18   1.00  0.49   0.46
#> LIVER    0.58  0.65   0.65   0.49  1.00   0.82
#> WEEK10   0.76  0.59   0.69   0.46  0.82   1.00
```

Body weight is most closely tied to liver (0.82) and fat pad (0.76), and
the spleen is the most independent trait, as its own dimension above
suggests.

## Overfitting: leave-one-out cross-validation

The `r2` above is in-sample. The paper refitted the coefficients without
each mouse in turn and predicted it (0.36 for its first dimension, 0.17
for its third). Leave-one-out refits the model once per mouse, which
took most of the time of this vignette:

``` r

loo <- indri_mgp(Y, dosage, X = X, dominance = TRUE, scale = TRUE,
                 n_components = 80, cv = "loo", n_dim = 4, cores = cores)
round(loo$dims[, c("dim", "r2", "r2_cv")], 3)
#>   dim    r2 r2_cv
#> 1   1 0.387 0.315
#> 2   2 0.254 0.163
#> 3   3 0.144 0.050
#> 4   4 0.194 0.097
```

Out of sample, the first dimension keeps 0.32 of its 0.39 and the second
0.16 of 0.25: much of the in-sample association is real.

The paper also showed that a multiple regression of body weight on all
706 scores, which explained 47% of its variance in Kramer et al. (1998),
fell to about 3% out of sample. The same regression for week-10 weight,
with 10 folds:

``` r

Zall <- cbind(dosage, (dosage == 1) * 1)
kramer <- indri_mgp(Y[, "WEEK10", drop = FALSE], Zall, X = X, cv = 10,
                    seed = 1, cores = cores)
round(kramer$dims[, c("r2", "r2_cv")], 3)
#>      r2  r2_cv
#> 1 0.725 -0.103
```

In sample the regression explains 73% of week-10 weight; out of sample
its predictions are worse than the mean (`r2_cv` is `1 - PRESS / SS`,
which goes below zero). The 80 components and the reduction to one
latent variable are what keep
[`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
from that overfit.

## How many components?

The results depend on the number of components in the inverse. The paper
found the phenotypic coefficients and the scree plot stable over a wide
range, and the genetic coefficients over small changes:

``` r

grid <- c(20, 40, 80, 160, 320)
stab <- do.call(rbind, lapply(grid, function(k) {
  f <- indri_mgp(Y, dosage, X = X, dominance = TRUE, scale = TRUE,
                 n_components = k, cv = 10, seed = 1, n_dim = 3,
                 cores = cores)
  data.frame(components = k,
             genotype_variance = round(f$component_variance, 2),
             fraction_1 = round(f$dims$fraction[1], 2),
             r2_1 = round(f$dims$r2[1], 2),
             r2_cv_1 = round(f$dims$r2_cv[1], 2),
             r2_cv_2 = round(f$dims$r2_cv[2], 2),
             cos_b1 = round(abs(sum(f$b[, 1] * fit$b[, 1])), 3),
             cor_a1 = round(abs(stats::cor(f$a[, 1], fit$a[, 1])), 2))
}))
stab
#>   components genotype_variance fraction_1 r2_1 r2_cv_1 r2_cv_2 cos_b1 cor_a1
#> 1         20              0.39       0.75 0.24    0.21    0.09  0.990   0.49
#> 2         40              0.56       0.68 0.29    0.24    0.14  0.998   0.69
#> 3         80              0.75       0.67 0.39    0.31    0.17  1.000   1.00
#> 4        160              0.89       0.65 0.45    0.31    0.11  1.000   0.77
#> 5        320              0.97       0.61 0.54    0.25   -0.01  0.998   0.41
```

`cos_b1` compares the first phenotypic vector with the 80-component one,
`cor_a1` the first genetic vectors. As in the paper, the phenotypic
vector does not move (cosine 0.99 or more at every setting), while the
genetic coefficients change with the number of components (correlation
0.41 to 1). The in-sample `r2` rises with every component, while the
cross-validated one levels off at 80 to 160 components for dimension 1
and peaks at 80 for dimension 2: the overfitting Appendix B warns about.

## Chromosome 6

The paper’s second analysis used chromosome 6 alone, with additive and
dominance scores at 22 SNPs and 89 loci imputed between them, and 8
components. `lgsm_genotypes` has the 22 SNPs only:

``` r

on6 <- info$chrom == 6
Z6 <- cbind(dosage[, on6], (dosage[, on6] == 1) * 1)
colnames(Z6) <- c(paste0(info$snp[on6], "_a"), paste0(info$snp[on6], "_d"))
fit6 <- indri_mgp(Y, Z6, X = X, scale = TRUE, n_components = 8,
                  n_permutations = 9999, seed = 1, cores = cores)
round(fit6$component_variance, 2)        # the paper: 0.89
#> [1] 0.85
signif(fit6$dims[1:3, c("genetic_variance", "fraction", "r2", "p_value")], 3)
#>   genetic_variance fraction     r2 p_value
#> 1           0.1640   0.8330 0.0649  0.0001
#> 2           0.0149   0.0758 0.0166  0.0423
#> 3           0.0111   0.0564 0.0127  0.0957
round(fit6$b[, 1:2], 2)
#>        dim1  dim2
#> FATPAD 0.27 -0.39
#> HEART  0.30  0.84
#> KIDNEY 0.30  0.25
#> SPLEEN 0.00  0.10
#> LIVER  0.45 -0.10
#> WEEK10 0.74 -0.24
```

Eight components hold 85% of the variation of the 44 scores (89% of 222
in the paper). The first dimension, body weight with liver and the other
organs but not the spleen, takes 83% of the genetic variance (the paper:
limb length, 85%); the second, heart against fat pad, 8% (the paper:
body and organ weight, 8%, p = 0.090), with p = 0.04 by the sequential
test.

``` r

plot(fit6)
```

![plot of chunk scree6](figures/indri-mgp-scree6-1.png)

plot of chunk scree6

### Bootstrap intervals (Figure 6)

The paper drew 90% bootstrap intervals for the coefficients of both
dimensions, to show how stable they are (not to test them). The fixed
effects are partialled out once (a resample can miss a cohort), then
mice are resampled, with the signs of each replicate matched to the fit:

``` r

Yr <- qr.resid(qr(X), Y)
Zr <- qr.resid(qr(X), Z6)
boot_one <- function(i) {
  set.seed(i)
  s <- sample(nrow(Y), replace = TRUE)
  f <- indri_mgp(Yr[s, ], Zr[s, ], scale = TRUE, n_components = 8, n_dim = 2)
  sg <- sign(colSums(f$b * fit6$b[, 1:2]))
  list(b = sweep(f$b, 2L, sg, "*"), a = sweep(f$a, 2L, sg, "*"))
}
boot <- parallel::mclapply(1:500, boot_one, mc.cores = cores)
band <- function(what, k) apply(sapply(boot, function(x) x[[what]][, k]), 1L,
                                stats::quantile, c(0.05, 0.95))
```

``` r

ph6 <- do.call(rbind, lapply(1:2, function(k) {
  bb <- band("b", k)
  data.frame(dim = paste("dimension", k),
             trait = factor(traits, levels = traits), value = fit6$b[, k],
             lower = bb[1, ], upper = bb[2, ])
}))
ggplot(ph6, aes(trait, value)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_pointrange(aes(ymin = lower, ymax = upper), size = 0.3) +
  facet_wrap(~dim) +
  labs(x = NULL, y = "phenotypic coefficient") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1))
```

![plot of chunk
figure6-phenotypic](figures/indri-mgp-figure6-phenotypic-1.png)

plot of chunk figure6-phenotypic

``` r

nl <- sum(on6)
ge6 <- do.call(rbind, lapply(1:2, function(k) {
  ab <- band("a", k)
  data.frame(dim = paste("dimension", k), cM = rep(info$cM[on6], 2),
             effect = rep(c("additive", "dominance"), each = nl),
             value = fit6$a[, k], lower = ab[1, ], upper = ab[2, ])
}))
colours <- c(additive = "#3b6fb6", dominance = "#c0392b")
ggplot(ge6, aes(cM, value, colour = effect, fill = effect)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, colour = NA) +
  geom_line() +
  geom_point(size = 1) +
  scale_colour_manual(values = colours, name = NULL) +
  scale_fill_manual(values = colours, name = NULL) +
  facet_wrap(~dim, ncol = 1, scales = "free_y") +
  labs(x = "chromosome 6 (cM)", y = "genetic coefficient") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(), legend.position = "top")
```

![plot of chunk
figure6-genetic](figures/indri-mgp-figure6-genetic-1.png)

plot of chunk figure6-genetic

The additive effects on dimension 1 (blue) rise towards the distal end
of the chromosome, and the second dimension’s intervals are much wider
than the first’s, most of its phenotypic intervals crossing zero: as in
the paper’s Figure 6, a stable first dimension and an uncertain second.

## The other three approaches (Appendix C)

The paper’s Appendix C applied approaches i, iii and iv to the same
data. Approach iii needed the traits reduced to their first principal
components (four of 11 in the paper; three of six here), and approach iv
needs no inverse at all:

``` r

other <- list(
  effect = indri_mgp(Y, dosage, X = X, dominance = TRUE, scale = TRUE,
                     n_components = 80, approach = "effect"),
  heritability = indri_mgp(Y, dosage, X = X, dominance = TRUE, scale = TRUE,
                           n_components = 80, approach = "heritability",
                           n_components_Y = 3),
  covariance = indri_mgp(Y, dosage, X = X, dominance = TRUE, scale = TRUE,
                         approach = "covariance"))
cosine <- function(x, y) abs(sum(x * y)) / sqrt(sum(x^2) * sum(y^2))
data.frame(
  approach = names(other),
  fractions = vapply(other, function(f)
    paste(round(f$dims$fraction[1:3], 2), collapse = " / "), ""),
  cos_b1_with_ii = vapply(other, function(f)
    round(cosine(f$b[, 1], fit$b[, 1]), 3), 0),
  cos_b2_with_ii = vapply(other, function(f)
    round(cosine(f$b[, 2], fit$b[, 2]), 3), 0))
#>                  approach          fractions cos_b1_with_ii cos_b2_with_ii
#> effect             effect 0.66 / 0.13 / 0.09          0.996          0.991
#> heritability heritability  0.53 / 0.3 / 0.18          0.911          0.946
#> covariance     covariance 0.71 / 0.11 / 0.08          0.997          0.995
```

Approaches i and iv find the dimensions of approach ii (cosines 0.99 or
more for the first two). Approach iii, which maximises heritability,
departs most (0.91 for the first), as the paper found it the least
stable; it also scales its vectors differently (`b = (Y'Y)^-1/2 v`), so
only their direction compares.

## Relatedness

The paper also ran a generalised least-squares version with a
relationship matrix as `Omega`, and found that it “had only a limited
effect on the results”. With the F3 relationship matrix, and with
`A + I`, the covariance between relatives’ phenotypes when heritability
is about one half:

``` r

A <- lgsm_A[rownames(Y), rownames(Y)]
gls <- list(A = indri_mgp(Y, dosage, X = X, A = A, dominance = TRUE,
                           scale = TRUE, n_components = 80),
            A_plus_I = indri_mgp(Y, dosage, X = X, A = A + diag(nrow(A)),
                                 dominance = TRUE, scale = TRUE,
                                 n_components = 80))
rbind(OLS = round(fit$dims$fraction[1:3], 2),
      t(sapply(gls, function(g) round(g$dims$fraction[1:3], 2))))
#>          [,1] [,2] [,3]
#> OLS      0.67 0.13 0.08
#> A        0.56 0.18 0.11
#> A_plus_I 0.60 0.16 0.10
t(sapply(gls, function(g) round(abs(colSums(g$b[, 1:3] * fit$b[, 1:3])), 2)))
#>          dim1 dim2 dim3
#> A           1 0.98 0.97
#> A_plus_I    1 0.99 0.98
```

The dimensions keep their directions (cosines 0.97 or more), and the
first loses some of its share of the genetic variance, more with `A`
itself than with `A + I`: the “limited effect” the paper reports.
Whitening by `A` alone discounts everything that sibs share, as if the
traits were fully heritable; `A + delta I` is the covariance of
relatives’ phenotypes.

## Summary

|  | paper (F2 and F3, 11 traits) | here (F3, 6 traits) |
|----|----|----|
| mice | 1581 | 1521 |
| 80 components hold | 76% | 75% |
| dimension 1 | limb length, 72% | general size, 67% |
| `r2` of dimension 1, in sample / leave-one-out | 0.43 / 0.36 | 0.39 / 0.32 |
| first three dimensions | 87% | 88% |
| dimensions significant | 1 and 3 (the paper’s test, all mice) | all six (sequential test, within families) |
| chromosome 6, dimension 1 | limb length, 85% | general size, 83% |
| other approaches | similar first two dimensions | the same, iii least stable |
| relationship matrix (GLS) | limited effect | limited effect |

## Reference

Mitteroecker, P., Cheverud, J. M. and Pavlicev, M. (2016). Multivariate
analysis of genotype-phenotype association. *Genetics* 202, 1345-1363.
[doi:10.1534/genetics.115.181339](https://doi.org/10.1534/genetics.115.181339).
