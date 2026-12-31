# Multivariate genotype-phenotype mapping

A marker-by-marker genome scan of 6 traits across 353 SNPs with additive
and dominance terms involves over four thousand separate tests.
Mitteroecker, Cheverud and Pavlicev (2016) instead extract orthogonal
combinations of traits and loci explaining the strongest joint genetic
associations using a single singular value decomposition (SVD), tested
sequentially by dimension.
[`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
implements this approach. This vignette applies the paper’s analyses to
the LG/SM F3 mice shipped with `indri` and compares the outputs with
those reported in the paper; results are precomputed.

## The method in brief

Given centred genotype scores `Z` and centred traits `Y`, approach ii
(the default) identifies the trait combination `Yb` and locus
combination `Za` that maximise the genetic variance of `Yb`,
`Cov(Za, Yb)^2 / Var(Za)`. The solution follows from the SVD of
`(Z'Z)^-1/2 Z'Y`: `b` is a right singular vector, `a = (Z'Z)^-1/2 u`
maps the left singular vector back to the marker space, and
`lambda^2 / df` gives the associated genetic variance. Subsequent
singular pairs partition the remaining genetic variance across
orthogonal trait directions. Approaches i, iii, and iv maximise the
genetic effect, heritability (canonical correlation), and covariance
(partial least squares), respectively, as summarised in
[`?indri_mgp`](https://diogro.github.io/indri/reference/indri_mgp.md).

## The data

The original study analysed 11 traits measured in the F2 and F3
generations of the LG/J × SM/J cross: four long bones, tail length, body
weight, and five organ weights. Although those data were deposited on
Dryad, the weight and tail-length columns in that deposit are misaligned
with the mouse IDs and show no association with either the markers or
the long bones on the same rows. By contrast, the corresponding weights
in `lgsm_f3` match the F3 genotypes. This vignette therefore uses the
five organ weights and week-10 body weight from `lgsm_f3` (long bones
and tail length are absent), adjusting for the same fixed effects as the
other vignettes (sex, litter size at birth and at weaning, and cohort):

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

Following the original analysis, fixed effects `X` are partialled out of
both traits and genotypes, and the residualised traits are standardised
(`scale = TRUE`).

## Approach ii on the whole genome

Each locus enters with both additive and dominance scores
(`dominance = TRUE`, yielding 706 columns). As in the original paper,
the generalised inverse square root of `Z'Z` is constructed from the
first 80 principal components of the genotype scores:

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

These 80 components capture 75% of the genotype variation (76% in the
paper). The first dimension explains 67% of the genetic variance across
the six traits (72% across 11 traits in the paper), and the first three
together explain 88% (87% in the paper).

### Testing the dimensions

[`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
tests dimensions sequentially by projecting out the trait directions of
earlier dimensions and comparing the leading singular value of the
remaining matrix against the same statistic under permutation. By
contrast, the paper compared the `k`-th observed singular value directly
against the `k`-th permuted singular value, which is anti-conservative
after a strong leading dimension because the observed `k`-th value
behaves like the largest of the remaining dimensions while the permuted
`k`-th value is only the `k`-th largest
([`?indri_mgp`](https://diogro.github.io/indri/reference/indri_mgp.md)
includes a simulation). In addition, unrestricted permutation across all
mice disrupts pedigree structure by breaking the link between markers
and shared polygenic background. Passing `strata = d$FAMILY` restricts
permutations within families, as suggested by the paper for structured
pedigrees, isolating segregation among sibs:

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

All six dimensions reach statistical significance under both
unrestricted and within-family permutations. With six heritable traits
and 1521 mice, detectable genetic variation spans the full trait space,
and cross-validation (below) supports positive out-of-sample prediction
for the first four dimensions. While the first dimension accounts for
most of the genetic variance, the remaining directions are not strictly
null.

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

Dimension 1 represents general size, with positive loadings on all
traits led by body weight and followed by the organs. Dimension 2
contrasts spleen with kidney and heart, while dimension 3 contrasts fat
pad with the remaining organs. The paper’s first dimension reflected
limb length, which is absent from this dataset; its second dimension
represented body and organ weight, corresponding to dimension 1 here.

### The genetic latent variable of the first dimension (Figure 4)

``` r

plot(fit, type = "genetic", dims = 1)
```

![plot of chunk genetic](figures/indri-mgp-genetic-1.png)

plot of chunk genetic

The additive (blue) and dominance (red) coefficients represent the
partial effects of each locus on the first dimension. The table below
counts the chromosomal locations of the 40 largest additive
coefficients:

``` r

table(info$chrom[order(-abs(fit$a[, 1]))[1:40]])
#> 
#>  1  2  4  5  6  7  8  9 10 11 19 
#>  3  1  7  2  6  3  3  1  5  8  1
```

Most of these large coefficients occur on chromosomes 4, 6, 10, and 11.

### The genetic covariance structure (Figure 5)

Because the `b` vectors of approach ii form an orthonormal basis of the
trait space, scaling them by `lambda_k` embeds each trait in a genetic
space where the squared vector length over the leading dimensions
approximates a trait’s genetic variance and the angle between vectors
reflects their genetic correlation. Summing over all dimensions yields
`G_markers`, the marker-implied genetic covariance matrix (Eq. B2 of the
paper):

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

Body weight correlates most strongly with liver (0.82) and fat pad
(0.76), whereas spleen is the most independent trait, consistent with
its prominent loading on dimension 2.

## Overfitting: leave-one-out cross-validation

Because `r2` is evaluated in sample, the paper also performed
leave-one-out cross-validation, reporting out-of-sample `r2` values of
0.36 for dimension 1 and 0.17 for dimension 3. Refitting the model once
per mouse accounts for most of the runtime of this vignette:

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

In leave-one-out cross-validation, dimension 1 achieves `r2_cv = 0.315`
(compared with an in-sample `r2` of 0.387), and dimension 2 achieves
`r2_cv = 0.163` (compared with 0.254), showing that most of the
in-sample variance explained by the leading dimensions generalises out
of sample.

The paper also demonstrated severe overfitting in an unregularised
multiple regression of body weight on all 706 genotype scores, where the
47% in-sample `r2` reported by Kramer et al. (1998) fell to roughly 3%
under cross-validation. Repeating that regression for week-10 body
weight with 10-fold cross-validation gives:

``` r

Zall <- cbind(dosage, (dosage == 1) * 1)
kramer <- indri_mgp(Y[, "WEEK10", drop = FALSE], Zall, X = X, cv = 10,
                    seed = 1, cores = cores)
round(kramer$dims[, c("r2", "r2_cv")], 3)
#>      r2  r2_cv
#> 1 0.725 -0.103
```

The full regression yields an in-sample `r2` of 0.725, whereas its
10-fold cross-validated `r2_cv` (`1 - PRESS / SS`) drops to -0.103,
performing worse than predicting the sample mean. Truncating `Z'Z` to 80
principal components and extracting low-rank latent variables mitigates
this overfitting.

## Choosing the number of components

Estimates depend on the number of principal components retained when
inverting `Z'Z`. The paper reported that the phenotypic vectors and
scree plot remained stable across a wide range of component counts,
while genetic coefficients were more sensitive:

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

Here `cos_b1` and `cor_a1` measure similarity to the 80-component first
phenotypic and genetic vectors, respectively. Consistent with the paper,
`b` remains nearly invariant across all tested component counts (cosine
\>= 0.99), whereas `a` varies substantially (correlation 0.41 to 1.00).
In-sample `r2` increases monotonically with the number of components,
while cross-validated `r2_cv` plateaus between 80 and 160 components for
dimension 1 and peaks at 80 for dimension 2, illustrating the
overfitting described in Appendix B of the paper.

## Chromosome 6

The paper’s second analysis examined chromosome 6 alone using 8
principal components across additive and dominance scores for 22
genotyped SNPs and 89 imputed intermediate loci. `lgsm_genotypes`
contains the 22 genotyped SNPs:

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

Eight components explain 85% of the variance among the 44 marker scores
(compared with 89% of 222 scores in the paper). Dimension 1 captures
body weight, liver, and the other organs except spleen, accounting for
83% of the genetic variance (versus limb length at 85% in the paper).
Dimension 2 contrasts heart against fat pad and accounts for 8% of the
genetic variance (versus body and organ weight at 8% and `p = 0.090` in
the paper), reaching `p = 0.04` under the sequential test.

``` r

plot(fit6)
```

![plot of chunk scree6](figures/indri-mgp-scree6-1.png)

plot of chunk scree6

### Bootstrap intervals (Figure 6)

To evaluate coefficient stability rather than perform hypothesis
testing, the paper computed 90% bootstrap intervals for both dimensions.
Below, fixed effects are partialled out once (preventing resamples from
dropping a cohort level), mice are resampled with replacement, and signs
in each replicate are aligned with the original fit:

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

For dimension 1, additive coefficients (blue) increase toward the distal
end of chromosome 6. Consistent with Figure 6 of the paper, dimension 1
has relatively narrow bootstrap intervals, whereas dimension 2 has wide
intervals with most phenotypic loadings overlapping zero.

## The other three approaches (Appendix C)

Appendix C of the paper compared approaches i, iii, and iv on the same
data. Approach iii required reducing the traits to their leading
principal components (four of 11 in the paper; three of six here), while
approach iv requires no matrix inversion:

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

Approaches i and iv recover essentially the same first two dimensions as
approach ii (cosines \>= 0.99). Approach iii, which maximises
heritability, diverges most (cosine 0.91 for dimension 1), matching the
paper’s observation that it is the least stable variant. Because
approach iii scales its vectors differently (`b = (Y'Y)^-1/2 v`), only
directions are comparable.

## Relatedness

The paper also evaluated a generalised least-squares (GLS) formulation
using a relationship matrix as `Omega` and reported that it had a
limited effect on the results. Below,
[`indri_mgp()`](https://diogro.github.io/indri/reference/indri_mgp.md)
is fitted using both the F3 relationship matrix `A` alone and `A + I`
(corresponding to the phenotypic covariance of relatives at a
heritability near 0.5):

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

The resulting dimensions retain nearly identical directions (cosines \>=
0.97). The first dimension accounts for a somewhat smaller share of the
genetic variance under GLS, more noticeably with `A` alone than with
`A + I`, consistent with the paper’s observation of a limited effect.
Whitening by `A` alone removes all variance shared among sibs as though
traits were completely heritable, whereas `A + delta I` reflects the
phenotypic covariance among relatives.

### The nurse

Many of these mice were raised by a female other than their mother, and
mice that share a nurse resemble each other for reasons other than their
genes. The method has no random effects, but `A` can be any covariance
among the mice. We estimate how much of the variance is genetic, due to
the nurse, and residual with
[`fit_G()`](https://diogro.github.io/indri/reference/fit_G.md), average
these shares over the six traits, and use the resulting covariance:

``` r

nurse <- as.character(d$NURSE)
parts <- fit_G(Y, X = X, A = A, random = list(nurse = nurse), cores = cores,
               seed = 1, progress = FALSE)
variances <- cbind(genetic = diag(parts$G), nurse = diag(parts$random$nurse),
                   residual = diag(parts$E))
shares <- variances / rowSums(variances)
round(rbind(shares, mean = colMeans(shares)), 2)
#>        genetic nurse residual
#> FATPAD    0.48  0.03     0.49
#> HEART     0.23  0.06     0.71
#> KIDNEY    0.48  0.05     0.47
#> SPLEEN    0.22  0.03     0.74
#> LIVER     0.41  0.06     0.53
#> WEEK10    0.78  0.03     0.19
#> mean      0.44  0.04     0.52
w <- colMeans(shares)
V <- w[["genetic"]] * A + w[["nurse"]] * outer(nurse, nurse, "==") +
  w[["residual"]] * diag(nrow(A))
with_nurse <- indri_mgp(Y, dosage, X = X, A = V, dominance = TRUE,
                        scale = TRUE, n_components = 80,
                        n_permutations = 9999, seed = 1, cores = cores)
data.frame(dim = 1:6, fraction = round(fit$dims$fraction, 3),
           fraction_nurse = round(with_nurse$dims$fraction, 3),
           cosine_b = round(abs(colSums(with_nurse$b * fit$b)), 2),
           p_nurse = signif(with_nurse$dims$p_value, 2))
#>      dim fraction fraction_nurse cosine_b p_nurse
#> dim1   1    0.671          0.602     1.00  0.0001
#> dim2   2    0.126          0.163     0.99  0.0001
#> dim3   3    0.084          0.099     0.99  0.0001
#> dim4   4    0.051          0.059     0.04  0.0001
#> dim5   5    0.043          0.052     0.04  0.0001
#> dim6   6    0.025          0.025     0.99  0.0048
```

The nurse accounts for 3 to 6% of the variance of these traits, measured
in adult mice, against 38% for growth in the second week (*Estimating G
for many traits*). Including it changes little beyond what relatedness
already does: the first dimension holds 60% of the genetic variance, as
with `A + I`, and all six dimensions remain significant. Dimensions 1,
2, 3 and 6 keep their directions (cosines \>= 0.99). Dimensions 4 and 5,
which hold similar shares, exchange places, so their order should not be
interpreted.

## Summary

|  | paper (F2 and F3, 11 traits) | here (F3, 6 traits) |
|----|----|----|
| mice | 1581 | 1521 |
| variance held by 80 components | 76% | 75% |
| dimension 1 | limb length, 72% | general size, 67% |
| `r2` of dimension 1 (in-sample / leave-one-out) | 0.43 / 0.36 | 0.39 / 0.32 |
| variance in first three dimensions | 87% | 88% |
| significant dimensions | 1 and 3 (paper’s test, all mice) | all six (sequential test, within families) |
| chromosome 6, dimension 1 | limb length, 85% | general size, 83% |
| other approaches | similar first two dimensions | similar; approach iii least stable |
| relationship matrix (GLS) | limited effect | limited effect, also with the nurse |

## Reference

Mitteroecker, P., Cheverud, J. M. and Pavlicev, M. (2016). Multivariate
analysis of genotype-phenotype association. *Genetics* 202, 1345-1363.
[doi:10.1534/genetics.115.181339](https://doi.org/10.1534/genetics.115.181339).
