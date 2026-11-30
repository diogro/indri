# indri_mgp(): multivariate genotype-phenotype mapping (Mitteroecker,
# Cheverud and Pavlicev 2016). The references are the paper's matrices,
# formed the slow, obvious way.

mgp_data <- function(N = 200L, M = 12L, P = 4L, seed = 1L) {
  set.seed(seed)
  geno <- matrix(stats::rbinom(N * M, 2L, 0.5), N, M,
                 dimnames = list(paste0("i", seq_len(N)), paste0("snp", seq_len(M))))
  B <- matrix(0, M, P)
  B[1:3, ] <- stats::rnorm(3 * P, sd = 0.4)
  Y <- geno %*% B + matrix(stats::rnorm(N * P), N, P)
  dimnames(Y) <- list(rownames(geno), paste0("t", seq_len(P)))
  list(Y = Y, geno = geno)
}

inv_sqrt <- function(S) {
  e <- eigen(S, symmetric = TRUE)
  e$vectors %*% (t(e$vectors) / sqrt(e$values))
}

centre <- function(x) sweep(x, 2L, colMeans(x))

# Columns equal up to sign.
expect_cols_equal <- function(x, y, tol = 1e-8) {
  x <- unname(as.matrix(x))
  y <- unname(as.matrix(y))
  s <- sign(colSums(x * y))
  expect_equal(sweep(x, 2L, s, "*"), y, tolerance = tol)
}

test_that("each approach is the SVD of the paper's matrix (Eqs. 2-4, iv)", {
  dat <- mgp_data()
  Z <- centre(dat$geno)
  Y <- centre(dat$Y)
  n1 <- nrow(Y) - 1
  S <- inv_sqrt(crossprod(Z))
  F <- solve(crossprod(Z), crossprod(Z, Y))
  G <- S %*% crossprod(Z, Y)
  H <- G %*% inv_sqrt(crossprod(Y))
  C <- crossprod(Z, Y)

  for (case in list(list("effect", F, function(u) u, function(v) v),
                    list("variance", G, function(u) S %*% u, function(v) v),
                    list("heritability", H, function(u) S %*% u,
                         function(v) inv_sqrt(crossprod(Y)) %*% v),
                    list("covariance", C, function(u) u, function(v) v))) {
    fit <- indri_mgp(dat$Y, dat$geno, approach = case[[1]])
    s <- svd(case[[2]])
    expect_equal(fit$dims$singular_value, s$d[seq_len(nrow(fit$dims))],
                 tolerance = 1e-8, info = case[[1]])
    expect_cols_equal(fit$b, case[[4]](s$v))
    expect_cols_equal(fit$a, case[[3]](s$u[, seq_len(ncol(fit$a))]))
  }
  # The quantities of Table 1 and their scaling.
  fit <- indri_mgp(dat$Y, dat$geno)
  expect_equal(fit$dims$genetic_variance, svd(G)$d^2 / n1)
  expect_equal(fit$dims$fraction, svd(G)$d^2 / sum(svd(G)$d^2))
  expect_equal(fit$df, n1)
  # Genetic latent variables uncorrelated, a_i' Z'Z a_j = delta_ij; the
  # phenotypic coefficients orthonormal; the explained share is Var_G / Var_P.
  expect_equal(unname(crossprod(fit$scores_genetic)), diag(4), tolerance = 1e-8)
  expect_equal(unname(crossprod(fit$b)), diag(4), tolerance = 1e-8)
  expect_equal(fit$dims$r2, fit$dims$genetic_variance /
                 fit$dims$phenotypic_variance, tolerance = 1e-8)
  # Eq. B2: the marker-implied genetic covariance.
  expect_equal(unname(fit$G_markers),
               unname(crossprod(Y, Z %*% F)) / n1, tolerance = 1e-8)
  expect_equal(dimnames(fit$G_markers), list(colnames(dat$Y), colnames(dat$Y)))
})

test_that("heritability is canonical correlation analysis", {
  dat <- mgp_data(seed = 2L)
  fit <- indri_mgp(dat$Y, dat$geno, approach = "heritability")
  cc <- stats::cancor(dat$geno, dat$Y)$cor
  expect_equal(fit$dims$heritability, cc^2, tolerance = 1e-8)
  expect_equal(fit$dims$r2, cc^2, tolerance = 1e-8)
})

test_that("Figure S1, panel A: two independent loci, effects 3 and 1", {
  set.seed(3)
  n <- 101L
  G <- qr.Q(qr(cbind(1, matrix(stats::rnorm(n * 2), n, 2))))[, 2:3]
  G <- G * sqrt(n - 1)                       # exactly uncorrelated, unit variance
  Y <- cbind(P1 = 3 * G[, 1], P2 = G[, 2])
  colnames(G) <- c("G1", "G2")
  # (the scores here are not dosages; the method takes any numeric scores)
  ef <- indri_mgp(Y, G, approach = "effect")
  expect_equal(ef$dims$effect, c(3, 1), tolerance = 1e-10)
  expect_cols_equal(ef$a, diag(2))
  va <- indri_mgp(Y, G, approach = "variance")
  expect_equal(va$dims$genetic_variance, c(9, 1), tolerance = 1e-10)
  expect_cols_equal(va$a, diag(2) * 0.1)          # 1 / sqrt(n - 1)
  he <- indri_mgp(Y, G, approach = "heritability")
  expect_equal(he$dims$heritability, c(1, 1), tolerance = 1e-10)
  co <- indri_mgp(Y, G, approach = "covariance")
  expect_equal(co$dims$covariance, c(3, 1), tolerance = 1e-10)
  # Panel F: a full-rank transformation of the loci leaves the variance
  # approach's singular values and phenotypic vectors unchanged (Appendix B).
  T <- matrix(c(2, 0, 0.5, 1), 2)
  va2 <- indri_mgp(Y, G %*% T, approach = "variance")
  expect_equal(va2$dims$genetic_variance, c(9, 1), tolerance = 1e-10)
  expect_cols_equal(va2$b, va$b)
  ef2 <- indri_mgp(Y, G %*% T, approach = "effect")
  expect_false(isTRUE(all.equal(ef2$dims$effect, c(3, 1))))
})

test_that("covariates are partialled out of both Y and the genotypes", {
  dat <- mgp_data(seed = 4L)
  sex <- rep(0:1, length.out = nrow(dat$Y))
  X <- cbind(1, sex)
  fit <- indri_mgp(dat$Y, dat$geno, X = X)
  Yr <- qr.resid(qr(X), dat$Y)
  Zr <- qr.resid(qr(X), dat$geno)
  G <- inv_sqrt(crossprod(Zr)) %*% crossprod(Zr, Yr)
  expect_equal(fit$dims$singular_value, svd(G)$d, tolerance = 1e-8)
  expect_equal(fit$dims$genetic_variance, svd(G)$d^2 / (nrow(X) - 2))
  expect_error(indri_mgp(dat$Y, dat$geno, X = cbind(sex)), "constant")
})

test_that("A gives the generalised least-squares matrices of Appendix B", {
  dat <- mgp_data(N = 120L, seed = 5L)
  A <- kronecker(diag(30), matrix(0.5, 4, 4))
  diag(A) <- 1
  fit <- indri_mgp(dat$Y, dat$geno, A = A)
  Oi <- solve(A)
  one <- matrix(1, nrow(A), 1)
  Pm <- Oi - Oi %*% one %*% solve(crossprod(one, Oi %*% one), t(one) %*% Oi)
  G <- inv_sqrt(crossprod(dat$geno, Pm %*% dat$geno)) %*%
    crossprod(dat$geno, Pm %*% dat$Y)
  expect_equal(fit$dims$singular_value, svd(G)$d, tolerance = 1e-8)
  for (ap in c("effect", "covariance")) {
    f <- indri_mgp(dat$Y, dat$geno, A = A, approach = ap)
    M <- if (ap == "effect")
      solve(crossprod(dat$geno, Pm %*% dat$geno),
            crossprod(dat$geno, Pm %*% dat$Y)) else
      crossprod(dat$geno, Pm %*% dat$Y)
    expect_equal(f$dims$singular_value, svd(M)$d, tolerance = 1e-8, info = ap)
  }
  expect_true(fit$relatedness)
  expect_error(indri_mgp(dat$Y, dat$geno, A = A - diag(nrow(A))),
               "positive definite")
})

test_that("n_components is the regression on the first principal components", {
  dat <- mgp_data(M = 30L, seed = 6L)
  Z <- centre(dat$geno)
  pcs <- svd(Z)$u[, 1:8] %*% diag(svd(Z)$d[1:8])
  fit <- indri_mgp(dat$Y, dat$geno, n_components = 8)
  ref <- indri_mgp(dat$Y, pcs)
  expect_equal(fit$dims$singular_value, ref$dims$singular_value, tolerance = 1e-8)
  expect_cols_equal(fit$b, ref$b)
  expect_equal(fit$n_components, 8L)
  expect_equal(fit$component_variance, sum(svd(Z)$d[1:8]^2) / sum(svd(Z)$d^2))
  # the coefficients map back to the loci: Z a reproduces the PC-scale scores
  expect_cols_equal(fit$scores_genetic, ref$scores_genetic)
  expect_warning(indri_mgp(dat$Y, dat$geno, n_components = 99), "non-null")
})

test_that("ridge replaces Z'Z by Z'Z + gamma I", {
  dat <- mgp_data(seed = 7L)
  Z <- centre(dat$geno)
  Y <- centre(dat$Y)
  g <- 50
  Sg <- inv_sqrt(crossprod(Z) + g * diag(ncol(Z)))
  fit <- indri_mgp(dat$Y, dat$geno, ridge = g)
  s <- svd(Sg %*% crossprod(Z, Y))
  expect_equal(fit$dims$singular_value, s$d, tolerance = 1e-8)
  expect_cols_equal(fit$b, s$v)
  expect_cols_equal(fit$a, Sg %*% s$u)
  ef <- indri_mgp(dat$Y, dat$geno, ridge = g, approach = "effect")
  expect_equal(ef$dims$singular_value,
               svd(solve(crossprod(Z) + g * diag(ncol(Z)), crossprod(Z, Y)))$d,
               tolerance = 1e-8)
  expect_error(indri_mgp(dat$Y, dat$geno, approach = "covariance", ridge = 1),
               "inverts no")
})

test_that("more markers than individuals warns; PLS does not", {
  dat <- mgp_data(N = 40L, M = 60L, seed = 8L)
  expect_warning(fit <- indri_mgp(dat$Y, dat$geno), "span all 39")
  expect_equal(sum(fit$dims$r2), 4, tolerance = 1e-8)       # perfect overfit
  expect_silent(indri_mgp(dat$Y, dat$geno, n_components = 10))
  expect_silent(indri_mgp(dat$Y, dat$geno, approach = "covariance"))
})

test_that("dominance adds heterozygote columns, split into a and d", {
  dat <- mgp_data(seed = 9L)
  fit <- indri_mgp(dat$Y, dat$geno, dominance = TRUE)
  Z <- cbind(dat$geno, (dat$geno == 1) * 1)
  ref <- indri_mgp(dat$Y, Z)
  expect_equal(fit$dims$singular_value, ref$dims$singular_value, tolerance = 1e-8)
  M <- ncol(dat$geno)
  expect_equal(unname(rbind(fit$a, fit$d)), unname(ref$a), tolerance = 1e-8)
  expect_equal(rownames(fit$d), colnames(dat$geno))
  expect_error(indri_mgp(dat$Y, dat$geno + 0.5, dominance = TRUE), "0, 1 and 2")
})

test_that("monomorphic SNPs get NA coefficients and do not change the fit", {
  dat <- mgp_data(seed = 10L)
  geno <- cbind(dat$geno, flat = 1)
  expect_warning(fit <- indri_mgp(dat$Y, geno), "do not vary")
  ref <- indri_mgp(dat$Y, dat$geno)
  expect_true(all(is.na(fit$a["flat", ])))
  expect_equal(fit$dims$singular_value, ref$dims$singular_value)
  expect_equal(fit$a[colnames(dat$geno), ], ref$a)
})

test_that("rows are matched by name and the signs are fixed", {
  dat <- mgp_data(seed = 11L)
  o <- rev(seq_len(nrow(dat$geno)))
  a <- indri_mgp(dat$Y, dat$geno)
  b <- indri_mgp(dat$Y, dat$geno[o, ])
  expect_equal(a$dims, b$dims)
  expect_equal(a$b, b$b)
  top <- apply(a$b, 2L, function(v) v[which.max(abs(v))])
  expect_true(all(top > 0))
  expect_equal(colnames(a$b), paste0("dim", 1:4))
  expect_equal(rownames(a$b), colnames(dat$Y))
})

test_that("scale standardises the traits; G_markers stays in units of Y", {
  dat <- mgp_data(seed = 12L)
  Y2 <- sweep(dat$Y, 2L, c(1, 10, 100, 0.1), "*")
  s <- indri_mgp(Y2, dat$geno, scale = TRUE)
  ref <- indri_mgp(sweep(Y2, 2L, apply(Y2, 2L, stats::sd), "/"), dat$geno)
  expect_equal(s$dims$singular_value, ref$dims$singular_value, tolerance = 1e-8)
  raw <- indri_mgp(Y2, dat$geno)
  expect_equal(s$G_markers, raw$G_markers, tolerance = 1e-8)
  expect_equal(unname(s$y_sd), unname(apply(Y2, 2L, stats::sd)))
})

test_that("permutation p-values: seeded, small for signal, spread for noise", {
  dat <- mgp_data(N = 300L, seed = 13L)
  fit <- indri_mgp(dat$Y, dat$geno, n_permutations = 199, seed = 1)
  expect_equal(fit$dims$p_value[1], 1 / 200)
  expect_equal(dim(fit$permuted_values), c(199L, 4L))
  again <- indri_mgp(dat$Y, dat$geno, n_permutations = 199, seed = 1)
  expect_identical(fit$dims$p_value, again$dims$p_value)
  # the caller's stream is untouched
  set.seed(99); x1 <- stats::runif(1)
  set.seed(99); indri_mgp(dat$Y, dat$geno, n_permutations = 5, seed = 1)
  expect_equal(stats::runif(1), x1)
  # p-values from the permutation distribution of the k-th singular value
  count <- colSums(sweep(fit$permuted_values, 2L, fit$dims$singular_value, ">="))
  expect_equal(fit$dims$p_value, unname((1 + count) / 200))
  noise <- indri_mgp(unname(dat$Y)[sample(nrow(dat$Y)), ], unname(dat$geno),
                     n_permutations = 199, seed = 2)
  expect_gt(noise$dims$p_value[1], 0.01)
})

test_that("strata restrict the permutations to within their levels", {
  strata <- as.integer(factor(rep(letters[1:5], each = 4)))
  set.seed(1)
  for (i in 1:20) {
    o <- .indri_mgp_permutation(20L, strata)
    expect_equal(strata[o], strata)
    expect_setequal(o, 1:20)
  }
  dat <- mgp_data(N = 100L, seed = 14L)
  fit <- indri_mgp(dat$Y, dat$geno, n_permutations = 9, seed = 1,
                   strata = rep(1:25, each = 4))
  expect_length(fit$dims$p_value, 4L)
  expect_error(indri_mgp(dat$Y, dat$geno, strata = 1:3), "one value")
})

test_that("leave-one-out cross-validation matches a brute-force refit", {
  dat <- mgp_data(N = 60L, M = 6L, P = 3L, seed = 15L)
  fit <- indri_mgp(dat$Y, dat$geno, cv = "loo")
  Z <- dat$geno
  Y <- dat$Y
  obs <- pred <- numeric(nrow(Y))
  for (i in seq_len(nrow(Y))) {
    Zt <- centre(Z[-i, ]); Yt <- centre(Y[-i, ])
    S <- inv_sqrt(crossprod(Zt))
    s <- svd(S %*% crossprod(Zt, Yt))
    b <- s$v[, 1] * sign(sum(s$v[, 1] * fit$b[, 1]))
    a <- S %*% s$u[, 1] * sign(sum(s$v[, 1] * fit$b[, 1]))
    za <- Zt %*% a
    slope <- sum(za * (Yt %*% b)) / sum(za^2)
    pred[i] <- slope * sum((Z[i, ] - colMeans(Z[-i, ])) * a)
    obs[i] <- sum((Y[i, ] - colMeans(Y[-i, ])) * b)
  }
  expect_equal(fit$dims$r2_cv[1],
               1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2),
               tolerance = 1e-8)
  expect_equal(fit$cv, "loo")
  # out of sample is below in sample, and folds run
  expect_lt(fit$dims$r2_cv[1], fit$dims$r2[1])
  k5 <- indri_mgp(dat$Y, dat$geno, cv = 5, seed = 1)
  expect_equal(k5$cv, 5L)
  expect_true(all(is.finite(k5$dims$r2_cv)))
  expect_error(indri_mgp(dat$Y, dat$geno, cv = 1), "folds")
})

test_that("overfitting shows in r2_cv: noise markers, many columns", {
  set.seed(16)
  N <- 150L; M <- 100L
  geno <- matrix(stats::rbinom(N * M, 2L, 0.5), N, M)
  Y <- matrix(stats::rnorm(N * 3), N, 3)
  fit <- indri_mgp(Y, geno, cv = 10, seed = 1)
  expect_gt(fit$dims$r2[1], 0.5)
  expect_lt(fit$dims$r2_cv[1], 0.05)
})

test_that("print, summary and plot work", {
  dat <- mgp_data(seed = 17L)
  fit <- indri_mgp(dat$Y, dat$geno, dominance = TRUE, n_permutations = 9,
                   seed = 1, snp_info = data.frame(snp = colnames(dat$geno),
                                                   chrom = rep(1:3, each = 4)))
  expect_output(print(fit), "genetic variance, reduced-rank regression")
  expect_s3_class(summary(fit), "data.frame")
  skip_if_not_installed("ggplot2")
  scree <- plot(fit)
  expect_s3_class(scree, "ggplot")
  expect_equal(scree$data$fraction, fit$dims$fraction)
  ph <- plot(fit, type = "phenotypic", dims = 1:2)
  expect_equal(nrow(ph$data), 2L * ncol(dat$Y))
  expect_equal(ph$data$value, c(fit$b[, 1:2]))
  ge <- plot(fit, type = "genetic", dims = 1)
  expect_setequal(unique(ge$data$effect), c("additive", "dominance"))
  expect_equal(nrow(ge$data), 2L * ncol(dat$geno))
  # chromosomes end to end, in order
  add <- ge$data[ge$data$effect == "additive", ]
  expect_true(all(diff(add$x) > 0))
  for (p in list(scree, ph, ge)) expect_gt(length(ggplot2::ggplot_build(p)$data), 0L)
  expect_error(indri_mgp(dat$Y, dat$geno, n_components_Y = 2),
               "heritability")
  expect_error(indri_mgp(cbind(dat$Y[, 1], NA), dat$geno), "missing")
})

test_that("the sequential test permutes what is left after earlier dimensions", {
  dat <- mgp_data(N = 150L, seed = 18L)
  seq <- indri_mgp(dat$Y, dat$geno, n_permutations = 49, seed = 3)
  # by hand: remove the first k - 1 trait directions, permute, first value
  Z <- centre(dat$geno)
  Y <- centre(dat$Y)
  S <- inv_sqrt(crossprod(Z))
  G <- S %*% crossprod(Z, Y)
  V <- svd(G)$v
  set.seed(3)
  perms <- vapply(1:49, function(i) sample.int(nrow(Y)), integer(nrow(Y)))
  null1 <- apply(perms, 2L, function(o) svd(S %*% crossprod(Z, Y[o, ]))$d[1])
  expect_equal(unname(seq$permuted_values[, 1]), null1, tolerance = 1e-8)
  for (k in 2:3) {
    Pk <- diag(ncol(Y)) - V[, 1:(k - 1)] %*% t(V[, 1:(k - 1)])
    expect_equal(svd(G %*% Pk)$d[1], seq$dims$singular_value[k])  # observed
    null <- apply(perms, 2L, function(o)
      svd(S %*% crossprod(Z, Y[o, ]) %*% Pk)$d[1])
    expect_equal(unname(seq$permuted_values[, k]), null, tolerance = 1e-8)
  }
})

test_that("the sequential test holds its level after a strong dimension", {
  # one real dimension, noise beyond: the paper's test (the k-th permuted
  # singular value, computed by hand here) rejects dimension 2 too often,
  # the sequential one does not (20 replicates; measured 0.21 vs 0.03 over
  # 100 at this size)
  set.seed(19)
  rej <- replicate(20, {
    N <- 400L; M <- 60L
    Z <- matrix(stats::rbinom(N * M, 2L, 0.5), N, M)
    Y <- (Z[, 1:10] %*% rep(0.25, 10)) %*% t(c(1, 1, 1, 1, 0, 0) / 2) +
      matrix(stats::rnorm(N * 6), N, 6)
    s <- sample.int(1e6, 1)
    fit <- indri_mgp(Y, Z, n_permutations = 99, seed = s)
    U <- svd(centre(Z))$u
    Yc <- centre(Y)
    obs <- svd(crossprod(U, Yc))$d[2]
    null <- replicate(99, svd(crossprod(U, Yc[sample.int(N), ]))$d[2])
    c(seq = fit$dims$p_value[2], rank = (1 + sum(null >= obs)) / 100) <= 0.05
  })
  expect_lte(mean(rej["seq", ]), 0.10)
  expect_gt(mean(rej["rank", ]), mean(rej["seq", ]))
})
