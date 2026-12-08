# Window variance-component scans (indri_gwas_local()): the low-rank REML
# against a dense likelihood, the score test against its dense formula, and
# the interface.

sim_local <- function(seed = 1, N = 80, P = 2, M = 30, Fn = 5) {
  set.seed(seed)
  founders <- matrix(stats::rbinom(Fn * M, 1, 0.5), Fn)
  mosaic <- function() {
    b <- sort(sample(2:M, 2)); f <- sample(Fn, 3, TRUE)
    h <- founders[f[1], ]
    h[b[1]:M] <- founders[f[2], b[1]:M]; h[b[2]:M] <- founders[f[3], b[2]:M]
    h
  }
  H <- array(0, c(N, 2, M), dimnames = list(NULL, NULL, paste0("m", seq_len(M))))
  for (i in seq_len(N)) for (h in 1:2) H[i, h, ] <- mosaic()
  geno <- H[, 1, ] + H[, 2, ]
  fam <- rep(seq_len(N / 4), each = 4)                  # A from families, not markers
  A <- 0.5 * outer(fam, fam, "==") + 0.5 * diag(N)
  tr <- paste0("t", P:1)
  G <- 0.5 * diag(P) + 0.2; E <- diag(P) + 0.1 * (1 - diag(P))
  dimnames(G) <- dimnames(E) <- list(tr, tr)
  X <- cbind(1, stats::rnorm(N))
  Y <- matrix(stats::rnorm(N * P), N, P, dimnames = list(NULL, tr)) +
    X %*% matrix(stats::rnorm(2 * P), 2) + 0.8 * outer(geno[, 12] - 1, rep(1, P))
  list(Y = Y, X = X, A = A, G = G, E = E, H = H)
}

# REML criterion of vec(Y) ~ N(vec(X B), s2 (G (x) A + tau G (x) K + delta E (x) I)).
dense_local_reml <- function(Y, X, G, E, A, K, tau, delta) {
  N <- nrow(Y); P <- ncol(Y)
  V <- kronecker(G, A) + tau * kronecker(G, K) + delta * kronecker(E, diag(N))
  D <- kronecker(diag(P), X)
  f <- dense_gls(c(Y), D, solve(V))
  n <- N * P - ncol(D)
  0.5 * (determinant(V)$modulus + determinant(f$A)$modulus + n * log(f$q / n))
}

dense_local_lrt <- function(Y, X, G, E, A, K, delta, refit = FALSE) {
  f <- function(tau, dl) dense_local_reml(Y, X, G, E, A, K, tau, dl)
  c0 <- f(0, delta)
  c1 <- if (refit) {
    stats::optim(c(log(delta), 0), function(p) f(exp(p[2]), exp(p[1])),
                 control = list(reltol = 1e-12))$value
  } else {
    {
    dm <- max(eigen(solve(E, G), only.values = TRUE)$values)
    stats::optimize(function(lk) f(exp(lk) * delta / dm, delta), c(-15, 6), tol = 1e-9)$objective
  }
  }
  max(0, 2 * (c0 - c1))
}

# Uncentred window relationship: REML must not see the centring the scan does.
window_K <- function(H, idx, kernel) {
  b <- indri:::.indri_local_windows(H[, , idx, drop = FALSE], NULL, length(idx),
                                    length(idx), kernel, dim(H)[1], NULL)
  tcrossprod(b$loadings[[1]])
}

test_that("the window LRT matches a dense REML fit", {
  s <- sim_local()
  for (kernel in c("identical", "match")) {
    sc <- indri_gwas_local(s$Y, s$H, G = s$G, E = s$E, A = s$A, X = s$X,
                           window = 10, step = 10, kernel = kernel)
    sr <- indri_gwas_local(s$Y, s$H, G = s$G, E = s$E, A = s$A, X = s$X,
                           window = 10, step = 10, kernel = kernel, background = "refit")
    for (w in 1:3) {
      K <- window_K(s$H, (w - 1) * 10 + 1:10, kernel)
      expect_equal(unname(sc$stat[w]),
                   dense_local_lrt(s$Y, s$X, s$G, s$E, s$A, K, sc$delta), tolerance = 1e-5)
      expect_equal(unname(sr$stat[w]),
                   dense_local_lrt(s$Y, s$X, s$G, s$E, s$A, K, sc$delta, refit = TRUE),
                   tolerance = 1e-4)
      expect_gte(sr$stat[w], sc$stat[w] - 1e-8)
    }
  }
  expect_lt(min(sc$pvalues), 0.01)          # the window holding the planted marker
})

test_that("single-trait scans are one-trait multi-trait scans", {
  s <- sim_local(P = 2)
  st <- indri_gwas_local(s$Y, s$H, A = s$A, X = s$X, window = 10, step = 10,
                         mode = "single_trait")
  for (k in colnames(s$Y)) {
    one <- indri_gwas_local(s$Y[, k, drop = FALSE], s$H, G = matrix(1), E = matrix(st$delta[[k]]),
                            A = s$A, X = s$X, window = 10, step = 10, delta = 1)
    expect_equal(unname(st$stat[, k]), unname(one$stat), tolerance = 1e-6)
  }
  df <- as.data.frame(st)
  expect_equal(nrow(df), 2 * 3)
  expect_setequal(df$trait, colnames(s$Y))
})

test_that("the score statistic matches its dense formula", {
  s <- sim_local()
  sc <- indri_gwas_local(s$Y, s$H, G = s$G, E = s$E, A = s$A, X = s$X,
                         window = 10, step = 10, kernel = "match", test = "score")
  N <- nrow(s$Y); P <- ncol(s$Y)
  V <- kronecker(s$G, s$A) + sc$delta * kronecker(s$E, diag(N))
  Vi <- solve(V); D <- kronecker(diag(P), s$X)
  Pm <- Vi - Vi %*% D %*% solve(crossprod(D, Vi %*% D), crossprod(D, Vi))
  y <- c(s$Y); s2 <- drop(crossprod(y, Pm %*% y)) / (N * P - ncol(D))
  hat <- s$X %*% solve(crossprod(s$X), t(s$X))
  for (w in 1:3) {
    K <- window_K(s$H, (w - 1) * 10 + 1:10, "match")
    Kc <- (diag(N) - hat) %*% K %*% (diag(N) - hat)      # the scan's scale for K
    GK <- kronecker(s$G, K / mean(diag(Kc)))             # uncentred: P sees no difference
    Q <- drop(crossprod(y, Pm %*% GK %*% Pm %*% y)) / s2
    e <- Re(eigen(Pm %*% GK, only.values = TRUE)$values)
    nu <- e[e > 1e-8 * max(e)]
    expect_equal(unname(sc$stat[w]), Q, tolerance = 1e-6)
    expect_equal(unname(sc$pvalues[w]), indri:::.indri_liu_pvalue(Q, nu), tolerance = 1e-6)
  }
})

test_that("the Liu approximation follows a weighted chi-square", {
  set.seed(3)
  nu <- c(3, 1, 0.5, 0.5, 0.2)
  draws <- colSums(nu * matrix(stats::rchisq(5 * 2e5, 1), 5))
  for (q in stats::quantile(draws, c(0.5, 0.9, 0.99)))
    expect_equal(indri:::.indri_liu_pvalue(q, nu), mean(draws > q), tolerance = 0.1)
})

test_that("window loadings can be passed directly", {
  s <- sim_local()
  b <- indri:::.indri_local_windows(s$H, NULL, 10, 10, "match", nrow(s$Y), NULL)
  a <- indri_gwas_local(s$Y, s$H, G = s$G, E = s$E, A = s$A, X = s$X, window = 10,
                        step = 10, kernel = "match")
  d <- indri_gwas_local(s$Y, windows = b$loadings, window_info = b$info, G = s$G,
                        E = s$E, A = s$A, X = s$X)
  expect_equal(unname(d$stat), unname(a$stat), tolerance = 1e-10)
  expect_equal(d$snp_info$snp, a$snp_info$snp)
})

test_that("windows follow chromosomes and the interface is checked", {
  s <- sim_local(M = 30)
  info <- data.frame(snp = dimnames(s$H)[[3]], chrom = rep(1:2, c(18, 12)),
                     pos = c(1:18, 1:12))
  w <- indri_gwas_local(s$Y, s$H, G = s$G, E = s$E, A = s$A, snp_info = info,
                        window = 8, step = 4)
  expect_true(all(table(w$snp_info$chrom) == c(3, 2)))
  expect_true(all(w$snp_info$n_markers == 8))
  expect_s3_class(w, "indri_gwas_local")
  expect_output(print(w), "window variance-component scan")
  expect_error(indri_gwas_local(s$Y, s$H, A = s$A), "multi-trait scan needs")
  expect_error(indri_gwas_local(s$Y, A = s$A, G = s$G, E = s$E), "one of `haplotypes`")
  expect_error(indri_gwas_local(s$Y, s$H, G = s$G, E = s$E, A = s$A, test = "score",
                                background = "refit"), "no fit per window")
  expect_error(indri_gwas_local(s$Y, s$H[, 1, , drop = FALSE], G = s$G, E = s$E, A = s$A),
               "individuals by 2 by markers")
})

test_that("windows with a nurse effect match a dense REML fit", {
  s <- sim_local(N = 80)
  N <- nrow(s$Y); P <- ncol(s$Y)
  nurse <- rep(seq_len(N / 8), each = 8)[sample(N)]
  Zn <- outer(nurse, sort(unique(nurse)), "==") * 1
  C <- 0.3 * diag(P) - 0.1 * (1 - diag(P)); dimnames(C) <- dimnames(s$G)
  rnd <- list(nurse = nurse); rc <- list(nurse = C)
  lrt <- indri_gwas_local(s$Y, s$H, G = s$G, E = s$E, A = s$A, X = s$X, window = 10,
                          step = 10, kernel = "match", random = rnd, random_cov = rc)
  sco <- indri_gwas_local(s$Y, s$H, G = s$G, E = s$E, A = s$A, X = s$X, window = 10,
                          step = 10, kernel = "match", random = rnd, random_cov = rc,
                          test = "score")
  base <- kronecker(C, tcrossprod(Zn))
  reml <- function(K, tau) {
    V <- kronecker(s$G, s$A) + base + tau * kronecker(s$G, K) +
      lrt$delta * kronecker(s$E, diag(N))
    D <- kronecker(diag(P), s$X)
    f <- dense_gls(c(s$Y), D, solve(V))
    n <- N * P - ncol(D)
    0.5 * (determinant(V)$modulus + determinant(f$A)$modulus + n * log(f$q / n))
  }
  V0 <- kronecker(s$G, s$A) + base + lrt$delta * kronecker(s$E, diag(N))
  Vi <- solve(V0); D <- kronecker(diag(P), s$X)
  Pm <- Vi - Vi %*% D %*% solve(crossprod(D, Vi %*% D), crossprod(D, Vi))
  y <- c(s$Y); s2 <- drop(crossprod(y, Pm %*% y)) / (N * P - ncol(D))
  hat <- s$X %*% solve(crossprod(s$X), t(s$X))
  for (w in 1:3) {
    K <- window_K(s$H, (w - 1) * 10 + 1:10, "match")
    K <- K / mean(diag((diag(N) - hat) %*% K %*% (diag(N) - hat)))
    dm <- max(eigen(solve(s$E, s$G), only.values = TRUE)$values)
    o <- stats::optimize(function(lk) reml(K, exp(lk) * lrt$delta / dm), c(-15, 6), tol = 1e-9)
    expect_equal(unname(lrt$stat[w]), max(0, 2 * (reml(K, 0) - o$objective)),
                 tolerance = 1e-5)
    GK <- kronecker(s$G, K)
    expect_equal(unname(sco$stat[w]),
                 drop(crossprod(y, Pm %*% GK %*% Pm %*% y)) / s2, tolerance = 1e-6)
  }
  # a zero nurse covariance gives the scan without random terms
  z <- indri_gwas_local(s$Y, s$H, G = s$G, E = s$E, A = s$A, X = s$X, window = 10,
                        step = 10, kernel = "match", random = rnd,
                        random_cov = list(nurse = C * 0))
  plain <- indri_gwas_local(s$Y, s$H, G = s$G, E = s$E, A = s$A, X = s$X, window = 10,
                            step = 10, kernel = "match")
  expect_equal(z$delta, plain$delta, tolerance = 1e-6)
  expect_equal(unname(z$stat), unname(plain$stat), tolerance = 1e-5)
  # single trait
  st <- indri_gwas_local(s$Y, s$H, G = s$G, E = s$E, A = s$A, X = s$X, window = 10,
                         step = 10, kernel = "match", mode = "single_trait",
                         random = rnd, random_cov = rc)
  expect_equal(dim(st$pvalues), c(3L, P))
  expect_error(indri_gwas_local(s$Y, s$H, G = s$G, E = s$E, A = s$A, window = 10,
                                random = rnd, random_cov = rc, background = "refit"),
               "background")
})

test_that("the variance share, summary and plot describe the window scan", {
  s <- sim_local()
  w <- indri_gwas_local(s$Y, s$H, G = s$G, E = s$E, A = s$A, X = s$X, window = 10, step = 10)
  expect_equal(dim(w$share), c(3L, 2L))
  expect_true(all(w$share >= 0 & w$share < 1))
  a <- mean(diag(s$A))
  for (k in colnames(s$Y))
    expect_equal(unname(w$share[, k]),
                 unname(w$tau * s$G[k, k] / ((a + w$tau) * s$G[k, k] + w$delta * s$E[k, k])))
  st <- indri_gwas_local(s$Y, s$H, A = s$A, X = s$X, window = 10, step = 10,
                         mode = "single_trait")
  expect_equal(unname(st$share), unname(st$tau / (a + st$tau + rep(st$delta, each = 3))))
  expect_true(all(st$share < 1))                       # bounded even where tau is not
  sm <- summary(st)
  expect_s3_class(sm, "summary.indri_gwas_local")
  expect_true(sm$boundary >= 0 && sm$boundary <= 1)
  expect_false("lambda_gc" %in% names(sm))
  expect_output(print(sm), "single-trait window scan")
  expect_true(all(c("share", "pvalue") %in% names(sm$top)))
  expect_true(all(paste0("share_", colnames(s$Y)) %in% names(as.data.frame(w))))
  skip_if_not_installed("ggplot2")
  p <- plot(w)
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$title, "window scan")
  expect_match(plot(st, trait = "t1")$labels$title, "t1")
})

test_that("founder windows match the same loadings passed as windows", {
  s <- sim_local()
  N <- nrow(s$Y)
  set.seed(9)
  Fd <- array(stats::runif(N * 4 * 12), c(N, 4, 12))
  Fd <- 2 * sweep(Fd, c(1, 3), apply(Fd, c(1, 3), sum), "/")      # dosages sum to 2
  info <- data.frame(snp = paste0("p", 1:12), chrom = rep(1:2, c(7, 5)), pos = c(1:7, 1:5))
  nurse <- rep(seq_len(N / 8), each = 8)
  C <- 0.3 * diag(2); dimnames(C) <- dimnames(s$G)
  for (rnd in list(NULL, list(nurse = nurse))) {
    rc <- if (!is.null(rnd)) list(nurse = C)
    f <- indri_gwas_local(s$Y, founders = Fd, snp_info = info, window = 3, step = 1,
                          G = s$G, E = s$E, A = s$A, X = s$X, random = rnd, random_cov = rc)
    # the same windows, built by hand
    wt <- c(1, 2, 1) / 4
    L <- lapply(seq_len(nrow(f$snp_info)), function(w) {
      k <- match(f$snp_info$start[w], info$snp):match(f$snp_info$end[w], info$snp)
      do.call(cbind, lapply(seq_along(k), function(i) Fd[, , k[i]] * sqrt(wt[i])))
    })
    h <- indri_gwas_local(s$Y, windows = L, window_info = f$snp_info, G = s$G, E = s$E,
                          A = s$A, X = s$X, random = rnd, random_cov = rc)
    expect_equal(unname(f$stat), unname(h$stat), tolerance = 1e-8)
    expect_equal(nrow(f$snp_info), (7 - 2) + (5 - 2))
  }
  one <- indri_gwas_local(s$Y, founders = Fd, snp_info = info, window = 1, G = s$G,
                          E = s$E, A = s$A, X = s$X, cores = 2)
  expect_equal(length(one$pvalues), 12L)
  expect_equal(one$rank[[1]], 3L)                    # 4 founders, centred: rank 3
  expect_output(print(one), "founder-dosage positions")
  expect_error(indri_gwas_local(s$Y, founders = Fd, window = 3, weights = 1:2, G = s$G,
                                E = s$E, A = s$A), "weights")
  # the methods take founder windows, multi- and single-trait, with the nurse
  st <- indri_gwas_local(s$Y, founders = Fd, snp_info = info, window = 3, G = s$G,
                         E = s$E, A = s$A, X = s$X, mode = "single_trait", test = "score",
                         random = list(nurse = nurse), random_cov = list(nurse = C))
  df <- as.data.frame(f)
  expect_equal(df$snp, f$snp_info$snp)
  expect_true(all(c("start", "end", "n_markers", paste0("share_", colnames(s$Y))) %in% names(df)))
  expect_equal(nrow(as.data.frame(st)), nrow(st$snp_info) * ncol(s$Y))
  expect_output(print(summary(f)), "window")
  expect_output(print(summary(st)), "single-trait window scan")
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(f), "ggplot")
  expect_match(plot(st, trait = colnames(s$Y)[2])$labels$title, colnames(s$Y)[2])
})
