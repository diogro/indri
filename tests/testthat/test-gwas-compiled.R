# The compiled scan kernels (src/scan*.cpp, src/mgp.cpp): what the comparisons
# with dense GLS in the other scan tests do not reach.

compiled_data <- function(N = 60L, P = 3L, M = 150L) {
  fam <- rep(seq_len(N / 5), each = 5)
  A <- 0.5 * outer(fam, fam, "==") + diag(0.5, N)
  tr <- paste0("trait", seq_len(P))
  G <- matrix(0.2, P, P, dimnames = list(tr, tr)) + diag(0.4, P)
  E <- diag(P)
  dimnames(E) <- dimnames(G)
  # M above 128 and N P above 32 columns cross the block borders of the kernels
  list(Y = matrix(stats::rnorm(N * P), N, dimnames = list(NULL, tr)),
       g = matrix(stats::rbinom(N * M, 2, 0.4), N), A = A, G = G, E = E,
       X = cbind(1, sex = rep(0:1, length.out = N)),
       nurse = list(nurse = factor(rep(1:10, length.out = N))))
}

test_that("SNPs in the span of the covariates are not tested", {
  set.seed(1)
  s <- compiled_data()
  s$g[, 2] <- s$X[, "sex"]
  s$g[, 3] <- 2 - s$X[, "sex"]
  scan <- function(...) indri_gwas(s$Y, s$g, G = s$G, E = s$E, A = s$A,
                                   X = s$X, ...)
  expect_identical(which(is.na(scan()$pvalues)), 2:3, ignore_attr = TRUE)
  single <- scan(mode = "single_trait")$pvalues
  expect_true(all(is.na(single[2:3, ])))
  expect_false(anyNA(single[-(2:3), ]))
  random <- scan(random = s$nurse, random_cov = list(nurse = 0.2 * s$E))
  expect_identical(which(is.na(random$pvalues)), 2:3, ignore_attr = TRUE)
})

test_that("the number of threads does not change a scan", {
  set.seed(2)
  s <- compiled_data()
  same <- function(...) {
    fits <- lapply(1:2, function(cores) {
      x <- indri_gwas(s$Y, s$g, G = s$G, E = s$E, A = s$A, X = s$X, ...,
                      cores = cores)
      x$call <- NULL
      x
    })
    expect_identical(fits[[1]], fits[[2]])
  }
  same()
  same(mode = "single_trait")
  same(model = "lm")
  same(gxe = "sex")
  same(random = s$nurse, random_cov = list(nurse = 0.2 * s$E))
})

test_that("a random term without variance changes nothing", {
  set.seed(3)
  s <- compiled_data(M = 20L)
  scan <- function(...) indri_gwas(s$Y, s$g, G = s$G, E = s$E, A = s$A,
                                   X = s$X, delta = 1, ...)
  expect_equal(scan(random = s$nurse, random_cov = list(nurse = 0 * s$E))$pvalues,
               scan()$pvalues, tolerance = 1e-8)
})

test_that("the permuted singular values of indri_mgp() are those of svd()", {
  set.seed(4)
  top <- function(M, Q, k) {
    Qk <- Q[, seq_len(k - 1L), drop = FALSE]
    svd(M - M %*% Qk %*% t(Qk), nu = 0L, nv = 0L)$d[1L]
  }
  for (n in list(c(12, 5), c(5, 12))) {
    M <- matrix(stats::rnorm(prod(n)), n[1])
    Q <- qr.Q(qr(matrix(stats::rnorm(n[2]^2), n[2])))
    dims <- c(1L, 2L, 4L)
    expect_equal(.Call(C_indri_mgp_values, M, Q, dims),
                 vapply(dims, function(k) top(M, Q, k), 0), tolerance = 1e-10)
    # with the leading dimensions out, little is left of a nearly low-rank M
    e <- svd(M, nv = n[2])
    M <- e$u %*% (c(1e6, 1e6, rep(1, 3)) * t(e$v[, 1:5]))
    expect_equal(.Call(C_indri_mgp_values, M, e$v, 3L), 1, tolerance = 1e-6)
  }
})
