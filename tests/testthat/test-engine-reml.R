# The built-in REML engine. Its likelihood is checked against dense algebra,
# so these tests need no other engine; sommer is a second check.

reml_block <- function(K = 3L, n_fam = 12L, size = 5L, G0 = NULL, seed = 1) {
  data <- simulate_block_data(n_fam = n_fam, size = size, K = K, G0 = G0,
                              seed = seed)
  set.seed(seed + 100)
  X <- cbind(intercept = 1, x = stats::rnorm(data$N))
  rownames(X) <- rownames(data$Y)
  list(Y = scale(data$Y), X = X, A = data$A, K = data$K, N = data$N,
       forms = indri_a_forms(data$A, need = "eigen"))
}

# the rotated data of a block, and everything the optimiser uses at the
# covariances `covs` (G, the random terms, E), in C++
reml_data <- function(Y, X, forms, random = NULL)
  .indri_reml_data(.indri_reml_prepare(Y, X, forms, list(random = random)),
                   seq_len(ncol(Y)))
reml_par <- function(covs)
  unlist(lapply(covs, function(m) t(chol(m))[.indri_vech_index(nrow(m))]))
reml_at <- function(par, data) .Call(C_indri_reml_at, data, par)

# Minus the REML log-likelihood and its average information, the slow way: the
# covariance of the observed records. `covs` is G, the random terms, E.
dense_reml_block <- function(b, covs, random = list()) {
  shapes <- c(list(b$A), lapply(random, function(f)
    outer(as.character(f), as.character(f), "==") * 1), list(diag(b$N)))
  y <- c(b$Y)
  seen <- !is.na(y)
  y <- y[seen]
  big <- function(m, shape) kronecker(m, shape)[seen, seen]
  V <- Reduce(`+`, Map(big, covs, shapes))
  D <- kronecker(diag(b$K), b$X)[seen, ]
  Vi <- solve(V)
  XVX <- crossprod(D, Vi %*% D)
  P <- Vi - Vi %*% D %*% solve(XVX, crossprod(D, Vi))
  index <- .indri_vech_index(b$K)
  q <- do.call(cbind, lapply(shapes, function(shape)
    vapply(seq_len(nrow(index)), function(a) {
      m <- matrix(0, b$K, b$K)
      m[index[a, 1L], index[a, 2L]] <- m[index[a, 2L], index[a, 1L]] <- 1
      drop(big(m, shape) %*% (P %*% y))
    }, y)))
  list(value = 0.5 * as.numeric(determinant(V)$modulus +
                                  determinant(XVX)$modulus +
                                  crossprod(y, P %*% y)),
       information = 0.5 * crossprod(q, P %*% q), n = length(y))
}

test_that("the reml engine is registered with its capabilities", {
  expect_true("reml" %in% indri_engines())
  # and is the default of fit_G()
  expect_identical(formals(fit_G)$engine, "reml")
  expect_identical(indri_engine()$name, "reml")
  engine <- indri_engine("reml")
  expect_equal(engine$name, "reml")
  expect_equal(engine$capabilities$a_form, "eigen")
  expect_true(engine$capabilities$vcov)
  expect_false(engine$capabilities$draws)
  expect_true(engine$capabilities$missing)
  expect_true(engine$capabilities$random)
})

test_that("likelihood, derivatives and information match dense algebra", {
  G <- matrix(c(0.6, 0.2, 0.1, 0.2, 0.5, -0.1, 0.1, -0.1, 0.4), 3)
  C <- matrix(c(0.3, 0.1, 0, 0.1, 0.2, 0.1, 0, 0.1, 0.3), 3)
  E <- matrix(c(0.5, -0.1, 0.2, -0.1, 0.6, 0, 0.2, 0, 0.7), 3)
  b <- reml_block()
  set.seed(9)
  # nurses that cut across the families, and a term with unequal levels
  random <- list(nurse = factor(sample(rep(1:12, 5))),
                 cage = factor(sample(1:7, 60, replace = TRUE)))
  gappy <- b
  gappy$Y[sample(length(b$Y), 25)] <- NA
  gappy$Y[4, ] <- NA                              # an individual without data
  cases <- list(
    plain = list(b = b, random = list()),
    random = list(b = b, random = random["nurse"]),
    gaps = list(b = gappy, random = list()),
    both = list(b = gappy, random = random))
  for (nm in names(cases)) {
    case <- cases[[nm]]
    data <- reml_data(case$b$Y, case$b$X, b$forms, case$random)
    covs <- c(list(G), rep(list(C), length(case$random)), list(E))
    # G proportional to E: equal eigenvalues, the other branch of the traces
    for (covs in list(covs, replace(covs, 1L, list(0.7 * E)))) {
      p <- reml_par(covs)
      at <- reml_at(p, data)
      dense <- dense_reml_block(case$b, at$cov, case$random)
      expect_equal(at$value, dense$value, tolerance = 1e-8, label = nm)
      expect_equal(at$information, dense$information, tolerance = 1e-7,
                   ignore_attr = TRUE, label = nm)
      expect_equal(data$df, dense$n - 6, label = nm)
      numeric_gradient <- vapply(seq_along(p), function(j) {
        h <- replace(numeric(length(p)), j, 1e-5)
        (reml_at(p + h, data)$value - reml_at(p - h, data)$value) / 2e-5
      }, numeric(1))
      expect_equal(at$gradient, numeric_gradient, tolerance = 1e-5, label = nm)
    }
  }
})

test_that("the observed information of a complete block is exact", {
  b <- reml_block()
  data <- reml_data(b$Y, b$X, b$forms)
  index <- .indri_vech_index(3L)
  G <- matrix(c(0.6, 0.2, 0.1, 0.2, 0.5, -0.1, 0.1, -0.1, 0.4), 3)
  E <- matrix(c(0.5, -0.1, 0.2, -0.1, 0.6, 0, 0.2, 0, 0.7), 3)
  at <- function(entries) reml_at(reml_par(lapply(0:1, function(r) {
    m <- matrix(0, 3, 3)
    m[index] <- m[index[, 2:1]] <- entries[r * 6 + 1:6]
    m
  })), data)
  gradient <- function(entries) unlist(lapply(at(entries)$score, function(s)
    s[index] * ifelse(index[, 1] == index[, 2], 1, 2)))
  entries <- c(G[index], E[index])
  numeric_hessian <- vapply(seq_along(entries), function(j) {
    h <- replace(numeric(length(entries)), j, 1e-5)
    (gradient(entries + h) - gradient(entries - h)) / 2e-5
  }, numeric(length(entries)))
  expect_equal(at(entries)$observed, numeric_hessian, tolerance = 1e-6)
})

test_that("blocks fitted from shared data match separate fits", {
  data <- simulate_block_data(n_fam = 20, size = 5, K = 5L)
  Y <- scale(data$Y)
  set.seed(11)
  Y[sample(length(Y), 20)] <- NA
  X <- cbind(intercept = 1, x = stats::rnorm(nrow(Y)))
  forms <- indri_a_forms(data$A, need = "eigen")
  control <- list(random = list(cage = factor(rep_len(1:7, nrow(Y)))))
  shared <- .indri_reml_prepare(Y, X, forms, control)
  for (cols in list(1:4, c(2L, 5L), c(5L, 1L, 3L))) {
    one <- .indri_reml_fit(Y[, cols], X, forms, control)
    both <- .indri_reml_fit_prepared(shared, cols, control)
    same <- setdiff(names(one), "time")
    expect_equal(both[same], one[same], tolerance = 1e-10)
  }
})

test_that("the reml engine finds the REML optimum and its uncertainty", {
  b <- reml_block(n_fam = 30L)
  fit <- .indri_reml_fit(b$Y, b$X, b$forms)
  expect_true(fit$converged)
  expect_null(fit$draws)
  best <- dense_reml_block(b, list(fit$G, fit$E))
  expect_equal(fit$loglik,
               -best$value - 0.5 * 3 * (b$N - 2) * log(2 * pi),
               tolerance = 1e-8)
  # no nearby pair of covariances does better
  set.seed(3)
  worse <- replicate(20, {
    wiggle <- function(m) {
      L <- t(chol(m)); L <- L + 0.03 * lower.tri(L, TRUE) * rnorm(9)
      tcrossprod(L)
    }
    dense_reml_block(b, list(wiggle(fit$G), wiggle(fit$E)))$value - best$value
  })
  expect_gt(min(worse), 0)
  expect_equal(fit$vcov, solve(best$information)[1:6, 1:6], tolerance = 1e-5,
               ignore_attr = TRUE)
  expect_equal(unname(fit$se[.indri_vech_index(3L)]), sqrt(diag(fit$vcov)))
  # started at the optimum, or far from it, the fit ends at the same place
  again <- .indri_reml_fit(b$Y, b$X, b$forms,
                           list(init = list(G = diag(0.01, 3), E = diag(2, 3))))
  expect_equal(again$G, fit$G, tolerance = 1e-4)
  expect_error(.indri_reml_fit(b$Y, b$X, b$forms, list(init = list(G = diag(2)))),
               "3 x 3")
})

test_that("the reml engine agrees with sommer", {
  skip_if_no_sommer()
  b <- reml_block(n_fam = 40L, seed = 4)
  fit <- .indri_reml_fit(b$Y, b$X, b$forms)
  ref <- .indri_sommer_fit(b$Y, b$X, indri_a_forms(b$A, need = "inverse"))
  expect_true(isTRUE(ref$converged))
  for (part in c("G", "E", "se"))
    expect_equal(fit[[part]], ref[[part]], tolerance = 5e-3, label = part)
  expect_equal(fit$vcov, ref$vcov, tolerance = 1e-2)

  # with a nurse and gaps
  nurse <- list(nurse = factor(rep_len(1:40, 200)[order(rep(1:5, 40))]))
  set.seed(5)
  b$Y[sample(length(b$Y), 60)] <- NA
  fit <- .indri_reml_fit(b$Y, b$X, b$forms, list(random = nurse))
  # sommer reaches the optimum but does not always certify it
  ref <- suppressWarnings(.indri_sommer_fit(
    b$Y, b$X, indri_a_forms(b$A, need = "inverse"), list(random = nurse)))
  expect_true(fit$converged)
  expect_named(fit$random, "nurse")
  expect_equal(fit$random$nurse, ref$random$nurse, tolerance = 2e-2)
  for (part in c("G", "E", "se"))
    expect_equal(fit[[part]], ref[[part]], tolerance = 2e-2, label = part)
})

test_that("a singular G is reached, certified and positive semi-definite", {
  # one genetic factor: the REML G of most such samples is singular
  G0 <- tcrossprod(c(0.6, 0.5, -0.4)) + diag(1e-6, 3)
  b <- reml_block(n_fam = 40L, G0 = G0, seed = 2)
  fit <- .indri_reml_fit(b$Y, b$X, b$forms)
  expect_true(fit$converged)
  expect_lt(min_eigen(fit$G), 1e-6)
  expect_gt(min_eigen(fit$G), -1e-10)
  expect_true(all(is.finite(fit$vcov)))
  # G = 0 is a stationary point of the Cholesky factor; the fit must leave it
  stuck <- .indri_reml_fit(b$Y, b$X, b$forms,
                           list(init = list(G = diag(1e-12, 3))))
  expect_true(stuck$converged)
  expect_equal(stuck$G, fit$G, tolerance = 1e-3)
})

test_that("a singular A and a vanishing residual are accepted", {
  # clones: A has zero eigenvalues
  A <- kronecker(diag(40), matrix(1, 3, 3))
  N <- nrow(A)
  ids <- paste0("id", seq_len(N))
  set.seed(6)
  G <- matrix(c(1, 0.4, 0.4, 1), 2)
  u <- matrix(rnorm(40 * 2), 40) %*% chol(G)
  Y <- scale(u[rep(1:40, each = 3), ] + matrix(rnorm(N * 2), N) * 0.7)
  dimnames(Y) <- list(ids, c("b", "a"))
  X <- matrix(1, N, 1, dimnames = list(ids, "intercept"))
  forms <- indri_a_forms(A, need = "eigen")
  fit <- .indri_reml_fit(Y, X, forms)
  expect_true(fit$converged)
  expect_equal(rownames(fit$G), c("b", "a"))
  # balanced one-way layout: REML equals the ANOVA estimate
  family <- rep(1:40, each = 3)
  means <- apply(Y, 2, function(v) tapply(v, family, mean))
  within <- crossprod(Y - means[family, ]) / (N - 40)
  expect_equal(fit$E, within, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(fit$G, cov(means) - within / 3, tolerance = 1e-4,
               ignore_attr = TRUE)

  exact <- scale(u[rep(1:40, each = 3), ])
  dimnames(exact) <- dimnames(Y)
  none <- .indri_reml_fit(exact, X, forms)
  expect_true(all(is.finite(none$G)))
  expect_lt(max(abs(none$E)), 1e-4)

  bad <- forms
  bad$eigen$lambda[1] <- -0.5
  expect_error(.indri_reml_fit(Y, X, bad), "positive semi-definite")
})

test_that("the reml engine fits a single trait", {
  b <- reml_block(n_fam = 30L)
  one <- .indri_reml_fit(b$Y[, 1, drop = FALSE], b$X, b$forms)
  expect_true(one$converged)
  expect_equal(dim(one$G), c(1L, 1L))
  expect_equal(dim(one$vcov), c(1L, 1L))
  expect_equal(one$G[1, 1] + one$E[1, 1], 1, tolerance = 0.25)
})

test_that("fit_G runs end to end with the reml engine", {
  data <- simulate_block_data(n_fam = 20, size = 5, K = 5L)
  colnames(data$Y) <- c("tail", "wing", "beak", "leg", "arm")
  fit <- fit_G(data$Y, A = data$A, engine = "reml", n_draws = 50L, seed = 1L)
  expect_s3_class(fit, "indri_fit")
  expect_equal(fit$engine, "reml")
  expect_true(fit$diagnostics$converged)
  expect_gt(min_eigen(fit$G), -1e-8)
  expect_equal(dimnames(fit$G), list(colnames(data$Y), colnames(data$Y)))
  expect_equal(dim(fit$corrG_draws), c(5L, 5L, 50L))
  expect_true(all(abs(fit$corrG_draws) <= 1))
  expect_output(print(fit), "reml")

  skip_if_no_sommer()
  ref <- fit_G(data$Y, A = data$A, engine = "sommer", n_draws = 50L, seed = 1L)
  expect_equal(fit$subsets, ref$subsets)
  expect_equal(fit$G, ref$G, tolerance = 1e-2)
})

test_that("parallel reml blocks give the same answer as sequential ones", {
  data <- simulate_block_data(n_fam = 12, size = 5, K = 5L)
  # the workers load the installed package, which can be another version
  skip_if_not(identical(system.file(package = "indri"),
                        find.package("indri", .libPaths(), quiet = TRUE)[1L]))
  one <- fit_G(data$Y, A = data$A, n_draws = 20L, seed = 1L)
  two <- fit_G(data$Y, A = data$A, n_draws = 20L, seed = 1L, cores = 2L)
  expect_equal(two$parallel$blocks_in_parallel, 2L)
  expect_equal(two$G, one$G, tolerance = 1e-12)
  expect_equal(two$G_draws, one$G_draws, tolerance = 1e-12)
})

test_that("fit_G takes a random term and gaps with the reml engine", {
  data <- simulate_block_data(n_fam = 30, size = 6, K = 4L)
  set.seed(8)
  nurse <- sample(rep(1:30, 6))
  effect <- matrix(rnorm(30 * 4), 30) %*% chol(0.5 * diag(4) + 0.5)
  Y <- data$Y + effect[nurse, ]
  Y[sample(length(Y), 20)] <- NA
  # the full four-trait model, as one block
  full <- fit_G(Y, A = data$A, engine = "reml", random = list(nurse = nurse),
                subsets = matrix(1:4, 1), assembly = "average",
                n_draws = 20L, seed = 1L)
  expect_true(full$diagnostics$converged)
  expect_equal(full$n_individuals, data$N)
  expect_equal(unname(full$random$nurse), 0.5 * diag(4) + 0.5, tolerance = 0.5)
  pairs <- fit_G(Y, A = data$A, engine = "reml", random = list(nurse = nurse),
                 n_draws = 20L, seed = 1L)
  expect_equal(pairs$random$nurse, full$random$nurse, tolerance = 0.1)
  # without the nurse its variance goes elsewhere
  naive <- fit_G(Y, A = data$A, engine = "reml", n_draws = 20L, seed = 1L)
  expect_null(naive$random)
  expect_gt(sum(diag(naive$E)), sum(diag(pairs$E)))
})

test_that("models that are not identified are refused", {
  data <- simulate_block_data(n_fam = 10, size = 5, K = 3L)
  apart <- data$Y
  apart[1:25, 1] <- NA
  apart[26:50, 2] <- NA
  expect_error(fit_G(apart, A = data$A, engine = "reml"), "not identified")
  X <- cbind(1, rep(0:1, c(10, 40)))
  partial <- data$Y
  partial[1:10, 1] <- NA
  expect_error(fit_G(partial, X = X, A = data$A, engine = "reml"),
               "rank deficient")
  expect_error(fit_G_env(data$Y, env = rep(c("f", "m"), 25), A = data$A,
                         engine = "reml"), "not identified")
})
