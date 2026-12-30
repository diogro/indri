test_that("the dense form is the matrix itself", {
  A <- diag(3)
  forms <- indri_a_forms(A, need = "dense")
  expect_equal(forms$dense, A)
  expect_null(forms$inverse)
})

test_that("the inverse form is marked for sommer", {
  A <- matrix(c(2, 0.5, 0.5, 1), 2, 2)
  forms <- indri_a_forms(A, need = "inverse")
  expect_equal(unclass(forms$inverse), unclass(solve(A)),
               ignore_attr = TRUE)
  expect_true(attr(forms$inverse, "inverse"))
})

test_that("the sparse inverse is a three-column ginv of the lower triangle", {
  A <- matrix(c(2, 0.5, 0.5, 1), 2, 2)
  forms <- indri_a_forms(A, need = "sparse_inverse")
  sparse <- forms$sparse_inverse

  expect_true("ginv" %in% class(sparse))
  expect_equal(colnames(sparse), c("Row", "Column", "Ainverse"))
  expect_true(all(sparse[, "Row"] >= sparse[, "Column"]))

  dense <- solve(A)
  for (i in seq_len(nrow(sparse))) {
    expect_equal(unname(sparse[i, "Ainverse"]),
                 unname(dense[sparse[i, "Row"], sparse[i, "Column"]]))
  }
  expect_equal(attr(sparse, "geneticGroups"), c(0, 0))
})

test_that("bad relationship matrices are refused", {
  expect_error(indri_a_forms(matrix(1:6, 2, 3), need = "dense"), "square")
  expect_error(indri_a_forms(matrix(c(1, NA, NA, 1), 2), need = "dense"),
               "missing")
})

test_that("the eigen form is the ascending decomposition stanimal takes", {
  A <- matrix(c(2, 0.5, 0.2, 0.5, 1, 0.1, 0.2, 0.1, 1.5), 3, 3)
  forms <- indri_a_forms(A, need = c("dense", "eigen"))
  e <- forms$eigen
  expect_false(is.unsorted(e$lambda))
  expect_equal(e$Q %*% (e$lambda * t(e$Q)), A, tolerance = 1e-12)
  expect_equal(crossprod(e$Q), diag(3), tolerance = 1e-12)
  expect_null(indri_a_forms(A, need = "dense")$eigen)
})

test_that("the stanimal engine shares the decomposition when stanimal takes it", {
  skip_if_not_installed("stanimal")
  engine <- indri_engine("stanimal")
  takes <- "eigen_A" %in% names(formals(stanimal::lmm_animal))
  expect_identical("eigen" %in% engine$capabilities$a_form, takes)
})

# Runs `test` with a function that sets the memory limit of the saved
# decompositions, starting from none saved, and puts the option back.
with_eigen_cache <- function(test) {
  old <- options(indri.eigen_cache = 1024)
  .indri_saved$eigen_A <- list()
  on.exit({
    options(old)
    .indri_saved$eigen_A <- list()
  })
  test(function(mb) options(indri.eigen_cache = mb))
}

test_that("the decomposition of the same A is reused, and only of the same A", {
  with_eigen_cache(function(size) {
    size(0)
    A <- matrix(c(2, 0.5, 0.2, 0.5, 1, 0.1, 0.2, 0.1, 1.5), 3, 3)
    fresh <- indri_a_forms(A, need = "eigen")$eigen
    expect_length(.indri_saved$eigen_A, 0L)

    size(1024)
    expect_identical(indri_a_forms(A, need = "eigen")$eigen, fresh)
    expect_length(.indri_saved$eigen_A, 1L)

    # Mark the saved copy: a call that returns the mark did not decompose again.
    .indri_saved$eigen_A[[1L]]$eigen$lambda <- c(7, 8, 9)
    expect_identical(indri_a_forms(A, need = "eigen")$eigen$lambda, c(7, 8, 9))
    named <- A
    dimnames(named) <- list(letters[1:3], letters[1:3])
    expect_identical(indri_a_forms(named, need = "eigen")$eigen$lambda, c(7, 8, 9))

    # Another order of the individuals, or any other value, is another matrix.
    reordered <- A[3:1, 3:1]
    e <- indri_a_forms(reordered, need = "eigen")$eigen
    expect_equal(e$Q %*% (e$lambda * t(e$Q)), reordered, tolerance = 1e-12)
    changed <- A
    changed[2, 2] <- changed[2, 2] * (1 + 1e-15)
    expect_false(identical(changed, A))
    expect_equal(indri_a_forms(changed, need = "eigen")$eigen$lambda, fresh$lambda,
                 tolerance = 1e-12)

    # Off: nothing is reused and nothing is kept.
    size(0)
    expect_identical(indri_a_forms(A, need = "eigen")$eigen, fresh)
    expect_length(.indri_saved$eigen_A, 0L)
  })
})

test_that("saved decompositions stay within their number and memory limits", {
  with_eigen_cache(function(size) {
    size(1024)
    first <- function() vapply(.indri_saved$eigen_A, function(x) x$A[1L], 1)
    for (k in c(1, 2, 3, 4, 5, 6, 7)) indri_a_forms(diag(k, 4), need = "eigen")
    expect_equal(first(), 7:3)
    indri_a_forms(diag(4, 4), need = "eigen")          # used again: now newest
    expect_equal(first(), c(4, 7, 6, 5, 3))

    # Room for two 100 x 100 matrices (0.16 MB each), and none for a larger one.
    size(0.4)
    for (k in 1:3) indri_a_forms(diag(k, 100), need = "eigen")
    expect_equal(first(), c(3, 2))
    indri_a_forms(diag(9, 200), need = "eigen")
    expect_false(9 %in% first())

    size("lots")
    expect_error(indri_a_forms(diag(2), need = "eigen"), "megabytes")
  })
})

test_that("fit_G() gives the same fit with a saved decomposition", {
  with_eigen_cache(function(size) {
    data <- simulate_gwas_data()
    fit <- function() {
      out <- fit_G(data$Y, X = data$X, A = data$A, engine = "reml", seed = 1L,
                   n_draws = 20L)
      out$call <- NULL
      out$blocks <- lapply(out$blocks, function(b) b[names(b) != "time"])
      out
    }
    size(0)
    without <- fit()
    size(1024)
    first <- fit()
    expect_length(.indri_saved$eigen_A, 1L)
    expect_identical(fit(), first)
    expect_identical(first, without)
  })
})

test_that("a scan reuses the decomposition of the fit before it", {
  with_eigen_cache(function(size) {
    sim <- simulate_gwas_data()
    size(0)
    scan <- function() {
      out <- indri_gwas(sim$Y, sim$geno, G = sim$G, E = sim$E, A = sim$A)
      out$call <- NULL
      out
    }
    without <- scan()
    size(1024)
    fit_G(sim$Y, A = sim$A, engine = "reml", seed = 1L, n_draws = 20L)
    expect_length(.indri_saved$eigen_A, 1L)
    expect_identical(scan(), without)
    expect_length(.indri_saved$eigen_A, 1L)             # the scan added none
  })
})
