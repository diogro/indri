# indri_epistasis() against the dense reference in helper-gwas.R, and the screen
# against the exact scan.

pair_data <- function(n_fam = 40L, size = 5L, P = 3L, M = 8L, seed = 1, maf = 0.45) {
  d <- simulate_gwas_data(n_fam = n_fam, size = size, P = P, M = M, seed = seed)
  d$geno[] <- stats::rbinom(length(d$geno), 2L, maf)
  d
}

# The orthogonal coding, written with regressions.
code_snp <- function(g) {
  a <- g - mean(g)
  cbind(a = a, d = stats::residuals(stats::lm((g == 1) ~ a)))
}

pair_terms <- function(g1, g2) {
  x <- code_snp(g1); y <- code_snp(g2)
  cbind(a1 = x[, "a"], d1 = x[, "d"], a2 = y[, "a"], d2 = y[, "d"],
        aa = x[, "a"] * y[, "a"], ad = x[, "a"] * y[, "d"],
        da = x[, "d"] * y[, "a"], dd = x[, "d"] * y[, "d"])
}

tests <- c("aa", "ad", "da", "dd")

test_that("multi-trait tests and effects match dense GLS", {
  d <- pair_data(n_fam = 24L, M = 3L, seed = 2)
  scan <- indri_epistasis(d$Y, d$geno, G = d$G, E = d$E, A = d$A, X = d$X,
                          delta = 0.8, p_threshold = 1, min_count = 1)
  expect_s3_class(scan, "indri_epistasis")
  expect_equal(nrow(scan$pairs), 3L)
  expect_equal(scan$n_pairs, 3)
  for (r in 1:3) {
    s <- unlist(scan$pairs[r, c("snp1", "snp2")])
    Z <- pair_terms(d$geno[, s[1]], d$geno[, s[2]])
    full <- cbind(d$X, Z)
    ref <- function(drop) dense_nested_multi(
      d$Y, full[, !colnames(full) %in% drop], full, E = d$E, G = d$G, A = d$A,
      delta = 0.8)
    expect_rel_equal(scan$pairs$p_joint[r], ref(tests)$p, 1e-6)
    for (t in tests)
      expect_rel_equal(scan$pairs[[paste0("p_", t)]][r],
                       dense_nested_multi(d$Y, full[, colnames(full) != t],
                                          cbind(full[, colnames(full) != t],
                                                full[, t, drop = FALSE]),
                                          E = d$E, G = d$G, A = d$A,
                                          delta = 0.8)$p, 1e-6)
    y <- c(d$Y)
    V <- kronecker(d$G, d$A) + 0.8 * kronecker(d$E, diag(d$N))
    b <- matrix(dense_gls(y, kronecker(diag(d$P), full), solve(V))$beta,
                ncol(full))
    expect_equal(unname(t(scan$effects[r, , ])), b[-(1:2), ], tolerance = 1e-6)
  }
})

test_that("single-trait tests match dense GLS", {
  d <- pair_data(n_fam = 60L, M = 3L, seed = 3)
  scan <- indri_epistasis(d$Y, d$geno, A = d$A, X = d$X, mode = "single_trait",
                          p_threshold = 1, min_count = 1)
  expect_equal(nrow(scan$pairs), 9L)
  expect_named(scan$delta, colnames(d$Y))
  for (r in seq_len(9L)) {
    row <- scan$pairs[r, ]
    full <- cbind(d$X, pair_terms(d$geno[, row$snp1], d$geno[, row$snp2]))
    y <- d$Y[, row$trait]
    Vi <- solve(d$A + scan$delta[[row$trait]] * diag(d$N))
    q <- function(drop) dense_gls(y, full[, !colnames(full) %in% drop], Vi)$q
    p <- function(drop) stats::pchisq(d$N * log(q(drop) / q(character())),
                                      length(drop), lower.tail = FALSE)
    expect_rel_equal(row$p_joint, p(tests), 1e-6)
    for (t in tests) expect_rel_equal(row[[paste0("p_", t)]], p(t), 1e-6)
    expect_equal(unname(scan$effects[r, ]),
                 unname(dense_gls(y, full, Vi)$beta[-(1:2)]), tolerance = 1e-6)
  }
})

test_that("each kind of interaction is found as itself", {
  for (t in tests) {
    d <- pair_data(n_fam = 120L, M = 4L, seed = 4)
    Z <- pair_terms(d$geno[, 1], d$geno[, 3])
    d$Y <- d$Y + outer(Z[, t] / stats::sd(Z[, t]), c(0.7, 0.5, -0.5))
    scan <- indri_epistasis(d$Y, d$geno, G = d$G, E = d$E, A = d$A, X = d$X)
    top <- scan$pairs[1, ]
    expect_equal(c(top$snp1, top$snp2), colnames(d$geno)[c(1, 3)])
    p <- unlist(top[paste0("p_", tests)])
    expect_equal(names(which.min(p)), paste0("p_", t))
    expect_lt(min(p), 1e-10)
    expect_gt(min(p[paste0("p_", setdiff(tests, t))]), 1e-4)
  }
})

test_that("`snps` and `pairs` give the same tests as the scan of all pairs", {
  d <- pair_data(M = 7L, seed = 5)
  run <- function(...) indri_epistasis(d$Y, d$geno, G = d$G, E = d$E, A = d$A,
                                       X = d$X, p_threshold = 1, ...)
  all <- run()
  snps <- colnames(d$geno)
  key <- function(x) paste(pmin(x$pairs$snp1, x$pairs$snp2),
                           pmax(x$pairs$snp1, x$pairs$snp2))
  some <- run(snps = snps[c(6, 2)])
  expect_equal(some$n_pairs, 11)          # 6 + 5: their own pair only once
  at <- match(key(some), key(all))
  expect_false(anyNA(at))
  expect_equal(some$pairs$p_joint, all$pairs$p_joint[at], tolerance = 1e-8)
  # turning a pair around swaps ad and da
  turned <- run(pairs = cbind(snps[5], snps[1]))
  other <- all$pairs[all$pairs$snp1 == snps[1] & all$pairs$snp2 == snps[5], ]
  expect_equal(turned$pairs$p_ad, other$p_da, tolerance = 1e-8)
  expect_equal(turned$pairs$p_aa, other$p_aa, tolerance = 1e-8)
  # chunks and threads change nothing
  for (x in list(run(chunk_size = 2L), run(cores = 2L)))
    expect_equal(x$pairs, all$pairs, tolerance = 1e-10)
  expect_error(run(pairs = cbind(1, 1)), "itself")
  expect_error(run(pairs = rbind(1:2, 2:1)), "repeated")
  expect_error(run(snps = "nothing"), "does not")
  expect_error(run(snps = 1, pairs = cbind(1, 2)), "not both")
})

test_that("dominance in the model keeps a dominant QTL from looking epistatic", {
  set.seed(6)
  N <- 600L
  g <- stats::rbinom(N, 2L, 0.5)
  # a linked neighbour: 5% of the alleles recombined
  near <- pmin(pmax(g + sample(c(-1, 0, 1), N, TRUE, c(0.05, 0.9, 0.05)), 0), 2)
  geno <- cbind(q = g, near = near)
  Y <- matrix(stats::rnorm(N * 2L), N, dimnames = list(NULL, c("u", "v"))) +
    0.8 * (g == 1)
  run <- function(...) indri_epistasis(Y, geno, G = diag(0.1, 2), E = diag(2),
                                       A = diag(N), p_threshold = 1, ...)
  expect_warning(without <- run(dominance = FALSE, interactions = "aa"), NA)
  expect_lt(without$pairs$p_joint, 1e-6)
  expect_gt(run(interactions = "aa")$pairs$p_joint, 1e-3)
  expect_equal(run(dominance = FALSE)$interactions, "aa")
  expect_error(run(dominance = FALSE, interactions = "dd"), "dominance = TRUE")
})

test_that("interactions with too few individuals in a cell are left out", {
  d <- pair_data(n_fam = 60L, M = 4L, seed = 7)
  g <- d$geno
  g[, 2] <- pmin(g[, 2], 1)              # no second homozygote: no dominance
  scan <- indri_epistasis(d$Y, g, G = d$G, E = d$E, A = d$A, X = d$X,
                          p_threshold = 1)
  p <- scan$pairs
  second <- p$snp1 == colnames(g)[2]; first <- p$snp2 == colnames(g)[2]
  expect_true(all(is.na(p$p_ad[first]) & is.na(p$p_dd[first]) &
                    !is.na(p$p_da[first]) & p$n_terms[first] == 2L))
  expect_true(all(is.na(p$p_da[second]) & !is.na(p$p_ad[second])))
  expect_true(all(p$n_terms[!first & !second] == 4L))
  # the table itself
  coded <- .indri_epi_code(g, TRUE, TRUE)
  cells <- .indri_epi_cells(coded, 1L, 3:4)
  expect_equal(cells[, 1], as.vector(table(factor(g[, 1], 0:2), factor(g[, 3], 0:2))))
  none <- indri_epistasis(d$Y, g, G = d$G, E = d$E, A = d$A, X = d$X,
                          min_count = 1e4)
  expect_equal(c(none$n_pairs, none$n_untested, nrow(none$pairs)), c(0, 6, 0))
  expect_output(print(none), "not tested")
  linked <- cbind(g[, 1:3], copy = g[, 1])
  scan <- indri_epistasis(d$Y, linked, G = d$G, E = d$E, A = d$A, X = d$X,
                          p_threshold = 1)
  expect_equal(scan$n_untested, 1)       # a SNP with its copy
})

test_that("the screen finds the pairs of the exact scan", {
  d <- pair_data(n_fam = 80L, M = 150L, seed = 8)
  d$geno[sample(length(d$geno), 200L)] <- NA
  g <- d$geno; g[is.na(g)] <- 1
  Z1 <- pair_terms(g[, 10], g[, 120]); Z2 <- pair_terms(g[, 70], g[, 71])
  d$Y <- d$Y + outer(Z1[, "aa"], c(0.5, 0.3, 0)) + outer(Z2[, "dd"], c(0, 1.2, 1.2))
  for (mode in c("multi_trait", "single_trait")) {
    run <- function(method, ...) indri_epistasis(
      d$Y, d$geno, G = d$G, E = d$E, A = d$A, X = d$X, mode = mode,
      method = method, p_threshold = 1e-3, ...)
    exact <- run("exact"); screen <- run("screen")
    expect_equal(screen$n_pairs, exact$n_pairs)
    expect_equal(screen$lambda, exact$lambda, tolerance = 0.03)
    key <- function(x) do.call(paste, x$pairs[intersect(c("snp1", "snp2", "trait"),
                                                        names(x$pairs))])
    expect_gt(nrow(exact$pairs), 10L)
    expect_gte(mean(key(exact) %in% key(screen)), 0.99)
    both <- intersect(key(exact), key(screen))
    expect_equal(screen$pairs$p_joint[match(both, key(screen))],
                 exact$pairs$p_joint[match(both, key(exact))], tolerance = 1e-8)
    expect_equal(run("screen", cores = 3L)$pairs, screen$pairs)
  }
  expect_error(indri_epistasis(d$Y, d$geno, G = d$G, E = d$E, A = d$A,
                               snps = 1, method = "screen"), "all pairs")
})

test_that("dosages are accepted for additive by additive interactions", {
  d <- pair_data(M = 3L, seed = 9)
  g <- d$geno
  g[] <- pmin(pmax(g + stats::runif(length(g), -0.2, 0.2), 0), 2)
  expect_error(indri_epistasis(d$Y, g, G = d$G, E = d$E, A = d$A), "coded 0, 1 and 2")
  scan <- indri_epistasis(d$Y, g, G = d$G, E = d$E, A = d$A, X = d$X, delta = 1,
                          dominance = FALSE, p_threshold = 1)
  r <- scan$pairs[1, ]
  main <- cbind(d$X, g[, r$snp1], g[, r$snp2])
  a <- scale(g, scale = FALSE)
  ref <- dense_nested_multi(d$Y, main, cbind(main, a[, r$snp1] * a[, r$snp2]),
                            E = d$E, G = d$G, A = d$A, delta = 1)
  expect_rel_equal(r$p_joint, ref$p, 1e-6)
})

test_that("input errors and methods", {
  d <- pair_data(M = 4L, seed = 10)
  run <- function(...) indri_epistasis(d$Y, d$geno, A = d$A, ...)
  expect_error(run(), "needs `G` and `E`")
  expect_error(run(G = d$G, E = d$E, X = d$X[, 2, drop = FALSE]), "intercept")
  expect_error(run(G = d$G, E = d$E, p_threshold = 2), "p_threshold")
  scan <- run(G = d$G, E = d$E, p_threshold = 1)
  expect_output(print(scan), "6 pairs tested")
  df <- as.data.frame(scan)
  expect_equal(nrow(df), 6L)
  expect_true(all(c("aa_wing", "dd_tail", "a1_beak") %in% names(df)))
  one <- run(mode = "single_trait", p_threshold = 1)
  expect_true(all(c("trait", "aa", "d2") %in% names(as.data.frame(one))))
})

test_that("linked pairs are left out by position", {
  d <- pair_data(n_fam = 60L, M = 90L, seed = 11)
  info <- data.frame(chrom = rep(c("1", "2", "X"), each = 30), pos = rep(1:30, 3))
  run <- function(...) indri_epistasis(d$Y, d$geno, G = d$G, E = d$E, A = d$A,
                                       p_threshold = 0.01, ...)
  expect_equal(run()$n_pairs, choose(90, 2))
  expect_output(print(run()), "linked SNPs are included")
  for (method in c("exact", "screen")) {
    far <- run(snp_info = info, method = method)
    expect_equal(far$n_pairs, 3 * 900)
    chrom <- function(s) info$chrom[match(s, colnames(d$geno))]
    expect_true(all(chrom(far$pairs$snp1) != chrom(far$pairs$snp2)))
    expect_equal(run(snp_info = info, min_distance = 10, method = method)$n_pairs,
                 3 * 900 + 3 * choose(21, 2))
  }
  expect_equal(run(snp_info = info, snps = 5)$n_pairs, 60)
  # a list of pairs is taken as it is
  expect_equal(run(snp_info = info, pairs = cbind(1, 2))$n_pairs, 1)
  expect_error(run(min_distance = 5), "snp_info")
  expect_error(run(snp_info = info, pairs = cbind(1, 2), min_distance = Inf),
               "No pairs are left")
  expect_error(run(snp_info = info["chrom"], min_distance = 5), "pos")
})

test_that("extra random effects match dense GLS, and the screen the exact scan", {
  d <- pair_data(n_fam = 40L, M = 4L, P = 2L, seed = 12)
  nurse <- paste0("n", (seq_len(d$N) * 7L) %% 25L)
  C <- matrix(c(0.6, -0.2, -0.2, 0.4), 2L, dimnames = dimnames(d$G))
  Z <- outer(nurse, unique(nurse), `==`) + 0
  set.seed(12)
  d$Y <- d$Y + Z %*% matrix(stats::rnorm(ncol(Z) * 2L), ncol(Z)) %*% chol(C)
  run <- function(mode, geno = d$geno, ...) indri_epistasis(
    d$Y, geno, G = d$G, E = d$E, A = d$A, X = d$X, mode = mode, min_count = 1,
    random = list(nurse = nurse), random_cov = list(nurse = C), ...)
  scan <- run("multi_trait", p_threshold = 1)
  expect_output(print(scan), "nurse")
  y <- c(d$Y)
  V <- kronecker(d$G, d$A) + kronecker(C, tcrossprod(Z)) +
    scan$delta * kronecker(d$E, diag(d$N))
  Vi <- solve(V)
  for (r in 1:2) {
    row <- scan$pairs[r, ]
    full <- cbind(d$X, pair_terms(d$geno[, row$snp1], d$geno[, row$snp2]))
    fit <- function(drop) dense_gls(y, kronecker(diag(2), full[, !colnames(full) %in% drop]), Vi)
    p <- function(drop) stats::pchisq(length(y) * log(fit(drop)$q / fit(character())$q),
                                      2 * length(drop), lower.tail = FALSE)
    expect_rel_equal(row$p_joint, p(tests), 1e-6)
    for (t in tests) expect_rel_equal(row[[paste0("p_", t)]], p(t), 1e-6)
    expect_equal(unname(t(scan$effects[r, , ])),
                 matrix(fit(character())$beta, ncol(full))[-(1:2), ], tolerance = 1e-6)
  }
  one <- run("single_trait", p_threshold = 1)
  row <- one$pairs[1, ]; k <- match(row$trait, colnames(d$Y))
  full <- cbind(d$X, pair_terms(d$geno[, row$snp1], d$geno[, row$snp2]))
  Vi <- solve(d$G[k, k] * d$A + C[k, k] * tcrossprod(Z) +
                one$delta[[k]] * d$E[k, k] * diag(d$N))
  a <- dense_gls(d$Y[, k], full, Vi)
  expect_rel_equal(row$p_joint, stats::pchisq(
    d$N * log(dense_gls(d$Y[, k], full[, 1:6], Vi)$q / a$q), 4, lower.tail = FALSE), 1e-6)
  expect_equal(unname(one$effects[1, ]), unname(a$beta[-(1:2)]), tolerance = 1e-6)

  set.seed(13)
  many <- matrix(stats::rbinom(d$N * 80L, 2L, 0.5), d$N,
                 dimnames = list(rownames(d$Y), paste0("m", 1:80)))
  for (mode in c("multi_trait", "single_trait")) {
    exact <- run(mode, many, p_threshold = 3e-3, method = "exact")
    screen <- run(mode, many, p_threshold = 3e-3, method = "screen")
    key <- function(x) do.call(paste, x$pairs[intersect(c("snp1", "snp2", "trait"),
                                                        names(x$pairs))])
    expect_gt(nrow(exact$pairs), 10L)
    expect_gte(mean(key(exact) %in% key(screen)), 0.98)
    expect_equal(screen$lambda, exact$lambda, tolerance = 0.05)
  }
  expect_warning(indri_epistasis(d$Y, d$geno, A = d$A, X = d$X,
                                 fit = list(G = d$G, E = d$E, random = list(nurse = C))),
                 "leaves out")
})
