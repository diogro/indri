# Association scans with extra random effects (indri_gwas(random =),
# indri_gwas_haplotypes(random =)).
#
# The covariance of vec(Y) is, up to the profiled scale sigma^2,
#   V = G (x) A + sum_r C_r (x) Z_r Z_r' + delta E (x) I,
# with Z_r the incidence matrix of random term r (L_r levels) and C_r its trait
# covariance. G (x) A + delta E (x) I is whitened as in the other scans: the
# traits by T (E -> I, G -> diag(d)), the individuals by the eigenvectors Q of
# A, giving a diagonal covariance D[i, c] = lambda_i d_c + delta. The random
# terms then add a low-rank part, W W' with
#   W = [Lc_1 (x) Q'Z_1, Lc_2 (x) Q'Z_2, ...],   T' C_r T = Lc_r Lc_r',
# of width w = P sum_r L_r. By the Woodbury identity every quadratic form of the
# GLS is the diagonal one minus a correction through S = I + W' D^-1 W, and
# log |V| = log |D| + log |S|. The scan never forms the NP x NP V. REML for
# delta repeats the null fit (one Cholesky of S) per evaluation.
#
# The null model and the tests are compiled: src/scan_random.h has the algebra,
# which uses that each design column belongs to one trait, e_c (x) v.

# Validate `random` (named list of factors, one value per individual) and
# match `random_cov` (named list of P x P matrices, in the units of Y) to it.
# Missing levels count as unshared, as in fit_G(random =). Returns a list of
# terms with the incidence matrix `Z` (N x L) and the covariance `C`.
.indri_gwas_random_terms <- function(random, random_cov, traits, N) {
  if (!is.list(random) || !length(random) || is.null(names(random)) ||
      any(names(random) == "") || anyDuplicated(names(random)))
    stop("`random` must be a named list of factors, one per random term.",
         call. = FALSE)
  if (is.null(random_cov))
    stop("`random` needs the covariance of each term: pass a `fit` from ",
         "fit_G(random = ) (its `random`), or `random_cov`.", call. = FALSE)
  if (!is.list(random_cov) || is.null(names(random_cov)))
    stop("`random_cov` must be a named list of trait covariance matrices, one ",
         "per term of `random`.", call. = FALSE)
  missing <- setdiff(names(random), names(random_cov))
  if (length(missing))
    stop("`random_cov` has no covariance for the random term(s) ",
         paste(missing, collapse = ", "), ".", call. = FALSE)
  lapply(stats::setNames(names(random), names(random)), function(nm) {
    f <- random[[nm]]
    if (length(f) != N)
      stop("`random$", nm, "` has ", length(f), " values; `Y` has ", N,
           " individuals.", call. = FALSE)
    f <- as.character(f)
    gone <- is.na(f)
    f[gone] <- paste0(".indri_unshared_", seq_len(sum(gone)))
    f <- factor(f, levels = unique(f))
    Z <- matrix(0, N, nlevels(f))
    Z[cbind(seq_len(N), as.integer(f))] <- 1
    C <- .indri_gwas_trait_matrix(as.matrix(random_cov[[nm]]), traits,
                                  paste0("random_cov$", nm))
    C <- (C + t(C)) / 2
    if (min(eigen(C, symmetric = TRUE, only.values = TRUE)$values) <
        -1e-8 * max(abs(diag(C)), 1e-12))
      stop("`random_cov$", nm, "` must be positive semi-definite.", call. = FALSE)
    list(Z = Z, C = C, levels = nlevels(f))
  })
}

# A factor B with B B' = M for a positive semi-definite M.
.indri_psd_factor <- function(M) {
  e <- eigen((M + t(M)) / 2, symmetric = TRUE)
  e$vectors %*% diag(sqrt(pmax(e$values, 0)), length(e$values))
}

# The whitened problem for one set of traits: the traits by T (E -> I,
# G -> diag(d)), the individuals by the eigenvectors of A. `Zt` are the rotated
# incidence matrices of the random terms.
.indri_random_problem <- function(Y, Xs, G, E, terms, rot, Zt, threads = 1L) {
  L <- .indri_gwas_chol(E, "E")
  Gw <- backsolve(L, t(backsolve(L, G, upper.tri = FALSE)), upper.tri = FALSE)
  eg <- eigen((Gw + t(Gw)) / 2, symmetric = TRUE)
  Tm <- backsolve(t(L), eg$vectors)
  list(Ys = .indri_gwas_rotate(rot$Q, Y %*% Tm, threads), Xs = Xs,
       lambda = rot$lambda, d = pmax(eg$values, 0), Zt = Zt,
       Lc = lapply(terms, function(tm)
         .indri_psd_factor(crossprod(Tm, tm$C %*% Tm))),
       Ti = solve(Tm), n = length(Y))
}

# REML for its delta, and the null model that the marker and window tests use,
# held in C++ (src/scan_random.cpp).
.indri_random_delta <- function(pb, threads = 1L) {
  .Call(C_indri_random_delta, pb$Ys, pb$Xs, pb$lambda, pb$d, pb$Zt, pb$Lc,
        threads)
}

.indri_random_background <- function(pb, delta, threads = 1L) {
  .Call(C_indri_random_background, pb$Ys, pb$Xs, pb$lambda, pb$d, pb$Zt, pb$Lc,
        as.double(delta), threads)
}

# The scan for indri_gwas() and indri_gwas_haplotypes(): multi-trait, or one
# trait at a time (each with its own G, E and C_r entries). `terms_of(idx)`
# returns a list of K matrices (N x length(idx)), the marker terms of positions
# idx, unrotated; one rotation serves every trait.
.indri_gwas_random <- function(Y, X, G, E, terms, A, mode, delta,
                               single_trait_variance, terms_of, M, K,
                               chunk_size, skip, threads = 1L) {
  null <- .indri_gwas_random_null(Y, X, G, E, terms, A, mode, delta,
                                  single_trait_variance, threads)
  rs <- .indri_gwas_random_fit(null, terms_of, M, K, chunk_size, skip, list(),
                               threads)
  multi <- mode == "multi_trait"
  list(stat = if (multi) rs$stat[, 1L] else rs$stat, df = if (multi) ncol(Y) * K else K,
       coef = rs$coef, delta = null$delta)
}

# The null models of a scan, one for all traits or one per trait. A scan and its
# permutations share them.
.indri_gwas_random_null <- function(Y, X, G, E, terms, A, mode, delta,
                                    single_trait_variance, threads = 1L) {
  P <- ncol(Y); traits <- colnames(Y)
  rot <- .indri_gwas_rotation(A)
  Xs <- .indri_gwas_rotate(rot$Q, X)
  Zt <- lapply(terms, function(tm) .indri_gwas_rotate(rot$Q, tm$Z, threads))
  problems <- if (mode == "multi_trait") {
    list(.indri_random_problem(Y, Xs, G, E, terms, rot, Zt, threads))
  } else lapply(seq_len(P), function(c) {
    if (G[c, c] <= 0)
      stop("Extra random effects in a single-trait scan need a positive genetic ",
           "variance for every trait (`", traits[c], "` has ", G[c, c], ").",
           call. = FALSE)
    one <- lapply(terms, function(tm) list(C = tm$C[c, c, drop = FALSE]))
    .indri_random_problem(Y[, c, drop = FALSE], Xs, G[c, c, drop = FALSE],
                          E[c, c, drop = FALSE], one, rot, Zt)
  })
  if (is.null(delta) && mode == "single_trait" && single_trait_variance == "fit")
    delta <- rep(1, P)
  if (is.null(delta))
    delta <- vapply(problems, .indri_random_delta, 0, threads = threads)
  list(Q = rot$Q, Ti = lapply(problems, `[[`, "Ti"), traits = traits,
       backgrounds = Map(.indri_random_background, problems, delta, threads),
       multi = mode == "multi_trait",
       delta = if (mode == "multi_trait") unname(delta) else
         stats::setNames(as.double(delta), traits))
}

# Tests of K terms per marker: `stat` (markers x null models) for all of them,
# `reduced` (markers x null models x sets) for the model that lacks each set of
# terms in `without`, and the coefficients `coef` (markers x terms x traits).
.indri_gwas_random_fit <- function(null, terms_of, M, K, chunk_size, skip,
                                   without, threads = 1L) {
  P <- length(null$traits); n <- length(null$backgrounds)
  stat <- matrix(NA_real_, M, n)
  if (!null$multi) colnames(stat) <- null$traits
  reduced <- array(NA_real_, c(M, n, length(without)))
  coef <- array(NA_real_, c(M, K, P))
  for (idx in .indri_gwas_chunks(M, chunk_size)) {
    Tr <- lapply(terms_of(idx), function(t) .indri_gwas_rotate(null$Q, t, threads))
    for (i in seq_len(n)) {
      fit <- .Call(C_indri_random_scan, null$backgrounds[[i]], Tr, skip[idx],
                   lapply(without, as.integer), threads)
      stat[idx, i] <- fit$stat
      reduced[idx, i, ] <- fit$reduced
      # term x whitened trait x marker, back to the traits of Y
      Ti <- null$Ti[[i]]
      at <- if (null$multi) seq_len(P) else i
      for (k in seq_len(K))
        coef[idx, k, at] <- t(fit$beta[k + K * (seq_along(at) - 1L), ,
                                       drop = FALSE]) %*% Ti
    }
  }
  list(stat = stat, reduced = reduced, coef = coef)
}

# The SNP scan of indri_gwas(): the dosage, and with them the heterozygote
# indicator `dom` and the products with the environments `env`. Each SNP uses
# the largest model whose terms are estimable for every trait, as in
# .indri_gwas_gxe().
.indri_gwas_random_snps <- function(null, genotypes, dom, env, estimable,
                                    monomorphic, chunk_size, threads = 1L) {
  M <- ncol(genotypes); P <- length(null$traits)
  m_env <- if (is.null(env)) 0L else ncol(env)
  # the SNPs `snps` with dominance and interactions or without
  fit <- function(snps, d, g, test = FALSE) {
    sets <- if (test) c(if (d) list(2L), if (g) list(1L + d + seq_len(m_env)))
    .indri_gwas_random_fit(null, function(idx) {
      x <- genotypes[, snps[idx], drop = FALSE]
      c(list(x), if (d) list(dom[, snps[idx], drop = FALSE]),
        if (g) lapply(seq_len(m_env), function(k) x * env[, k]))
    }, length(snps), 1L + d + g * m_env, chunk_size, monomorphic[snps],
    as.list(sets), threads)
  }
  fitted <- function(snps, d, g) rowSums(is.na(fit(snps, d, g)$stat)) == 0
  d_ok <- if (is.null(dom)) rep(FALSE, M) else estimable & !monomorphic
  if (any(d_ok)) d_ok[d_ok] <- fitted(which(d_ok), TRUE, FALSE)
  g_ok <- rep(FALSE, M)
  if (m_env) for (d in unique(d_ok))
    g_ok[d_ok == d] <- fitted(which(d_ok == d), d, TRUE)

  n <- length(null$backgrounds); size <- if (null$multi) P else 1L
  p <- p_d <- p_g <- matrix(NA_real_, M, n)
  a <- b_d <- matrix(NA_real_, M, P)
  b_g <- array(NA_real_, c(M, P, m_env))
  tail_p <- function(x, df) stats::pchisq(x, df, lower.tail = FALSE)
  for (d in unique(d_ok)) for (g in unique(g_ok[d_ok == d])) {
    snps <- which(d_ok == d & g_ok == g)
    f <- fit(snps, d, g, test = TRUE)
    # rounding can leave a difference just below zero
    gain <- function(s) pmax(f$stat - matrix(f$reduced[, , s], length(snps)), 0)
    p[snps, ] <- tail_p(f$stat, size * (1L + d + g * m_env))
    a[snps, ] <- f$coef[, 1L, ]
    if (d) {
      p_d[snps, ] <- tail_p(gain(1L), size)
      b_d[snps, ] <- f$coef[, 2L, ]
    }
    if (g) {
      p_g[snps, ] <- tail_p(gain(1L + d), size * m_env)
      for (k in seq_len(m_env)) b_g[snps, , k] <- f$coef[, 1L + d + k, ]
    }
  }
  ids <- colnames(genotypes)
  test <- function(x) if (null$multi) stats::setNames(x[, 1L], ids) else
    matrix(x, M, P, dimnames = list(ids, null$traits))
  effect <- function(x) matrix(x, M, P, dimnames = list(ids, null$traits))
  out <- list(pvalues = test(p), betas = effect(a), delta = null$delta)
  if (!is.null(dom)) {
    out$pvalues_dominance <- test(p_d)
    out$betas_dominance <- effect(b_d)
    out$dominance_estimable <- stats::setNames(d_ok, ids)
  }
  if (m_env) {
    out$pvalues_gxe <- test(p_g)
    out$betas_gxe <- array(b_g, dim(b_g), list(ids, null$traits, colnames(env)))
    out$gxe_estimable <- stats::setNames(g_ok, ids)
  }
  out
}

#' Generalised least squares with the scan covariance
#'
#' Fits the fixed-effect matrix `B` in `Y = X B + U + Eps` by generalised least
#' squares under the multi-trait scan covariance
#' `V = G (x) A + sum_r C_r (x) Z_r Z_r' + delta E (x) I` (see the Models and
#' Extra random effects sections of [indri_gwas()]), estimating `delta` by
#' REML. This supports joint multi-locus models (such as estimating founder
#' effects across all mapped QTLs simultaneously) using the same rotation and
#' low-rank Woodbury update as the scans, without forming the full `NP x NP`
#' covariance matrix.
#'
#' @param Y Numeric matrix with individuals in rows and traits in columns,
#'   containing no missing values.
#' @param X Full-rank fixed-effects design matrix (individuals by effects).
#' @param G,E Genetic and residual trait covariance matrices in the units of
#'   `Y` (or supplied via `fit`).
#' @param A Relationship matrix of the individuals.
#' @param fit Optional `indri_fit` object supplying `G`, `E`, and `random`.
#' @param random,random_cov Optional extra random effects, as in [indri_gwas()].
#' @param delta Optional fixed multiplier for `E`; fitted by REML by default.
#' @return A list containing `coefficients` (effects by traits, in the units of
#'   `Y`), `vcov` (covariance matrix of `c(coefficients)`, stacked by trait),
#'   `se` (effects by traits), `delta`, `sigma2` (profiled variance scale;
#'   `vcov` is scaled to `sigma2 = 1`), `reml` (the REML criterion at `delta`,
#'   equal to minus the restricted log-likelihood up to a constant), and `n`.
#' @seealso [indri_gwas()], [indri_gwas_haplotypes()]
#' @export
indri_gls <- function(Y, X, G = NULL, E = NULL, A, fit = NULL, random = NULL,
                      random_cov = NULL, delta = NULL) {
  Y <- .indri_gwas_matrix(Y, "Y")
  if (anyNA(Y)) stop("`Y` has missing values.", call. = FALSE)
  N <- nrow(Y); P <- ncol(Y)
  if (is.null(colnames(Y))) colnames(Y) <- paste0("trait", seq_len(P))
  traits <- colnames(Y)
  X <- .indri_gwas_rows(.indri_gwas_matrix(X, "X"), rownames(Y), N, "X")
  if (is.null(colnames(X))) colnames(X) <- paste0("x", seq_len(ncol(X)))
  .indri_check_design(X)
  A <- .indri_gwas_matrix(A, "A")
  if (!is.null(fit)) {
    if (!is.null(G) || !is.null(E))
      stop("Pass either `fit` or `G` and `E`, not both.", call. = FALSE)
    G <- fit$G; E <- fit$E
    if (is.null(random_cov)) random_cov <- fit$random
  }
  if (is.null(G) || is.null(E)) stop("`indri_gls()` needs `G` and `E` (or `fit`).", call. = FALSE)
  G <- .indri_gwas_trait_matrix(G, traits, "G")
  E <- .indri_gwas_trait_matrix(E, traits, "E")
  if (!is.null(delta) && (!is.numeric(delta) || length(delta) != 1L || !is.finite(delta) || delta <= 0))
    stop("`delta` must be one positive number.", call. = FALSE)
  terms <- if (is.null(random)) {
    # no extra term: one level with zero covariance leaves V unchanged
    list(.none = list(Z = matrix(1, N, 1L), C = G * 0))
  } else .indri_gwas_random_terms(random, random_cov, traits, N)
  rot <- .indri_gwas_rotation(A)
  pb <- .indri_random_problem(
    Y, .indri_gwas_rotate(rot$Q, X), G, E, terms, rot,
    lapply(terms, function(tm) .indri_gwas_rotate(rot$Q, tm$Z)))
  if (is.null(delta)) delta <- .indri_random_delta(pb)
  nf <- .Call(C_indri_random_null, pb$Ys, pb$Xs, pb$lambda, pb$d, pb$Zt, pb$Lc,
              as.double(delta), 1L)
  J <- ncol(X)
  B <- matrix(nf$beta, J, P) %*% pb$Ti
  Kt <- kronecker(t(pb$Ti), diag(J))              # vec(B) = (T^-T (x) I) vec(B_t)
  V <- Kt %*% nf$XXinv %*% t(Kt)
  V <- (V + t(V)) / 2
  dimnames(B) <- list(colnames(X), traits)
  nm <- paste(rep(traits, each = J), rep(colnames(X), P), sep = ":")
  dimnames(V) <- list(nm, nm)
  n <- N * P - P * J
  list(coefficients = B, vcov = V,
       se = matrix(sqrt(pmax(diag(V), 0)), J, P, dimnames = dimnames(B)),
       delta = unname(delta), sigma2 = nf$q0 / n, reml = nf$reml, n = N)
}
