# reml engine: indri's own REML fit of one multivariate animal model per trait
# subset, with no other package. With A = Q diag(lambda) Q' the rotated records
# have, without extra terms, independent rows
#   y*_i ~ N(B' x*_i, lambda_i G + E),
# and T with T E T' = I and T G T' = diag(d) makes the k traits independent
# too: the covariance is D, diagonal, with D[i, a] = 1 + lambda_i d_a.
#
# Everything else enters as columns U added to that diagonal model:
#   fixed effects     e_t (x) x*_j, no penalty
#   gaps in Y         e_t (x) Q'e_i, no penalty: a fixed effect of its own for
#                     each missing cell. The restricted likelihood is then
#                     exactly that of the observed records, whatever value
#                     stands in the gap.
#   random term r     L_r[, t] (x) Q'Z_r[, l], penalty 1, with C_r = L_r L_r'
# With H = U'D^-1 U + penalty,
#   log|V| + log|F'V^-1 F| = log|D| + log|H|,  P = D^-1 - D^-1 U H^-1 U'D^-1,
# so an evaluation costs O(N v^2 + u^3), for v = J + gaps + levels rotated
# vectors and u = gaps + s levels columns, and no N x N algebra.
#
# The fit itself is in src/reml.cpp. This file prepares the data: the rotation,
# which all the blocks of a fit_G() call share, and the starting values.

.indri_engine_reml <- function() {
  list(
    name = "reml",
    capabilities = list(
      draws = FALSE,
      se = TRUE,
      vcov = TRUE,
      a_form = "eigen",
      missing = TRUE,
      # as for the other REML engines; see .indri_engine_defaults()
      default_s = 3L,
      default_cooccurrence = 1L,
      random = TRUE
    ),
    fit = .indri_reml_fit,
    prepare = .indri_reml_prepare,
    fit_prepared = .indri_reml_fit_prepared
  )
}

# E is estimated as L_E L_E' + floor * I, so that it can be factorised when
# the REML estimate is singular. The traits have unit variance here.
.indri_reml_floor <- 1e-6

.indri_reml_fit <- function(Y, X, a_forms, control = list()) {
  .indri_reml_fit_prepared(.indri_reml_prepare(Y, X, a_forms, control),
                           seq_len(ncol(Y)), control)
}

# What the blocks of one fit_G() call share: the data rotated by the
# eigenvectors of A, for all traits at once, and starting values. Rotating
# costs O(N^2) per trait, far more than a block's fit.
.indri_reml_prepare <- function(Y, X, a_forms, control = list()) {
  Q <- a_forms$eigen$Q
  lambda <- a_forms$eigen$lambda
  if (min(lambda) < -1e-6 * max(lambda))
    stop("`A` is not positive semi-definite (smallest eigenvalue ",
         signif(min(lambda), 3), ").", call. = FALSE)
  lambda <- pmax(lambda, 0)
  traits <- colnames(Y)
  if (is.null(traits)) traits <- paste0("trait", seq_len(ncol(Y)))
  Y <- unname(Y)
  X <- unname(X)
  storage.mode(Y) <- storage.mode(X) <- "double"
  seen <- !is.na(Y)
  gappy <- which(rowSums(!seen) > 0L)              # individuals with a gap
  Y[!seen] <- 0

  # Residuals of Y on X, each trait on its observed rows; 0 in the gaps.
  complete <- colSums(!seen) == 0L
  R <- matrix(0, nrow(Y), ncol(Y))
  full_rank <- rep(TRUE, ncol(Y))
  if (any(complete))
    R[, complete] <- stats::lm.fit(X, Y[, complete, drop = FALSE])$residuals
  for (j in which(!complete)) {
    fit <- stats::lm.fit(X[seen[, j], , drop = FALSE], Y[seen[, j], j])
    full_rank[j] <- fit$rank == ncol(X)
    R[seen[, j], j] <- fit$residuals
  }
  together <- crossprod(seen)                      # individuals with both traits

  random <- lapply(control$random, function(f) droplevels(as.factor(f)))
  levels <- vapply(random, nlevels, integer(1))
  random_vectors <- do.call(cbind, lapply(unname(random), function(f)
    unname(t(rowsum(Q, as.integer(f))))))
  residual <- crossprod(R) / pmax(together - 1, 1)
  list(Y = crossprod(Q, Y), X = crossprod(Q, X), lambda = lambda,
       traits = traits, seen = if (length(gappy)) seen, gappy = gappy,
       gap_vectors = t(Q[gappy, , drop = FALSE]),
       random_vectors = random_vectors,
       levels = levels, together = together, full_rank = full_rank,
       residual = residual,
       start = .indri_reml_moments(crossprod(Q, R), lambda, random_vectors,
                                   levels, nrow(Y) / pmax(together, 1)))
}

# Moment estimates of all the covariances (G, the random terms, E) between all
# traits, to start from: the crossproducts of the rotated residuals regressed
# on what the model expects of them, weighted as if G and E were equal. For a
# model without random terms this is a step of Fisher scoring from there. They
# need not be positive definite; src/reml.cpp sees to that. `scale` makes up
# for the zeros in the gaps.
.indri_reml_moments <- function(R, lambda, random_vectors, levels, scale) {
  w <- 1 / (1 + lambda)
  WR <- w * R
  ends <- cumsum(levels)
  terms <- Map(function(end, n) random_vectors[, seq.int(end - n + 1L, end),
                                               drop = FALSE], ends, levels)
  products <- c(list(crossprod(WR, lambda * WR)),
                lapply(terms, function(Z) crossprod(crossprod(Z, WR))),
                list(crossprod(WR)))
  n <- length(products)
  # tr(W K_r W K_s), for K = Lambda, Z Z' and I
  S <- matrix(0, n, n)
  S[1L, 1L] <- sum((w * lambda)^2)
  S[1L, n] <- S[n, 1L] <- sum(w^2 * lambda)
  S[n, n] <- sum(w^2)
  for (r in seq_along(terms)) {
    WZ <- w * terms[[r]]
    S[r + 1L, 1L] <- S[1L, r + 1L] <- sum(lambda * WZ^2)
    S[r + 1L, n] <- S[n, r + 1L] <- sum(WZ^2)
    for (q in seq_len(r))
      S[r + 1L, q + 1L] <- S[q + 1L, r + 1L] <-
        sum(crossprod(WZ, terms[[q]])^2)
  }
  # a term confounded with another is left at zero
  e <- eigen(S, symmetric = TRUE)
  keep <- e$values > 1e-8 * e$values[1L]
  Sinv <- e$vectors[, keep, drop = FALSE] %*%
    (t(e$vectors[, keep, drop = FALSE]) / e$values[keep])
  lapply(seq_len(n), function(r)
    Reduce(`+`, Map(`*`, products, Sinv[r, ])) * scale)
}

# The rotated data of the block of traits `cols`, as src/reml.cpp reads them.
# `V` holds the rotated vectors of the gaps (one per individual with a gap in
# the block) and the incidence of the random terms.
.indri_reml_data <- function(shared, cols) {
  k <- length(cols)
  if (any(shared$together[cols, cols] == 0))
    stop("The `reml` engine needs at least one individual with both traits of ",
         "every pair in a block: their residual covariance is not identified ",
         "otherwise. Use the sommer, asreml or wombat engine.", call. = FALSE)
  if (!all(shared$full_rank[cols]))
    stop("`X` is rank deficient among the individuals observed for trait ",
         shared$traits[cols][!shared$full_rank[cols]][1L], ".", call. = FALSE)
  N <- nrow(shared$Y)
  V <- matrix(0, N, 0L)
  gap_vector <- gap_trait <- integer()
  if (length(shared$gappy)) {
    gaps <- which(!shared$seen[shared$gappy, cols, drop = FALSE],
                  arr.ind = TRUE)
    with_gap <- sort(unique(gaps[, 1L]))
    V <- shared$gap_vectors[, with_gap, drop = FALSE]
    gap_vector <- match(gaps[, 1L], with_gap)
    gap_trait <- as.integer(gaps[, 2L])
  }
  if (length(shared$levels)) V <- cbind(V, shared$random_vectors)
  list(Y = shared$Y[, cols, drop = FALSE], X = shared$X, V = V,
       lambda = shared$lambda, gap_vector = gap_vector, gap_trait = gap_trait,
       levels = unname(shared$levels), floor = .indri_reml_floor,
       df = (N - ncol(shared$X)) * k - length(gap_trait))
}

.indri_reml_fit_prepared <- function(shared, cols, control = list()) {
  started <- proc.time()[["elapsed"]]
  k <- length(cols)
  data <- .indri_reml_data(shared, cols)
  n_terms <- length(shared$levels)

  init <- .indri_check_init(control$init, k)
  start <- lapply(shared$start, function(m) m[cols, cols, drop = FALSE])
  given <- c(!is.null(init$G), rep(FALSE, n_terms), !is.null(init$E))
  if (given[1L]) start[[1L]] <- init$G
  if (given[n_terms + 2L]) start[[n_terms + 2L]] <- init$E
  fit <- .Call(C_indri_reml_fit, data, start, given,
               shared$residual[cols, cols, drop = FALSE],
               as.integer(control$max_iter %||% 200L), 1e-9)

  index <- .indri_vech_index(k)
  # inverse average information, as sommer, asreml and WOMBAT report it
  vcov <- fit$vcov
  traits <- shared$traits[cols]
  named <- function(m) {
    dimnames(m) <- list(traits, traits)
    m
  }
  se <- NULL
  if (!is.null(vcov)) {
    se <- matrix(0, k, k)
    se[index] <- se[index[, 2:1, drop = FALSE]] <- sqrt(diag(vcov))
    se <- named(se)
  }
  cov <- lapply(fit$cov, named)
  list(
    G = cov[[1L]],
    E = cov[[n_terms + 2L]],
    random = if (n_terms)
      stats::setNames(cov[1L + seq_len(n_terms)], names(shared$levels)),
    draws = NULL,
    se = se,
    vcov = vcov,
    converged = fit$converged,
    loglik = -fit$value - 0.5 * data$df * log(2 * pi),
    iterations = fit$iterations,
    evaluations = fit$evaluations,
    time = proc.time()[["elapsed"]] - started
  )
}
