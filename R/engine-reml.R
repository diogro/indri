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
# vectors and u = s (J + levels) + gaps columns, and no N x N algebra.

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
    fit = .indri_reml_fit
  )
}

# E is estimated as L_E L_E' + floor * I, so that it can be factorised when
# the REML estimate is singular. The traits have unit variance here.
.indri_reml_floor <- 1e-6

.indri_reml_fit <- function(Y, X, a_forms, control = list()) {
  started <- proc.time()[["elapsed"]]
  k <- ncol(Y)
  traits <- colnames(Y)
  if (is.null(traits)) traits <- paste0("trait", seq_len(k))
  data <- .indri_reml_data(Y, X, a_forms$eigen, control$random)
  n_terms <- length(data$random)

  # Start from equal shares of the residual covariance, unless told otherwise.
  init <- .indri_check_init(control$init, k)
  share <- .indri_reml_residual(Y, X) / (n_terms + 2)
  start <- c(list(init$G %||% share), rep(list(share), n_terms),
             list(init$E %||% share))

  max_iter <- control$max_iter %||% 200L
  fit <- .indri_reml_optimise(.indri_reml_par(start), data, max_iter)
  # C = L L' is stationary at a singular L whatever the likelihood does off
  # it. If more variance in some direction would still help, step there.
  for (attempt in seq_len(3L)) {
    if (min(fit$escape) >= -fit$tol) break
    from <- fit$at$cov
    for (r in which(fit$escape < -fit$tol))
      from[[r]] <- from[[r]] + 0.05 * tcrossprod(fit$direction[[r]])
    again <- .indri_reml_optimise(.indri_reml_par(from), data, max_iter)
    if (again$at$value >= fit$at$value - 1e-8) break
    fit <- again
  }

  index <- .indri_vech_index(k)
  g <- seq_len(nrow(index))
  # inverse average information, as sommer, asreml and WOMBAT report it
  vcov <- tryCatch(chol2inv(chol(fit$at$information))[g, g, drop = FALSE],
                   error = function(e) NULL)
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
  cov <- lapply(fit$at$cov, named)
  list(
    G = cov[[1L]],
    E = cov[[n_terms + 2L]],
    random = if (n_terms)
      stats::setNames(cov[1L + seq_len(n_terms)], names(data$random)),
    draws = NULL,
    se = se,
    vcov = vcov,
    converged = fit$converged,
    loglik = -fit$at$value - 0.5 * data$df * log(2 * pi),
    iterations = fit$iterations,
    time = proc.time()[["elapsed"]] - started
  )
}

# Residual covariance of Y on X, each trait on its observed rows and each pair
# on the rows both have, kept positive definite. Starting values only.
.indri_reml_residual <- function(Y, X) {
  R <- vapply(seq_len(ncol(Y)), function(j) {
    seen <- !is.na(Y[, j])
    r <- rep(NA_real_, nrow(Y))
    r[seen] <- stats::lm.fit(X[seen, , drop = FALSE], Y[seen, j])$residuals
    r
  }, numeric(nrow(Y)))
  S <- stats::cov(matrix(R, ncol = ncol(Y)), use = "pairwise.complete.obs")
  e <- eigen(S, symmetric = TRUE)
  e$vectors %*% (pmax(e$values, 1e-3 * e$values[1L]) * t(e$vectors))
}

# The rotated data. `V` holds the rotated vectors (design, gaps, incidence of
# the random terms). Column c of U is a trait loading, set by the parameters
# in .indri_reml_state(), times column `vector[c]` of V.
.indri_reml_data <- function(Y, X, eigen_A, random = NULL) {
  N <- nrow(Y)
  k <- ncol(Y)
  lambda <- eigen_A$lambda
  if (min(lambda) < -1e-6 * max(lambda))
    stop("`A` is not positive semi-definite (smallest eigenvalue ",
         signif(min(lambda), 3), ").", call. = FALSE)
  seen <- !is.na(Y)
  if (any(crossprod(seen) == 0))
    stop("The `reml` engine needs at least one individual with both traits of ",
         "every pair in a block: their residual covariance is not identified ",
         "otherwise. Use the sommer, asreml or wombat engine.", call. = FALSE)
  for (j in which(colSums(!seen) > 0))
    if (qr(X[seen[, j], , drop = FALSE])$rank < ncol(X))
      stop("`X` is rank deficient among the individuals observed for trait ",
           colnames(Y)[j] %||% j, ".", call. = FALSE)
  gaps <- which(!seen, arr.ind = TRUE)
  Y[!seen] <- 0

  Q <- eigen_A$Q
  J <- ncol(X)
  V <- cbind(crossprod(Q, X), t(Q[gaps[, 1L], , drop = FALSE]))
  vector <- c(rep(seq_len(J), k), J + seq_len(nrow(gaps)))
  terms <- list()
  for (nm in names(random)) {
    f <- droplevels(as.factor(random[[nm]]))
    at <- ncol(V) + seq_len(nlevels(f))
    V <- cbind(V, t(rowsum(Q, as.integer(f))))
    terms[[nm]] <- list(vectors = at,
                        columns = length(vector) + seq_len(k * length(at)))
    vector <- c(vector, rep(at, k))
  }
  list(Y = crossprod(Q, Y), V = unname(V), lambda = pmax(lambda, 0), k = k,
       J = J, gap_trait = unname(gaps[, 2L]), vector = vector, random = terms,
       penalty = rep(c(0, 1), c(k * J + nrow(gaps),
                                length(vector) - k * J - nrow(gaps))),
       df = N * k - k * J - nrow(gaps))
}

# Parameters: the lower triangles of the Cholesky factors of G, the random
# terms and E, in that order, each in .indri_vech_index() order.
.indri_reml_par <- function(covs) {
  k <- nrow(covs[[1L]])
  index <- .indri_vech_index(k)
  ridge <- c(rep(1e-10, length(covs) - 1L), 0)
  unlist(Map(function(m, r) t(chol(m + diag(r, k)))[index], covs, ridge),
         use.names = FALSE)
}

.indri_reml_optimise <- function(par, data, max_iter) {
  # nlminb() asks for the value, the gradient and the Hessian separately, at
  # the same parameters: keep the last state and add to it
  last <- NULL
  at <- function(p, order) {
    if (is.null(last) || !identical(last$par, p))
      last <<- .indri_reml_state(p, data)
    if (order > 0L && is.null(last$gradient))
      last <<- .indri_reml_gradient(last, data)
    if (order > 1L && is.null(last$hessian))
      last <<- .indri_reml_hessian(last, data)
    last
  }
  opt <- stats::nlminb(par, function(p) at(p, 0L)$value,
                       function(p) at(p, 1L)$gradient,
                       function(p) at(p, 2L)$hessian,
                       control = list(iter.max = max_iter,
                                      eval.max = 2L * max_iter,
                                      rel.tol = 1e-12, x.tol = 1e-10))
  end <- at(opt$par, 2L)
  tol <- 1e-5 * nrow(data$Y)

  # Converged when a Newton step would gain less than 1e-6 log-likelihood
  # units and no direction outside the current covariances would raise the
  # likelihood. nlminb()'s own code is not used: it often reports "false
  # convergence" at a singular covariance, where the Cholesky factor is not
  # identified but the covariance is.
  h <- eigen(end$hessian, symmetric = TRUE)
  keep <- h$values > 1e-8 * max(h$values)
  step <- crossprod(h$vectors[, keep, drop = FALSE], end$gradient)
  gain <- 0.5 * sum(step^2 / h$values[keep])
  s <- lapply(end$score[-length(end$score)], eigen, symmetric = TRUE)
  escape <- vapply(s, function(e) e$values[data$k], numeric(1))
  list(at = end, tol = tol, escape = escape,
       direction = lapply(s, function(e) e$vectors[, data$k]),
       iterations = opt$iterations,
       converged = is.finite(gain) && gain < 1e-6 && min(escape) >= -tol)
}

# Minus the REML log-likelihood (without its constant) at the Cholesky
# parameters, and what the derivatives reuse.
.indri_reml_state <- function(par, data) {
  k <- data$k
  index <- .indri_vech_index(k)
  m <- nrow(index)
  n_cov <- length(data$random) + 2L
  L <- lapply(seq_len(n_cov), function(r) {
    out <- matrix(0, k, k)
    out[index] <- par[(r - 1L) * m + seq_len(m)]
    out
  })
  cov <- lapply(L, tcrossprod)
  cov[[n_cov]] <- cov[[n_cov]] + diag(.indri_reml_floor, k)
  C_E <- t(chol(cov[[n_cov]]))
  e <- eigen(tcrossprod(forwardsolve(C_E, L[[1L]])), symmetric = TRUE)
  d <- pmax(e$values, 0)
  Tr <- t(backsolve(t(C_E), e$vectors))            # T E T' = I, T G T' = d

  # trait loadings of the columns of U, on the diagonal scale (k x u)
  loads <- cbind(Tr[, rep(seq_len(k), each = data$J), drop = FALSE],
                 Tr[, data$gap_trait, drop = FALSE])
  for (r in seq_along(data$random))
    loads <- cbind(loads, (Tr %*% L[[r + 1L]])[
      , rep(seq_len(k), each = length(data$random[[r]]$vectors)), drop = FALSE])

  W <- 1 / (1 + outer(data$lambda, d))             # D^-1
  Z <- tcrossprod(data$Y, Tr)
  Fs <- lapply(seq_len(k), function(a) crossprod(data$V * sqrt(W[, a])))
  H <- diag(data$penalty, length(data$penalty))
  for (a in seq_len(k))
    H <- H + Fs[[a]][data$vector, data$vector] * tcrossprod(loads[a, ])
  R <- chol(H)
  Uy <- rowSums(crossprod(data$V, W * Z)[data$vector, , drop = FALSE] *
                  t(loads))
  half <- backsolve(R, Uy, transpose = TRUE)
  list(par = par, L = L, cov = cov, d = d, Tr = Tr, loads = loads, W = W,
       Z = Z, Fs = Fs, R = R, beta = backsolve(R, half),
       value = nrow(Z) * sum(log(diag(C_E))) - 0.5 * sum(log(W)) +
         sum(log(diag(R))) + 0.5 * (sum(W * Z^2) - sum(half^2)))
}

# Adds the scores (derivatives in the covariances, as symmetric matrices) and
# the gradient in the Cholesky parameters.
.indri_reml_gradient <- function(at, data) {
  k <- data$k
  V <- data$V
  lambda <- data$lambda
  d <- at$d
  W <- at$W
  index <- .indri_vech_index(k)
  fitted <- V %*% unname(rowsum(at$beta * t(at$loads),
                                factor(data$vector, seq_len(ncol(V)))))
  Py <- W * (at$Z - fitted)                        # on the diagonal scale
  Hinv <- chol2inv(at$R)

  # Traces of P against G's and E's derivatives. For traits a != b,
  #   lambda / (D_a D_b) = (1 / D_b - 1 / D_a) / (d_a - d_b),
  # so the crossproducts in Fs are enough unless d_a and d_b are close, and
  # for any two traits 1 / (D_a D_b) = 1 / D_b - d_a lambda / (D_a D_b).
  trace_G <- trace_E <- matrix(0, k, k)
  against <- function(M, a, b)
    sum(Hinv * M[data$vector, data$vector] *
          outer(at$loads[a, ], at$loads[b, ]))
  for (a in seq_len(k)) for (b in seq_len(a)) {
    f_b <- against(at$Fs[[b]], a, b)
    g <- if (abs(d[a] - d[b]) > 1e-6 * (1 + d[1L]))
      (f_b - against(at$Fs[[a]], a, b)) / (d[a] - d[b]) else
      against(crossprod(V * sqrt(lambda * W[, a] * W[, b])), a, b)
    e <- f_b - d[a] * g
    trace_G[a, b] <- trace_G[b, a] <- (a == b) * sum(lambda * W[, a]) - g
    trace_E[a, b] <- trace_E[b, a] <- (a == b) * sum(W[, a]) - e
  }
  back <- function(trace, products) {
    S <- 0.5 * crossprod(at$Tr, (trace - products) %*% at$Tr)
    (S + t(S)) / 2
  }
  score_random <- lapply(data$random, function(term) {
    z <- term$vectors
    ZDU <- lapply(seq_len(k), function(a)
      at$Fs[[a]][z, data$vector, drop = FALSE] *
        rep(at$loads[a, ], each = length(z)))
    trace <- matrix(0, k, k)
    for (a in seq_len(k)) {
      ZDUH <- ZDU[[a]] %*% Hinv
      trace[a, a] <- sum(diag(at$Fs[[a]])[z])
      for (b in seq_len(k)) trace[a, b] <- trace[a, b] - sum(ZDUH * ZDU[[b]])
    }
    back(trace, crossprod(crossprod(V[, z, drop = FALSE], Py)))
  })
  at$Py <- Py
  at$score <- c(list(back(trace_G, crossprod(Py, lambda * Py))),
                unname(score_random), list(back(trace_E, crossprod(Py))))
  at$gradient <- unlist(Map(function(S, L) (2 * S %*% L)[index],
                            at$score, at$L), use.names = FALSE)
  at
}

# Adds the average information of the covariance entries (Gilmour, Thompson
# and Cullis 1995) and the Hessian in the Cholesky parameters: J' I_a J, with
# J the derivative of the entries, plus the curvature of C = L L' itself.
.indri_reml_hessian <- function(at, data) {
  k <- data$k
  index <- .indri_vech_index(k)
  m <- nrow(index)
  Tr <- at$Tr
  Py <- at$Py %*% Tr                               # on the trait scale
  N <- nrow(Py)

  # working variates q = dV P y, one N x (all parameters) matrix per trait of
  # the diagonal scale
  bases <- c(list(data$lambda * Py),
             lapply(unname(data$random), function(term) {
               Z <- data$V[, term$vectors, drop = FALSE]
               Z %*% crossprod(Z, Py)
             }), list(Py))
  q <- lapply(seq_len(k), function(j) do.call(cbind, lapply(bases, function(B)
    vapply(seq_len(m), function(a) {
      r <- index[a, 1L]
      c <- index[a, 2L]
      if (r == c) B[, r] * Tr[j, r] else B[, r] * Tr[j, c] + B[, c] * Tr[j, r]
    }, numeric(N)))))
  UDq <- 0
  information <- 0
  for (j in seq_len(k)) {
    Dq <- at$W[, j] * q[[j]]
    information <- information + crossprod(q[[j]], Dq)
    UDq <- UDq + at$loads[j, ] *
      crossprod(data$V, Dq)[data$vector, , drop = FALSE]
  }
  information <- 0.5 * (information -
                          crossprod(backsolve(at$R, UDq, transpose = TRUE)))
  at$information <- (information + t(information)) / 2

  jacobian <- function(L) vapply(seq_len(m), function(a) {
    dC <- matrix(0, k, k)
    dC[index[a, 1L], ] <- L[, index[a, 2L]]
    (dC + t(dC))[index]
  }, numeric(m))
  jac <- curvature <- matrix(0, length(at$par), length(at$par))
  for (r in seq_along(at$L)) {
    i <- (r - 1L) * m + seq_len(m)
    jac[i, i] <- jacobian(at$L[[r]])
    curvature[i, i] <- 2 * at$score[[r]][index[, 1L], index[, 1L]] *
      outer(index[, 2L], index[, 2L], "==")
  }
  hessian <- crossprod(jac, at$information %*% jac) + curvature
  at$hessian <- (hessian + t(hessian)) / 2
  at
}
