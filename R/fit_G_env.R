#' Environment-specific genetic covariance (experimental)
#'
#' Estimates the genetic covariance of a set of traits within and between the
#' levels of a discrete environment (such as sex, diet, or site) using a
#' character-state formulation in which each trait-by-environment combination is
#' treated as a separate trait. Because each individual is observed in only one
#' environment, cross-environment genetic covariances are identified solely
#' through relatives observed across environments, and cross-environment
#' residual covariances are fixed to zero by construction.
#'
#' @details The phenotype matrix is reshaped into one column per
#' trait-environment state (`"trait:level"`), observed only in individuals from
#' that environment, and fitted via [fit_G()]. Unless `subsets`, `s`, or
#' `min_cooccurrence` is supplied explicitly, `fit_G_env()` uses trait-paired
#' subsets: one block per pair of traits containing both traits in every
#' environment (`P (P - 1) / 2` blocks of `2 L` states for `P` traits across
#' `L` environments; fewer than three traits fall back to the standard subset
#' design of [fit_G()]). Estimating each cross-environment covariance alongside
#' the corresponding within-environment variances avoids under-weighting those
#' entries during assembly. `G` is the assembled covariance across character
#' states, with diagonal blocks giving within-environment genetic covariances
#' and off-diagonal blocks giving cross-environment genetic covariances (a
#' correlation below 1 indicates polygenic genotype-by-environment interaction).
#' `E` is block diagonal, with each within-environment block computed as the
#' residual covariance after `X` minus that environment's `G` block (scaled for
#' within-environment relatedness) and eigenvalue-floored like [fit_G()]'s `E`.
#'
#' Because environment main effects are absorbed into the state-specific
#' intercepts, any column of `X` named by `env` is dropped; all remaining
#' columns of `X` must vary within each environment.
#'
#' This function is experimental. In simulations (900 sibs of both sexes, 10
#' and 30 traits; `DEVELOPMENT.md`), the standard subset design of [fit_G()]
#' underestimated cross-environment genetic correlations (0.67-0.77 for a true
#' correlation of 1, and 0.38-0.45 for 0.5) because most blocks contained a
#' trait in only one environment and PSD projection pulled the scarce
#' cross-environment entries toward zero. Trait-paired subsets raised those
#' estimates to 0.84-0.85 and 0.49-0.50, respectively. Interaction scans using
#' this covariance via [indri_gwas()] remain mildly conservative (genomic
#' inflation 0.91-0.99).
#'
#' @param Y Numeric matrix with individuals in rows and traits in columns.
#' @param env Environment assignment for each individual: a vector or factor of
#'   length `nrow(Y)` with at least two levels, or the name of a column in `X`.
#' @param X,A Passed to [fit_G()].
#' @param engine Block engine, defaulting to `"sommer"` (using `"stanimal"` is
#'   considerably slower because it imputes all unobserved character states).
#'   `"wombat"` fixes the unidentifiable cross-environment residual covariances
#'   at zero rather than estimating them. `"reml"` requires every pair of
#'   traits to be jointly observed and is therefore rejected.
#' @param ... Additional arguments passed to [fit_G()], such as `random` for
#'   extra random effects (engines `"sommer"` and `"asreml"`).
#' @return An object of class `indri_fit_env` containing `G` and `E`
#'   (character states by character states, in the units of `Y`),
#'   `corr_between` (traits by environment pairs, giving each trait's
#'   cross-environment genetic correlation), `levels`, `traits`, `states`,
#'   `env` (named vector of assignments), `random` (with extra random effects,
#'   the covariance of the character states for each), and `fit` (the underlying [fit_G()]
#'   object). Pass this object to [indri_gwas()] as `fit` to scan under an
#'   environment-specific background covariance.
#' @seealso [fit_G()], [indri_gwas()]
#' @export
fit_G_env <- function(Y, env, X = NULL, A, engine = "sommer", ...) {
  if (identical(engine, "reml"))
    stop("The `reml` engine cannot fit character states: no individual is seen ",
         "in two environments, so their residual covariance is not identified. ",
         "Use the sommer, asreml or wombat engine.", call. = FALSE)
  Y <- .indri_gwas_matrix(Y, "Y")
  N <- nrow(Y)
  if (is.null(colnames(Y))) colnames(Y) <- paste0("trait", seq_len(ncol(Y)))
  if (is.null(rownames(Y))) rownames(Y) <- paste0("id", seq_len(N))
  traits <- colnames(Y)
  if (is.null(X)) {
    X <- matrix(1, N, 1L, dimnames = list(rownames(Y), "(Intercept)"))
  } else {
    X <- .indri_gwas_matrix(X, "X")
    if (is.null(rownames(X))) rownames(X) <- rownames(Y)
  }

  if (is.character(env) && length(env) == 1L && N > 1L) {
    if (is.null(colnames(X)) || !env %in% colnames(X))
      stop("`env` names no column of `X`.", call. = FALSE)
    column <- env
    env <- X[, column]
    X <- X[, colnames(X) != column, drop = FALSE]
  }
  if (length(env) != N)
    stop("`env` must have one value per row of `Y` (", N, "), or name a ",
         "column of `X`.", call. = FALSE)
  if (anyNA(env))
    stop("`env` has missing values.", call. = FALSE)
  env <- factor(env)
  levels <- levels(env)
  if (length(levels) < 2L)
    stop("`env` must have at least two levels.", call. = FALSE)
  for (l in levels) {
    rows <- env == l
    if (qr(X[rows, , drop = FALSE])$rank < ncol(X))
      stop("`X` is rank deficient within environment ", l, ": every column ",
           "must vary within each environment (the environment's main ",
           "effect is in the character states' means already).",
           call. = FALSE)
  }

  # character states: one column per trait and environment
  states <- as.vector(outer(traits, levels, paste, sep = ":"))
  Ys <- matrix(NA_real_, N, length(states),
               dimnames = list(rownames(Y), states))
  for (l in levels) {
    rows <- env == l
    Ys[rows, paste(traits, l, sep = ":")] <- Y[rows, ]
  }
  dots <- list(...)
  # exact names: `$` would match `s` to `seed`
  if (!any(c("subsets", "s", "min_cooccurrence") %in% names(dots)))
    dots[["subsets"]] <- .indri_env_subsets(length(traits), length(levels))
  fit <- do.call(fit_G, c(list(Ys, X = X, A = A, engine = engine,
                               missing = "model"), dots))
  G <- fit$G
  terms <- .indri_random_terms(dots[["random"]], N, indri_engine(engine))

  # block-diagonal E: within each environment, residual covariance minus
  # c G of that environment's block
  A <- .indri_match_A(A, rownames(Y))
  E <- matrix(0, length(states), length(states),
              dimnames = list(states, states))
  for (l in levels) {
    rows <- env == l
    s <- paste(traits, l, sep = ":")
    E[s, s] <- .indri_residual_E(Y[rows, , drop = FALSE],
                                 X[rows, , drop = FALSE],
                                 unname(G[s, s]),
                                 A[rows, rows, drop = FALSE],
                                 lapply(fit$random, function(C) unname(C[s, s])),
                                 lapply(terms, `[`, rows))
  }

  # each trait's genetic correlation between pairs of environments
  pairs <- utils::combn(levels, 2L)
  corr_between <- matrix(NA_real_, length(traits), ncol(pairs),
                         dimnames = list(traits, apply(pairs, 2L, paste,
                                                       collapse = "-")))
  for (k in seq_along(traits)) for (i in seq_len(ncol(pairs))) {
    a <- paste(traits[k], pairs[1L, i], sep = ":")
    b <- paste(traits[k], pairs[2L, i], sep = ":")
    corr_between[k, i] <- G[a, b] / sqrt(G[a, a] * G[b, b])
  }

  structure(list(G = G, E = E, corr_between = corr_between, levels = levels,
                 traits = traits, states = states,
                 env = stats::setNames(env, rownames(Y)),
                 random = fit$random, fit = fit),
            class = "indri_fit_env")
}

# Trait-paired subsets of the character states: one block per pair of
# traits, holding both traits in every environment, so each cross-environment
# covariance is estimated next to its own within-environment variances (see
# fit_G_env()). States are ordered trait within environment, as in
# fit_G_env(). NULL (fit_G()'s usual subsets) when a block would hold every
# state.
.indri_env_subsets <- function(P, L) {
  if (P < 3L) return(NULL)
  pairs <- t(utils::combn(P, 2L))
  do.call(cbind, lapply(seq_len(L) - 1L, function(l) pairs + l * P))
}

#' @export
print.indri_fit_env <- function(x, ...) {
  cat("indri environment-specific G (experimental):", length(x$traits),
      "traits in", length(x$levels), "environments (",
      paste(x$levels, collapse = ", "), ")\n")
  cat("genetic correlation of each trait between environments:\n")
  print(round(x$corr_between, 3))
  invisible(x)
}
