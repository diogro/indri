#' Block engines
#'
#' Per-subset model fitting is delegated to an interchangeable engine object
#' containing a `name`, a `capabilities` list, and a `fit(Y, X, a_forms,
#' control)` function. `fit()` returns at least `G` and `E` on the
#' standardised scale in the column order of `Y`, together with either posterior
#' `draws` (an `s` by `s` by `D` array, for `stanimal`) or `se` and `vcov` (the
#' joint sampling covariance of the lower-triangle entries of `G`, used by
#' [fit_G()] to generate normal draws for REML engines).
#'
#' Whereas LiMMBo delegates subset fits solely to limix, `indri` provides a
#' built-in `"reml"` engine (the default) alongside interfaces to `stanimal`,
#' `sommer`, ASReml-R, and WOMBAT, accommodating different relationship-matrix
#' structures and inferential goals. WOMBAT is a standalone REML program for
#' Linux and Windows (free for academic use). The `"wombat"` engine locates the
#' executable via `engine_args = list(wombat = <path>)`,
#' `options(indri.wombat = <path>)`, or `PATH`; `wombat_dir` retains temporary
#' files for inspection, and `wombat_rank = q` fits `G` at reduced rank `q`
#' while keeping the residual covariance full rank.
#'
#' The built-in `"reml"` engine rotates the data by the eigenvectors of `A` to
#' decorrelate individuals and matches the estimates and standard errors of
#' `sommer` and `asreml` at substantially lower runtime in most dense-`A`
#' settings. Missing values in `Y` and extra `random` terms are handled exactly
#' as additional columns alongside the rotated model; cost scales with the cube
#' of missing cells plus traits times total random-effect levels, remaining fast
#' when those dimensions are small relative to the number of records. Singular
#' `A` matrices are supported, provided every pair of traits in a block is
#' observed together in at least one individual. `engine_args` accepts `init`
#' and `max_iter` (default 200).
#'
#' @param name Engine name.
#'
#' @return An engine list.
#'
#' @examples
#' # Inspect the registry without fitting a model or loading an engine.
#' indri_engines()
#' engine <- indri_engine("sommer")
#' engine$name
#' engine$capabilities
#'
#' @export
indri_engine <- function(name = "reml") {
  if (!is.character(name) || length(name) != 1L || is.na(name))
    stop("`engine` must be a single engine name.", call. = FALSE)
  switch(name,
    stanimal = .indri_engine_stanimal(),
    sommer = .indri_engine_sommer(),
    asreml = .indri_engine_asreml(),
    wombat = .indri_engine_wombat(),
    reml = .indri_engine_reml(),
    stop("Unknown engine `", name, "`. Implemented: ",
         paste(indri_engines(), collapse = ", "), ".", call. = FALSE)
  )
}

#' @rdname indri_engine
#' @return `indri_engines()` returns the names of the implemented engines.
#' @export
indri_engines <- function() {
  c("reml", "stanimal", "sommer", "asreml", "wombat")
}

# Starting covariances for a block fit, `control$init = list(G =, E =)` on the
# standardised scale. Either may be NULL; a supplied one must be a symmetric
# positive-definite k x k matrix.
.indri_check_init <- function(init, k) {
  if (is.null(init)) return(list(G = NULL, E = NULL))
  if (!is.list(init))
    stop("`init` must be a list with elements `G` and/or `E`.", call. = FALSE)
  for (part in c("G", "E")) {
    m <- init[[part]]
    if (is.null(m)) next
    m <- as.matrix(m)
    if (!identical(dim(m), c(k, k)) || anyNA(m) ||
        max(abs(m - t(m))) > 1e-8 ||
        min(eigen((m + t(m)) / 2, symmetric = TRUE,
                  only.values = TRUE)$values) <= 0)
      stop("`init$", part, "` must be a symmetric positive-definite ", k,
           " x ", k, " matrix.", call. = FALSE)
    init[[part]] <- unname((m + t(m)) / 2)
  }
  list(G = init$G, E = init$E)
}

# Lower-triangle positions of a k x k matrix, row by row: (1,1), (2,1), (2,2),
# (3,1), ... The order of the REML engines' `vcov`.
.indri_vech_index <- function(k) {
  cbind(rep(seq_len(k), seq_len(k)), sequence(seq_len(k)))
}

# Normal draws of a block's G from its point estimate and the sampling
# covariance of its lower-triangle entries (the REML engines' `vcov`): the
# asymptotic REML sampling distribution, drawn jointly so that the entries
# keep their correlation. Without a usable `vcov` the block contributes its
# point estimate only (no spread). A draw near a boundary can be indefinite;
# .indri_corr_draws() copes with that.
.indri_normal_draws <- function(G, vcov, n_draws) {
  k <- nrow(G)
  if (is.null(vcov)) return(array(G, c(k, k, n_draws)))
  index <- .indri_vech_index(k)
  e <- eigen((vcov + t(vcov)) / 2, symmetric = TRUE)
  L <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow(index))
  x <- G[index] + L %*% matrix(stats::rnorm(nrow(index) * n_draws),
                               nrow(index), n_draws)
  entry <- matrix(0L, k, k)                        # the row of x of each entry
  entry[index] <- entry[index[, 2:1, drop = FALSE]] <- seq_len(nrow(index))
  array(x[entry, ], c(k, k, n_draws))
}
