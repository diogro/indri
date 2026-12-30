# stanimal engine: one multivariate animal model per trait subset, fitted with
# stanimal::lmm_animal(). Returns posterior draws, so the assembly can carry
# block-level uncertainty through to the full matrix.

.indri_engine_stanimal <- function() {
  list(
    name = "stanimal",
    capabilities = list(
      draws = TRUE,
      se = FALSE,
      # the eigendecomposition is shared by every block when stanimal can take
      # it, so the O(N^3) step runs once per fit_G() call instead of once per
      # block (and, before stanimal took it as data, once per chain)
      a_form = if (.indri_stanimal_takes_eigen()) c("dense", "eigen") else "dense",
      missing = TRUE,
      # what lmm_animal() uses when the caller does not say otherwise, so that
      # fit_G() can divide a core budget without oversubscribing
      default_chains = 4L
    ),
    fit = .indri_stanimal_fit
  )
}

.indri_stanimal_fit <- function(Y, X, a_forms, control = list()) {
  if (length(control$random))
    stop("Extra random effects (`random`) need the reml, sommer or asreml engine.", call. = FALSE)
  if (!requireNamespace("stanimal", quietly = TRUE))
    stop("The `stanimal` engine needs the stanimal package. Install it, or ",
         "choose a different engine.", call. = FALSE)

  args <- utils::modifyList(list(chains = 4L, iter = 3000L), control)
  args <- utils::modifyList(.indri_stanimal_prior(Y, control), args)
  # a_forms carries `eigen` only when the engine asked for it, which it does
  # only when stanimal takes it (decided once, in the main process: a PSOCK
  # worker may not see the same helpers)
  if (!is.null(a_forms$eigen)) args$eigen_A <- a_forms$eigen
  # Each block writes its CSVs to its own directory, removed once the draws
  # are extracted. cmdstanr names output files from the minute, the process id
  # and one runif(), so two fits in one session that start from the same
  # random state within a minute get the same path, and the first fit's
  # cleanup deletes the second one's output. That showed up as intermittent
  # "file does not exist" test failures; it also keeps hundreds of block CSVs
  # from piling up in tempdir().
  if (!isFALSE(args$cmd_stan) && is.null(args$output_dir)) {
    output_dir <- tempfile("indri-block-")
    dir.create(output_dir)
    on.exit(unlink(output_dir, recursive = TRUE), add = TRUE)
    args$output_dir <- output_dir
  }
  fit <- do.call(stanimal::lmm_animal,
                 c(list(Y = Y, X = X, A = a_forms$dense), args))

  draws <- stanimal::fit_draws(fit)
  G_draws <- draws$G
  E_draws <- draws$E

  # The CmdStanMCMC object is deliberately not kept: it carries the draws of
  # every parameter plus handles on its output files, and a fit keeps one per
  # subset. Everything the assembly needs is extracted here.
  list(
    G = apply(G_draws, c(1L, 2L), mean),
    E = apply(E_draws, c(1L, 2L), mean),
    draws = G_draws,
    se = NULL,
    lkj_prior = args$lkj_prior,
    converged = .indri_stanimal_rhat(fit),
    divergences = .indri_stanimal_divergences(fit),
    n_draws = dim(G_draws)[3L]
  )
}

# The prior of a block, for the settings the caller left open. It is always
# passed by name, so that a new default in stanimal cannot change indri's
# estimates unnoticed (0.10.0 did, by moving the priors to another basis).
#
# "phenotypic" puts the scale and LKJ priors on the principal axes of the
# block's phenotypic covariance, and there LKJ(2) had the smaller error of G,
# with nominal coverage. On the traits themselves LKJ(2) shrank the
# correlations too much, so LKJ(1) stays the choice for that basis. The
# measurements are in DEVELOPMENT.md (examples/stanimal_priors.R).
#
# The traits basis is used where the phenotypic one does not exist: stanimal
# before 0.10.0, models other than the unstructured one, and blocks with a pair
# of traits that is not observed together in at least two individuals (every
# block of fit_G_env()).
.indri_stanimal_prior <- function(Y, control = list(),
                                  has_basis = .indri_stanimal_takes_basis()) {
  basis <- control$prior_basis
  if (is.null(basis) && has_basis) {
    other_model <- !is.null(control$model_file) ||
      !identical(control$genetic_structure %||% "unstructured", "unstructured") ||
      !identical(control$residual_structure %||% "unstructured", "unstructured") ||
      !identical(control$correlation_prior %||% "lkj", "lkj")
    basis <- if (other_model || ncol(Y) < 2L ||
                 min(crossprod(!is.na(Y))) < 2) "traits" else "phenotypic"
  }
  traits <- is.null(basis) || identical(basis, "traits")
  out <- list(lkj_prior = control$lkj_prior %||% if (traits) 1 else 2)
  if (!is.null(basis)) out$prior_basis <- basis
  out
}

# Max Rhat over the covariance entries, when the backend reports it. rstan fits
# go through stanimal's draw extraction, which drops the chain structure, so the
# number is only available for cmdstanr.
# Divergent transitions after warmup, summed over the block's chains (NA when
# the backend does not report them).
.indri_stanimal_divergences <- function(fit) {
  if (!inherits(fit, "CmdStanMCMC")) return(NA_integer_)
  tryCatch(as.integer(sum(fit$diagnostic_summary("divergences",
                                                 quiet = TRUE)$num_divergent)),
           error = function(e) NA_integer_)
}

.indri_stanimal_rhat <- function(fit) {
  if (!inherits(fit, "CmdStanMCMC")) return(NA_real_)
  tryCatch({
    draws <- fit$draws(variables = "G")
    value <- max(posterior::rhat(draws), na.rm = TRUE)
    if (is.finite(value)) value else NA_real_
  }, error = function(e) NA_real_)
}

# stanimal accepts a precomputed eigendecomposition of A from the version that
# takes it as model data; older versions decompose A themselves.
.indri_stanimal_takes_eigen <- function() {
  requireNamespace("stanimal", quietly = TRUE) &&
    "eigen_A" %in% names(formals(stanimal::lmm_animal))
}

# The basis of the priors is an argument from stanimal 0.10.0.
.indri_stanimal_takes_basis <- function() {
  requireNamespace("stanimal", quietly = TRUE) &&
    "prior_basis" %in% names(formals(stanimal::lmm_animal))
}
