# The built-in REML engine against sommer: whole fit_G() runs on the same data
# and subsets, one core. Prints one row per replicate.
#
# Settings: INDRI_REML_K (16), INDRI_REML_N (300), INDRI_REML_H2 (0.4),
# INDRI_REML_SEEDS (1), INDRI_REML_LEVELS (levels of a nurse effect, 0),
# INDRI_REML_GAPS (share of missing values, 0). Start R with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1.

library(indri)

setting <- function(name, default) as.numeric(Sys.getenv(name, default))
K <- setting("INDRI_REML_K", 16)
N <- 5 * (setting("INDRI_REML_N", 300) %/% 5)
h2 <- setting("INDRI_REML_H2", 0.4)
levels <- setting("INDRI_REML_LEVELS", 0)
gaps <- setting("INDRI_REML_GAPS", 0)

one <- function(seed) {
  set.seed(seed)
  A <- kronecker(diag(N / 5), matrix(0.5, 5, 5))
  diag(A) <- 1
  # genetic correlations from three factors, residual correlations from one
  G <- cov2cor(tcrossprod(matrix(rnorm(3 * K), K)) + diag(0.5, K)) * h2
  E <- cov2cor(tcrossprod(rnorm(K, 0, 0.6)) + diag(K)) * (1 - h2)
  Y <- t(chol(A)) %*% matrix(rnorm(N * K), N) %*% chol(G) +
    matrix(rnorm(N * K), N) %*% chol(E)
  random <- NULL
  if (levels > 0) {
    random <- list(nurse = sample(rep_len(seq_len(levels), N)))
    Y <- Y + matrix(rnorm(levels * K, 0, 0.4), levels)[random$nurse, ]
  }
  Y[sample(length(Y), round(gaps * length(Y)))] <- NA
  X <- cbind(intercept = 1, x = rnorm(N))
  run <- function(engine) {
    time <- system.time(fit <- suppressWarnings(
      fit_G(Y, X = X, A = A, engine = engine, random = random, seed = seed,
            n_draws = 500L)))
    list(fit = fit, time = time[["elapsed"]])
  }
  reml <- run("reml")
  ref <- run("sommer")
  pairs <- upper.tri(G)
  width <- function(f) mean(apply(f$corrG_draws, 1:2, function(d)
    diff(quantile(d, c(0.025, 0.975))))[pairs])
  error <- function(f) median(abs(f$corrG - cov2cor(G))[pairs])
  data.frame(
    seed, blocks = nrow(ref$fit$subsets),
    reml_s = reml$time, sommer_s = ref$time,
    reml_uncertified = reml$fit$diagnostics$n_unconverged,
    sommer_uncertified = ref$fit$diagnostics$n_unconverged,
    max_diff_corr = max(abs(reml$fit$corrG - ref$fit$corrG)),
    reml_error = error(reml$fit), sommer_error = error(ref$fit),
    reml_width = width(reml$fit), sommer_width = width(ref$fit))
}

out <- do.call(rbind, lapply(seq_len(setting("INDRI_REML_SEEDS", 1)), one))
options(width = 200)
cat("K", K, "N", N, "h2", h2, "levels", levels, "gaps", gaps, "\n")
print(out, digits = 3, row.names = FALSE)
