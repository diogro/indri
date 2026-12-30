# Which prior should the blocks of the stanimal engine use? stanimal 0.10.0
# moved the priors of its unstructured model from the traits to the principal
# axes of the phenotypic covariance (`prior_basis = "phenotypic"`). This study
# fits the same simulated populations with either basis through fit_G(), and
# with reml as the reference: accuracy and coverage of G, calibration of the
# multi-trait scan on null SNPs, and its power.
#
# One process fits one population with one prior. Run from the repository root:
#   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
#     Rscript examples/stanimal_priors.R <design> <seed> <prior> <folder>
# and, when all have finished,
#   Rscript examples/stanimal_priors.R summary <folder>
# which writes results/stanimal_priors.csv and prints the tables.
#
# Needs stanimal >= 0.10.0 and CmdStan. Fit one population first, so that the
# Stan programs are compiled before many processes start. A stanimal fit of 10
# traits (about 40 blocks) takes about an hour on one core. INDRI_PRIORS_ITER
# sets the iterations of each of the four chains (default 1500).
#
# Priors: reml, phenotypic1, phenotypic2, traits1 (basis and LKJ shape;
# phenotypic2 is stanimal's default).
#
# Designs, all with 10 traits and 300 individuals in families of 5 full sibs:
#   partial   strong genetic correlations, E LKJ(2) (h2 about 0.48)
#   lkj       weak genetic correlations, E LKJ(2)
#             (these two are the populations of gwas_engines.R, seed by seed)
#   size      G and E share a size axis: P has the shape of G, which favours
#             the phenotypic basis
#   size_E    a size axis in E only, weak genetic correlations: P has the
#             wrong shape for G, which favours the traits basis
#   modules   two trait modules in G and other loadings in E, h2 0.15-0.35:
#             closer to groups of co-expressed genes

library(indri)
source("examples/gwas_simulate.R")

designs <- c("partial", "lkj", "size", "size_E", "modules")
priors <- list(
  phenotypic1 = list(prior_basis = "phenotypic", lkj_prior = 1),
  phenotypic2 = list(prior_basis = "phenotypic", lkj_prior = 2),
  traits1 = list(prior_basis = "traits", lkj_prior = 1))
P <- 10L
n_fam <- 60L
M <- 5000L
reps <- 25L
iter <- as.integer(Sys.getenv("INDRI_PRIORS_ITER", "1500"))

one_factor <- function(loadings) {
  r <- tcrossprod(loadings)
  diag(r) <- 1
  r
}

simulate <- function(design, seed) {
  pop <- gwas_simulate_population(P = P, n_fam = n_fam, M = M, seed = seed,
                                  G_method = if (design == "partial") "partial"
                                  else "lkj")
  if (design %in% c("partial", "lkj")) return(pop)
  set.seed(1000L + seed)
  scale_by <- function(r, v) r * tcrossprod(sqrt(v))
  if (design == "size") {
    l <- stats::runif(P, 0.7, 0.95)
    pop$G <- scale_by(one_factor(l), stats::runif(P, 0.6, 1.2))
    pop$E <- scale_by(one_factor(l), stats::runif(P, 0.8, 1.6))
  } else if (design == "size_E") {
    pop$E <- scale_by(one_factor(stats::runif(P, 0.7, 0.95)),
                      stats::runif(P, 0.8, 1.6))
  } else {
    module <- rep(1:2, each = P / 2)
    within <- outer(module, module, "==")
    rG <- one_factor(stats::runif(P, 0.6, 0.95)) * ifelse(within, 1, 0.2)
    h2 <- stats::runif(P, 0.15, 0.35)
    pop$G <- scale_by(rG, h2)
    pop$E <- scale_by(one_factor(stats::runif(P, -0.3, 0.8)), 1 - h2)
  }
  traits <- colnames(pop$Y)
  dimnames(pop$G) <- dimnames(pop$E) <- list(traits, traits)
  stopifnot(min(eigen(pop$G)$values) > 0, min(eigen(pop$E)$values) > 0)
  n <- pop$N
  U <- t(chol(pop$A)) %*% matrix(stats::rnorm(n * P), n) %*% chol(pop$G)
  Y <- 10 + outer(pop$X[, "sex"], rep(0.5, P)) + U +
    matrix(stats::rnorm(n * P), n) %*% chol(pop$E)
  dimnames(Y) <- list(rownames(pop$A), traits)
  pop$Y <- Y
  pop
}

run <- function(design, seed, prior) {
  pop <- simulate(design, seed)
  bayes <- prior != "reml"
  args <- if (bayes) c(priors[[prior]], list(
    chains = 4L, iter = iter, refresh = 0, show_messages = FALSE,
    seed = seed)) else list()
  seconds <- system.time(fit <- suppressWarnings(fit_G(
    pop$Y, X = pop$X, A = pop$A, engine = if (bayes) "stanimal" else "reml",
    engine_args = args, cores = 1L, seed = seed, progress = FALSE)))[[3L]]
  pairs <- upper.tri(pop$G)
  truth <- stats::cov2cor(pop$G)
  bounds <- apply(fit$corrG_draws, 1:2, stats::quantile, c(0.025, 0.975))
  h2 <- diag(pop$G) / diag(pop$G + pop$E)
  h2_fit <- diag(fit$G) / diag(fit$G + fit$E)
  spread <- function(r) stats::var(eigen(r, TRUE, only.values = TRUE)$values)
  out <- data.frame(
    design, seed, prior, seconds, blocks = nrow(fit$subsets),
    unconverged = fit$diagnostics$n_unconverged,
    G_error = sqrt(sum((fit$G - pop$G)^2) / sum(pop$G^2)),
    r_error = sqrt(mean((fit$corrG - truth)[pairs]^2)),
    r_median_error = stats::median(abs(fit$corrG - truth)[pairs]),
    r_bias = mean((fit$corrG - truth)[pairs]),
    r_cor = stats::cor(fit$corrG[pairs], truth[pairs]),
    r_slope = stats::cov(fit$corrG[pairs], truth[pairs]) /
      stats::var(truth[pairs]),
    coverage = mean((truth >= bounds[1L, , ] & truth <= bounds[2L, , ])[pairs]),
    width = mean((bounds[2L, , ] - bounds[1L, , ])[pairs]),
    h2_bias = mean(h2_fit - h2), h2_error = sqrt(mean((h2_fit - h2)^2)),
    integration = spread(fit$corrG) / spread(truth))

  scan <- function(Y, g, G = fit$G, E = fit$E)
    unname(indri_gwas(Y, g, G = G, E = E, A = pop$A, X = pop$X)$pvalues)
  p <- scan(pop$Y, pop$genotypes)
  out$lambda <- stats::qchisq(stats::median(p), P, lower.tail = FALSE) /
    stats::qchisq(0.5, P)
  out$type1_0.01 <- mean(p <= 0.01)
  out$type1_0.001 <- mean(p <= 0.001)

  # causal SNPs: the same ones for every prior
  set.seed(5000L + seed)
  effects <- list(one = c(1, rep(0, P - 1L)), all_same = rep(1, P),
                  all_random = stats::rnorm(P))
  power <- vapply(effects, function(b) {
    p <- vapply(seq_len(reps), function(i) {
      g <- gwas_simulate_genotypes(n_fam, pop$size, stats::runif(1, 0.2, 0.5))
      dimnames(g) <- list(rownames(pop$Y), "causal")
      s <- sqrt(0.0075 * sum(diag(pop$G + pop$E)) / stats::var(c(g)))
      scan(pop$Y + outer(c(g), s * b / sqrt(sum(b^2))), g)
    }, numeric(1))
    c(mean(p <= 1e-5), mean(-log10(p)))
  }, numeric(2))
  out$power <- mean(power[1L, ])
  out$log10p <- mean(power[2L, ])
  out
}

args <- commandArgs(trailingOnly = TRUE)
if (args[1L] == "summary") {
  files <- list.files(args[2L], pattern = "\\.csv$", full.names = TRUE)
  d <- do.call(rbind, lapply(files, utils::read.csv))
  d <- d[order(match(d$design, designs), d$seed, d$prior), ]
  utils::write.csv(d, "results/stanimal_priors.csv", row.names = FALSE)
  options(width = 200)
  print(table(d$design, d$prior))
  m <- stats::aggregate(d[-(1:3)], d[c("prior", "design")], mean)
  print(m[order(match(m$design, designs)), ], digits = 3, row.names = FALSE)
} else {
  stopifnot(args[1L] %in% designs, args[3L] %in% c("reml", names(priors)))
  out <- run(args[1L], as.integer(args[2L]), args[3L])
  utils::write.csv(out, file.path(args[4L], paste0(
    paste(args[1:3], collapse = "_"), ".csv")), row.names = FALSE)
}
