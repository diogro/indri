# Does the engine behind G and E matter for mapping? The reml and stanimal
# engines, at their defaults, on the same simulated populations: accuracy of
# G, calibration of the multi-trait scan on null SNPs, and its power on
# causal SNPs. The scan with the true G and E is the reference.
#
# Run from the repository root:
#   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
#     Rscript examples/gwas_engines.R
#
# Needs stanimal and CmdStan. Settings:
#   INDRI_GWAS_STUDY_P       traits                           (default 10)
#   INDRI_GWAS_STUDY_SEEDS   populations, as "from:to"         (default 1:8)
#   INDRI_GWAS_STUDY_N_FAM   families of 5 full sibs           (default 60)
#   INDRI_GWAS_STUDY_M       null SNPs per population          (default 5000)
#   INDRI_GWAS_STUDY_REPS    causal SNPs per population,
#                            pattern and effect size           (default 10)
#   INDRI_GWAS_STUDY_H       share of the total phenotypic variance of a
#                            causal SNP, comma-separated       (default
#                            0.005,0.01)
#   INDRI_GWAS_STUDY_G       G generator, "partial" or "lkj"   (default partial)
#   INDRI_GWAS_STUDY_TAG     extra tag for the output files    (default none)
#   INDRI_GWAS_STUDY_CORES   cores of each stanimal fit        (default 1)
#
# A stanimal fit takes minutes to hours: run one process per population
# (SEEDS=1:1 TAG=s1, SEEDS=2:2 TAG=s2, ...) and stack the files.
#
# Writes results/gwas_engines_P<P>_N<N><tag>_{G,null,power}.csv, all with one
# or more rows per population.

library(indri)
source("examples/gwas_simulate.R")

setting <- function(name, default)
  Sys.getenv(paste0("INDRI_GWAS_STUDY_", name), default)
P <- as.integer(setting("P", "10"))
seeds <- eval(parse(text = setting("SEEDS", "1:8")))
n_fam <- as.integer(setting("N_FAM", "60"))
M <- as.integer(setting("M", "5000"))
reps <- as.integer(setting("REPS", "10"))
hs <- as.numeric(strsplit(setting("H", "0.005,0.01"), ",")[[1]])
cores <- as.integer(setting("CORES", "1"))
G_method <- gwas_study_G_method()
patterns <- c("one", "three", "all_same", "all_random")

pattern <- function(name) {
  v <- switch(name,
    one = c(1, rep(0, P - 1L)),
    three = c(rep(1, 3L), rep(0, P - 3L)),
    all_same = rep(1, P),
    all_random = stats::rnorm(P))
  v / sqrt(sum(v^2))
}

one_population <- function(seed) {
  pop <- gwas_simulate_population(P = P, n_fam = n_fam, M = M, seed = seed,
                                  G_method = G_method)
  stan_args <- list(chains = 4, refresh = 0, show_messages = FALSE,
                    seed = seed)
  time <- list()
  fits <- list()
  for (engine in c("reml", "stanimal")) {
    time[[engine]] <- system.time(fits[[engine]] <- suppressWarnings(fit_G(
      pop$Y, X = pop$X, A = pop$A, engine = engine, seed = seed,
      cores = if (engine == "stanimal") cores else 1L,
      engine_args = if (engine == "stanimal") stan_args else list(),
      progress = FALSE)))[["elapsed"]]
  }
  truth <- stats::cov2cor(pop$G)
  pairs <- upper.tri(truth)
  accuracy <- do.call(rbind, lapply(names(fits), function(engine) {
    f <- fits[[engine]]
    bounds <- apply(f$corrG_draws, 1:2, stats::quantile, c(0.025, 0.975))
    data.frame(
      seed, engine, seconds = time[[engine]],
      unconverged = f$diagnostics$n_unconverged, blocks = nrow(f$subsets),
      cor = stats::cor(f$corrG[pairs], truth[pairs]),
      median_error = stats::median(abs(f$corrG - truth)[pairs]),
      G_error = sqrt(sum((f$G - pop$G)^2) / sum(pop$G^2)),
      coverage = mean((truth >= bounds[1L, , ] &
                         truth <= bounds[2L, , ])[pairs]))
  }))

  covs <- c(lapply(fits, function(f) list(G = f$G, E = f$E)),
            list(truth = list(G = pop$G, E = pop$E)))
  scan <- function(Y, genotypes) vapply(covs, function(cv) unname(
    indri_gwas(Y, genotypes, G = cv$G, E = cv$E, A = pop$A,
               X = pop$X)$pvalues), numeric(ncol(genotypes)))
  p_null <- scan(pop$Y, pop$genotypes)
  null <- do.call(rbind, lapply(colnames(p_null), function(m) {
    p <- p_null[, m]
    data.frame(seed, method = m, snps = M,
               lambda = stats::qchisq(stats::median(p), P, lower.tail = FALSE) /
                 stats::qchisq(0.5, P),
               rate_0.05 = mean(p <= 0.05), rate_0.01 = mean(p <= 0.01),
               rate_0.001 = mean(p <= 1e-3))
  }))
  power <- do.call(rbind, lapply(patterns, function(name)
    do.call(rbind, lapply(hs, function(h)
      do.call(rbind, lapply(seq_len(reps), function(r) {
        g <- gwas_simulate_genotypes(n_fam, pop$size, stats::runif(1, 0.2, 0.5))
        dimnames(g) <- list(rownames(pop$Y), "causal")
        s <- sqrt(h * sum(diag(pop$G + pop$E)) / stats::var(c(g)))
        p <- scan(pop$Y + outer(c(g), s * pattern(name)), g)
        data.frame(seed, pattern = name, h, rep = r, t(p))
      }))))))
  list(G = accuracy, null = null, power = power)
}

out <- lapply(seeds, one_population)
dir.create("results", showWarnings = FALSE)
stem <- sprintf("results/gwas_engines_P%d_N%d%s", P, 5L * n_fam,
                gwas_study_tag())
out <- lapply(c(G = "G", null = "null", power = "power"), function(part) {
  d <- do.call(rbind, lapply(out, `[[`, part))
  utils::write.csv(d, paste0(stem, "_", part, ".csv"), row.names = FALSE)
  d
})

options(width = 160)
cat("P", P, "N", 5L * n_fam, "G", G_method, "\n\n")
print(stats::aggregate(cbind(seconds, unconverged, blocks, cor, median_error,
                             G_error, coverage) ~ engine, out$G, mean),
      digits = 3, row.names = FALSE)
cat("\nnull SNPs\n")
print(stats::aggregate(cbind(snps, lambda, rate_0.05, rate_0.01, rate_0.001) ~
                         method, out$null, mean), digits = 3,
      row.names = FALSE)
cat("\npower at 1e-5\n")
print(stats::aggregate(cbind(reml, stanimal, truth) ~ pattern + h, out$power,
                       function(p) mean(p <= 1e-5)), digits = 3,
      row.names = FALSE)
cat("\nmedian -log10 p\n")
print(stats::aggregate(cbind(reml, stanimal, truth) ~ pattern + h, out$power,
                       function(p) stats::median(-log10(p))), digits = 3,
      row.names = FALSE)
