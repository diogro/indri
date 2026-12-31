# Calibration and power of indri_epistasis() on the genotypes of the LG/SM F3
# (1548 mice, 353 markers), with simulated traits.
#
#   Rscript examples/epistasis_study.R <seed> [folder]
#
# One process per seed, one core each; writes <folder>/epistasis_<seed>.csv.
# INDRI_EPI_P sets the number of traits (10).
#
# Null scenarios, all pairs of markers tested exactly:
#   none       polygenic background only
#   polygenic  a polygenic additive x additive background, G2 (x) (A o A), that
#              the scan does not model (20% of the variance)
#   main       six additive and dominant QTL that are markers, no epistasis
#   hidden     the same, with the QTL markers removed from the scan
#   given      pairs on the QTL chromosomes, without the QTL and their nearest
#              markers, with nothing, the QTL or the nearest markers in X
# Power: one interacting pair of each kind, 1% of the variance of each trait.
suppressMessages(library(indri))
arg <- commandArgs(TRUE)
seed <- as.integer(arg[1])
folder <- if (length(arg) > 1) arg[2] else "results"
P <- as.integer(Sys.getenv("INDRI_EPI_P", "10"))
set.seed(seed)

ids <- intersect(rownames(lgsm_genotypes$A), rownames(lgsm_A))
geno <- lgsm_genotypes$A[ids, ] + 1
A <- lgsm_A[ids, ids]
map <- lgsm_markers
N <- length(ids); M <- ncol(geno)
traits <- paste0("t", seq_len(P))

random_cov <- function() {
  L <- matrix(rnorm(P * 3), P)
  cov2cor(tcrossprod(L) + diag(P))
}
draw <- function(K, S) {
  L <- if (is.null(K)) diag(N) else t(chol(K + diag(1e-6, N)))
  L %*% matrix(rnorm(N * P), N) %*% chol(S)
}
G <- random_cov() * 0.4
E <- random_cov()
background <- function(e = 0.6) {
  Y <- draw(A, G) + draw(NULL, E * e)
  dimnames(Y) <- list(ids, traits)
  Y
}
scan <- function(Y, geno, X = NULL, ...) {
  fit <- fit_G(Y, X = X, A = A, progress = FALSE, n_draws = 10L)
  indri_epistasis(Y, geno, fit = fit, A = A, X = X, ...)
}
distance <- function(s1, s2) {
  i <- match(s1, map$snp); j <- match(s2, map$snp)
  ifelse(map$chrom[i] == map$chrom[j], abs(map$cM[i] - map$cM[j]), Inf)
}
tests <- c("p_joint", "p_aa", "p_ad", "p_da", "p_dd")
rates <- function(scenario, group, p) do.call(rbind, lapply(tests, function(t) {
  v <- p[[t]][!is.na(p[[t]])]
  if (!length(v)) return(NULL)
  data.frame(seed, P, scenario, group, test = sub("p_", "", t), n = length(v),
             r05 = mean(v < 0.05), r01 = mean(v < 0.01), r001 = mean(v < 1e-3),
             r1e5 = mean(v < 1e-5))
}))

out <- list()
for (s in c("none", "polygenic")) {
  Y <- if (s == "none") background() else background(0.4) + draw(A * A, random_cov() * 0.2)
  p <- scan(Y, geno, p_threshold = 1)$pairs
  far <- is.infinite(distance(p$snp1, p$snp2))
  out[[s]] <- rbind(rates(s, "unlinked", p[far, ]), rates(s, "linked", p[!far, ]))
}

# QTL with additive and dominance effects, on the scan and hidden from it
q <- sample(M, 6)
std <- function(x) scale(x)[, 1]
Y <- background() + sapply(q, function(j) std(geno[, j])) %*% matrix(rnorm(6 * P, 0, 0.2), 6) +
  sapply(q, function(j) std(geno[, j] == 1)) %*% matrix(rnorm(6 * P, 0, 0.2), 6)
for (s in c("main", "hidden")) {
  p <- scan(Y, if (s == "main") geno else geno[, -q], p_threshold = 1)$pairs
  d <- distance(p$snp1, p$snp2)
  # pairs with both markers within 20 cM of the same QTL
  near <- Reduce(`|`, lapply(map$snp[q], function(x)
    distance(p$snp1, x) < 20 & distance(p$snp2, x) < 20))
  bin <- cut(d, c(-1, 5, 10, 20, 40), labels = c("0-5", "5-10", "10-20", "20-40"))
  for (b in levels(bin)) out[[paste(s, b)]] <- rates(s, paste("near QTL,", b, "cM"), p[near & bin %in% b, ])
  out[[paste(s, "far")]] <- rates(s, "unlinked", p[is.infinite(d), ])
}

nearest <- sapply(q, function(j) {
  k <- setdiff(which(map$chrom == map$chrom[j]), q)
  k[which.min(abs(map$cM[k] - map$cM[j]))]
})
use <- setdiff(which(map$chrom %in% map$chrom[q]), c(q, nearest))
for (what in c("nothing", "QTL", "nearest markers")) {
  k <- switch(what, nothing = integer(), QTL = q, unique(nearest))
  X <- cbind(rep(1, N), geno[, k], (geno[, k] == 1) * 1)
  dimnames(X) <- list(ids, paste0("x", seq_len(ncol(X))))
  p <- scan(Y, geno[, use], X = X, p_threshold = 1)$pairs
  p <- p[is.finite(distance(p$snp1, p$snp2)), ]
  out[[paste("given", what)]] <- rates("given", paste(what, "in X"), p)
}

# power: loci on different chromosomes, 1% of the variance per trait
code <- function(j) {
  a <- geno[, j] - mean(geno[, j])
  cbind(a, residuals(lm((geno[, j] == 1) ~ a)))
}
for (k in 1:4) {
  repeat { ij <- sample(M, 2); if (map$chrom[ij[1]] != map$chrom[ij[2]]) break }
  z <- code(ij[1])[, 1 + (k > 2)] * code(ij[2])[, 1 + (k %% 2 == 0)]
  Y <- background() + outer(std(z), sample(c(-0.1, 0.1), P, TRUE))
  fit <- fit_G(Y, A = A, progress = FALSE, n_draws = 10L)
  name <- c("aa", "ad", "da", "dd")[k]
  for (mode in c("multi_trait", "single_trait")) {
    p <- indri_epistasis(Y, geno, fit = fit, A = A, pairs = t(ij), mode = mode)$pairs
    m <- if (mode == "single_trait") P else 1
    for (t in tests) out[[paste(k, mode, t)]] <- data.frame(
      seed, P, scenario = paste0("power_", mode), group = name, test = sub("p_", "", t),
      n = 1, r05 = min(1, m * min(p[[t]])), r01 = NA, r001 = NA, r1e5 = NA)
  }
}
write.csv(do.call(rbind, out), file.path(folder, sprintf("epistasis_%d.csv", seed)),
          row.names = FALSE)
