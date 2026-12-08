# Window variance-component scans (indri_gwas_local()): calibration, and power
# against the multi-trait SNP scan (indri_gwas()).
#
# Population: F founder haplotypes on two chromosomes, n_gen generations of
# random mating (Ne individuals, one crossover per chromosome per meiosis on
# average), then a scanned generation of full-sib families. Founder origins
# are tracked along the genome, so a QTL can be multi-allelic: each founder
# haplotype carries its own effect ("multi"), or the founders fall into two
# allelic classes ("bi"); the QTL itself is not a marker. "null" has no QTL.
# A is the genomic relationship of all markers; the polygenic background is
# drawn from A and the true G, and the scans use the true G and E (delta is
# fitted by REML in each).
#
# Methods: the SNP scan; window scans of `window` markers moved by `step`,
# with the "identical" and "match" kernels, each by the likelihood-ratio
# test and the score test, with the null delta held fixed. With
# INDRI_LOCAL_REFIT=1, also the LRT with delta refitted, for the "match"
# kernel only (with "identical" the windows are near full rank here, and a
# refitted scan took about five minutes).
#
# Settings: INDRI_LOCAL_REPS (100 per scenario), _N (500), _F (16), _M
# (400 markers per chromosome), _GEN (10), _NE (300), _WINDOW (20), _STEP
# (5), _H (0.04, the QTL's share of the variance of the first trait),
# _CORES (8), _TAG (appended to the output names). Writes
# results/local_vc_study<TAG>.csv (one row per seed and method) and
# results/local_vc_study<TAG>_summary.csv.
if (!identical(Sys.getenv("OPENBLAS_NUM_THREADS"), "1"))
  warning("Set OPENBLAS_NUM_THREADS=1 (and OMP_, MKL_) before starting R.")
suppressPackageStartupMessages(library(indri))
env <- function(name, default) as.numeric(Sys.getenv(paste0("INDRI_LOCAL_", name), default))
reps <- env("REPS", 100); N <- env("N", 500); Fn <- env("F", 16); Mc <- env("M", 400)
n_gen <- env("GEN", 10); Ne <- env("NE", 300); window <- env("WINDOW", 20)
step <- env("STEP", 5); h_qtl <- env("H", 0.04); cores <- env("CORES", 8)
refit <- env("REFIT", 0) == 1
tag <- Sys.getenv("INDRI_LOCAL_TAG", "")
out <- function(x) file.path("results", paste0("local_vc_study", tag, x))
traits <- c("t1", "t2", "t3"); P <- 3L
G <- 0.4 * (0.7 * diag(P) + 0.3); E <- 0.6 * (0.9 * diag(P) + 0.1)
dimnames(G) <- dimnames(E) <- list(traits, traits)
v_qtl <- c(1, 0.6, -0.4)
chrom <- rep(1:2, each = Mc); M <- 2 * Mc
qtl_at <- round(Mc / 2)                     # on chromosome 1

# One gamete from a parent's two origin vectors, chromosome by chromosome.
gamete <- function(o) {
  out <- integer(M)
  for (ch in 1:2) {
    at <- which(chrom == ch)
    k <- stats::rpois(1, 1)
    cuts <- sort(sample(length(at), k, replace = TRUE))
    strand <- sample(2L, 1L)
    seg <- findInterval(seq_along(at), cuts + 1L)
    s <- ((strand - 1L + seg) %% 2L) + 1L
    out[at] <- ifelse(s == 1L, o[1, at], o[2, at])
  }
  out
}

simulate <- function(seed, scenario) {
  set.seed(seed)
  founders <- matrix(stats::rbinom(Fn * M, 1, rep(stats::runif(M, 0.1, 0.9), each = Fn)), Fn)
  pop <- array(sample(Fn, 2 * Ne * 2, replace = TRUE), c(Ne, 2, 2))
  orig <- array(0L, c(Ne, 2, M))
  for (i in seq_len(Ne)) for (h in 1:2) orig[i, h, ] <- rep(pop[i, h, ], each = Mc)
  for (g in seq_len(n_gen)) {
    new <- array(0L, c(Ne, 2, M))
    for (i in seq_len(Ne)) {
      par <- sample(Ne, 2)
      new[i, 1, ] <- gamete(orig[par[1], , ]); new[i, 2, ] <- gamete(orig[par[2], , ])
    }
    orig <- new
  }
  n_fam <- N / 4
  sc <- array(0L, c(N, 2, M))
  for (f in seq_len(n_fam)) {
    par <- sample(Ne, 2)
    for (j in 1:4) {
      i <- (f - 1) * 4 + j
      sc[i, 1, ] <- gamete(orig[par[1], , ]); sc[i, 2, ] <- gamete(orig[par[2], , ])
    }
  }
  hap <- array(founders[cbind(c(sc), rep(seq_len(M), each = 2 * N))], c(N, 2, M))
  geno <- hap[, 1, ] + hap[, 2, ]
  keep <- apply(geno, 2, stats::var) > 0
  Z <- scale(geno[, keep], scale = FALSE)
  pq <- sum(colMeans(geno[, keep]) / 2 * (1 - colMeans(geno[, keep]) / 2))
  A <- 0.99 * tcrossprod(Z) / (2 * pq) + 0.01 * diag(N)
  ids <- paste0("i", seq_len(N)); dimnames(A) <- list(ids, ids)
  U <- crossprod(chol(A), matrix(stats::rnorm(N * P), N)) %*% chol(G)
  Y <- U + matrix(stats::rnorm(N * P), N) %*% chol(E)
  if (scenario != "null") {
    a <- if (scenario == "multi") stats::rnorm(Fn) else {
      cls <- sample(rep(0:1, length.out = Fn)); cls - mean(cls)
    }
    q <- a[sc[, 1, qtl_at]] + a[sc[, 2, qtl_at]]
    q <- (q - mean(q)) / stats::sd(q)
    Y <- Y + outer(q, v_qtl) * sqrt(h_qtl)
  }
  dimnames(Y) <- list(ids, traits)
  dimnames(hap) <- list(ids, NULL, paste0("snp", seq_len(M)))
  colnames(geno) <- paste0("snp", seq_len(M))
  list(Y = Y, A = A, hap = hap, geno = geno,
       snp_info = data.frame(snp = paste0("snp", seq_len(M)), chrom = chrom,
                             pos = unlist(lapply(table(chrom), seq_len))))
}

counts <- function(p) {
  p <- p[!is.na(p)]
  c(n_tested = length(p), n_05 = sum(p < 0.05), n_01 = sum(p < 0.01), n_001 = sum(p < 0.001))
}

one <- function(seed, scenario) {
  d <- simulate(seed, scenario)
  rows <- list()
  add <- function(method, p, in_qtl, secs) {
    rows[[length(rows) + 1L]] <<- data.frame(
      seed = seed, scenario = scenario, method = method,
      min_p = min(p, na.rm = TRUE), min_p_qtl = min(p[in_qtl], na.rm = TRUE),
      t(counts(p)), seconds = secs)
  }
  t0 <- proc.time()[[3]]
  s <- indri_gwas(d$Y, d$geno, G = G, E = E, A = d$A, snp_info = d$snp_info)
  add("snp", s$pvalues, d$snp_info$chrom == 1 & abs(seq_len(M) - qtl_at) <= window / 2,
      proc.time()[[3]] - t0)
  arms <- expand.grid(kernel = c("identical", "match"), test = c("lrt", "score"),
                      background = "fixed", stringsAsFactors = FALSE)
  if (refit) arms <- rbind(arms, data.frame(kernel = "match", test = "lrt",
                                            background = "refit"))
  for (k in seq_len(nrow(arms))) {
    t0 <- proc.time()[[3]]
    w <- indri_gwas_local(d$Y, d$hap, G = G, E = E, A = d$A, snp_info = d$snp_info,
                          window = window, step = step, kernel = arms$kernel[k],
                          test = arms$test[k], background = arms$background[k])
    st <- match(w$snp_info$start, d$snp_info$snp); en <- match(w$snp_info$end, d$snp_info$snp)
    in_qtl <- w$snp_info$chrom == 1 & st <= qtl_at & en >= qtl_at
    add(paste("local", arms$kernel[k], arms$test[k], arms$background[k], sep = "_"),
        w$pvalues, in_qtl, proc.time()[[3]] - t0)
  }
  do.call(rbind, rows)
}

jobs <- expand.grid(seed = seq_len(reps), scenario = c("null", "multi", "bi"),
                    stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(jobs)), function(j)
  tryCatch(one(jobs$seed[j], jobs$scenario[j]), error = function(e) {
    message("job ", j, ": ", conditionMessage(e)); NULL }),
  mc.cores = cores, mc.preschedule = FALSE)
res <- do.call(rbind, res)
dir.create("results", showWarnings = FALSE)
utils::write.csv(res, out(".csv"), row.names = FALSE)

# Summary: per-test type-I error under the null; genome-wide thresholds (the
# 5% quantile of the null scans' smallest p-value) and the power to pass them
# within the QTL region.
nul <- res[res$scenario == "null", ]
summ <- do.call(rbind, lapply(split(res, res$method), function(r) {
  n0 <- r[r$scenario == "null", ]
  thr <- stats::quantile(n0$min_p, 0.05, type = 1)
  data.frame(method = r$method[1], tests_per_scan = round(mean(n0$n_tested)),
             typeI_05 = sum(n0$n_05) / sum(n0$n_tested),
             typeI_01 = sum(n0$n_01) / sum(n0$n_tested),
             typeI_001 = sum(n0$n_001) / sum(n0$n_tested),
             gw_threshold = unname(thr),
             bonferroni_fwer = mean(n0$min_p < 0.05 / n0$n_tested),
             power_multi = mean(r$min_p_qtl[r$scenario == "multi"] <= thr),
             power_bi = mean(r$min_p_qtl[r$scenario == "bi"] <= thr),
             seconds = mean(r$seconds))
}))
utils::write.csv(summ, out("_summary.csv"), row.names = FALSE)
print(summ, digits = 3)
file.create(out(".done"))
