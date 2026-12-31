# Scans for epistasis: tests of the interactions between pairs of SNPs.
#
# The model is that of indri_gwas() (see R/gwas.R), with the terms of two SNPs:
#   main effects  a1, d1, a2, d2
#   interactions  aa = a1 o a2, ad = a1 o d2, da = d1 o a2, dd = d1 o d2.
# The interactions are tested given the main effects, all together (`joint`)
# and each given the other three.
#
# Coding. The joint test does not depend on how a and d are coded, but the test
# of one interaction does: with dosages and heterozygote indicators, aa and dd
# are correlated even in linkage equilibrium. So d is made orthogonal to a and
# both are centred, by the genotype frequencies of each SNP (the statistical
# model of Alvarez-Castro and Carlborg 2007). In linkage equilibrium the eight
# terms are then uncorrelated.
#
# The exact fit of a pair needs its products rotated by the eigenvectors of A,
# N^2 operations each. SNP 1 is absorbed into the fixed effects once for all its
# partners. With many pairs, src/scan_pairs.cpp chooses the ones to fit.
#
# With extra random effects (`random`) the whitened traits are no longer
# independent. The exact fits then go through src/scan_random.cpp with all eight
# terms, and the screen gets residuals transformed so that the average
# denominator of a product is the identity over traits.

.indri_epi_terms <- c("aa", "ad", "da", "dd")

#' Scan pairs of SNPs for epistasis
#'
#' Tests the interactions between pairs of SNPs for many traits, given the
#' additive and dominance effects of both SNPs, with the mixed model of
#' [indri_gwas()]. The scan covers all pairs, chosen SNPs against the genome, or
#' a list of pairs. Experimental.
#'
#' @param Y,fit,G,E,A,X,delta,cores As in [indri_gwas()]. `Y` must be complete.
#' @param genotypes Individuals by SNPs matrix of genotypes 0, 1 and 2, which
#'   may have missing values. Other dosages are accepted with
#'   `interactions = "aa"` and `dominance = FALSE`.
#' @param snps Names or column numbers of SNPs to test against all others, for
#'   example the hits of an [indri_gwas()] scan. The default tests all pairs.
#' @param pairs Matrix or data frame with two columns, the names or column
#'   numbers of the SNPs of each pair. Use it instead of `snps`.
#' @param interactions Interactions to test: any of `"aa"` (additive by
#'   additive), `"ad"` (additive effect of the first SNP by dominance of the
#'   second), `"da"` and `"dd"`.
#' @param dominance Include the dominance effects of both SNPs in the model?
#'   Without them, the dominance of a QTL appears as epistasis between the
#'   linked SNPs around it. Needed for the interactions that involve dominance.
#' @param mode `"multi_trait"` tests each interaction on all traits together;
#'   `"single_trait"` tests each trait on its own.
#' @param p_threshold Pairs are returned when any of their p-values is at or
#'   below this value. The default is `10 / (number of pairs)`, which returns
#'   about ten pairs per test in a scan without epistasis, and 1 (all pairs)
#'   when `pairs` is given.
#' @param min_count Smallest number of individuals in any cell of the two-locus
#'   genotype table that an interaction needs. See Details.
#' @param snp_info Data frame with one row per column of `genotypes`, and
#'   columns `chrom` and, for a finite `min_distance`, `pos`.
#' @param min_distance Pairs of SNPs on the same chromosome closer than this
#'   distance (in the units of `snp_info$pos`) are left out of the scan. The
#'   default, `Inf`, leaves out all pairs on the same chromosome when `snp_info`
#'   is given. Without `snp_info`, and for `pairs` unless you set it, no pair is
#'   left out. See Details.
#' @param method `"exact"` fits every pair. `"screen"` finds candidate pairs
#'   with an approximate test and fits those exactly; it is available for all
#'   pairs of SNPs. `"auto"` screens when there are more than 200,000 pairs.
#' @param chunk_size Number of partner SNPs handled at a time.
#' @param random,random_cov Extra random effects, such as litter or nurse, as in
#'   [indri_gwas()]: a named list of factors, and the trait covariance of each,
#'   by default those of `fit` (from `fit_G(random = )`).
#'
#' @details
#' **Tests.** The joint p-value tests all interactions of the pair (`4 P`
#' degrees of freedom for `P` traits, or 4 in single-trait mode). The p-values
#' `p_aa` to `p_dd` test one interaction given the others. A pair is reported
#' for any of the five, so correct for that as well as for the number of pairs.
#'
#' **Coding.** Within each SNP the additive term is the centred dosage, and the
#' dominance term is the heterozygote indicator after removing its regression on
#' the dosage. Interactions are products of these terms. In linkage equilibrium
#' they are uncorrelated, so that an interaction of one type does not appear as
#' another. The additive coefficients are therefore average effects in the
#' sample, and not half the difference between homozygotes.
#'
#' **Rare genotypes.** An interaction carried by a few individuals has no
#' reliable p-value. `"aa"` needs `min_count` individuals in each cell of the
#' table of carriers by carriers (a carrier has any allele of the rarer
#' homozygote), `"ad"` and `"da"` in the table of carriers by genotypes, and
#' `"dd"` in all nine cells. Interactions that fail are left out of the pair's
#' model, and `n_terms` counts the ones that remain. With rare alleles most
#' pairs are tested for `"aa"` only.
#'
#' **Linked SNPs.** A QTL with dominance makes the SNPs on its two sides look
#' epistatic when it acts alone, because the terms of the two SNPs capture its
#' heterozygotes only in part and the `"aa"` product picks up some of the rest.
#' In simulations on the LG/SM F3, up to 85% of the `"aa"` tests of SNPs around a
#' dominant QTL had p < 0.05, and 5% around an additive one (see
#' `vignette("indri-epistasis")`). In an outbred population additive QTL can do
#' the same (Wood et al. 2014). Give `snp_info` so that pairs on the same
#' chromosome are left out. Where linkage disequilibrium is short, a finite
#' `min_distance` may be enough. The column `r2`, the squared correlation of the
#' dosages, does not tell which pairs are safe.
#'
#' To test linked SNPs, put the dosage and the heterozygote indicator of the
#' known QTL of that chromosome in `X`. This removes the false signal when the
#' QTL itself is genotyped, and most of it with the nearest marker. A SNP that is
#' in `X` cannot be tested itself.
#'
#' @return An object of class `indri_epistasis`, a list with
#'   \describe{
#'     \item{`pairs`}{data frame of the reported pairs, by increasing joint
#'       p-value: `snp1`, `snp2`, `trait` (single-trait mode), `r2`,
#'       `min_cell` (individuals in the smallest of the nine cells),
#'       `n_terms`, `p_joint`, and one p-value per interaction.}
#'     \item{`effects`}{their coefficients in the units of `Y`: an array of
#'       pairs by traits by terms, or a matrix of pairs by terms in
#'       single-trait mode.}
#'     \item{`n_pairs`, `n_untested`}{pairs tested, and pairs where no
#'       interaction could be tested.}
#'     \item{`lambda`}{the genomic inflation factor of each test over all
#'       tested pairs (approximate statistics if screened).}
#'   }
#'   and `delta`, `p_threshold`, `method`, `mode`, `traits` and `call`.
#' @seealso [indri_gwas()], [fit_G()]
#' @references
#' Alvarez-Castro, J. M., and Carlborg, O. (2007). A unified model for
#' functional and statistical epistasis and its application in quantitative
#' trait loci analysis. Genetics 176, 1151-1167.
#' \doi{10.1534/genetics.106.067348}
#'
#' Wood, A. R., et al. (2014). Another explanation for apparent epistasis. Nature
#' 514, E3-E5. \doi{10.1038/nature13691}
#' @examples
#' set.seed(1)
#' N <- 200
#' A <- diag(N)
#' geno <- matrix(rbinom(N * 12, 2, 0.5), N,
#'                dimnames = list(NULL, paste0("snp", 1:12)))
#' Y <- matrix(rnorm(N * 3), N, dimnames = list(NULL, c("t1", "t2", "t3")))
#' Y <- Y + outer((geno[, 2] - 1) * (geno[, 7] - 1), c(1, 0.5, 0))
#' scan <- indri_epistasis(Y, geno, G = diag(0.1, 3), E = diag(3), A = A)
#' scan
#' @export
indri_epistasis <- function(Y, genotypes, fit = NULL, G = NULL, E = NULL, A,
                            X = NULL, snps = NULL, pairs = NULL,
                            interactions = c("aa", "ad", "da", "dd"),
                            dominance = TRUE,
                            mode = c("multi_trait", "single_trait"),
                            delta = NULL, p_threshold = NULL, min_count = 5,
                            snp_info = NULL, min_distance = NULL,
                            method = c("auto", "exact", "screen"),
                            cores = 1L, chunk_size = 1000L,
                            random = NULL, random_cov = NULL) {
  call <- match.call()
  mode <- match.arg(mode)
  method <- match.arg(method)
  asked <- !missing(interactions)
  interactions <- match.arg(interactions, several.ok = TRUE)
  wanted <- .indri_epi_terms %in% interactions
  names(wanted) <- .indri_epi_terms
  if (!is.logical(dominance) || length(dominance) != 1L || is.na(dominance))
    stop("`dominance` must be TRUE or FALSE.", call. = FALSE)
  if (!dominance && any(wanted[-1L])) {
    if (asked)
      stop("The interactions \"ad\", \"da\" and \"dd\" need `dominance = TRUE`: ",
           "without the dominance effects in the model they are not ",
           "interactions.", call. = FALSE)
    wanted[-1L] <- FALSE
  }
  number <- function(x, name, low, high) {
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < low || x > high)
      stop("`", name, "` must be a number between ", low, " and ", high, ".",
           call. = FALSE)
    x
  }
  if (!is.null(p_threshold)) number(p_threshold, "p_threshold", 0, 1)
  number(min_count, "min_count", 1, Inf)
  if (!is.null(min_distance)) number(min_distance, "min_distance", 0, Inf)
  cores <- .indri_count(cores, "cores")
  chunk_size <- .indri_count(chunk_size, "chunk_size")

  # ---- the data, as in indri_gwas()
  if (inherits(fit, "indri_fit_env"))
    stop("indri_epistasis() does not take an environment-specific fit ",
         "(fit_G_env()) yet.", call. = FALSE)
  if (length(fit$random) && is.null(random))
    warning("`fit` has extra random effects (",
            paste(names(fit$random), collapse = ", "), ") that the scan leaves ",
            "out: pass their levels in `random`.", call. = FALSE)
  if (is.null(random_cov)) random_cov <- fit$random
  Y <- .indri_gwas_matrix(Y, "Y")
  if (anyNA(Y))
    stop("`Y` has missing values; indri_epistasis() needs complete phenotypes.",
         call. = FALSE)
  N <- nrow(Y); P <- ncol(Y)
  if (is.null(colnames(Y))) colnames(Y) <- paste0("trait", seq_len(P))
  traits <- colnames(Y)
  genotypes <- .indri_gwas_matrix(genotypes, "genotypes")
  if (is.null(colnames(genotypes)))
    colnames(genotypes) <- paste0("snp", seq_len(ncol(genotypes)))
  if (anyDuplicated(colnames(genotypes)))
    stop("The SNP names (column names of `genotypes`) must be unique.",
         call. = FALSE)
  genotypes <- .indri_gwas_rows(genotypes, rownames(Y), N, "genotypes")
  M <- ncol(genotypes)
  if (is.null(X)) {
    X <- matrix(1, N, 1L, dimnames = list(rownames(Y), "(Intercept)"))
  } else {
    X <- .indri_gwas_rows(.indri_gwas_matrix(X, "X"), rownames(Y), N, "X")
  }
  .indri_check_design(X)
  if (max(abs(stats::lm.fit(X, rep(1, N))$residuals)) > 1e-8)
    stop("`X` needs an intercept (or columns that add up to one): the coding of ",
         "the genotypes depends on it.", call. = FALSE)
  A <- .indri_gwas_matrix(A, "A")
  if (is.null(rownames(A)) && !is.null(colnames(A))) rownames(A) <- colnames(A)
  if (is.null(colnames(A))) colnames(A) <- rownames(A)
  A <- .indri_gwas_rows(A, rownames(Y), N, "A")
  A <- t(.indri_gwas_rows(t(A), rownames(Y), N, "A"))
  if (!is.null(fit)) {
    if (!is.null(G) || !is.null(E))
      stop("Pass either `fit` or `G` and `E`, not both.", call. = FALSE)
    G <- fit$G; E <- fit$E
  }
  if (mode == "multi_trait" || !is.null(random)) {
    if (is.null(G) || is.null(E))
      stop(if (is.null(random)) "The multi-trait test" else
             "A scan with extra random effects", " needs `G` and `E` (or an indri `fit`).",
           call. = FALSE)
    G <- .indri_gwas_trait_matrix(G, traits, "G")
    E <- .indri_gwas_trait_matrix(E, traits, "E")
  }
  if (!is.null(delta)) delta <- .indri_gwas_delta(delta, mode, traits)

  seen <- genotypes[!is.na(genotypes)]
  hard <- !any(abs(seen - round(seen)) > 1e-8 | seen < 0 | seen > 2)
  if (!hard && dominance)
    stop("Dominance needs genotypes coded 0, 1 and 2 (the heterozygote is ",
         "genotype 1). For other dosages use `dominance = FALSE`, which tests ",
         "additive by additive interactions.", call. = FALSE)

  # ---- the pairs
  chosen <- .indri_epi_pairs(snps, pairs, colnames(genotypes))
  if (method == "screen" && (!is.null(chosen) || !hard))
    stop("`method = \"screen\"` works on all pairs of SNPs with genotypes 0, 1 ",
         "and 2.", call. = FALSE)
  if (is.null(chosen) && M < 2L) stop("A pair needs two SNPs.", call. = FALSE)
  place <- .indri_epi_place(snp_info, min_distance, M, is.null(pairs))
  if (!is.null(chosen)) chosen$partners <- Map(function(i, js)
    js[!.indri_epi_close(place, i, js)], chosen$first, chosen$partners)
  n_all <- if (is.null(chosen))
    sum(vapply(seq_len(M - 1L), function(i)
      sum(!.indri_epi_close(place, i, (i + 1L):M)), 0)) else
    sum(lengths(chosen$partners))
  if (!n_all)
    stop("No pairs are left to test: all are closer than `min_distance` on the ",
         "same chromosome.", call. = FALSE)
  if (method == "auto")
    method <- if (is.null(chosen) && hard && n_all > 2e5)
      "screen" else "exact"
  if (is.null(p_threshold))
    p_threshold <- if (is.null(pairs)) min(1, 10 / n_all) else 1

  coded <- .indri_epi_code(genotypes, dominance, hard)
  terms <- if (!is.null(random))
    .indri_gwas_random_terms(random, random_cov, traits, N)
  back <- if (is.null(random)) {
    .indri_epi_background(Y, X, G, E, A, mode, delta, cores)
  } else .indri_epi_background_random(Y, X, G, E, A, terms, mode, delta, cores)
  rule <- list(wanted = wanted, min_count = min_count, place = place,
               threshold = p_threshold)

  if (method == "screen") {
    screen <- .indri_epi_screen(back, coded, rule, cores)
    refit <- if (length(screen$i)) {
      # in single-trait mode the exact fit gives every trait of a pair; only
      # those that pass are kept
      keep <- !duplicated(cbind(screen$i, screen$j))
      .indri_epi_exact(back, coded, .indri_epi_group(screen$i[keep], screen$j[keep]),
                       rule, cores, chunk_size)
    }
    found <- refit$found
    tested <- screen[c("tested", "untested", "lambda")]
  } else {
    if (is.null(chosen))
      chosen <- list(first = seq_len(M - 1L),
                     partners = lapply(seq_len(M - 1L), function(i) {
                       js <- (i + 1L):M
                       js[!.indri_epi_close(place, i, js)]
                     }))
    tested <- .indri_epi_exact(back, coded, chosen, rule, cores, chunk_size)
    found <- tested$found
  }

  out <- .indri_epi_report(found, back, coded, wanted, cores, chunk_size)
  structure(c(out, list(
    n_pairs = tested$tested, n_untested = tested$untested,
    lambda = tested$lambda[c("joint", names(wanted)[wanted])],
    delta = back$delta, p_threshold = p_threshold, method = method,
    interactions = names(wanted)[wanted], dominance = dominance, mode = mode,
    min_count = min_count, min_distance = place$min_distance, n_individuals = N, n_snps = M,
    random_terms = names(random), traits = traits, call = call)),
    class = "indri_epistasis")
}

# ---------------------------------------------------------------------------
# The pairs, as the partners of each first SNP. NULL means all pairs.

.indri_epi_index <- function(x, names, what) {
  if (is.factor(x)) x <- as.character(x)
  at <- if (is.character(x)) match(x, names) else {
    if (!is.numeric(x) || any(is.na(x) | x != round(x)))
      stop("`", what, "` must hold SNP names or column numbers.", call. = FALSE)
    ifelse(x >= 1 & x <= length(names), x, NA)
  }
  if (anyNA(at))
    stop("`", what, "` has SNPs that `genotypes` does not: ",
         paste(utils::head(unique(x[is.na(at)]), 5L), collapse = ", "), ".",
         call. = FALSE)
  as.integer(at)
}

.indri_epi_pairs <- function(snps, pairs, names) {
  if (!is.null(snps) && !is.null(pairs))
    stop("Pass `snps` or `pairs`, not both.", call. = FALSE)
  if (!is.null(pairs)) {
    if (length(dim(pairs)) != 2L || ncol(pairs) != 2L || !nrow(pairs))
      stop("`pairs` must have two columns, the SNPs of each pair.",
           call. = FALSE)
    i <- .indri_epi_index(pairs[, 1L, drop = TRUE], names, "pairs")
    j <- .indri_epi_index(pairs[, 2L, drop = TRUE], names, "pairs")
    if (any(i == j))
      stop("`pairs` pairs a SNP with itself: ",
           paste(utils::head(names[i[i == j]], 5L), collapse = ", "), ".",
           call. = FALSE)
    twice <- duplicated(cbind(pmin(i, j), pmax(i, j)))
    if (any(twice))
      stop("`pairs` has ", sum(twice), " repeated pair(s).", call. = FALSE)
    return(.indri_epi_group(i, j))
  }
  if (is.null(snps)) return(NULL)
  first <- unique(.indri_epi_index(snps, names, "snps"))
  if (!length(first)) stop("`snps` is empty.", call. = FALSE)
  # a pair of two chosen SNPs is tested once
  partners <- lapply(seq_along(first), function(k)
    setdiff(seq_along(names), first[seq_len(k)]))
  list(first = first, partners = partners)
}

# The positions behind `min_distance`. Without them, every SNP has a chromosome
# of its own and no pair is left out.
.indri_epi_place <- function(snp_info, min_distance, M, scan) {
  if (is.null(snp_info)) {
    if (!is.null(min_distance) && min_distance > 0)
      stop("`min_distance` needs `snp_info` with the positions of the SNPs.",
           call. = FALSE)
    return(list(chrom = seq_len(M), pos = numeric(M), min_distance = 0))
  }
  snp_info <- as.data.frame(snp_info)
  if (nrow(snp_info) != M)
    stop("`snp_info` must have one row per column of `genotypes` (", M,
         "), not ", nrow(snp_info), ".", call. = FALSE)
  if (is.null(min_distance)) min_distance <- if (scan) Inf else 0
  if (is.null(snp_info$chrom) || anyNA(snp_info$chrom))
    stop("`snp_info` needs a column `chrom` without missing values.",
         call. = FALSE)
  pos <- numeric(M)
  if (is.finite(min_distance) && min_distance > 0) {
    if (!is.numeric(snp_info$pos) || anyNA(snp_info$pos))
      stop("A finite `min_distance` needs a numeric column `pos` in `snp_info`, ",
           "without missing values.", call. = FALSE)
    pos <- as.double(snp_info$pos)
  }
  list(chrom = as.integer(factor(snp_info$chrom)), pos = pos,
       min_distance = as.double(min_distance))
}

.indri_epi_close <- function(place, i, js) {
  place$chrom[js] == place$chrom[i] &
    abs(place$pos[js] - place$pos[i]) < place$min_distance
}

.indri_epi_group <- function(i, j) {
  first <- unique(i)
  list(first = first, partners = unname(split(j, factor(i, levels = first))))
}

# ---------------------------------------------------------------------------
# The coded SNPs. `a` and `d` are zero where the genotype is missing. `value`
# has the codes of genotypes 0, 1, 2 (additive, then dominance), `major` the
# commoner homozygote, `has_d` whether all three genotypes occur.

.indri_epi_code <- function(genotypes, dominance, hard) {
  M <- ncol(genotypes)
  gone <- is.na(genotypes)
  center <- colMeans(genotypes, na.rm = TRUE)
  center[!is.finite(center)] <- 0
  a <- sweep(genotypes, 2L, center)
  a[gone] <- 0
  varies <- apply(a, 2L, function(x) max(x) - min(x)) > 1e-12
  out <- list(a = a, snps = colnames(genotypes), varies = varies)
  # the classes behind the counts; other dosages are rounded for them only
  codes <- genotypes
  if (!hard) codes <- pmin(pmax(round(codes), 0), 2)
  storage.mode(codes) <- "integer"
  n <- vapply(0:2, function(g) colSums(codes == g, na.rm = TRUE), numeric(M))
  n <- matrix(n, M, 3L)
  out$codes <- codes
  out$major <- ifelse(n[, 1L] >= n[, 3L], 0L, 2L)
  out$has_d <- dominance & rowSums(n > 0) == 3L
  value <- matrix(0, 6L, M)
  for (g in 0:2) value[g + 1L, ] <- g - center
  if (dominance) {
    total <- pmax(rowSums(n), 1)
    het <- n[, 2L] / total
    # slope of the heterozygote indicator on the dosage
    v <- colSums(t(n) * value[1:3, , drop = FALSE]^2) / total
    slope <- ifelse(v > 0, het * value[2L, ] / v, 0)
    for (g in 0:2)
      value[g + 4L, ] <- (g == 1) - het - slope * value[g + 1L, ]
    value[4:6, !out$has_d] <- 0
    d <- matrix(value[cbind(c(codes) + 4L, rep(seq_len(M), each = nrow(codes)))],
                nrow(codes), M)
    d[gone] <- 0
    out$d <- d
  }
  out$value <- value
  out
}

# The null model of the scan, whitened and rotated as in indri_gwas().
.indri_epi_background <- function(Y, X, G, E, A, mode, delta, threads) {
  N <- nrow(Y); P <- ncol(Y)
  rot <- .indri_gwas_rotation(A)
  Xs <- .indri_gwas_rotate(rot$Q, X)
  if (mode == "multi_trait") {
    L <- .indri_gwas_chol(E, "E")
    Gw <- backsolve(L, t(backsolve(L, G, upper.tri = FALSE)), upper.tri = FALSE)
    eg <- eigen((Gw + t(Gw)) / 2, symmetric = TRUE)
    d <- pmax(eg$values, 0)
    Tm <- backsolve(t(L), eg$vectors)
    Ys <- .indri_gwas_rotate(rot$Q, Y %*% Tm, threads)
    if (is.null(delta))
      delta <- .indri_gwas_reml_delta(Ys, Xs, rot$lambda, d, threads = threads)
    V <- outer(rot$lambda, d) + c(delta)
    delta <- unname(c(delta))
    Ti <- solve(Tm)
  } else {
    Ys <- .indri_gwas_rotate(rot$Q, Y, threads)
    if (is.null(delta))
      delta <- .indri_gwas_reml_delta(Ys, Xs, rot$lambda, rep(1, P), each = TRUE,
                                      threads = threads)
    V <- outer(rot$lambda, rep(1, P)) + matrix(delta, N, P, byrow = TRUE)
    delta <- stats::setNames(c(delta), colnames(Y))
    Ti <- NULL
  }
  list(Q = rot$Q, Xs = Xs, Ys = Ys, V = V, null = .indri_gwas_null(Ys, Xs, V),
       delta = delta, Ti = Ti, multi = mode == "multi_trait", N = N, P = P,
       traits = colnames(Y))
}

# The same with extra random effects: one null model for all traits, or one per
# trait in single-trait mode, held in C++.
.indri_epi_background_random <- function(Y, X, G, E, A, terms, mode, delta,
                                         threads) {
  P <- ncol(Y)
  multi <- mode == "multi_trait"
  rot <- .indri_gwas_rotation(A)
  Xs <- .indri_gwas_rotate(rot$Q, X)
  Zt <- lapply(terms, function(tm) .indri_gwas_rotate(rot$Q, tm$Z, threads))
  problems <- lapply(if (multi) list(seq_len(P)) else seq_len(P), function(k) {
    if (!multi && G[k, k] <= 0)
      stop("Extra random effects in a single-trait scan need a positive genetic ",
           "variance for every trait (`", colnames(Y)[k], "`).", call. = FALSE)
    .indri_random_problem(Y[, k, drop = FALSE], Xs, G[k, k, drop = FALSE],
                          E[k, k, drop = FALSE],
                          lapply(terms, function(tm) list(C = tm$C[k, k, drop = FALSE])),
                          rot, Zt, threads)
  })
  if (is.null(delta))
    delta <- vapply(problems, .indri_random_delta, 0, threads = threads)
  list(Q = rot$Q, Xs = Xs, Ti = lapply(problems, `[[`, "Ti"),
       random = Map(.indri_random_background, problems, delta, threads),
       delta = if (multi) unname(c(delta)) else
         stats::setNames(c(delta), colnames(Y)),
       multi = multi, N = nrow(Y), P = P, traits = colnames(Y))
}

# Cells of the two-locus table of SNP i and each SNP of `js` (9 x length(js),
# the genotype of SNP i fastest).
.indri_epi_cells <- function(coded, i, js) {
  x <- coded$codes[, i]
  y <- coded$codes[, js, drop = FALSE]
  n <- matrix(0, 9L, length(js))
  for (h in 0:2) {
    at <- y == h
    at[is.na(at)] <- FALSE
    for (g in 0:2)
      n[3L * h + g + 1L, ] <- colSums(at[which(x == g), , drop = FALSE])
  }
  n
}

# Which interactions each pair can be tested for: the smallest cell of the table
# of each interaction must hold `min_count` individuals (see ?indri_epistasis;
# usable() in src/scan_pairs.cpp has the same rule).
.indri_epi_usable <- function(cells, major_i, major_js, wanted, min_count) {
  m <- ncol(cells)
  g <- rep(0:2, 3L); h <- rep(0:2, each = 3L)
  low <- function(full1, full2) {
    # rows of the table: genotypes, or carriers and non-carriers
    c1 <- if (full1) matrix(g, 9L, m) else matrix(g == major_i, 9L, m) + 0
    c2 <- if (full2) matrix(h, 9L, m) else outer(h, major_js, `==`) + 0
    least <- rep(Inf, m)
    for (u in seq_len(if (full1) 3L else 2L) - 1L)
      for (v in seq_len(if (full2) 3L else 2L) - 1L)
        least <- pmin(least, colSums(cells * (c1 == u & c2 == v)))
    least
  }
  cbind(aa = wanted[["aa"]] & low(FALSE, FALSE) >= min_count,
        ad = wanted[["ad"]] & low(FALSE, TRUE) >= min_count,
        da = wanted[["da"]] & low(TRUE, FALSE) >= min_count,
        dd = wanted[["dd"]] & low(TRUE, TRUE) >= min_count)
}

# The unrotated product terms of SNP i with SNPs js.
.indri_epi_products <- function(coded, i, js, which) {
  lapply(stats::setNames(which, which), function(term) {
    x <- if (term %in% c("aa", "ad")) coded$a[, i] else coded$d[, i]
    y <- if (term %in% c("aa", "da")) coded$a else coded$d
    x * y[, js, drop = FALSE]
  })
}

# Bins for the genomic inflation factors: p-values in steps of 1/500.
.indri_epi_bins <- 500L
.indri_epi_breaks <- function(df) {
  p <- rev(seq_len(.indri_epi_bins - 1L)) / .indri_epi_bins
  vapply(1:4, function(k) stats::qchisq(p, df * k, lower.tail = FALSE),
         numeric(length(p)))
}
.indri_epi_lambda <- function(counts, df) {
  # counts: bins (by increasing statistic, so decreasing p) x tests
  out <- apply(counts, 2L, function(n) {
    if (!sum(n)) return(NA_real_)
    below <- cumsum(n) / sum(n)
    k <- which(below >= 0.5)[1L]
    before <- if (k > 1L) below[k - 1L] else 0
    p <- 1 - (k - 1 + (0.5 - before) / (below[k] - before)) / nrow(counts)
    stats::qchisq(p, df, lower.tail = FALSE) / stats::qchisq(0.5, df)
  })
  stats::setNames(out, c("joint", .indri_epi_terms))
}

# ---------------------------------------------------------------------------
# Exact tests. `chosen` lists the partners of each first SNP. Returns the pairs
# (and traits) with a p-value at or below the threshold.

.indri_epi_exact <- function(back, coded, chosen, rule, threads, chunk_size) {
  N <- back$N; P <- back$P
  df <- if (back$multi) P else 1L
  M <- length(coded$snps)
  used <- sort(unique(unlist(chosen$partners)))
  tests <- c("joint", .indri_epi_terms)
  counts <- matrix(0, .indri_epi_bins, 5L)
  tested <- untested <- 0
  found <- list()
  # The null model of each first SNP is kept between chunks if they fit in
  # about a gigabyte.
  chunks <- split(used, ceiling(seq_along(used) / chunk_size))
  keep_null <- length(chunks) > 1L &&
    8 * N * P * length(chosen$first) < 1e9 && is.null(back$random)
  nulls <- if (keep_null) vector("list", length(chosen$first))
  for (chunk in chunks) {
    a2 <- .indri_gwas_rotate(back$Q, coded$a[, chunk, drop = FALSE], threads)
    d2 <- if (!is.null(coded$d))
      .indri_gwas_rotate(back$Q, coded$d[, chunk, drop = FALSE], threads)
    for (s in seq_along(chosen$first)) {
      i <- chosen$first[s]
      js <- intersect(chosen$partners[[s]], chunk)
      if (!length(js)) next
      cells <- .indri_epi_cells(coded, i, js)
      on <- .indri_epi_usable(cells, coded$major[i], coded$major[js],
                              rule$wanted, rule$min_count)
      r2 <- .indri_epi_r2(coded, i, js)
      ok <- rowSums(on) > 0 & coded$varies[i] & coded$varies[js]
      untested <- untested + sum(!ok)
      if (!any(ok)) next
      one <- if (keep_null) nulls[[s]]
      if (!is.null(back$random)) {
        one <- list(main = list(
          a1 = .indri_gwas_rotate(back$Q, coded$a[, i, drop = FALSE]),
          d1 = if (coded$has_d[i])
            .indri_gwas_rotate(back$Q, coded$d[, i, drop = FALSE])))
      } else if (is.null(one)) {
        one <- .indri_epi_null(back, coded, i, threads)
        if (keep_null) nulls[[s]] <- one
      }
      p <- matrix(NA_real_, 0L, 5L)
      # pairs with the same terms are fitted together
      pattern <- as.vector(cbind(on, coded$has_d[js]) %*% 2^(0:4))
      for (group in split(which(ok), pattern[ok])) {
        j <- js[group]
        at <- match(j, chunk)
        inter <- .indri_epi_terms[on[group[1L], ]]
        main <- c(list(a2 = a2[, at, drop = FALSE]),
                  if (coded$has_d[j[1L]]) list(d2 = d2[, at, drop = FALSE]))
        products <- .indri_epi_products(coded, i, j, inter)
        terms <- c(main, lapply(products, function(z)
          .indri_gwas_rotate(back$Q, z, threads)))
        stat <- if (is.null(back$random))
          .indri_epi_stats(back, one, terms, inter, threads)
        else .indri_epi_stats_random(back, one$main, terms, inter, threads)
        n_traits <- nrow(stat$joint)
        p <- matrix(NA_real_, length(stat$joint), 5L, dimnames = list(NULL, tests))
        p[, "joint"] <- stats::pchisq(stat$joint, df * length(inter),
                                      lower.tail = FALSE)
        for (t in inter)
          p[, t] <- stats::pchisq(stat[[t]], df, lower.tail = FALSE)
        good <- !is.na(p[, "joint"])
        done <- sum(good) / n_traits
        tested <- tested + done
        untested <- untested + length(j) - done
        for (t in seq_len(5L)) {
          v <- p[good, t]
          v <- v[!is.na(v)]
          bin <- pmin(floor((1 - v) * .indri_epi_bins) + 1L, .indri_epi_bins)
          counts[, t] <- counts[, t] + tabulate(bin, .indri_epi_bins)
        }
        best <- do.call(pmin, c(lapply(seq_len(5L), function(t) p[, t]),
                                na.rm = TRUE))
        hit <- which(good & best <= rule$threshold)
        if (length(hit)) {
          pair <- (hit - 1L) %/% n_traits + 1L
          found[[length(found) + 1L]] <- data.frame(
            i = i, j = j[pair], trait = (hit - 1L) %% n_traits + 1L,
            r2 = r2[group[pair]],
            min_cell = apply(cells[, group[pair], drop = FALSE], 2L, min),
            n_terms = length(inter), p[hit, , drop = FALSE])
        }
      }
    }
  }
  list(found = if (length(found)) do.call(rbind, found), tested = tested,
       untested = untested, lambda = .indri_epi_lambda(counts, df))
}

# Likelihood-ratio statistics of the interactions, all together (`joint`) and
# each given the others: matrices with a row for all traits together, or one per
# trait, and a column per pair. `terms` holds the rotated main effects of SNP 2
# and then the products `inter`.
.indri_epi_stats <- function(back, one, terms, inter, threads) {
  K <- length(terms); k <- K - length(inter)
  subsets <- list(main = seq_len(k), full = seq_len(K))
  if (length(inter) > 1L)
    for (t in seq_along(inter))
      subsets[[inter[t]]] <- setdiff(seq_len(K), k + t)
  fits <- .indri_gwas_nested(one$null, one$Xs, unname(terms), subsets, threads)
  q <- function(name) {
    v <- fits[[name]]$q
    if (back$multi) matrix(colSums(v), 1L) else v
  }
  scale <- if (back$multi) back$N * back$P else back$N
  full <- q("full")
  out <- list(joint = scale * log(q("main") / full))
  for (t in inter)
    out[[t]] <- if (length(inter) == 1L) out$joint else scale * log(q(t) / full)
  out
}

.indri_epi_stats_random <- function(back, main, terms, inter, threads) {
  m <- ncol(terms[[1L]])
  main <- lapply(main[!vapply(main, is.null, NA)], function(x)
    matrix(x, nrow(x), m))
  terms <- unname(c(main, terms))
  K <- length(terms); at <- K - length(inter) + seq_along(inter)
  without <- c(list(at), if (length(inter) > 1L) as.list(at))
  fits <- lapply(back$random, function(b)
    .Call(C_indri_random_scan, b, terms, logical(m), without, threads))
  # rounding can leave a difference just below zero
  gain <- function(s) do.call(rbind, lapply(fits, function(f)
    pmax(f$stat - f$reduced[, s], 0)))
  out <- list(joint = gain(1L))
  for (t in seq_along(inter))
    out[[inter[t]]] <- if (length(inter) == 1L) out$joint else gain(t + 1L)
  out
}

.indri_epi_r2 <- function(coded, i, js) {
  x <- coded$a[, i]
  y <- coded$a[, js, drop = FALSE]
  r2 <- as.vector(crossprod(y, x))^2 / (sum(x^2) * colSums(y^2))
  r2[!is.finite(r2)] <- 0
  pmin(r2, 1)
}

# The null model with the main effects of SNP i among the fixed effects.
.indri_epi_null <- function(back, coded, i, threads = 1L) {
  x <- cbind(coded$a[, i], if (coded$has_d[i]) coded$d[, i])
  Xs <- cbind(back$Xs, .indri_gwas_rotate(back$Q, x, threads))
  # a SNP that is a combination of the covariates leaves nothing to test
  if (qr(Xs)$rank < ncol(Xs)) {
    Xs <- back$Xs
    null <- back$null
    null$q0[] <- NA_real_
  } else {
    null <- .indri_gwas_null(back$Ys, Xs, back$V)
    null$W <- back$null$W            # one copy for all the SNPs
  }
  list(null = null, Xs = Xs)
}

# ---------------------------------------------------------------------------
# The screen of all pairs (src/scan_pairs.cpp).

.indri_epi_screen <- function(back, coded, rule, threads, margin = 10,
                              n_sample = 300L) {
  df <- if (back$multi) back$P else 1L
  gamma <- .indri_epi_gamma(back, coded, rule, n_sample, threads)
  if (is.null(back$random)) {
    R <- back$null$W * back$null$r0
    q0 <- back$null$q0
  } else {
    null <- lapply(back$random, function(b) .Call(C_indri_random_residuals, b))
    R <- do.call(cbind, lapply(null, `[[`, "R")) %*% gamma$turn
    q0 <- vapply(null, `[[`, 0, "q0")
    if (back$multi) q0 <- rep(q0 / back$P, back$P)     # only the sum is used
  }
  R <- .indri_gwas_rotate(t(back$Q), R, threads)       # individuals' own order
  # SNPs without variation never reach min_count, so they need no flag here
  p <- min(1, margin * rule$threshold)
  limits <- rbind(stats::qchisq(p, df * 1:4, lower.tail = FALSE),
                  stats::qchisq(p, df, lower.tail = FALSE))
  out <- .Call(C_indri_pairs_screen, coded$codes, coded$value, coded$major,
               coded$has_d, R, q0, gamma$main, gamma$int,
               unname(rule$wanted), as.double(rule$min_count),
               rule$place$chrom, rule$place$pos,
               rule$place$min_distance, limits,
               .indri_epi_breaks(df), back$multi, threads)
  out$lambda <- .indri_epi_lambda(out$counts, df)
  out
}

# gamma_c, the mean of z'V_c^-1 z / z'z over a sample of terms z: the main
# effects, and the products left after the main effects. The sample is evenly
# spaced, so a scan gives the same result every time. With extra random effects
# the traits are correlated and the mean is a matrix over traits, Gamma = L L':
# `turn` is L^-T, which makes it the identity for the products.
.indri_epi_gamma <- function(back, coded, rule, n, threads) {
  # the mean ratio per trait, or for all pairs of traits with `random`
  ratio <- function(z) {
    z <- z[, colSums(z^2) > 1e-8, drop = FALSE]
    z <- sweep(z, 2L, sqrt(colSums(z^2)), `/`)
    zr <- .indri_gwas_rotate(back$Q, z, threads)
    if (!is.null(back$random)) {
      g <- lapply(back$random, function(b) .Call(C_indri_random_gram, b, zr, threads))
      return(if (back$multi) g[[1L]] else diag(unlist(g), length(g)))
    }
    # the part of the fixed effects taken off, in the metric of each trait
    H <- crossprod(back$null$W, zr^2)
    for (c in seq_len(back$P)) {
      XWz <- crossprod(back$Xs * back$null$W[, c], zr)
      H[c, ] <- H[c, ] - colSums(XWz * (back$null$XtWX_inv[[c]] %*% XWz))
    }
    rowMeans(H)
  }
  snps <- which(coded$varies)
  M <- length(snps)
  if (M < 2L) return(list(main = rep(1, back$P), int = rep(1, back$P),
                          turn = diag(back$P)))
  s <- snps[unique(round(seq(1, M, length.out = min(n, M))))]
  main <- ratio(cbind(coded$a[, s, drop = FALSE],
                      if (!is.null(coded$d)) coded$d[, s, drop = FALSE]))
  # partners half the genome away, so that few sampled pairs are linked
  i <- snps[unique(round(seq(1, M, length.out = min(n, M))))]
  j <- snps[(match(i, snps) - 1L + M %/% 2L) %% M + 1L]
  z <- lapply(seq_along(i), function(k) {
    if (i[k] == j[k]) return(NULL)
    on <- .indri_epi_usable(.indri_epi_cells(coded, i[k], j[k]),
                            coded$major[i[k]], coded$major[j[k]], rule$wanted,
                            rule$min_count)
    if (!any(on)) return(NULL)
    z <- do.call(cbind, .indri_epi_products(coded, i[k], j[k],
                                            .indri_epi_terms[on]))
    B <- cbind(1, coded$a[, i[k]], coded$a[, j[k]],
               if (coded$has_d[i[k]]) coded$d[, i[k]],
               if (coded$has_d[j[k]]) coded$d[, j[k]])
    qr.resid(qr(B), z)
  })
  z <- do.call(cbind, z)
  int <- if (is.null(z)) main else ratio(z)
  if (is.null(back$random)) return(list(main = main, int = int))
  turn <- t(solve(t(chol(int))))
  list(main = diag(t(turn) %*% main %*% turn), int = rep(1, back$P), turn = turn)
}

# ---------------------------------------------------------------------------
# The reported pairs and their effects, from one fit of all eight terms.

.indri_epi_report <- function(found, back, coded, wanted, threads, chunk_size) {
  labels <- c("a1", "d1", "a2", "d2", .indri_epi_terms)
  labels <- labels[c(TRUE, !is.null(coded$d), TRUE, !is.null(coded$d), wanted)]
  tests <- .indri_epi_terms[wanted]
  P <- back$P
  if (is.null(found)) found <- data.frame(
    i = integer(), j = integer(), trait = integer(), r2 = numeric(),
    min_cell = numeric(), n_terms = integer(), joint = numeric(),
    aa = numeric(), ad = numeric(), da = numeric(), dd = numeric())
  found <- found[order(found$joint, found$i, found$j, found$trait), ,
                 drop = FALSE]
  n <- nrow(found)
  id <- paste(coded$snps[found$i], coded$snps[found$j], sep = ":")
  effects <- if (back$multi) {
    array(NA_real_, c(n, P, length(labels)),
          dimnames = list(id, back$traits, labels))
  } else matrix(NA_real_, n, length(labels), dimnames = list(NULL, labels))
  # which terms each pair was fitted with
  has <- cbind(a1 = rep(TRUE, n), d1 = coded$has_d[found$i], a2 = rep(TRUE, n),
               d2 = coded$has_d[found$j],
               !is.na(as.matrix(found[, .indri_epi_terms, drop = FALSE])))
  if (n) {
    pattern <- as.vector(has %*% 2^(0:7))
    for (rows in split(seq_len(n), pattern)) {
      use <- colnames(has)[has[rows[1L], ]]
      for (r in split(rows, ceiling(seq_along(rows) / chunk_size))) {
        i <- found$i[r]; j <- found$j[r]
        # each SNP is rotated once, however many of the pairs it is in
        snps <- unique(c(i, j))
        main <- function(x, at)
          .indri_gwas_rotate(back$Q, x[, snps, drop = FALSE], threads)[
            , match(at, snps), drop = FALSE]
        terms <- lapply(stats::setNames(use, use), function(t) {
          x <- if (t %in% c("a1", "a2", "aa", "ad")) coded$a else coded$d
          y <- if (t %in% c("aa", "da")) coded$a else coded$d
          switch(t, a1 = , d1 = main(x, i), a2 = , d2 = main(x, j),
                 .indri_gwas_rotate(back$Q, x[, i, drop = FALSE] *
                                      y[, j, drop = FALSE], threads))
        })
        if (!is.null(back$random)) {
          K <- length(use)
          for (b in seq_along(back$random)) {
            mine <- if (back$multi) seq_along(r) else which(found$trait[r] == b)
            if (!length(mine)) next
            fitted <- .Call(C_indri_random_scan, back$random[[b]],
                            lapply(unname(terms), function(z) z[, mine, drop = FALSE]),
                            logical(length(mine)), list(), threads)$beta
            traits <- nrow(fitted) / K
            for (t in seq_len(K)) {
              v <- t(fitted[t + K * (seq_len(traits) - 1L), , drop = FALSE]) %*%
                back$Ti[[b]]
              if (back$multi) effects[r, , use[t]] <- v
              else effects[r[mine], use[t]] <- v
            }
          }
          next
        }
        beta <- .indri_gwas_nested(back$null, back$Xs, unname(terms),
                                   list(full = seq_along(use)), threads)$full$beta
        for (t in seq_along(use)) {
          b <- .indri_gwas_layer(beta, t)
          if (back$multi) effects[r, , use[t]] <- t(b) %*% back$Ti
          else effects[r, use[t]] <- b[cbind(found$trait[r], seq_along(r))]
        }
      }
    }
  }
  table <- data.frame(snp1 = coded$snps[found$i], snp2 = coded$snps[found$j],
                      stringsAsFactors = FALSE)
  if (!back$multi) table$trait <- back$traits[found$trait]
  table <- cbind(table, found[c("r2", "min_cell", "n_terms")],
                 p_joint = found$joint)
  for (t in tests) table[[paste0("p_", t)]] <- found[[t]]
  rownames(table) <- NULL
  list(pairs = table, effects = effects)
}

# ---------------------------------------------------------------------------
# Methods.

#' @export
print.indri_epistasis <- function(x, n = 10L, ...) {
  count <- function(v) format(v, big.mark = ",", scientific = FALSE)
  cat("indri scan for epistasis:",
      if (x$mode == "multi_trait") "multi-trait" else "single-trait",
      if (x$method == "screen") "(screened, then exact)" else "(exact)", "\n")
  cat(sprintf("  %s pairs tested, %d traits, %d individuals\n",
              count(x$n_pairs), length(x$traits), x$n_individuals))
  if (length(x$random_terms))
    cat("  extra random effects:", paste(x$random_terms, collapse = ", "), "\n")
  if (x$min_distance == 0) {
    cat("  linked SNPs are included: a QTL between them can look epistatic\n")
  } else {
    cat("  left out: pairs on the same chromosome",
        if (is.finite(x$min_distance)) paste("closer than", x$min_distance), "\n")
  }
  if (x$n_untested > 0)
    cat(sprintf("  %s pairs not tested (rare genotypes or collinear)\n",
                count(x$n_untested)))
  if (x$n_pairs > 0)
    cat("  genomic inflation:",
        paste(names(x$lambda), sprintf("%.3f", x$lambda), collapse = ", "), "\n")
  tests <- x$n_pairs * if (x$mode == "multi_trait") 1 else length(x$traits)
  cat(sprintf("  %s with a p-value <= %.3g; Bonferroni for one test: %.3g\n",
              count(nrow(x$pairs)), x$p_threshold, 0.05 / max(tests, 1)))
  if (nrow(x$pairs)) {
    cat("\n")
    print(utils::head(x$pairs, n), row.names = FALSE, digits = 3)
    if (nrow(x$pairs) > n) cat("  ...", count(nrow(x$pairs) - n), "more\n")
  }
  invisible(x)
}

#' @export
as.data.frame.indri_epistasis <- function(x, row.names = NULL, optional = FALSE,
                                          ...) {
  out <- x$pairs
  terms <- dimnames(x$effects)[[length(dim(x$effects))]]
  for (t in terms) {
    if (x$mode == "multi_trait") {
      for (k in x$traits) out[[paste(t, k, sep = "_")]] <- unname(x$effects[, k, t])
    } else out[[t]] <- unname(x$effects[, t])
  }
  rownames(out) <- row.names
  out
}
