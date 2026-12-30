#' Association scan with founder haplotypes
#'
#' Tests each genomic position for association between the traits in `Y` and
#' founder haplotype dosages in multi-parent crosses (such as advanced
#' intercrosses, Diversity Outbred, MAGIC, or heterogeneous stocks) using the
#' same linear mixed models as [indri_gwas()]. At each position, all founder
#' dosages (expected copies of each founder's haplotype, such as
#' `2 * qtl2::genoprob_to_alleleprob()`) enter jointly, giving `F - 1` degrees
#' of freedom per trait for `F` founders.
#'
#' @param Y Numeric matrix with individuals in rows and traits in columns,
#'   containing no missing values.
#' @param haplotypes Numeric array of founder dosages with dimensions
#'   individuals by founders by positions (dosages per individual sum to 2 at
#'   each position). Founder and position names are carried into the output.
#' @param fit,G,E,A,X,mode,model,single_trait_variance,delta,random,random_cov
#'   As for [indri_gwas()]. When using `random`, see the Extra random effects
#'   section of [indri_gwas()].
#' @param snp_info Optional data frame with one row per position (for example
#'   `snp`, `chrom`, `pos`), carried into the output object.
#' @param baseline Founder whose dosage is omitted from the design matrix
#'   because dosages sum to 2 and are therefore collinear with the intercept;
#'   defaults to the founder with the highest mean dosage. Returned effects are
#'   centred on the unweighted founder mean and are therefore invariant to this
#'   choice.
#' @param chunk_size Number of positions rotated per batch.
#' @param cores Number of threads. Results are independent of `cores`.
#'
#' @return An object of class `indri_gwas` compatible with `plot()`,
#'   `summary()`, and `as.data.frame()`, containing `pvalues` (vector over
#'   positions, or matrix of positions by traits), `effects` (positions by
#'   founders by traits, in the units of `Y` per copy of each founder's
#'   haplotype, centred on the founder mean), `a` (positions by traits, giving
#'   the range of founder effects), `df` (degrees of freedom per test),
#'   `delta`, `snp_info`, `mode`, `model`, `founders`, `baseline`, `traits`,
#'   `n_individuals`, `haplotypes = TRUE`, `call`, and (when `random` is set)
#'   `random_terms`.
#'
#' @details
#' This function uses the same mixed-model formulation as [indri_gwas()],
#' replacing the single SNP dosage with the `F - 1` founder dosages: in the
#' multi-trait LMM,
#' `vec(Y - X B - H Beta) ~ N(0, sigma^2 (G (x) A + delta E (x) I))`, tested
#' via a likelihood-ratio test of `Beta = 0` with `P (F - 1)` degrees of
#' freedom. The null variance ratio `delta` is estimated once by REML and held
#' fixed across positions. Positions with collinear rotated founder columns
#' (for example, an absent founder or indistinguishable founder pairs) return
#' `NA`.
#'
#' @seealso [indri_gwas()] for SNP scans, [indri_locus_G()].
#' @export
indri_gwas_haplotypes <- function(Y, haplotypes, fit = NULL, G = NULL, E = NULL, A = NULL,
                                  X = NULL, snp_info = NULL,
                                  mode = c("multi_trait", "single_trait"),
                                  model = c("lmm", "lm"),
                                  single_trait_variance = c("reml", "fit"),
                                  delta = NULL, baseline = NULL, chunk_size = 500L,
                                  random = NULL, random_cov = NULL, cores = 1L) {
  call <- match.call()
  mode <- match.arg(mode)
  model <- match.arg(model)
  single_trait_variance <- match.arg(single_trait_variance)
  chunk_size <- .indri_count(chunk_size, "chunk_size")
  cores <- .indri_count(cores, "cores")

  Y <- .indri_gwas_matrix(Y, "Y")
  if (anyNA(Y))
    stop("`Y` has missing values; drop or impute the incomplete individuals first.",
         call. = FALSE)
  N <- nrow(Y); P <- ncol(Y)
  if (is.null(colnames(Y))) colnames(Y) <- paste0("trait", seq_len(P))
  traits <- colnames(Y)

  if (!is.array(haplotypes) || length(dim(haplotypes)) != 3L || !is.numeric(haplotypes))
    stop("`haplotypes` must be a numeric array, individuals by founders by positions.",
         call. = FALSE)
  if (dim(haplotypes)[1] != N)
    stop("`haplotypes` must have one row per row of `Y`.", call. = FALSE)
  if (!is.null(rownames(Y)) && !is.null(dimnames(haplotypes)[[1]]) &&
      !identical(dimnames(haplotypes)[[1]], rownames(Y)))
    stop("The individuals of `haplotypes` are not in the order of the rows of `Y`.",
         call. = FALSE)
  if (anyNA(haplotypes)) stop("`haplotypes` has missing values.", call. = FALSE)
  Fn <- dim(haplotypes)[2]; M <- dim(haplotypes)[3]
  if (Fn < 2L) stop("`haplotypes` needs at least two founders.", call. = FALSE)
  founders <- dimnames(haplotypes)[[2]] %||% paste0("founder", seq_len(Fn))
  positions <- dimnames(haplotypes)[[3]] %||% paste0("pos", seq_len(M))
  storage.mode(haplotypes) <- "double"

  if (is.null(baseline)) {
    baseline <- founders[which.max(apply(haplotypes, 2, mean))]
  } else if (!baseline %in% founders) {
    stop("`baseline` must be one of the founders.", call. = FALSE)
  }
  b0 <- match(baseline, founders)
  kept <- setdiff(seq_len(Fn), b0)

  if (is.null(X)) {
    X <- matrix(1, N, 1L, dimnames = list(rownames(Y), "(Intercept)"))
  } else {
    X <- .indri_gwas_rows(.indri_gwas_matrix(X, "X"), rownames(Y), N, "X")
  }
  .indri_check_design(X)
  if (model == "lmm") {
    if (is.null(A)) stop("`A` is required for model = \"lmm\".", call. = FALSE)
    A <- .indri_gwas_matrix(A, "A")
    if (is.null(rownames(A)) && !is.null(colnames(A))) rownames(A) <- colnames(A)
    if (is.null(colnames(A))) colnames(A) <- rownames(A)
    A <- .indri_gwas_rows(A, rownames(Y), N, "A")
    A <- t(.indri_gwas_rows(t(A), rownames(Y), N, "A"))
  }
  if (!is.null(snp_info)) {
    snp_info <- as.data.frame(snp_info)
    if (nrow(snp_info) != M)
      stop("`snp_info` must have one row per position (", M, ").", call. = FALSE)
    if (is.null(snp_info$snp)) snp_info$snp <- positions
  } else {
    snp_info <- data.frame(snp = positions, stringsAsFactors = FALSE)
  }
  if (!is.null(fit)) {
    if (!is.null(G) || !is.null(E))
      stop("Pass either `fit` or `G` and `E`, not both.", call. = FALSE)
    G <- fit$G; E <- fit$E
  }
  if (!is.null(G)) G <- G[traits, traits, drop = FALSE]
  if (!is.null(E)) E <- E[traits, traits, drop = FALSE]
  if (mode == "multi_trait" && model == "lmm" && (is.null(G) || is.null(E)))
    stop("The multi-trait LMM needs `fit`, or `G` and `E`.", call. = FALSE)
  if (!is.null(delta)) delta <- .indri_gwas_delta(delta, mode, traits)

  # ---- extra random effects: the low-rank path (gwas-random.R) ----------------
  if (!is.null(random)) {
    if (model != "lmm")
      stop("Extra random effects (`random`) need model = \"lmm\".", call. = FALSE)
    if (is.null(G) || is.null(E))
      stop("Extra random effects (`random`) need `G` and `E` (or an indri `fit`), ",
           "in both modes.", call. = FALSE)
    terms <- .indri_gwas_random_terms(random, random_cov %||% fit$random, traits, N)
    K <- length(kept)
    rs <- .indri_gwas_random(Y, X, G, E, terms, A, mode, delta, single_trait_variance,
                             terms_of = function(idx) lapply(kept, function(f)
                               matrix(haplotypes[, f, idx], N, length(idx))),
                             M = M, K = K, chunk_size = chunk_size,
                             skip = rep(FALSE, M), threads = cores)
    pvalues <- stats::pchisq(rs$stat, rs$df, lower.tail = FALSE)
    effects <- array(0, c(M, Fn, P), dimnames = list(positions, founders, traits))
    for (k in seq_len(K)) effects[, kept[k], ] <- rs$coef[, k, ]
    effects <- sweep(effects, c(1, 3), apply(effects, c(1, 3), mean))
    if (mode == "multi_trait") {
      names(pvalues) <- positions
      bad <- is.na(pvalues)
    } else {
      pvalues <- matrix(pvalues, M, P, dimnames = list(positions, traits))
      bad <- apply(is.na(pvalues), 1, all)
    }
    effects[bad, , ] <- NA_real_
    spread <- apply(effects, c(1, 3), function(v) diff(range(v)))
    dimnames(spread) <- list(positions, traits)
    return(structure(list(pvalues = pvalues, a = spread, effects = effects, df = rs$df,
                          delta = rs$delta, pvalues_adjust = NULL, n_tests = NULL,
                          snp_info = snp_info, dominance = FALSE, gxe_terms = NULL,
                          background = "kronecker", random_terms = names(terms),
                          mode = mode, model = model, n_individuals = N,
                          traits = traits, founders = founders, baseline = baseline,
                          haplotypes = TRUE, call = call),
                     class = "indri_gwas"))
  }

  # ---- rotation and null model (as in indri_gwas) ----------------------------
  if (mode == "multi_trait") {
    if (model == "lm" && is.null(E)) {
      resid <- stats::lm.fit(X, Y)$residuals
      E <- crossprod(resid) / (N - ncol(X))
    }
    L <- .indri_gwas_chol(E, "E")
    if (model == "lmm") {
      Gw <- backsolve(L, t(backsolve(L, G, upper.tri = FALSE)), upper.tri = FALSE)
      eg <- eigen((Gw + t(Gw)) / 2, symmetric = TRUE)
      d <- pmax(eg$values, 0)
      Tm <- backsolve(t(L), eg$vectors)
      rot <- .indri_gwas_rotation(A)
    } else {
      d <- rep(0, P); Tm <- backsolve(t(L), diag(P))
      rot <- list(Q = NULL, lambda = rep(0, N))
    }
    Ys <- .indri_gwas_rotate(rot$Q, Y %*% Tm, cores)
    Xs <- .indri_gwas_rotate(rot$Q, X)
    if (model == "lmm" && is.null(delta))
      delta <- .indri_gwas_reml_delta(Ys, Xs, rot$lambda, d, threads = cores)
    V <- outer(rot$lambda, d) + if (model == "lmm") delta else 1
  } else {
    rot <- if (model == "lmm") .indri_gwas_rotation(A) else list(Q = NULL, lambda = rep(0, N))
    Ys <- .indri_gwas_rotate(rot$Q, Y, cores)
    Xs <- .indri_gwas_rotate(rot$Q, X)
    if (model == "lmm" && is.null(delta)) {
      delta <- if (single_trait_variance == "fit") {
        if (is.null(G) || is.null(E) || any(diag(G) <= 0))
          stop("`single_trait_variance = \"fit\"` needs `G` and `E` with positive ",
               "genetic variances.", call. = FALSE)
        diag(E) / diag(G)
      } else {
        .indri_gwas_reml_delta(Ys, Xs, rot$lambda, rep(1, P), each = TRUE, threads = cores)
      }
      names(delta) <- traits
    }
    V <- if (model == "lmm") outer(rot$lambda, rep(1, P)) + matrix(delta, N, P, byrow = TRUE)
         else matrix(1, N, P)
  }
  null <- .indri_gwas_null(Ys, Xs, V)

  # ---- scan ---------------------------------------------------------------------
  K <- length(kept)
  df <- if (mode == "multi_trait") P * K else K
  pvalues <- if (mode == "multi_trait") rep(NA_real_, M) else matrix(NA_real_, M, P)
  beta <- array(NA_real_, c(M, K, P))                 # baseline-coded, rotated columns
  for (idx in .indri_gwas_chunks(M, chunk_size)) {
    terms <- lapply(kept, function(f)
      .indri_gwas_rotate(rot$Q, matrix(haplotypes[, f, idx], N, length(idx)), cores))
    fits <- .indri_gwas_nested(null, Xs, terms, list(all = seq_len(K)), cores)$all
    if (mode == "multi_trait") {
      ok <- colSums(!fits$ok) == 0L
      q1 <- colSums(fits$q)
      stat <- N * P * log(sum(null$q0) / q1)
      pvalues[idx] <- ifelse(ok, stats::pchisq(stat, df, lower.tail = FALSE), NA_real_)
      for (c in seq_len(P)) beta[idx, , c] <- fits$beta[c, , ]
    } else {
      stat <- N * log(null$q0 / fits$q)               # columns x positions
      p <- stats::pchisq(stat, df, lower.tail = FALSE)
      p[!fits$ok] <- NA_real_
      pvalues[idx, ] <- t(p)
      for (c in seq_len(P)) beta[idx, , c] <- fits$beta[c, , ]
    }
  }

  # effects on the traits: back-transform the multi-trait columns, add the
  # baseline (0) and centre on the mean founder
  effects <- array(0, c(M, Fn, P), dimnames = list(positions, founders, traits))
  for (k in seq_len(K)) {
    bk <- matrix(beta[, k, ], M, P)
    effects[, kept[k], ] <- if (mode == "multi_trait") bk %*% solve(Tm) else bk
  }
  effects <- sweep(effects, c(1, 3), apply(effects, c(1, 3), mean))
  bad <- if (mode == "multi_trait") is.na(pvalues) else apply(is.na(pvalues), 1, all)
  effects[bad, , ] <- NA_real_
  spread <- apply(effects, c(1, 3), function(v) diff(range(v)))
  dimnames(spread) <- list(positions, traits)
  if (mode == "multi_trait") names(pvalues) <- positions
  else dimnames(pvalues) <- list(positions, traits)

  structure(list(pvalues = pvalues, a = spread, effects = effects, df = df,
                 delta = if (model == "lmm") unname(delta) else NULL,
                 pvalues_adjust = NULL, n_tests = NULL, snp_info = snp_info,
                 dominance = FALSE, gxe_terms = NULL, background = "kronecker",
                 mode = mode, model = model, n_individuals = N, traits = traits,
                 founders = founders, baseline = baseline, haplotypes = TRUE,
                 call = call),
            class = "indri_gwas")
}
