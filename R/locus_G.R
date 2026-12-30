#' Genetic covariance matrices from locus effects
#'
#' Computes the additive (`G`) and dominance (`D`) genetic covariance matrices
#' implied by per-locus additive and dominance effects, allele frequencies, and
#' linkage disequilibrium (Melo, Marroig and Wolf 2019, Eqs. 7-14). Summing
#' each locus's pleiotropic contribution quantifies how loci mapped by
#' [indri_gwas()] or external tools construct the trait covariance matrices.
#'
#' @details For locus `j` with frequency `p_j` for the allele counted by the
#' 0/1/2 dosage (`q_j = 1 - p_j`), additive effect vector `a_j`, and dominance
#' effect vector `d_j`, the average effect of allele substitution is
#' `alpha_j = a_j + (q_j - p_j) d_j` (Eq. 7), giving
#'
#' * `G = sum_j 2 p_j q_j alpha_j alpha_j' + sum_{j != x} 2 lambda_jx
#'   alpha_j alpha_x'` (Eqs. 9-10),
#' * `D = sum_j (2 p_j q_j)^2 d_j d_j' + sum_{j != x} 4 lambda_jx^2 d_j d_x'`
#'   (Eqs. 11-12),
#'
#' where `lambda_jx` denotes the linkage disequilibrium between loci `j` and
#' `x`. From an unphased dosage matrix, this is computed as the composite
#' estimate `lambda_jx = Cov(g_j, g_x) / 2`.
#'
#' The first sum represents the genic component of `G` (returned as `genic`,
#' with individual locus terms `C_j = 2 p_j q_j alpha_j alpha_j'` stored in
#' `contributions`), and the second sum represents the linkage-disequilibrium
#' component (`ld`).
#'
#' @section Multi-allelic loci (founder haplotypes):
#' For loci with more than two alleles, such as founder haplotypes in a
#' multi-parent cross, supply effects as a loci-by-founders-by-traits array
#' (`beta_jf`, the effect of one copy of founder `f`'s haplotype at locus `j`)
#' or directly as an [indri_gwas_haplotypes()] scan, together with founder
#' dosages (`haplotypes`, individuals by founders by loci) or founder
#' frequencies (`p`, loci by founders). Writing `h_j` for the dosage vector at
#' locus `j`,
#'
#' * `G = sum_j beta_j' Cov(h_j) beta_j + sum_{j != x} beta_j' Cov(h_j, h_x) beta_x`.
#'
#' The genic term uses the Hardy-Weinberg dosage covariance
#' `Cov(h_j) = 2 (diag(p_j) - p_j p_j')`, so locus `j` contributes
#' `C_j = 2 sum_f p_jf (beta_jf - beta_j.)(beta_jf - beta_j.)'`, where
#' `beta_j. = sum_f p_jf beta_jf` is the frequency-weighted mean effect (reducing
#' to `2 p q alpha alpha'` in the biallelic case). The LD term uses the sample
#' cross-covariances `Cov(h_j, h_x)` estimated from `haplotypes`. Because
#' adding a constant across all founders leaves `beta_jf - beta_j.` unchanged,
#' any effect centring yields identical results. Each locus contributes at most
#' `F - 1` dimensions of variance. Dominance is not implemented for
#' multi-allelic loci.
#'
#' @section Conventions for effects from other software:
#' Input effects from external mapping software must follow the conventions
#' below to avoid silent bias in `G` and `D`:
#'
#' * **Effect allele.** `a` must represent the effect of one copy of the allele
#'   counted by the 0/1/2 dosages (half the difference between homozygotes),
#'   and `p` must be that allele's frequency. Because external tools name the
#'   effect allele differently (`A1` in PLINK 2 `--glm`, `ALLELE1` in regenie,
#'   `allele1` in GEMMA), verify alignment per locus and negate `a` where the
#'   counted allele is reversed.
#' * **Dominance coding.** `d` must represent the heterozygote deviation from
#'   the homozygote midpoint, as estimated by regressing on additive dosage
#'   plus a heterozygote indicator (1 for genotype 1, 0 otherwise; used in
#'   [indri_gwas()] and in the `A`/`D` coding of [lgsm_genotypes]). Orthogonal
#'   or frequency-centred codings (such as Cockerham's) define different
#'   parameters and require conversion beforehand. Leave `d = NULL` when
#'   dominance effects are unavailable.
#' * **Units.** Effects in the original trait units yield `G` and `D` in those
#'   units squared; standardised effects yield standardised matrices.
#' * **Shape.** Effects are arranged as loci by traits by default; pass
#'   `traits_in = "rows"` if traits occupy rows. A data frame may include a
#'   single non-numeric column of locus names.
#'
#' When both sides carry names, loci are matched by name to the columns of
#' `genotypes` and to `d`, `p`, and `lambda`. Positional matching warns when
#' names are absent on one or both sides.
#'
#' @param a Additive effects: a loci-by-traits matrix (or data frame, with an
#'   optional non-numeric locus-name column; a vector for a single trait), or
#'   an `indri_gwas` object (using `a`, plus `d` when `dominance = TRUE`). For
#'   multi-allelic loci, a loci-by-founders-by-traits array or an
#'   [indri_gwas_haplotypes()] object (using `effects`). Loci with missing
#'   estimates are dropped.
#' @param d Optional dominance effects using the same layout as `a`.
#' @param genotypes Numeric matrix (individuals by loci) of 0/1/2 dosages of
#'   the effect allele, used to estimate allele frequencies and composite LD.
#'   May include additional loci beyond those in `a`.
#' @param p Optional allele frequencies (one per locus) supplied instead of
#'   `genotypes`, or founder frequencies (loci by founders) for multi-allelic
#'   loci supplied instead of `haplotypes` (omitting LD).
#' @param haplotypes For multi-allelic loci, founder dosage array (individuals
#'   by founders by loci, matching [indri_gwas_haplotypes()]) used to estimate
#'   founder frequencies and LD. May include additional loci beyond the effect
#'   array.
#' @param loci Optional character vector restricting the calculation to a
#'   subset of locus names (for example, peak QTL markers).
#' @param lambda Optional loci-by-loci linkage disequilibrium matrix (diagonal
#'   ignored), replacing the estimate from `genotypes`.
#' @param ld Logical; if `FALSE`, omits pairwise linkage-disequilibrium terms.
#' @param traits_in Orientation of `a` and `d`: `"columns"` (default, loci by
#'   traits) or `"rows"` (traits by loci).
#' @return A list containing `G` and `D` (traits by traits), `genic` and `ld`
#'   (the additive decomposition of `G`), `contributions` (traits by traits by
#'   loci, holding each locus's genic term `C_j`), `p`, `loci`, and either
#'   `alpha` (average effects, loci by traits) for biallelic loci or `effects`
#'   (loci by founders by traits) for multi-allelic loci.
#' @references Melo, D., Marroig, G. and Wolf, J. B. (2019). Genomic
#'   perspective on multivariate variation, pleiotropy, and evolution.
#'   Journal of Heredity 110, 479-493. \doi{10.1093/jhered/esz011}
#' @seealso [indri_gwas()]
#' @examples
#' # one locus with effects on three traits
#' indri_locus_G(matrix(c(0.5, -0.2, 0.1), 1), d = matrix(c(0.3, 0, 0), 1),
#'               p = 0.4)$G
#' # a locus with three founder alleles and two traits: founder 1 raises
#' # trait 1, founder 3 lowers trait 2
#' b <- array(c(1, 0, 0, 0, 0, -1), c(1, 3, 2))
#' indri_locus_G(b, p = matrix(c(0.2, 0.5, 0.3), 1))$G
#' @export
indri_locus_G <- function(a, d = NULL, genotypes = NULL, p = NULL,
                          lambda = NULL, ld = TRUE,
                          traits_in = c("columns", "rows"),
                          haplotypes = NULL, loci = NULL) {
  traits_in <- match.arg(traits_in)
  if (inherits(a, "indri_gwas") && isTRUE(a$haplotypes)) a <- a$effects
  if (is.array(a) && length(dim(a)) == 3L) {
    if (!is.null(d)) stop("Dominance is not available for multi-allelic loci.", call. = FALSE)
    return(.indri_locus_G_founders(a, haplotypes, p, ld, loci))
  }
  if (!is.null(haplotypes))
    stop("`haplotypes` needs effects for each founder: an array, loci by ",
         "founders by traits, or an indri_gwas_haplotypes() scan.", call. = FALSE)
  if (inherits(a, "indri_gwas")) {
    scan <- a
    a <- scan$a
    d <- if (isTRUE(scan$dominance)) scan$d else NULL
  }
  a <- .indri_effects(a, "a", traits_in)
  if (!is.null(loci)) {
    if (is.null(rownames(a))) stop("`loci` needs named effects.", call. = FALSE)
    miss <- setdiff(loci, rownames(a))
    if (length(miss)) stop("`loci` not in the effects: ", paste(utils::head(miss, 5L), collapse = ", "),
                           call. = FALSE)
    a <- a[loci, , drop = FALSE]
    if (!is.null(d) && !is.null(rownames(.indri_effects(d, "d", traits_in))))
      d <- .indri_effects(d, "d", traits_in)[loci, , drop = FALSE]
  }
  d <- if (is.null(d)) NULL else .indri_effects(d, "d", traits_in)
  a_named <- !is.null(rownames(a))
  M <- nrow(a)

  if (!is.null(genotypes)) {
    genotypes <- .indri_locus_genotypes(genotypes)
    .indri_check_transposed(a, genotypes)
    genotypes <- .indri_match_loci(genotypes, if (a_named) rownames(a), M,
                                   "genotypes", columns = TRUE)
  } else if (is.null(p)) {
    stop("Give `genotypes` (0/1/2 dosages) or the allele frequencies `p`.",
         call. = FALSE)
  }
  if (!a_named) rownames(a) <- paste0("locus", seq_len(M))
  loci <- rownames(a)

  if (!is.null(d)) {
    if (ncol(d) != ncol(a))
      stop("`d` must have the traits of `a` (", ncol(a), ").", call. = FALSE)
    d <- .indri_match_loci(d, if (a_named) loci, M, "d")
    rownames(d) <- loci
  }

  # loci with no estimate (monomorphic, or dominance not estimable) go
  keep <- stats::complete.cases(a)
  if (!is.null(d)) keep <- keep & stats::complete.cases(d)
  if (!all(keep)) {
    message(sum(!keep), ngettext(sum(!keep), " locus", " loci"),
            " without estimated effects dropped: ",
            paste(utils::head(loci[!keep], 5L), collapse = ", "))
  }

  if (is.null(p)) {
    p <- colMeans(genotypes, na.rm = TRUE) / 2
  } else {
    p <- .indri_match_vector(p, if (a_named) loci, M, "p")
  }
  if (any(!is.finite(p)) || any(p < 0 | p > 1))
    stop("Allele frequencies `p` must lie in [0, 1].", call. = FALSE)

  if (ld && is.null(lambda) && !is.null(genotypes)) {
    lambda <- stats::cov(genotypes, use = "pairwise.complete.obs") / 2
  }
  if (!ld || is.null(lambda)) {
    lambda <- matrix(0, M, M)
  } else {
    lambda <- as.matrix(lambda)
    if (!identical(dim(lambda), c(M, M)))
      stop("`lambda` must be ", M, " x ", M, ", one row and column per locus.",
           call. = FALSE)
    if (a_named && !is.null(rownames(lambda)) && !is.null(colnames(lambda))) {
      lambda <- .indri_match_loci(lambda, loci, M, "lambda")
      lambda <- .indri_match_loci(lambda, loci, M, "lambda", columns = TRUE)
    }
  }

  a <- a[keep, , drop = FALSE]
  if (!is.null(d)) d <- d[keep, , drop = FALSE]
  p <- unname(p[keep])
  lambda <- unname(lambda[keep, keep, drop = FALSE])
  q <- 1 - p
  het <- 2 * p * q

  alpha <- if (is.null(d)) a else a + (q - p) * d
  S <- 2 * lambda
  diag(S) <- het
  G <- crossprod(alpha, S %*% alpha)
  genic <- crossprod(alpha * het, alpha)
  contributions <- array(vapply(seq_len(nrow(alpha)), function(j)
    het[j] * tcrossprod(alpha[j, ]), matrix(0, ncol(a), ncol(a))),
    c(ncol(a), ncol(a), nrow(alpha)))
  D <- if (is.null(d)) {
    matrix(0, ncol(a), ncol(a))
  } else {
    Delta <- 4 * lambda^2
    diag(Delta) <- het^2
    crossprod(d, Delta %*% d)
  }
  traits <- colnames(a)
  G <- (G + t(G)) / 2
  D <- (D + t(D)) / 2
  genic <- (genic + t(genic)) / 2
  dimnames(G) <- dimnames(D) <- dimnames(genic) <- list(traits, traits)
  dimnames(contributions) <- list(traits, traits, rownames(a))
  list(G = G, D = D, genic = genic, ld = G - genic, contributions = contributions,
       alpha = alpha, p = stats::setNames(p, rownames(a)), loci = rownames(a))
}

# G from multi-allelic loci: effects loci x founders x traits; founder
# dosages (individuals x founders x loci) or founder frequencies (loci x
# founders).
.indri_locus_G_founders <- function(effects, haplotypes, p, ld, loci) {
  if (!is.numeric(effects)) stop("Founder effects must be numeric.", call. = FALSE)
  M <- dim(effects)[1]; Fn <- dim(effects)[2]; P <- dim(effects)[3]
  dn <- dimnames(effects)
  locus_names <- dn[[1]] %||% paste0("locus", seq_len(M))
  founders <- dn[[2]]
  traits <- dn[[3]]
  dimnames(effects) <- list(locus_names, founders, traits)
  if (!is.null(loci)) {
    miss <- setdiff(loci, locus_names)
    if (length(miss)) stop("`loci` not in the effects: ", paste(utils::head(miss, 5L), collapse = ", "),
                           call. = FALSE)
    effects <- effects[loci, , , drop = FALSE]
    locus_names <- loci
  }
  keep <- apply(effects, 1, function(b) all(is.finite(b)))
  if (!all(keep)) {
    message(sum(!keep), ngettext(sum(!keep), " locus", " loci"),
            " without estimated effects dropped: ",
            paste(utils::head(locus_names[!keep], 5L), collapse = ", "))
    effects <- effects[keep, , , drop = FALSE]
    locus_names <- locus_names[keep]
  }
  M <- length(locus_names)

  if (!is.null(haplotypes)) {
    if (!is.array(haplotypes) || length(dim(haplotypes)) != 3L)
      stop("`haplotypes` must be an array, individuals by founders by loci.", call. = FALSE)
    if (dim(haplotypes)[2] != Fn)
      stop("`haplotypes` has ", dim(haplotypes)[2], " founders, the effects ", Fn, ".", call. = FALSE)
    hf <- dimnames(haplotypes)[[2]]
    if (!is.null(founders) && !is.null(hf)) {
      if (!setequal(founders, hf))
        stop("The founders of `haplotypes` and of the effects differ.", call. = FALSE)
      haplotypes <- haplotypes[, founders, , drop = FALSE]
    }
    hl <- dimnames(haplotypes)[[3]]
    if (!is.null(hl) && !is.null(dn[[1]])) {
      miss <- setdiff(locus_names, hl)
      if (length(miss))
        stop("`haplotypes` has no position for ", length(miss), ngettext(length(miss), " locus", " loci"),
             " of the effects: ", paste(utils::head(miss, 5L), collapse = ", "), call. = FALSE)
      haplotypes <- haplotypes[, , locus_names, drop = FALSE]
    } else if (dim(haplotypes)[3] != M) {
      stop("`haplotypes` must have one position per locus of the effects (", M, ").", call. = FALSE)
    }
    freq <- t(apply(haplotypes, c(2, 3), mean, na.rm = TRUE) / 2)    # loci x founders
  } else if (!is.null(p)) {
    freq <- as.matrix(p)
    if (!is.null(rownames(freq)) && !is.null(dn[[1]])) freq <- freq[locus_names, , drop = FALSE]
    if (!is.null(founders) && !is.null(colnames(freq))) freq <- freq[, founders, drop = FALSE]
    if (!identical(dim(freq), c(M, Fn)))
      stop("`p` must be loci by founders (", M, " x ", Fn, ").", call. = FALSE)
  } else {
    stop("Give the founder dosages `haplotypes` or the founder frequencies `p`.", call. = FALSE)
  }
  if (any(!is.finite(freq)) || any(freq < 0))
    stop("Founder frequencies must be non-negative.", call. = FALSE)
  freq <- freq / rowSums(freq)

  contributions <- array(0, c(P, P, M), dimnames = list(traits, traits, locus_names))
  for (j in seq_len(M)) {
    b <- matrix(effects[j, , ], Fn, P)
    S <- 2 * (diag(freq[j, ], Fn) - tcrossprod(freq[j, ]))
    contributions[, , j] <- crossprod(b, S %*% b)
  }
  genic <- apply(contributions, c(1, 2), sum)
  ldm <- matrix(0, P, P)
  if (ld && !is.null(haplotypes) && M > 1L) {
    # cross terms: beta_j' Cov(h_j, h_x) beta_x, from the centred dosage
    # contribution of each locus to each individual's genotypic value
    vals <- vapply(seq_len(M), function(j) {
      h <- matrix(haplotypes[, , j], dim(haplotypes)[1], Fn)
      h <- sweep(h, 2, colMeans(h, na.rm = TRUE))
      h[is.na(h)] <- 0
      h %*% matrix(effects[j, , ], Fn, P)
    }, matrix(0, dim(haplotypes)[1], P))                    # individuals x traits x loci
    N <- dim(vals)[1]
    total <- crossprod(matrix(apply(vals, c(1, 2), sum), N, P)) / (N - 1)
    within <- Reduce(`+`, lapply(seq_len(M), function(j) crossprod(matrix(vals[, , j], N, P)) / (N - 1)))
    ldm <- total - within
  }
  G <- genic + ldm
  G <- (G + t(G)) / 2
  dimnames(G) <- dimnames(genic) <- dimnames(ldm) <- list(traits, traits)
  list(G = G, D = matrix(0, P, P, dimnames = list(traits, traits)), genic = genic, ld = ldm,
       contributions = contributions, effects = effects,
       p = freq, loci = locus_names)
}

# Effects as a numeric matrix, loci by traits. A data frame may carry one
# non-numeric column, taken as the locus names.
.indri_effects <- function(x, name, traits_in) {
  ids <- NULL
  if (is.data.frame(x)) {
    id <- !vapply(x, is.numeric, logical(1))
    if (sum(id) > 1L)
      stop("`", name, "` has more than one non-numeric column (",
           paste(names(x)[id], collapse = ", "), "); keep at most one, of ",
           "locus names, and numeric effects.", call. = FALSE)
    if (any(id)) ids <- as.character(x[[which(id)]])
    x <- as.matrix(x[!id])
    if (!is.null(ids)) rownames(x) <- ids
  }
  if (is.null(dim(x)))
    x <- matrix(x, ncol = 1L, dimnames = list(names(x), NULL))
  x <- as.matrix(x)
  if (!is.numeric(x))
    stop("`", name, "` must hold numeric effects, loci by traits.",
         call. = FALSE)
  if (traits_in == "rows") x <- t(x)
  storage.mode(x) <- "double"
  x
}

.indri_locus_genotypes <- function(genotypes) {
  genotypes <- as.matrix(genotypes)
  if (!is.numeric(genotypes))
    stop("`genotypes` must be numeric 0/1/2 dosages.", call. = FALSE)
  range <- suppressWarnings(range(genotypes, na.rm = TRUE))
  if (range[1] < 0 || range[2] > 2)
    stop("`genotypes` must be 0/1/2 dosages of the allele the effects refer ",
         "to (values run from ", signif(range[1], 3), " to ",
         signif(range[2], 3), "); a -1/0/1 coding needs + 1.", call. = FALSE)
  genotypes
}

# Effects given traits by loci: the column names of `a` are genotype columns
# and its row names are not, or (without names to go by) the trait count
# matches the genotype columns and the locus count does not.
.indri_check_transposed <- function(a, genotypes) {
  g_names <- colnames(genotypes)
  by_name <- !is.null(g_names) && !is.null(colnames(a)) &&
    all(colnames(a) %in% g_names) && !any(rownames(a) %in% g_names)
  by_size <- is.null(rownames(a)) && ncol(a) == ncol(genotypes) &&
    nrow(a) != ncol(genotypes)
  if (by_name || by_size)
    stop("The effects look transposed: they must be loci by traits (one row ",
         "per locus). Use t(), or `traits_in = \"rows\"`.",
         call. = FALSE)
}

# Rows (or, with `columns`, columns) of `x` put in the order of `loci`: by
# name when both are named (every locus must be there), by position
# otherwise. Position matching warns for genotypes, and for `d` when only
# one side is named.
.indri_match_loci <- function(x, loci, M, name, columns = FALSE) {
  have <- if (columns) colnames(x) else rownames(x)
  n <- if (columns) ncol(x) else nrow(x)
  what <- if (columns) "column" else "row"
  if (!is.null(loci) && !is.null(have)) {
    missing <- setdiff(loci, have)
    if (length(missing))
      stop("`", name, "` has no ", what, " for ", length(missing),
           ngettext(length(missing), " locus", " loci"), " of the effects: ",
           paste(utils::head(missing, 5L), collapse = ", "),
           if (length(missing) > 5L) ", ...", ". Loci are matched by name.",
           call. = FALSE)
    return(if (columns) x[, loci, drop = FALSE] else x[loci, , drop = FALSE])
  }
  if (n != M)
    stop("`", name, "` must have one ", what, " per locus of the effects (",
         M, "), not ", n, ".", call. = FALSE)
  one_named <- xor(is.null(loci), is.null(have))
  if (name == "genotypes" || (name == "d" && one_named))
    warning("The loci of the effects and of `", name, "` were matched by ",
            "position; name both (row names of the effects, ",
            if (columns) "column" else "row", " names of `", name,
            "`) to match them by name.", call. = FALSE)
  x
}

.indri_match_vector <- function(v, loci, M, name) {
  if (!is.null(loci) && !is.null(names(v))) {
    missing <- setdiff(loci, names(v))
    if (length(missing))
      stop("`", name, "` has no value for ", length(missing),
           ngettext(length(missing), " locus", " loci"), " of the effects: ",
           paste(utils::head(missing, 5L), collapse = ", "), call. = FALSE)
    return(v[loci])
  }
  if (length(v) != M)
    stop("`", name, "` must have one value per locus of the effects (", M,
         "), not ", length(v), ".", call. = FALSE)
  v
}
