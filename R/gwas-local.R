# Window variance-component scans (indri_gwas_local()): a test, window by
# window, of the variance explained by local haplotype sharing, in the spirit
# of combined linkage-disequilibrium and linkage analysis (cLDLA).
#
# Model, for window w and up to the profiled scale sigma^2,
#   vec(Y) ~ N((I (x) X) vec(B), G (x) A + tau G (x) K_w + delta E (x) I),
# with K_w = L_w L_w' the local relationship of the window (low rank). The
# window term shares the trait covariance shape of the polygenic one, so a
# window adds one parameter, tau, in both modes. Whitening the traits by T
# (E -> I, G -> diag(d)) and rotating the individuals by the eigenvectors Q of
# A makes the covariance block-diagonal over the whitened traits c:
#   V_c = diag(lambda d_c + delta) + tau d_c Lt Lt',   Lt = Q' L_w.
# For a given delta, one eigendecomposition per trait of the r x r matrix
#   M_c = Lt' D_c^-1 Lt = U diag(mu) U'
# gives, by the Woodbury identity with f = tau d_c / (1 + tau d_c mu),
#   a' V_c^-1 b = a' D_c^-1 b - (U' Lt' D_c^-1 a)' diag(f) (U' Lt' D_c^-1 b),
#   log |V_c|   = sum log D_c + sum log(1 + tau d_c mu),
# so each evaluation of the REML criterion in tau costs O(P r J^2), whatever N.
# With background = "refit", delta moves with tau and M_c is redone at each
# evaluation (O(N r^2 + r^3) per trait).
#
# REML depends on V only through the error contrasts, so terms of V with X on
# either side do not change it: the loadings are centred on X (projected out)
# before use, which changes nothing in the likelihood and makes the scale of
# K_w (mean diagonal 1) meaningful.

#' Window variance-component scan (experimental)
#'
#' Tests, window by window along the genome, whether the local relationship of
#' the individuals (their sharing of haplotypes in the window) explains
#' variance in the traits beyond the genome-wide polygenic background. This is
#' the test of combined linkage-disequilibrium and linkage analysis (cLDLA),
#' run in the linear mixed models of [indri_gwas()]: a random-effects
#' counterpart of [indri_gwas_haplotypes()] for populations without known
#' founders.
#'
#' @param Y Numeric matrix, individuals by traits, with no missing values.
#' @param haplotypes Phased haplotypes: an array, individuals by 2 by markers,
#'   of allele codes (0/1, or any codes compared for equality). Windows of
#'   `window` consecutive markers, moved by `step`, are built within each
#'   chromosome of `snp_info$chrom`.
#' @param windows Instead of `haplotypes`, a list of window loadings: matrices
#'   with one row per individual such that `L %*% t(L)` is the local
#'   relationship of the window (for example a factor of an IBD matrix from
#'   another program). `window_info`, a data frame with one row per window,
#'   is carried into the results.
#' @param window_info See `windows`.
#' @param founders Instead of `haplotypes` or `windows`, expected founder
#'   dosages of a multi-parent cross: an array, individuals by founders by
#'   positions, as for [indri_gwas_haplotypes()]. A window's local
#'   relationship is the weighted expected sharing of founder haplotypes,
#'   `sum_m w_m D_m D_m'` over its positions (`D_m` the dosages at position
#'   `m`); `window = 1` tests each position alone. The dosages are rotated
#'   once per chromosome and the windows built from the rotated columns,
#'   which is much faster than passing the same loadings as `windows`.
#' @param weights With `founders`, the relative weights of the positions of
#'   a window (length `window`); by default they rise linearly to the middle
#'   (1-2-3-2-1 for five positions).
#' @param fit,G,E,A,X As for [indri_gwas()]. `A` is required.
#' @param snp_info Data frame with one row per marker of `haplotypes`
#'   (`snp`, `chrom`, `pos`); windows are reported at their middle marker.
#' @param window,step Window width and step, in markers (in positions with
#'   `founders`).
#' @param kernel How haplotypes are compared within a window:
#'   `"identical"` (two haplotypes share an effect when identical at every
#'   marker of the window, so the window term is a random effect of the
#'   distinct haplotypes) or `"match"` (the share is the proportion of
#'   matching alleles, weighted towards the middle of the window).
#' @param mode `"multi_trait"` (one test per window, all traits) or
#'   `"single_trait"` (one test per window and trait).
#' @param test `"lrt"`, a restricted likelihood-ratio test of `tau = 0`, or
#'   `"score"`, a variance-component score test (no fit per window).
#' @param background `"fixed"` holds the null `delta` for every window;
#'   `"refit"` fits `delta` again with the window term (with `"lrt"` only).
#'   For one trait, `"refit"` refits every variance component, as cLDLA does.
#' @param single_trait_variance,delta As for [indri_gwas()].
#' @param random,random_cov Extra random effects (a litter, nurse or cage),
#'   as in [indri_gwas()]: named lists of factors and of their trait
#'   covariances (or `fit$random`). Only with `background = "fixed"`. The
#'   window term is then tested against `V = G (x) A + sum_r C_r (x) Z_r Z_r' +
#'   delta E (x) I`.
#' @param cores Number of forked processes over windows (not on Windows).
#'
#' @return An object of class `c("indri_gwas_local", "indri_gwas")`:
#'   `pvalues` (windows, or windows by traits), `stat` (the likelihood-ratio
#'   or score statistic), `tau` (the window variance relative to the
#'   polygenic one, per unit of the window's mean local relationship;
#'   `NA` for the score test; it grows without bound when a trait has little
#'   polygenic variance), `share` (windows by traits: the window's share of
#'   each trait's variance at the estimate, the readable version of `tau`),
#'   `delta` (the null `delta`, or per window with
#'   `"refit"`), `rank` and `n_haplotypes` per window, `snp_info` (one row
#'   per window: middle marker, `start`, `end`), and the scan's settings.
#'
#' @details
#' The model for window `w` is
#' `vec(Y) ~ N(vec(X B), sigma^2 (G (x) A + tau G (x) K_w + delta E (x) I))`,
#' with `K_w` the local relationship of the window scaled to a mean diagonal
#' of one. The window term has the trait covariance shape of the polygenic
#' term, so every test has one parameter. `G` and `E` set the shapes and are
#' held fixed; `delta` is fitted once by REML under the null, or again in
#' every window with `background = "refit"`.
#'
#' The likelihood-ratio p-value uses the 50:50 mixture of a point mass at
#' zero and a chi-square with one degree of freedom, the large-sample null of
#' a variance on its boundary. The score statistic is referred to its
#' weighted chi-square null by the moment matching of Liu, Tang and Zhang
#' (2009). Both are approximations whose calibration in a given design should
#' be checked, by permutation or simulation, before trusting small p-values.
#'
#' **Relationship matrices.** The window test asks whether the window
#' explains variance that `A` does not. With a leave-one-chromosome-out `A`
#' (as from [indri_gemma_kinship()]), the scanned chromosome's own polygenic
#' variance is not in `A`, so a window test picks it up wherever the window
#' tags it, as a SNP or founder scan does, and somewhat more readily: in
#' traits drawn from a fitted polygenic model with no QTL in a mouse
#' intercross, LOCO scans had about a quarter of the windows at p < 0.001,
#' and the scans with the genome-wide `A` that generated the traits were
#' calibrated. Read windows that pass a threshold under LOCO as regions with
#' genetic variance, not necessarily single QTL.
#'
#' Each window costs an SVD of its loadings, their rotation by the
#' eigenvectors of `A` (`O(N^2 r)` for rank `r`), and, with the fixed
#' background, one eigendecomposition of an r-by-r matrix per trait.
#'
#' @references Liu H, Tang Y, Zhang HH (2009). A new chi-square approximation
#'   to the distribution of non-negative definite quadratic forms in
#'   non-central normal variables. *Computational Statistics & Data
#'   Analysis* 53, 853-856.
#' @seealso [indri_gwas()], [indri_gwas_haplotypes()]
#' @export
indri_gwas_local <- function(Y, haplotypes = NULL, windows = NULL, window_info = NULL,
                             founders = NULL, weights = NULL,
                             fit = NULL, G = NULL, E = NULL, A, X = NULL,
                             snp_info = NULL, window = 40L, step = 1L,
                             kernel = c("identical", "match"),
                             mode = c("multi_trait", "single_trait"),
                             test = c("lrt", "score"),
                             background = c("fixed", "refit"),
                             single_trait_variance = c("reml", "fit"),
                             delta = NULL, random = NULL, random_cov = NULL,
                             cores = 1L) {
  call <- match.call()
  kernel <- match.arg(kernel)
  mode <- match.arg(mode)
  test <- match.arg(test)
  background <- match.arg(background)
  single_trait_variance <- match.arg(single_trait_variance)
  if (test == "score" && background == "refit")
    stop("The score test has no fit per window: use background = \"fixed\".",
         call. = FALSE)
  cores <- .indri_count(cores, "cores")

  Y <- .indri_gwas_matrix(Y, "Y")
  if (anyNA(Y))
    stop("`Y` has missing values; drop or impute the incomplete individuals first.",
         call. = FALSE)
  N <- nrow(Y); P <- ncol(Y)
  if (is.null(colnames(Y))) colnames(Y) <- paste0("trait", seq_len(P))
  traits <- colnames(Y)
  if (is.null(X)) {
    X <- matrix(1, N, 1L, dimnames = list(rownames(Y), "(Intercept)"))
  } else {
    X <- .indri_gwas_rows(.indri_gwas_matrix(X, "X"), rownames(Y), N, "X")
  }
  .indri_check_design(X)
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
  if (!is.null(G)) G <- .indri_gwas_trait_matrix(G, traits, "G")
  if (!is.null(E)) E <- .indri_gwas_trait_matrix(E, traits, "E")
  if (mode == "multi_trait" && (is.null(G) || is.null(E)))
    stop("The multi-trait scan needs `fit`, or `G` and `E`.", call. = FALSE)
  if (!is.null(delta)) delta <- .indri_gwas_delta(delta, mode, traits)
  terms <- NULL
  if (!is.null(random)) {
    if (background == "refit")
      stop("Extra random effects (`random`) need background = \"fixed\".", call. = FALSE)
    if (is.null(G) || is.null(E))
      stop("Extra random effects (`random`) need `G` and `E` (or an indri `fit`), ",
           "in both modes.", call. = FALSE)
    terms <- .indri_gwas_random_terms(random, random_cov %||% fit$random, traits, N)
  }

  # ---- windows ----------------------------------------------------------------
  if (sum(!is.null(haplotypes), !is.null(windows), !is.null(founders)) != 1L)
    stop("Pass one of `haplotypes`, `windows` or `founders`.", call. = FALSE)
  fw <- NULL
  if (!is.null(founders)) {
    fw <- .indri_local_founder_windows(founders, snp_info, window, step, weights, N,
                                       rownames(Y))
    info <- fw$info
    W <- nrow(info)
    built <- list(n_haplotypes = rep(NA_integer_, W))
  } else if (!is.null(haplotypes)) {
    built <- .indri_local_windows(haplotypes, snp_info, window, step, kernel, N,
                                  rownames(Y))
    loadings <- built$loadings
    info <- built$info
  } else {
    if (!is.list(windows) || !length(windows))
      stop("`windows` must be a non-empty list of loading matrices.", call. = FALSE)
    loadings <- lapply(seq_along(windows), function(w) {
      L <- .indri_gwas_matrix(windows[[w]], paste0("windows[[", w, "]]"))
      if (nrow(L) != N)
        stop("`windows[[", w, "]]` has ", nrow(L), " rows; `Y` has ", N, ".",
             call. = FALSE)
      if (any(!is.finite(L))) stop("`windows[[", w, "]]` has non-finite values.",
                                   call. = FALSE)
      L
    })
    info <- if (is.null(window_info)) {
      data.frame(snp = names(windows) %||% paste0("window", seq_along(windows)),
                 stringsAsFactors = FALSE)
    } else {
      window_info <- as.data.frame(window_info)
      if (nrow(window_info) != length(windows))
        stop("`window_info` must have one row per window.", call. = FALSE)
      if (is.null(window_info$snp))
        window_info$snp <- names(windows) %||% paste0("window", seq_along(windows))
      window_info
    }
    built <- list(n_haplotypes = rep(NA_integer_, length(windows)))
  }
  if (is.null(fw)) W <- length(loadings)

  # ---- whitening, rotation and the null fit -----------------------------------
  rot <- .indri_gwas_rotation(A)
  Xs <- .indri_gwas_rotate(rot$Q, X)
  XsXinv <- solve(crossprod(Xs))
  if (!is.null(terms)) {
    groups <- if (mode == "multi_trait") {
      list(.indri_local_random_group(Y, Xs, G, E, terms, rot, delta))
    } else lapply(seq_len(P), function(c) {
      one <- lapply(terms, function(tm) list(Z = tm$Z, C = tm$C[c, c, drop = FALSE]))
      d_c <- if (!is.null(delta)) delta[c] else if (single_trait_variance == "fit") 1 else NULL
      .indri_local_random_group(Y[, c, drop = FALSE], Xs, G[c, c, drop = FALSE],
                                E[c, c, drop = FALSE], one, rot, d_c)
    })
    delta <- vapply(groups, `[[`, 0, "delta")
    if (mode == "single_trait") names(delta) <- traits
  } else if (mode == "multi_trait") {
    Lc <- .indri_gwas_chol(E, "E")
    Gw <- backsolve(Lc, t(backsolve(Lc, G, upper.tri = FALSE)), upper.tri = FALSE)
    eg <- eigen((Gw + t(Gw)) / 2, symmetric = TRUE)
    d <- pmax(eg$values, 0)
    Tm <- backsolve(t(Lc), eg$vectors)
    Ys <- .indri_gwas_rotate(rot$Q, Y %*% Tm)
    if (is.null(delta))
      delta <- .indri_gwas_reml_delta(Ys, Xs, function(dl) outer(rot$lambda, d) + dl)
    groups <- list(list(Ys = Ys, d = d, delta = delta))
  } else {
    Ys <- .indri_gwas_rotate(rot$Q, Y)
    if (is.null(delta)) {
      delta <- if (single_trait_variance == "fit") {
        if (is.null(G) || is.null(E) || any(diag(G) <= 0))
          stop("`single_trait_variance = \"fit\"` needs `G` and `E` with positive ",
               "genetic variances.", call. = FALSE)
        diag(E) / diag(G)
      } else {
        vapply(seq_len(P), function(k)
          .indri_gwas_reml_delta(Ys[, k, drop = FALSE], Xs,
                                 function(dl) matrix(rot$lambda + dl, ncol = 1L)),
          numeric(1))
      }
      names(delta) <- traits
    }
    groups <- lapply(seq_len(P), function(k)
      list(Ys = Ys[, k, drop = FALSE], d = 1, delta = unname(delta[k])))
  }
  n_reml <- function(g) length(g$Ys) - ncol(g$Ys) * ncol(Xs)
  if (is.null(terms)) for (j in seq_along(groups)) {
    groups[[j]]$null <- .indri_local_null(groups[[j]]$Ys, Xs, rot$lambda,
                                          groups[[j]]$d, groups[[j]]$delta)
    groups[[j]]$n <- n_reml(groups[[j]])
  }

  # ---- the scan ---------------------------------------------------------------
  # Each block of windows has a getter for a window's rotated loadings. With
  # founders, a block is a chromosome whose dosages are rotated in one product.
  test_window <- function(Lt) {
    Lt <- .indri_local_prepare(Lt, Xs, XsXinv)
    if (is.null(Lt))
      return(list(stat = rep(NA_real_, length(groups)), tau = rep(NA_real_, length(groups)),
                  delta = rep(NA_real_, length(groups)), rank = 0L))
    out <- lapply(groups, function(g)
      .indri_local_test(Lt, g, Xs, rot$lambda, test, background))
    list(stat = vapply(out, `[[`, 0, "stat"), p = vapply(out, `[[`, 0, "p"),
         tau = vapply(out, `[[`, 0, "tau"), delta = vapply(out, `[[`, 0, "delta"),
         rank = ncol(Lt))
  }
  run <- function(ws, get) {
    one <- function(w) tryCatch(test_window(get(w)), error = function(e)
      structure(conditionMessage(e), class = "try-error"))
    if (cores > 1L && .Platform$OS.type != "windows") {
      parallel::mclapply(ws, one, mc.cores = cores)
    } else lapply(ws, one)
  }
  res <- vector("list", W)
  if (is.null(fw)) {
    res <- run(seq_len(W), function(w) .indri_gwas_rotate(rot$Q, loadings[[w]]))
  } else {
    Fn <- dim(founders)[2]
    for (ws in split(seq_len(W), factor(fw$block, levels = unique(fw$block)))) {
      pos <- min(fw$starts[ws]):max(fw$ends[ws])
      Ht <- .indri_gwas_rotate(rot$Q, matrix(founders[, , pos], N, Fn * length(pos)))
      res[ws] <- run(ws, function(w) {
        k <- fw$starts[w]:fw$ends[w]
        cols <- as.vector(outer(seq_len(Fn), (k - pos[1]) * Fn, `+`))
        Ht[, cols, drop = FALSE] * rep(sqrt(fw$wt[[w]]), each = Fn * N)
      })
      rm(Ht)
    }
  }
  failed <- vapply(res, inherits, NA, "try-error")
  if (any(failed)) stop("Window scan failed: ", as.character(res[[which(failed)[1]]]),
                        call. = FALSE)

  G_ <- length(groups)
  grab <- function(field) {
    m <- t(vapply(res, function(r) r[[field]] %||% rep(NA_real_, G_), numeric(G_)))
    if (G_ == 1L) m <- matrix(m, ncol = 1L)
    m
  }
  stat <- grab("stat"); pv <- grab("p"); tau <- grab("tau"); dl <- grab("delta")
  wnames <- as.character(info$snp)
  if (mode == "multi_trait") {
    stat <- stats::setNames(stat[, 1], wnames)
    pv <- stats::setNames(pv[, 1], wnames)
    tau <- stats::setNames(tau[, 1], wnames)
    dl <- if (background == "refit") stats::setNames(dl[, 1], wnames) else delta
  } else {
    dn <- list(wnames, traits)
    dimnames(stat) <- dn; dimnames(pv) <- dn; dimnames(tau) <- dn
    if (background == "refit") dimnames(dl) <- dn else dl <- delta
  }
  if (test == "score") tau[] <- NA_real_

  # The window's share of the variance of each trait, in the units of Y: the
  # window term is tau G_cc per unit of K's mean diagonal (one), next to
  # G_cc mean(diag(A)), delta E_cc and the random terms C_r,cc. In single-trait
  # scans without random terms, G = E = 1 and delta is their ratio.
  a_bar <- mean(diag(A))
  csum <- if (is.null(terms)) rep(0, P) else Reduce(`+`, lapply(terms, function(tm) diag(tm$C)))
  share_of <- function(tau, dl, Gd, Ed, Cd) tau * Gd / ((a_bar + tau) * Gd + dl * Ed + Cd)
  if (mode == "multi_trait") {
    share <- vapply(seq_len(P), function(c) share_of(tau, dl, G[c, c], E[c, c], csum[c]),
                    numeric(W))
    share <- matrix(share, W, P, dimnames = list(wnames, traits))
  } else {
    share <- tau
    for (c in seq_len(P)) {
      dlc <- if (is.matrix(dl)) dl[, c] else dl[c]
      share[, c] <- if (is.null(terms)) share_of(tau[, c], dlc, 1, 1, 0)
                    else share_of(tau[, c], dlc, G[c, c], E[c, c], csum[c])
    }
  }

  structure(list(pvalues = pv, stat = stat, tau = tau, share = share, delta = dl,
                 delta_null = delta,
                 rank = stats::setNames(vapply(res, `[[`, 0L, "rank"), wnames),
                 n_haplotypes = stats::setNames(built$n_haplotypes, wnames),
                 snp_info = info, mode = mode, model = "lmm", test = test,
                 background = background, random_terms = names(terms),
                 kernel = if (!is.null(haplotypes)) kernel, founders = !is.null(founders),
                 window = if (is.null(windows)) window, step = if (is.null(windows)) step,
                 traits = traits, n_individuals = N, df = 1L, call = call),
            class = c("indri_gwas_local", "indri_gwas"))
}

# Windows of `window` consecutive markers moved by `step`, within each
# chromosome of snp_info$chrom (one window for a chromosome shorter than the
# window), reported at their middle marker.
.indri_local_spans <- function(snp_info, M, window, step, what) {
  chrom <- if (is.null(snp_info$chrom)) rep(1L, M) else snp_info$chrom
  starts <- list(); ends <- list(); block <- list()
  for (ch in unique(chrom)) {
    at <- which(chrom == ch)
    if (is.unsorted(at) || any(diff(at) != 1L))
      stop("The markers of each chromosome must be contiguous in `", what, "`.",
           call. = FALSE)
    n <- length(at)
    s <- if (n <= window) at[1] else at[1] - 1L + seq(1L, n - window + 1L, by = step)
    starts[[length(starts) + 1L]] <- s
    ends[[length(ends) + 1L]] <- pmin(s + window - 1L, max(at))
    block[[length(block) + 1L]] <- rep(as.character(ch), length(s))
  }
  starts <- unlist(starts); ends <- unlist(ends)
  mids <- (starts + ends) %/% 2L
  info <- snp_info[mids, , drop = FALSE]
  info$start <- as.character(snp_info$snp[starts])
  info$end <- as.character(snp_info$snp[ends])
  info$n_markers <- ends - starts + 1L
  rownames(info) <- NULL
  list(starts = starts, ends = ends, info = info, block = unlist(block))
}

# ---- windows from founder dosages ----------------------------------------------

.indri_local_founder_windows <- function(founders, snp_info, window, step, weights, N, ids) {
  if (!is.array(founders) || length(dim(founders)) != 3L || !is.numeric(founders))
    stop("`founders` must be a numeric array, individuals by founders by positions.",
         call. = FALSE)
  if (dim(founders)[1] != N)
    stop("`founders` must have one row per row of `Y`.", call. = FALSE)
  if (!is.null(ids) && !is.null(dimnames(founders)[[1]]) &&
      !identical(dimnames(founders)[[1]], ids))
    stop("The individuals of `founders` are not in the order of the rows of `Y`.",
         call. = FALSE)
  if (dim(founders)[2] < 2L) stop("`founders` needs at least two founders.", call. = FALSE)
  if (anyNA(founders) || any(!is.finite(founders)))
    stop("`founders` has missing or non-finite values.", call. = FALSE)
  M <- dim(founders)[3]
  window <- .indri_count(window, "window")
  step <- .indri_count(step, "step")
  default <- function(n) { mid <- (n + 1) / 2; mid - abs(seq_len(n) - mid) }
  if (is.null(weights)) weights <- default(window)
  if (!is.numeric(weights) || length(weights) != window || any(!is.finite(weights)) ||
      any(weights < 0) || !any(weights > 0))
    stop("`weights` must be ", window, " non-negative numbers, one per position of a window.",
         call. = FALSE)
  positions <- dimnames(founders)[[3]] %||% paste0("pos", seq_len(M))
  if (is.null(snp_info)) {
    snp_info <- data.frame(snp = positions, stringsAsFactors = FALSE)
  } else {
    snp_info <- as.data.frame(snp_info)
    if (nrow(snp_info) != M)
      stop("`snp_info` must have one row per position (", M, ").", call. = FALSE)
    if (is.null(snp_info$snp)) snp_info$snp <- positions
  }
  sp <- .indri_local_spans(snp_info, M, window, step, "founders")
  # a window cut short by its chromosome keeps the middle of the weights
  sp$wt <- lapply(sp$ends - sp$starts + 1L, function(n) {
    w <- weights[seq_len(n) + (window - n) %/% 2L]
    if (!any(w > 0)) w <- rep(1, n)
    w / sum(w)
  })
  sp
}

# ---- windows from phased haplotypes ------------------------------------------

.indri_local_windows <- function(haplotypes, snp_info, window, step, kernel, N, ids) {
  if (!is.array(haplotypes) || length(dim(haplotypes)) != 3L || dim(haplotypes)[2] != 2L)
    stop("`haplotypes` must be an array, individuals by 2 by markers.", call. = FALSE)
  if (dim(haplotypes)[1] != N)
    stop("`haplotypes` must have one row per row of `Y`.", call. = FALSE)
  if (!is.null(ids) && !is.null(dimnames(haplotypes)[[1]]) &&
      !identical(dimnames(haplotypes)[[1]], ids))
    stop("The individuals of `haplotypes` are not in the order of the rows of `Y`.",
         call. = FALSE)
  if (anyNA(haplotypes)) stop("`haplotypes` has missing alleles.", call. = FALSE)
  M <- dim(haplotypes)[3]
  window <- .indri_count(window, "window")
  step <- .indri_count(step, "step")
  if (window < 2L) stop("`window` must be at least 2 markers.", call. = FALSE)
  markers <- dimnames(haplotypes)[[3]] %||% paste0("snp", seq_len(M))
  if (is.null(snp_info)) {
    snp_info <- data.frame(snp = markers, stringsAsFactors = FALSE)
  } else {
    snp_info <- as.data.frame(snp_info)
    if (nrow(snp_info) != M)
      stop("`snp_info` must have one row per marker (", M, ").", call. = FALSE)
    if (is.null(snp_info$snp)) snp_info$snp <- markers
  }
  sp <- .indri_local_spans(snp_info, M, window, step, "haplotypes")
  starts <- sp$starts; ends <- sp$ends; info <- sp$info
  nh <- integer(length(starts))
  loadings <- vector("list", length(starts))
  for (w in seq_along(starts)) {
    idx <- starts[w]:ends[w]
    h <- rbind(matrix(haplotypes[, 1L, idx], N), matrix(haplotypes[, 2L, idx], N))
    key <- do.call(paste, c(as.data.frame(h), sep = "\r"))
    id <- match(key, unique(key))
    U <- max(id)
    nh[w] <- U
    Dw <- matrix(0, N, U)
    for (s in 0:1) {
      ii <- cbind(seq_len(N), id[s * N + seq_len(N)])
      Dw[ii] <- Dw[ii] + 1
    }
    loadings[[w]] <- if (kernel == "identical") Dw else {
      hu <- h[!duplicated(id), , drop = FALSE][order(unique(id)), , drop = FALSE]
      Dw %*% .indri_local_match_factor(hu)
    }
  }
  list(loadings = loadings, info = info, n_haplotypes = nh)
}

# A factor F of the weighted allele-matching similarity S of haplotypes (rows
# of `hu`): S[a, b] = sum_m w_m [hu[a, m] == hu[b, m]] / sum_m w_m, F F' = S.
# Weights fall linearly from the middle of the window. Each marker contributes
# the indicator of its alleles, so S is positive semi-definite.
.indri_local_match_factor <- function(hu) {
  m <- ncol(hu)
  mid <- (m + 1) / 2
  wt <- 1 - abs(seq_len(m) - mid) / (mid + 1)
  wt <- wt / sum(wt)
  do.call(cbind, lapply(seq_len(m), function(j) {
    lv <- unique(hu[, j])
    outer(hu[, j], lv, `==`) * sqrt(wt[j])
  }))
}

# Centre the rotated loadings on X (REML does not see the part in the span of
# X; Q is orthogonal, so Q'(I - H_X) L = Lt - Xs (Xs'Xs)^-1 Xs' Lt), reduce them
# to their rank, and scale K = L L' to a mean diagonal of one (rotation keeps
# both). NULL for a window with no variation left.
.indri_local_prepare <- function(Lt, Xs, XsXinv) {
  Lt <- Lt - Xs %*% (XsXinv %*% crossprod(Xs, Lt))
  if (!any(abs(Lt) > 0)) return(NULL)
  s <- svd(Lt, nv = 0L)
  keep <- s$d > 1e-8 * max(s$d)
  if (!any(keep)) return(NULL)
  Lt <- s$u[, keep, drop = FALSE] %*% diag(s$d[keep], sum(keep))
  Lt / sqrt(sum(Lt^2) / nrow(Lt))
}

# ---- the null model and the per-window tests ---------------------------------

# Everything the window tests reuse under tau = 0, for one group of whitened
# traits (all of them in multi-trait mode, one in single-trait mode).
.indri_local_null <- function(Ys, Xs, lambda, d, delta) {
  P <- ncol(Ys)
  Dinv <- 1 / (outer(lambda, d) + delta)
  per <- lapply(seq_len(P), function(c) {
    XX <- crossprod(Xs, Xs * Dinv[, c])
    b <- solve(XX, crossprod(Xs, Ys[, c] * Dinv[, c]))
    r <- drop(Ys[, c] - Xs %*% b)
    list(XXinv = solve(XX), r = r, q = sum(r^2 * Dinv[, c]))
  })
  list(Dinv = Dinv, per = per, q0 = sum(vapply(per, `[[`, 0, "q")))
}

# Per-trait pieces of the Woodbury REML at a given delta: eigen of
# M = Lt' D^-1 Lt, and the projections of y and X on its eigenvectors.
.indri_local_pieces <- function(Lt, Ys, Xs, lambda, d, delta) {
  P <- ncol(Ys)
  lapply(seq_len(P), function(c) {
    Dc <- lambda * d[c] + delta
    Dinv <- 1 / Dc
    LD <- Lt * Dinv
    e <- eigen(crossprod(Lt, LD), symmetric = TRUE)
    U <- e$vectors
    list(d = d[c], mu = pmax(e$values, 0), logD = sum(log(Dc)),
         ay = drop(crossprod(U, crossprod(LD, Ys[, c]))),
         Ax = crossprod(U, crossprod(LD, Xs)),
         yy = sum(Ys[, c]^2 * Dinv),
         Xy = drop(crossprod(Xs, Ys[, c] * Dinv)),
         XX = crossprod(Xs, Xs * Dinv))
  })
}

# REML criterion (half of minus twice the restricted log-likelihood, up to a
# constant, sigma^2 profiled) at tau, from the pieces of one delta.
.indri_local_reml <- function(pieces, tau, n) {
  q <- 0; ld <- 0
  for (pc in pieces) {
    wv <- tau * pc$d
    f <- wv / (1 + wv * pc$mu)
    yy <- pc$yy - sum(f * pc$ay^2)
    Xy <- pc$Xy - drop(crossprod(pc$Ax, f * pc$ay))
    XX <- pc$XX - crossprod(pc$Ax, pc$Ax * f)
    R <- chol((XX + t(XX)) / 2)
    z <- backsolve(R, Xy, transpose = TRUE)
    q <- q + yy - sum(z^2)
    ld <- ld + pc$logD + sum(log1p(wv * pc$mu)) + 2 * sum(log(diag(R)))
  }
  0.5 * (ld + n * log(q / n))
}

.indri_local_test <- function(Lt, g, Xs, lambda, test, background) {
  if (isTRUE(g$random)) {
    rp <- .indri_local_random_pieces(Lt, g, Xs)
    if (test == "score") return(.indri_local_random_score(rp, g))
    pieces0 <- rp$pieces
  } else {
    if (test == "score") return(.indri_local_score(Lt, g, Xs, lambda))
    pieces0 <- .indri_local_pieces(Lt, g$Ys, Xs, lambda, g$d, g$delta)
  }
  n <- g$n
  crit0 <- .indri_local_reml(pieces0, 0, n)
  # tau = k delta / max(d): k is the largest window variance relative to the
  # residual one over the whitened traits, which stays bounded when the
  # polygenic variance is small (and tau, relative to it, does not).
  dm <- max(g$d)
  if (!(dm > 0)) return(list(stat = NA_real_, p = NA_real_, tau = NA_real_, delta = g$delta))
  opt <- stats::optimize(function(lk) .indri_local_reml(pieces0, exp(lk) * g$delta / dm, n),
                         c(-15, 6), tol = 1e-8)
  tau <- exp(opt$minimum) * g$delta / dm; crit1 <- opt$objective; dl <- g$delta
  if (background == "refit") {
    # V / delta = a (A-part) + (k / max(d)) (K-part) + I, with a = 1 / delta:
    # finite at a polygenic variance of zero, where delta and tau are not.
    f2 <- function(par) {
      a <- exp(par[1]); k <- exp(par[2])
      .indri_local_reml(.indri_local_pieces(Lt, g$Ys, Xs, lambda, g$d * a, 1),
                        k / (a * dm), n)
    }
    o2 <- stats::optim(c(-log(g$delta), log(max(tau * dm / g$delta, 1e-3))), f2,
                       method = "Nelder-Mead", control = list(reltol = 1e-12, maxit = 1000))
    if (o2$value < crit1) {
      crit1 <- o2$value; dl <- exp(-o2$par[1]); tau <- exp(o2$par[2]) * dl / dm
    }
  }
  if (crit1 >= crit0) { crit1 <- crit0; tau <- 0; dl <- g$delta }
  stat <- 2 * (crit0 - crit1)
  p <- if (stat <= 0) 1 else 0.5 * stats::pchisq(stat, 1, lower.tail = FALSE)
  list(stat = stat, p = p, tau = tau, delta = dl)
}

# Variance-component score test of tau = 0 at the null delta. With P_c the
# REML projection of whitened trait c, the statistic
#   Q = sum_c d_c |Lt' P_c y_c|^2 / sigma^2
# is, under the null, a weighted sum of chi-squares with weights the
# eigenvalues of d_c Lt' P_c Lt (P_c V_c P_c = P_c).
.indri_local_score <- function(Lt, g, Xs, lambda) {
  nl <- g$null
  s2 <- nl$q0 / g$n
  Q <- 0; nu <- numeric(0)
  for (c in seq_len(ncol(g$Ys))) {
    if (g$d[c] <= 0) next
    LD <- Lt * nl$Dinv[, c]
    u <- crossprod(LD, nl$per[[c]]$r)
    LX <- crossprod(LD, Xs)
    LPL <- crossprod(Lt, LD) - LX %*% nl$per[[c]]$XXinv %*% t(LX)
    Q <- Q + g$d[c] * sum(u^2) / s2
    nu <- c(nu, g$d[c] * eigen((LPL + t(LPL)) / 2, symmetric = TRUE,
                               only.values = TRUE)$values)
  }
  nu <- nu[nu > 1e-10 * max(nu)]
  list(stat = Q, p = .indri_liu_pvalue(Q, nu), tau = NA_real_, delta = g$delta)
}

# P(sum_j nu_j chi2_1 > q) by the moment matching of Liu, Tang and Zhang (2009).
.indri_liu_pvalue <- function(q, nu) {
  if (!length(nu)) return(NA_real_)
  c1 <- sum(nu); c2 <- sum(nu^2); c3 <- sum(nu^3); c4 <- sum(nu^4)
  s1 <- c3 / c2^1.5; s2 <- c4 / c2^2
  if (s1^2 > s2) {
    a <- 1 / (s1 - sqrt(s1^2 - s2)); dl <- s1 * a^3 - a^2; l <- a^2 - 2 * dl
  } else {
    l <- 1 / s1^2; a <- sqrt(l); dl <- 0
  }
  qx <- (q - c1) / sqrt(2 * c2) * sqrt(2) * a + l + dl
  stats::pchisq(qx, df = l, ncp = dl, lower.tail = FALSE)
}

# ---- extra random effects ------------------------------------------------------
# With random terms (a nurse, a litter), the null covariance is
#   V0 = D + W W'   (D diagonal after the rotation, W the random terms; see
# gwas-random.R), which couples the whitened traits. The window then adds
#   tau Lw Lw',  Lw = [e_c (x) sqrt(d_c) Lt]_c   (NP x Pr),
# and the Woodbury identity is applied a second time, on V0: with
# M = Lw' V0^-1 Lw = U diag(mu) U', every quadratic form under V0 + tau Lw Lw'
# is the one under V0 minus a correction through U, as in the diagonal case.
# V0^-1 acts through the null fit of gwas-random.R (one Cholesky factor R of
# width P sum_r L_r), so each window costs O(N r P sum_r L_r) on top of the
# rotation of its loadings.

.indri_local_random_group <- function(Y, Xs, G, E, terms, rot, delta) {
  L <- .indri_gwas_chol(E, "E")
  Gw <- backsolve(L, t(backsolve(L, G, upper.tri = FALSE)), upper.tri = FALSE)
  eg <- eigen((Gw + t(Gw)) / 2, symmetric = TRUE)
  d <- pmax(eg$values, 0)
  Tm <- backsolve(t(L), eg$vectors)
  Ys <- .indri_gwas_rotate(rot$Q, Y %*% Tm)
  Zt <- lapply(terms, function(tm) .indri_gwas_rotate(rot$Q, tm$Z))
  Lc <- lapply(terms, function(tm) .indri_psd_factor(crossprod(Tm, tm$C %*% Tm)))
  D_of <- function(dl) outer(rot$lambda, d) + dl
  if (is.null(delta))
    delta <- exp(stats::optimize(function(ld) .indri_lr_null(Ys, Xs, D_of(exp(ld)), Zt, Lc)$reml,
                                 c(-12, 12), tol = 1e-9)$minimum)
  D <- D_of(delta)
  nl <- .indri_lr_null(Ys, Xs, D, Zt, Lc)
  list(random = TRUE, Ys = Ys, d = d, delta = unname(delta), Zt = Zt, Lc = Lc, nl = nl,
       n = length(Ys) - ncol(Ys) * ncol(Xs),
       logdet0 = sum(log(D)) + 2 * sum(log(diag(nl$R))))
}

.indri_local_random_pieces <- function(Lt, g, Xs) {
  P <- ncol(g$Ys); J <- ncol(Xs); r <- ncol(Lt); nl <- g$nl
  Om <- do.call(cbind, lapply(seq_len(P), function(c)
    backsolve(nl$R, .indri_lr_m(Lt * sqrt(g$d[c]), nl$Dinv[, c], c, g$Zt, g$Lc),
              transpose = TRUE)))                                  # w x Pr
  M <- -crossprod(Om)
  Ly <- -drop(crossprod(Om, nl$oy))
  LX <- -crossprod(Om, nl$Ox)                                      # Pr x PJ
  for (c in seq_len(P)) {
    if (g$d[c] <= 0) next
    i <- (c - 1L) * r + seq_len(r)
    LD <- Lt * nl$Dinv[, c]
    M[i, i] <- M[i, i] + g$d[c] * crossprod(Lt, LD)
    Ly[i] <- Ly[i] + sqrt(g$d[c]) * drop(crossprod(LD, g$Ys[, c]))
    cols <- (c - 1L) * J + seq_len(J)
    LX[i, cols] <- LX[i, cols] + sqrt(g$d[c]) * crossprod(LD, Xs)
  }
  M <- (M + t(M)) / 2
  e <- eigen(M, symmetric = TRUE)
  U <- e$vectors
  list(pieces = list(list(d = 1, mu = pmax(e$values, 0), logD = g$logdet0,
                          ay = drop(crossprod(U, Ly)), Ax = crossprod(U, LX),
                          yy = nl$yy, Xy = nl$Xy, XX = nl$XX)),
       M = M, Ly = Ly, LX = LX)
}

# Score test with random terms: Lw' P y = Ly - LX XX^-1 Xy, and the weights
# are the eigenvalues of Lw' P Lw = M - LX XX^-1 LX'.
.indri_local_random_score <- function(rp, g) {
  nl <- g$nl
  s2 <- nl$q0 / g$n
  u <- rp$Ly - drop(rp$LX %*% (nl$XXinv %*% nl$Xy))
  LPL <- rp$M - rp$LX %*% nl$XXinv %*% t(rp$LX)
  nu <- eigen((LPL + t(LPL)) / 2, symmetric = TRUE, only.values = TRUE)$values
  nu <- nu[nu > 1e-10 * max(nu)]
  Q <- sum(u^2) / s2
  list(stat = Q, p = .indri_liu_pvalue(Q, nu), tau = NA_real_, delta = g$delta)
}

# ---- methods -------------------------------------------------------------------

#' @export
print.indri_gwas_local <- function(x, ...) {
  what <- if (x$mode == "multi_trait") "multi-trait" else "single-trait"
  cat("indri window variance-component scan:", what,
      if (x$test == "lrt") "likelihood-ratio test" else "score test",
      sprintf("(%s background)", x$background), "\n")
  cat(sprintf("  %d windows, %d traits, %d individuals\n", NROW(x$pvalues),
              length(x$traits), x$n_individuals))
  if (!is.null(x$kernel))
    cat(sprintf("  windows of %d markers, step %d, kernel \"%s\"\n", x$window,
                x$step, x$kernel))
  if (isTRUE(x$founders))
    cat(sprintf("  windows of %d founder-dosage positions, step %d\n", x$window, x$step))
  if (all(is.na(x$pvalues))) cat("  no window could be tested\n")
  else cat(sprintf("  smallest p-value: %.3g\n", min(x$pvalues, na.rm = TRUE)))
  invisible(x)
}

#' @export
as.data.frame.indri_gwas_local <- function(x, row.names = NULL, optional = FALSE, ...) {
  info <- x$snp_info
  extra <- data.frame(rank = unname(x$rank), n_haplotypes = unname(x$n_haplotypes))
  out <- if (x$mode == "multi_trait") {
    sh <- as.data.frame(unname(x$share))
    names(sh) <- paste0("share_", x$traits)
    cbind(info, extra, pvalue = unname(x$pvalues), stat = unname(x$stat),
          tau = unname(x$tau),
          delta = if (length(x$delta) == nrow(info)) unname(x$delta) else x$delta, sh)
  } else {
    do.call(rbind, lapply(x$traits, function(k)
      cbind(info, extra, trait = k, pvalue = unname(x$pvalues[, k]),
            stat = unname(x$stat[, k]), tau = unname(x$tau[, k]),
            delta = if (is.matrix(x$delta)) unname(x$delta[, k]) else unname(x$delta[k]),
            share = unname(x$share[, k]), stringsAsFactors = FALSE)))
  }
  rownames(out) <- row.names
  out
}

.indri_local_label <- function(x, trait = NULL) {
  test <- if (x$test == "lrt") "likelihood-ratio test" else "score test"
  scope <- if (x$mode == "multi_trait") {
    sprintf("multi-trait window scan, %d traits", length(x$traits))
  } else if (!is.null(trait)) {
    sprintf("single-trait window scan, %s", trait)
  } else "single-trait window scan, best trait per window"
  paste0(scope, ": ", test)
}

#' Summarise a window variance-component scan
#'
#' The windows with the smallest p-values, and for the likelihood-ratio test
#' the share of tests whose estimate is on the boundary (`tau = 0`; about half
#' under the null). Genomic inflation (`lambda_gc`) is not reported: the
#' p-values of a variance on its boundary are not chi-square, and more than
#' half are exactly one under the null.
#'
#' @param object An `indri_gwas_local` scan.
#' @param n Number of windows to show.
#' @param ... Unused.
#' @return An object of class `summary.indri_gwas_local`: `top` (a data
#'   frame), `n_tested`, `boundary` (share of tests with `tau = 0`, or `NA`
#'   for the score test) and the scan's description.
#' @seealso [indri_gwas_local()]
#' @export
summary.indri_gwas_local <- function(object, n = 10L, ...) {
  df <- as.data.frame(object)
  df <- df[!is.na(df$pvalue), , drop = FALSE]
  drop <- c("tau", "delta", "rank", "n_haplotypes")
  top <- utils::head(df[order(df$pvalue), setdiff(names(df), drop), drop = FALSE], n)
  rownames(top) <- NULL
  boundary <- if (object$test == "lrt") mean(df$stat <= 0) else NA_real_
  structure(list(top = top, n_tested = sum(!is.na(as.matrix(object$pvalues)[, 1L])),
                 boundary = boundary, label = .indri_local_label(object),
                 background = object$background, random_terms = object$random_terms),
            class = "summary.indri_gwas_local")
}

#' @export
print.summary.indri_gwas_local <- function(x, ...) {
  cat("indri", x$label, sprintf("(%s background)", x$background), "\n")
  if (length(x$random_terms))
    cat("  random terms:", paste(x$random_terms, collapse = ", "), "\n")
  cat(sprintf("  %d windows tested\n", x$n_tested))
  if (!is.na(x$boundary))
    cat(sprintf("  tests with the window variance on its boundary (tau = 0): %.0f%%\n",
                100 * x$boundary))
  cat("\nsmallest p-values:\n")
  print(x$top, row.names = FALSE, digits = 4)
  invisible(x)
}

#' Plot a window variance-component scan
#'
#' As [plot.indri_gwas()], titled for the window scan.
#'
#' @param x An `indri_gwas_local` scan.
#' @param ... Passed to [plot.indri_gwas()] (`type`, `trait`, `threshold`,
#'   `highlight`).
#' @return A `ggplot` object.
#' @seealso [indri_gwas_local()]
#' @export
plot.indri_gwas_local <- function(x, ...) {
  p <- NextMethod()
  p + ggplot2::labs(title = .indri_local_label(x, list(...)$trait))
}
