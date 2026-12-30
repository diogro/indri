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
# For a given delta everything goes through the r x r matrix
#   M_c = Lt' D_c^-1 Lt,
# by the Woodbury identity with w = tau d_c and u_a = Lt' D_c^-1 a,
#   a' V_c^-1 b = a' D_c^-1 b - w u_a' (I + w M_c)^-1 u_b,
#   log |V_c|   = sum log D_c + log |I + w M_c|.
# With M_c reduced once to tridiagonal form, each evaluation of the REML
# criterion in tau costs O(P r J^2), whatever N (src/scan_local.cpp).
# With background = "refit", delta moves with tau and M_c is redone at each
# evaluation (O(N r^2 + r^3) per trait).
#
# REML depends on V only through the error contrasts, so terms of V with X on
# either side do not change it: the loadings are centred on X (projected out)
# before use, which changes nothing in the likelihood and makes the scale of
# K_w (mean diagonal 1) meaningful.

#' Window variance-component scan (experimental)
#'
#' Tests sequentially across genomic windows whether local haplotype sharing
#' explains trait variance beyond the genome-wide polygenic background. This
#' implements combined linkage-disequilibrium and linkage analysis (cLDLA)
#' within the linear mixed-model framework of [indri_gwas()], providing a
#' random-effects counterpart to [indri_gwas_haplotypes()] when founder
#' identities are unknown.
#'
#' @param Y Numeric matrix with individuals in rows and traits in columns,
#'   containing no missing values.
#' @param haplotypes Phased haplotype array (individuals by 2 by markers) of
#'   allele codes (0/1 or any values compared for equality). Sliding windows of
#'   `window` consecutive markers advancing by `step` are constructed within
#'   each chromosome defined by `snp_info$chrom`.
#' @param windows Alternative to `haplotypes`: a list of window loading
#'   matrices with one row per individual such that `L %*% t(L)` equals the
#'   local relationship matrix (for example, factors of externally computed IBD
#'   matrices). `window_info` is a data frame with one row per window carried
#'   into the results.
#' @param window_info See `windows`.
#' @param founders Alternative to `haplotypes` and `windows`: expected founder
#'   dosages from a multi-parent cross (individuals by founders by positions),
#'   as in [indri_gwas_haplotypes()]. Local sharing in a window is computed as
#'   the weighted cross-product `sum_m w_m D_m D_m'` across positions (`window =
#'   1` tests each position individually). Dosages are rotated once per
#'   chromosome before forming windows, which is substantially faster than
#'   supplying precomputed loadings via `windows`.
#' @param weights Relative weights across positions within each founder window
#'   (length `window`); defaults to symmetric linear weights peaking at the
#'   centre (for example 1-2-3-2-1 for five positions).
#' @param fit,G,E,A,X As for [indri_gwas()]. `A` is required.
#' @param snp_info Data frame with one row per marker of `haplotypes` (`snp`,
#'   `chrom`, `pos`); windows are indexed by their middle marker.
#' @param window,step Window width and step size, measured in markers (or
#'   positions when using `founders`).
#' @param kernel Haplotype similarity kernel within a window: `"identical"`
#'   treats distinct haplotypes as independent levels of a random effect,
#'   whereas `"match"` computes the proportion of matching alleles weighted
#'   toward the window centre.
#' @param mode `"multi_trait"` (one joint test per window) or `"single_trait"`
#'   (separate tests per window and trait).
#' @param test `"lrt"` for a restricted likelihood-ratio test of `tau = 0`, or
#'   `"score"` for a variance-component score test that avoids per-window
#'   optimisation.
#' @param background `"fixed"` holds the null `delta` constant across windows,
#'   whereas `"refit"` re-estimates `delta` jointly with the window component
#'   (supported with `"lrt"` only; for a single trait this refits all variance
#'   components, matching cLDLA).
#' @param single_trait_variance,delta As for [indri_gwas()].
#' @param random,random_cov Optional extra random effects (such as litter,
#'   nurse, or cage), as in [indri_gwas()], supported with
#'   `background = "fixed"` only. The window term is tested against
#'   `V = G (x) A + sum_r C_r (x) Z_r Z_r' + delta E (x) I`.
#' @param cores Number of forked processes across windows (single-threaded on
#'   Windows).
#'
#' @return An object of class `c("indri_gwas_local", "indri_gwas")` containing
#'   `pvalues` (windows, or windows by traits), `stat` (LRT or score
#'   statistic), `tau` (window variance relative to polygenic variance per unit
#'   mean local relationship; `NA` for the score test, and potentially large
#'   when a trait has near-zero polygenic variance), `share` (windows by
#'   traits, giving each window's estimated share of total trait variance),
#'   `delta` (null scalar, or per window under `"refit"`), `rank` and
#'   `n_haplotypes` per window, `snp_info` (one row per window with middle
#'   marker, `start`, and `end`), and scan metadata.
#'
#' @details
#' For window `w`, the model is
#' `vec(Y) ~ N(vec(X B), sigma^2 (G (x) A + tau G (x) K_w + delta E (x) I))`,
#' where `K_w` is the window's local relationship matrix scaled to unit mean
#' diagonal. Constraining the window term to share the trait covariance shape
#' of `G` yields a single variance-ratio parameter `tau` per window. `G` and
#' `E` are held fixed; `delta` is estimated once under the null or re-fitted
#' per window when `background = "refit"`.
#'
#' Likelihood-ratio p-values are computed from the asymptotic 50:50 mixture of
#' a point mass at zero and a chi-square(1) distribution, corresponding to a
#' variance component tested on its lower boundary. Score-test p-values use the
#' weighted chi-square moment-matching approximation of Liu, Tang and Zhang
#' (2009). Both approximations should be checked via permutation or simulation
#' for a given study design before interpreting extreme p-values.
#'
#' **Relationship matrices.** Window tests detect variance not captured by
#' `A`. Under a leave-one-chromosome-out (LOCO) relationship matrix (such as
#' from [indri_gemma_kinship()]), the scanned chromosome's polygenic variance
#' is absent from `A` and therefore registers as window signal. In null traits
#' simulated from a fitted polygenic model in a mouse intercross, LOCO scans
#' produced `p < 0.001` at roughly one quarter of windows, whereas scans using
#' the full genome-wide `A` remained calibrated. Significant windows under
#' LOCO should therefore be interpreted as regions carrying genetic variance
#' rather than necessarily isolated QTLs.
#'
#' Computational cost per window consists of an SVD of its loadings, rotation
#' by the eigenvectors of `A` (`O(N^2 r)` for rank `r`), and under the fixed
#' background one `r`-by-`r` eigendecomposition per trait.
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
  if (!is.null(terms)) {
    Zt <- lapply(terms, function(tm) .indri_gwas_rotate(rot$Q, tm$Z, cores))
    groups <- if (mode == "multi_trait") {
      list(.indri_local_random_group(Y, Xs, G, E, terms, rot, Zt, delta, cores))
    } else lapply(seq_len(P), function(c) {
      one <- lapply(terms, function(tm) list(C = tm$C[c, c, drop = FALSE]))
      d_c <- if (!is.null(delta)) delta[c] else if (single_trait_variance == "fit") 1 else NULL
      .indri_local_random_group(Y[, c, drop = FALSE], Xs, G[c, c, drop = FALSE],
                                E[c, c, drop = FALSE], one, rot, Zt, d_c)
    })
    delta <- vapply(groups, `[[`, 0, "delta")
    if (mode == "single_trait") names(delta) <- traits
  } else if (mode == "multi_trait") {
    Lc <- .indri_gwas_chol(E, "E")
    Gw <- backsolve(Lc, t(backsolve(Lc, G, upper.tri = FALSE)), upper.tri = FALSE)
    eg <- eigen((Gw + t(Gw)) / 2, symmetric = TRUE)
    d <- pmax(eg$values, 0)
    Tm <- backsolve(t(Lc), eg$vectors)
    Ys <- .indri_gwas_rotate(rot$Q, Y %*% Tm, cores)
    if (is.null(delta))
      delta <- .indri_gwas_reml_delta(Ys, Xs, rot$lambda, d, threads = cores)
    groups <- list(list(Ys = Ys, d = d, delta = delta))
  } else {
    Ys <- .indri_gwas_rotate(rot$Q, Y, cores)
    if (is.null(delta)) {
      delta <- if (single_trait_variance == "fit") {
        if (is.null(G) || is.null(E) || any(diag(G) <= 0))
          stop("`single_trait_variance = \"fit\"` needs `G` and `E` with positive ",
               "genetic variances.", call. = FALSE)
        diag(E) / diag(G)
      } else {
        .indri_gwas_reml_delta(Ys, Xs, rot$lambda, rep(1, P), each = TRUE,
                               threads = cores)
      }
      names(delta) <- traits
    }
    groups <- lapply(seq_len(P), function(k)
      list(Ys = Ys[, k, drop = FALSE], d = 1, delta = unname(delta[k])))
  }
  groups <- lapply(groups, function(g) {
    g$n <- length(g$Ys) - ncol(g$Ys) * ncol(Xs)
    g
  })

  # ---- the scan ---------------------------------------------------------------
  # Each block of windows has a getter for a window's rotated loadings. With
  # founders, a block is a chromosome whose dosages are rotated in one product.
  test_window <- function(Lt) {
    out <- .Call(C_indri_local_test, Lt, Xs, rot$lambda, groups,
                 test == "score", background == "refit")
    if (test == "score" && out$rank > 0L)
      out$p <- mapply(.indri_liu_pvalue, out$stat, out$nu)
    out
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
      Ht <- .indri_gwas_rotate(
        rot$Q, matrix(as.double(founders[, , pos]), N, Fn * length(pos)), cores)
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

# ---- the window tests ---------------------------------------------------------

# src/scan_local.cpp centres the rotated loadings on X, reduces them to their
# rank, scales K = L L' to a mean diagonal of one, and tests the window.
#
# The variance-component score test of tau = 0 is made at the null delta. With
# P_c the REML projection of whitened trait c, the statistic
#   Q = sum_c d_c |Lt' P_c y_c|^2 / sigma^2
# is, under the null, a weighted sum of chi-squares with weights `nu`, the
# eigenvalues of d_c Lt' P_c Lt (P_c V_c P_c = P_c).

# P(sum_j nu_j chi2_1 > q) by the moment matching of Liu, Tang and Zhang (2009).
.indri_liu_pvalue <- function(q, nu) {
  nu <- nu[nu > 1e-10 * max(nu, 0)]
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
# M = Lw' V0^-1 Lw, every quadratic form under V0 + tau Lw Lw'
# is the one under V0 minus a correction through U, as in the diagonal case.
# V0^-1 acts through the null model of src/scan_random.h.

.indri_local_random_group <- function(Y, Xs, G, E, terms, rot, Zt, delta,
                                      threads = 1L) {
  pb <- .indri_random_problem(Y, Xs, G, E, terms, rot, Zt, threads)
  if (is.null(delta)) delta <- .indri_random_delta(pb, threads)
  list(random = .indri_random_background(pb, delta, threads), Ys = pb$Ys,
       d = pb$d, delta = unname(delta))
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
#' Reports the windows with the smallest p-values and, for likelihood-ratio
#' tests, the proportion of windows estimated on the lower boundary (`tau = 0`,
#' expected to be roughly 0.5 under the null). Genomic inflation (`lambda_gc`)
#' is omitted because boundary-variance p-values follow a mixture distribution
#' rather than a chi-square distribution.
#'
#' @param object An `indri_gwas_local` object.
#' @param n Number of top windows to display.
#' @param ... Unused.
#' @return An object of class `summary.indri_gwas_local` containing `top` (a
#'   data frame), `n_tested`, `boundary` (proportion of tests with `tau = 0`,
#'   or `NA` for the score test), and the scan metadata.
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
