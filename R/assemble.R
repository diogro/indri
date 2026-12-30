#' Place a subset covariance matrix into the full trait space
#'
#' @param small Square subset covariance matrix.
#' @param index Traits the subset covers, as indices into the full set.
#' @param K Number of traits in the full set.
#' @param fill Value for the entries the subset does not cover.
#'
#' @return A `K` by `K` matrix.
#'
#' @examples
#' block <- matrix(c(1, 0.4, 0.4, 2), nrow = 2)
#' indri_inflate(block, index = c(1, 3), K = 4)
#' indri_inflate(block, index = c(1, 3), K = 4, fill = 0)
#'
#' @export
indri_inflate <- function(small, index, K, fill = NA_real_) {
  small <- as.matrix(small)
  if (length(index) != nrow(small))
    stop("`index` must have one entry per row of `small`.", call. = FALSE)
  out <- matrix(fill, K, K)
  out[index, index] <- small
  out
}

#' Average subset estimates into a single matrix
#'
#' Each entry of the assembled matrix is a weighted mean across all subsets
#' containing both corresponding traits. With `weights = "none"` (as in
#' LiMMBo), all subsets receive equal weight. With
#' `weights = "inverse_variance"`, each estimate is weighted by the inverse of
#' its reported variance: squared standard errors for REML engines, or
#' posterior variance across draws for `stanimal`.
#'
#' Because the average of overlapping subset matrices is generally indefinite,
#' [indri_project_psd()] is used subsequently to obtain a valid positive
#' semi-definite covariance matrix.
#'
#' @param blocks List of subset fits, each containing a `G` matrix and
#'   optionally a `se` matrix of the same dimensions.
#' @param subsets Integer matrix of trait indices with one subset per row.
#' @param K Number of traits; inferred from `subsets` when `NULL`.
#' @param weights `"none"` or `"inverse_variance"`. The latter requires each
#'   block to provide a `se` matrix or a `draws` array (used when `se` is
#'   absent); blocks lacking both receive weight 1.
#'
#' @return A list containing `G` (the averaged matrix) and `counts` (the number
#'   of subsets contributing to each entry).
#'
#' @examples
#' # Two estimates of traits 1 and 2, plus blocks covering trait 3.
#' subsets <- rbind(c(1, 2), c(1, 2), c(1, 3), c(2, 3))
#' blocks <- list(
#'   list(G = matrix(c(1, 0.8, 0.8, 1), 2), se = matrix(0.1, 2, 2)),
#'   list(G = matrix(c(1, 0.2, 0.2, 1), 2), se = matrix(0.4, 2, 2)),
#'   list(G = matrix(c(1, 0.3, 0.3, 1), 2), se = matrix(0.2, 2, 2)),
#'   list(G = matrix(c(1, 0.4, 0.4, 1), 2), se = matrix(0.2, 2, 2))
#' )
#' equal <- indri_assemble(blocks, subsets, K = 3)
#' weighted <- indri_assemble(blocks, subsets, K = 3,
#'                            weights = "inverse_variance")
#' equal$G
#' equal$counts
#' weighted$G[1, 2]  # Closer to the more precise first block.
#'
#' @export
indri_assemble <- function(blocks, subsets, K = NULL,
                           weights = c("none", "inverse_variance")) {
  weights <- match.arg(weights)
  if (length(blocks) != nrow(subsets))
    stop("`blocks` and `subsets` disagree on the number of subsets.",
         call. = FALSE)
  if (is.null(K)) K <- max(subsets)

  accumulated <- matrix(0, K, K)
  weight_sum <- matrix(0, K, K)
  counts <- matrix(0L, K, K)

  for (i in seq_along(blocks)) {
    index <- subsets[i, ]
    G <- blocks[[i]]$G
    w <- .indri_weights(blocks[[i]], weights)
    if (is.null(w)) w <- matrix(1, nrow(G), ncol(G))
    value <- indri_inflate(G * w, index, K, fill = 0)
    weight <- indri_inflate(w, index, K, fill = 0)
    accumulated <- accumulated + value
    weight_sum <- weight_sum + weight
    counts[index, index] <- counts[index, index] + 1L
  }

  assembled <- matrix(NA_real_, K, K)
  covered <- weight_sum > 0
  assembled[covered] <- accumulated[covered] / weight_sum[covered]
  list(G = assembled, counts = counts)
}

# Inverse-variance weights for one subset, or NULL when unweighted or when the
# engine reported nothing to weight by. REML engines report `se`; the stanimal
# engine reports posterior draws instead, so its precision is the inverse
# posterior variance.
.indri_weights <- function(block, weights) {
  if (weights == "none") return(NULL)

  precision <- function(sd) {
    sd <- as.matrix(sd)
    sd[!is.finite(sd) | sd <= 0] <- NA_real_
    out <- 1 / sd^2
    # A missing standard error should not silently drop the estimate: fall back
    # to weight 1 for that entry.
    out[is.na(out)] <- 1
    out
  }

  if (!is.null(block$se)) return(precision(block$se))

  draws <- block$draws
  if (!is.null(draws)) return(precision(apply(draws, c(1L, 2L), stats::sd)))

  NULL
}

#' Assemble block draws into one array
#'
#' Combines per-block draws (posterior draws from `stanimal`, or normal draws
#' from REML sampling covariances) into a `K` by `K` by `D` array. [fit_G()]
#' defaults to `"mixture"`; `"average"` remains the default here solely for
#' backward compatibility. Because overlapping subsets share traits and
#' individuals, the assembled array reflects block-level uncertainty rather
#' than a joint posterior over the full matrix. See `DEVELOPMENT.md` in the
#' repository for empirical coverage results.
#'
#' Under `method = "average"`, draw `d` is averaged across all blocks covering
#' each entry. Because independent block draws have uncorrelated Monte Carlo
#' variation while the underlying block estimates share the same data and
#' therefore have correlated estimation errors, averaging shrinks interval
#' widths by roughly `1 / sqrt(c)` for coverage count `c`, yielding
#' under-covering intervals that narrow further as coverage increases.
#'
#' Under `method = "mixture"`, each entry of draw `d` is sampled from a single
#' covering block chosen at random, producing a mixture of the covering block
#' distributions whose variance equals the average within-block variance plus
#' the between-block variance. Because entries are sampled independently, a
#' single mixed covariance draw need not be positive semi-definite; pass
#' per-block correlation draws to obtain correlation intervals bounded in
#' `[-1, 1]`.
#'
#' @param draws List of `s` by `s` by `D` arrays, one per subset.
#' @param subsets Integer matrix of trait indices with one subset per row.
#' @param K Number of traits; inferred from `subsets` when `NULL`, which is
#'   accurate only if at least one subset contains the last trait.
#' @param method `"average"` or `"mixture"`. Use `"mixture"` for interval
#'   estimation, because `"average"` understates uncertainty.
#' @param seed Optional seed for selecting blocks under `"mixture"`. The
#'   caller's random state is restored afterwards.
#'
#' @return A `K` by `K` by `D` array. Uncovered entries are `0` under
#'   `"average"` and `NA` under `"mixture"`.
#'
#' @examples
#' # Illustrative draws for the same two-trait subset from two block fits.
#' subsets <- rbind(c(1, 2), c(1, 2))
#' make_draws <- function(correlations) {
#'   array(unlist(lapply(correlations, function(r)
#'     matrix(c(1, r, r, 1), 2))), dim = c(2, 2, length(correlations)))
#' }
#' draws <- list(make_draws(c(0.1, 0.2, 0.3, 0.4)),
#'               make_draws(c(0.5, 0.6, 0.7, 0.8)))
#' averaged <- indri_assemble_draws(draws, subsets)
#' mixed <- indri_assemble_draws(draws, subsets, method = "mixture")
#' averaged[1, 2, ]
#' mixed[1, 2, ]
#' # Mixture entries are pointwise draws, not a joint PSD matrix posterior.
#'
#' @export
indri_assemble_draws <- function(draws, subsets, K = NULL,
                                 method = c("average", "mixture"),
                                 seed = NULL) {
  method <- match.arg(method)
  if (is.null(K)) K <- max(subsets)
  if (length(draws) != nrow(subsets))
    stop("`draws` and `subsets` disagree on the number of subsets.",
         call. = FALSE)
  D <- dim(draws[[1L]])[3L]
  if (method == "mixture")
    return(.indri_mix_draws(draws, subsets, K, D, seed))
  accumulated <- array(0, c(K, K, D))
  counts <- matrix(0, K, K)

  for (i in seq_along(draws)) {
    index <- subsets[i, ]
    block <- draws[[i]]
    if (dim(block)[3L] != D)
      stop("every draw array must have the same number of draws.", call. = FALSE)
    big <- array(0, c(K, K, D))
    big[index, index, ] <- block
    accumulated <- accumulated + big
    counts[index, index] <- counts[index, index] + 1
  }

  counts[counts == 0] <- 1
  sweep(accumulated, c(1L, 2L), counts, "/")
}

# For every entry (a, b), a <= b, pick one covering block per draw and copy its
# value; mirror to (b, a).
.indri_mix_draws <- function(draws, subsets, K, D, seed) {
  for (block in draws)
    if (dim(block)[3L] != D)
      stop("every draw array must have the same number of draws.", call. = FALSE)
  restore <- .indri_use_seed(seed)
  on.exit(restore(), add = TRUE)

  # position[j, a]: where trait a is in subset j, 0 when it is not
  position <- matrix(0L, nrow(subsets), K)
  for (p in rev(seq_len(ncol(subsets))))
    position[cbind(seq_len(nrow(subsets)), subsets[, p])] <- p

  out <- array(NA_real_, c(K, K, D))
  for (b in seq_len(K)) {
    for (a in seq_len(b)) {
      covering <- which(position[, a] > 0L & position[, b] > 0L)
      if (!length(covering)) next
      values <- vapply(covering, function(j)
        draws[[j]][position[j, a], position[j, b], ], numeric(D))
      values <- matrix(values, nrow = D)          # D x n_covering
      pick <- sample.int(length(covering), D, replace = TRUE)
      out[a, b, ] <- out[b, a, ] <- values[cbind(seq_len(D), pick)]
    }
  }
  out
}
