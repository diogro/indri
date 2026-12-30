#' Fit the assembled blocks to the closest positive semi-definite matrix
#'
#' The average of overlapping subset estimates is not a covariance matrix: it is
#' a patchwork, and nothing constrains it to be positive semi-definite. This fits
#' the full matrix that is closest to all the subset estimates at once,
#'
#'   `C* = argmin over C >= 0 of sum_j || W_j * (C[I_j, I_j] - G_j) ||_F^2`
#'
#' by writing `C = L L'` with `L` lower triangular, which makes every candidate
#' positive semi-definite by construction, and optimising the `K (K + 1) / 2`
#' free entries of `L` with L-BFGS-B. The average is used as the starting point.
#' The per-entry weights `W_j` are all one unless `weights = "inverse_variance"`,
#' in which case they come from each block's `se` or `draws` (see
#' [indri_assemble()]).
#'
#' @param blocks List of subset fits, each with a `G` matrix and, when
#'   `weights = "inverse_variance"`, a `se` matrix or `draws` array.
#' @param subsets Integer matrix of trait indices, one subset per row.
#' @param K Number of traits; inferred from `subsets` when `NULL`.
#' @param init Starting matrix. Defaults to the average of the blocks.
#' @param weights `"none"` for LiMMBo's equal weights, or `"inverse_variance"`
#'   to weight each block's entries by their inverse uncertainty.
#' @param control Optional list of controls for [stats::optim()].
#'
#' @return A list with `matrix`, the fitted PSD matrix, plus `convergence`,
#'   `value` and the raw `optim` result.
#'
#' @examples
#' # Three pairwise estimates can imply an indefinite full matrix.
#' subsets <- t(utils::combn(3, 2))
#' blocks <- list(
#'   list(G = matrix(c(1, 0.9, 0.9, 1), 2)),
#'   list(G = matrix(c(1, -0.9, -0.9, 1), 2)),
#'   list(G = matrix(c(1, 0.9, 0.9, 1), 2))
#' )
#' average <- indri_assemble(blocks, subsets)$G
#' eigen(average, symmetric = TRUE)$values
#' fit <- indri_project_psd(blocks, subsets)
#' fit$matrix
#' fit$convergence
#' eigen(fit$matrix, symmetric = TRUE)$values
#'
#' @export
indri_project_psd <- function(blocks, subsets, K = NULL, init = NULL,
                              weights = c("none", "inverse_variance"),
                              control = list()) {
  weights <- match.arg(weights)
  if (is.null(K)) K <- max(subsets)
  if (is.null(init)) {
    init <- indri_assemble(blocks, subsets, K, weights = weights)$G
  }
  init <- as.matrix(init)
  if (anyNA(init)) {
    # entries no subset covered: leave them at zero, they are unconstrained by
    # the objective anyway
    init[is.na(init)] <- 0
  }
  ridge <- max(1e-8, 1e-8 * max(abs(diag(init))))
  start <- tryCatch(t(chol(init + ridge * diag(K))),
                    error = function(e) diag(sqrt(pmax(diag(init), 1e-8)), K))

  parts <- .indri_psd_parts(blocks, subsets, K, weights = weights)
  theta0 <- start[parts$lt]

  fit <- stats::optim(
    theta0,
    fn = function(theta) .indri_psd_objective(theta, K, parts),
    gr = function(theta) .indri_psd_gradient(theta, K, parts),
    method = "L-BFGS-B",
    control = utils::modifyList(list(maxit = 1000), control)
  )
  list(matrix = .indri_from_theta(fit$par, K),
       convergence = fit$convergence,
       value = fit$value,
       optim = fit)
}

# Free entries of L: the lower triangle, column by column.
.indri_theta_map <- function(K) {
  which(lower.tri(matrix(0, K, K), diag = TRUE), arr.ind = TRUE)
}

# The objective depends on the blocks only through, for each entry of the full
# matrix, the sum of the weights W of the blocks that cover it and their
# weighted mean M:
#   sum_j || W_j^(1/2) * (C[I_j, I_j] - G_j) ||^2
#     = sum(W * (C - M)^2) + constant.
# So an evaluation costs O(K^3) however many blocks there are.
.indri_psd_parts <- function(blocks, subsets, K, weights = "none") {
  W <- WG <- matrix(0, K, K)
  square <- 0
  for (j in seq_along(blocks)) {
    index <- subsets[j, ]
    G <- as.matrix(blocks[[j]]$G)
    w <- .indri_weights(blocks[[j]], weights)
    w <- if (is.null(w)) matrix(1, nrow(G), ncol(G)) else as.matrix(w)
    W[index, index] <- W[index, index] + w
    WG[index, index] <- WG[index, index] + w * G
    square <- square + sum(w * G^2)
  }
  M <- ifelse(W > 0, WG / W, 0)
  list(lt = .indri_theta_map(K), W = W, M = M,
       constant = square - sum(W * M^2))
}

.indri_psd_objective <- function(theta, K, parts) {
  L <- matrix(0, K, K)
  L[parts$lt] <- theta
  sum(parts$W * (tcrossprod(L) - parts$M)^2) + parts$constant
}

# d/d L of the objective, with C = L L': 2 (R + R') L for R = W * (C - M), on
# the free entries of L.
.indri_psd_gradient <- function(theta, K, parts) {
  L <- matrix(0, K, K)
  L[parts$lt] <- theta
  R <- parts$W * (tcrossprod(L) - parts$M)
  (2 * (R + t(R)) %*% L)[parts$lt]
}

# Rebuild C = L L' from the free entries of the lower triangle of L.
.indri_from_theta <- function(theta, K) {
  L <- matrix(0, K, K)
  L[.indri_theta_map(K)] <- theta
  L %*% t(L)
}

# Smallest eigenvalue of a symmetric matrix, for reporting whether a result is
# usable. Negative values below tolerance are rounding.
.indri_min_eigen <- function(m) {
  min(eigen((m + t(m)) / 2, symmetric = TRUE, only.values = TRUE)$values)
}
