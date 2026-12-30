#' Relationship matrices formatted for the fitting engines
#'
#' Each engine expects the relationship matrix in a specific representation:
#' `stanimal` and the built-in `"reml"` engine accept a dense matrix or its
#' eigendecomposition, `sommer` requires its dense inverse with matching
#' attributes, and ASReml requires a sparse three-column inverse. Constructing
#' these forms once per run avoids repeating matrix inversions or
#' decompositions across trait subsets.
#'
#' @param A Square relationship matrix.
#' @param need Character vector specifying which representations to compute.
#'   `"dense"` is always returned.
#'
#' @return A list containing any requested entries among `dense`, `inverse`,
#'   `sparse_inverse`, and `eigen`. `eigen` is `list(Q, lambda)`, giving the
#'   eigenvectors and eigenvalues of `A` in ascending order as expected by
#'   `stanimal::lmm_animal(eigen_A = )`, producing identical block fits to
#'   passing `A` directly.
#'
#' @section Saved decompositions:
#' Because eigendecomposition dominates runtime when `N` is in the thousands,
#' `indri` caches up to five decompositions for the duration of the R session
#' and reuses them across [fit_G()], [indri_gwas()], and related functions
#' whenever `A` has identical values in the same order. Cached results are
#' numerically identical to fresh decompositions. Each cached entry occupies
#' `16 N^2` bytes (64 MB for 2000 individuals), with a total default limit of
#' 1024 MB, so matrices larger than roughly 8000 individuals are not stored.
#' Set `options(indri.eigen_cache = <megabytes>)` to adjust this limit; `0`
#' disables caching and clears saved entries on the next decomposition.
#'
#' @examples
#' # A relationship matrix for two pairs of full siblings.
#' A <- kronecker(diag(2), matrix(c(1, 0.5, 0.5, 1), 2))
#' forms <- indri_a_forms(A, need = c("inverse", "eigen"))
#' forms$inverse
#' forms$eigen$lambda
#'
#' # Reconstruct A from the shared eigendecomposition.
#' Q <- forms$eigen$Q
#' Q %*% diag(forms$eigen$lambda) %*% t(Q)
#'
#' @export
indri_a_forms <- function(A, need = c("dense", "inverse", "sparse_inverse",
                                     "eigen")) {
  need <- match.arg(need, several.ok = TRUE)
  A <- as.matrix(A)
  if (nrow(A) != ncol(A))
    stop("`A` must be a square matrix.", call. = FALSE)
  if (anyNA(A))
    stop("`A` contains missing values.", call. = FALSE)

  out <- list(dense = A)
  if ("inverse" %in% need) {
    inverse <- solve(A)
    attr(inverse, "inverse") <- TRUE
    out$inverse <- inverse
  }
  if ("sparse_inverse" %in% need) {
    out$sparse_inverse <- .indri_sparse_inverse(A)
  }
  if ("eigen" %in% need) {
    out$eigen <- .indri_eigen_A(A)
  }
  out
}

# The eigendecompositions of the last few relationship matrices, kept for the
# session: it takes O(N^3), half of a fit_G() call at 2000 individuals, and
# repeated fits, and the scans that follow them, usually have the same `A`. A saved one is used only for a
# matrix with exactly the same values in the same order, so results never
# depend on what ran before. Most recent first, at most .indri_eigen_max of
# them and within the memory budget of getOption("indri.eigen_cache").
.indri_saved <- new.env(parent = emptyenv())
.indri_saved$eigen_A <- list()
.indri_eigen_max <- 5L

.indri_eigen_A <- function(A) {
  attributes(A) <- list(dim = dim(A))              # the names do not matter
  budget <- .indri_eigen_budget()
  if (budget == 0) .indri_saved$eigen_A <- list()
  saved <- .indri_saved$eigen_A
  hit <- Position(function(entry) identical(entry$A, A), saved)
  if (!is.na(hit)) {
    entry <- saved[[hit]]
    saved <- saved[-hit]
  } else {
    e <- eigen(A, symmetric = TRUE)
    ascending <- rev(seq_len(nrow(A)))
    entry <- list(A = A,
                  eigen = list(Q = e$vectors[, ascending, drop = FALSE],
                               lambda = e$values[ascending]))
  }
  saved <- utils::head(c(list(entry), saved), .indri_eigen_max)
  size <- cumsum(vapply(saved, function(x) 16 * length(x$A), numeric(1)))
  .indri_saved$eigen_A <- saved[size <= budget]
  entry$eigen
}

# The memory budget in bytes; the option is in megabytes, and FALSE is 0.
.indri_eigen_budget <- function() {
  size <- getOption("indri.eigen_cache", 1024)
  if (isFALSE(size)) size <- 0
  if (!is.numeric(size) || length(size) != 1L || is.na(size) || size < 0)
    stop("`options(indri.eigen_cache = )` must be a size in megabytes; ",
         "0 turns it off.", call. = FALSE)
  size * 2^20
}

# Three-column sparse inverse in the layout asreml::vm() expects: row, column
# and value for the lower triangle, sorted row-major. Ported from the comparison
# script in stanimal's examples, which builds it this way instead of calling
# asreml::ainverse(). A pedigree-based inverse (nadiv::ainv) avoids the dense
# solve entirely and should be preferred when one is available.
.indri_sparse_inverse <- function(A) {
  inverse <- solve(A)
  small <- abs(inverse) < 1e-10 * max(abs(inverse))
  inverse[small] <- 0
  lower <- lower.tri(inverse, diag = TRUE) & inverse != 0
  index <- which(lower, arr.ind = TRUE)
  index <- index[order(index[, 1L], index[, 2L]), , drop = FALSE]
  out <- cbind(Row = index[, 1L], Column = index[, 2L],
               Ainverse = inverse[index])
  attr(out, "rowNames") <- rownames(A)
  attr(out, "geneticGroups") <- c(0, 0)
  class(out) <- c(class(out), "ginv")
  out
}
