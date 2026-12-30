#' Multivariate genotype-phenotype mapping
#'
#' Extracts orthogonal pairs of latent variables (a linear combination of
#' genotype scores `Za` and a linear combination of traits `Yb`) maximising
#' their association via a singular value decomposition (SVD) of a
#' marker-by-trait association matrix (Mitteroecker, Cheverud and Pavlicev
#' 2016). Rather than testing each SNP and trait individually, this summarises
#' the genotype-phenotype map in a small number of dimensions that can each be
#' tested sequentially by permutation.
#'
#' @section Approaches:
#' Let `Z` denote the genotype scores (additive 0/1/2 dosages, plus
#' heterozygote indicators when `dominance = TRUE`) and `Y` the traits, both
#' after partialling out the covariates in `X`. Each approach decomposes its
#' association matrix as `U Lambda V'`, maximising a distinct association
#' criterion between `Za` and `Yb`:
#'
#' | `approach` | maximises | matrix | `a`, `b` | quantity |
#' |---|---|---|---|---|
#' | `"effect"` (i) | slope `Cov(Za, Yb) / Var(Za)` | `(Z'Z)^-1 Z'Y` | `u`, `v` | `lambda` |
#' | `"variance"` (ii) | `Cov(Za, Yb)^2 / Var(Za)` | `(Z'Z)^-1/2 Z'Y` | `(Z'Z)^-1/2 u`, `v` | `lambda^2 / df` |
#' | `"heritability"` (iii) | `Cor(Za, Yb)^2` | `(Z'Z)^-1/2 Z'Y (Y'Y)^-1/2` | `(Z'Z)^-1/2 u`, `(Y'Y)^-1/2 v` | `lambda^2` |
#' | `"covariance"` (iv) | `Cov(Za, Yb)` | `Z'Y` | `u`, `v` | `lambda / df` |
#'
#' Here `df` equals the number of individuals minus `ncol(X)` (`n - 1` when
#' only an intercept is fitted). Subsequent dimensions correspond to successive
#' singular pairs. `"variance"` corresponds to reduced-rank regression, whose
#' criterion equals the genetic variance of `Yb` (additive, or additive plus
#' dominance when `dominance = TRUE`), decomposing the marker-implied genetic
#' covariance `G_markers = Y'Z(Z'Z)^-1 Z'Y / df` (Eq. B2 of the paper).
#' `"heritability"` corresponds to canonical correlation analysis and
#' `"covariance"` to partial least squares.
#'
#' Because `"effect"`, `"variance"`, and `"covariance"` constrain `b` to unit
#' length, traits should be placed on commensurate scales (set `scale = TRUE`
#' when units differ). `"heritability"` is scale-invariant with respect to
#' `Y`. When no genotype components are truncated, singular values and `b`
#' under `"variance"` and `"heritability"` are invariant to linear
#' transformations of `Z` (such as allele recoding or collinearity).
#'
#' @section More markers than individuals:
#' Approaches i-iii invert `Z'Z`, which is singular when markers are
#' collinear or outnumber individuals. Setting `n_components` retains the first
#' principal components of `Z` (a truncated Moore-Penrose inverse, as in the
#' paper's 80-component analysis), while `ridge = gamma` substitutes
#' `Z'Z + gamma I`. By default all non-null components are retained, giving the
#' ordinary least-squares solution for full-rank `Z` and the minimum-norm
#' solution otherwise. When retained components span all `df` residual degrees
#' of freedom, the in-sample fit is trivially exact and a warning is issued.
#' Because estimates depend on regularisation strength, the paper recommends
#' evaluating stability across component counts and checking overfitting with
#' cross-validation (`cv`). `"covariance"` requires no inversion and ignores
#' both arguments. For `"heritability"`, `n_components_Y` similarly truncates
#' `(Y'Y)^-1/2`.
#'
#' @section Relatedness:
#' Supplying `A` applies the paper's generalised least-squares (GLS)
#' formulation by premultiplying `Y`, `Z`, and `X` by `L^-1`, where `A = L L'`,
#' replacing `Z'Z` with `Z' A^-1 Z` (Appendix B). Because `A` is used directly
#' as `Omega`, pass `A + delta I` to reflect phenotypic covariance among
#' relatives rather than purely genetic covariance. Permutations and
#' cross-validation operate on the whitened rows.
#'
#' @section Testing and cross-validation:
#' These methods are exploratory and test each dimension as a whole rather than
#' marker by marker. When `n_permutations > 0`, rows of the residualised traits
#' are permuted and singular values recomputed sequentially: for dimension `k`,
#' trait directions from dimensions `1, ..., k - 1` are projected out of both
#' observed and permuted association matrices, and the test statistic is the
#' leading singular value of the remainder (equal to `lambda_k` for the
#' observed data). `p_value` is
#' `(1 + #{permuted statistic >= lambda_k}) / (n_permutations + 1)`, testing
#' association beyond the first `k - 1` dimensions.
#'
#' This sequential procedure differs from the paper's comparison of `lambda_k`
#' against the `k`-th permuted singular value. Following a strong leading
#' dimension, the observed `lambda_2` behaves like the largest remaining noise
#' singular value whereas the permuted `lambda_2` is only the second largest,
#' inflating false positives (in 100 simulated replicates with one true
#' dimension, 600 individuals, 100 markers, and 6 traits, dimension 2 yielded
#' `p <= 0.05` in 21% of replicates under the paper's test versus 3% under the
#' sequential test).
#'
#' Because unrestricted permutation assumes exchangeable individuals, `strata`
#' (such as family) restricts permutations within strata as recommended for
#' structured pedigrees, holding family means constant and testing within-family
#' segregation.
#'
#' When `cv` is specified, held-out individuals in each fold are predicted from
#' parameters estimated on the remaining folds: `(y - mean) b` is compared
#' against `slope * (z - mean) a` with signs aligned to the full fit, and
#' `r2_cv = 1 - PRESS / SS` gives the out-of-sample analogue of `r2`.
#' `cv = "loo"` performs leave-one-out cross-validation by refitting once per
#' individual.
#'
#' @param Y Numeric matrix with individuals in rows and traits in columns,
#'   containing no missing values.
#' @param genotypes Numeric matrix of genotype scores with individuals in rows
#'   and markers in columns (0/1/2 dosages, founder probabilities, or imputed
#'   values). Missing entries are imputed with the column mean; columns with no
#'   residual variance after `X` receive `NA` coefficients.
#' @param X Full-rank covariate design matrix able to represent a constant, as
#'   in [fit_G()], partialled out of both `Y` and `genotypes`; defaults to an
#'   intercept.
#' @param A Optional positive-definite relationship matrix for the GLS variant;
#'   see the Relatedness section.
#' @param approach Criterion to maximise; see the Approaches section. Defaults
#'   to `"variance"` (reduced-rank regression).
#' @param dominance Logical; if `TRUE`, adds a heterozygote indicator (1 for
#'   genotype 1, 0 for homozygotes) for each SNP and returns separate additive
#'   (`a`) and dominance (`d`) coefficients. Requires 0/1/2 coding.
#' @param n_components Optional number of genotype principal components
#'   retained in `(Z'Z)^-1` and `(Z'Z)^-1/2`.
#' @param ridge Optional ridge penalty `gamma >= 0` added to the eigenvalues of
#'   `Z'Z`.
#' @param n_components_Y Optional number of trait principal components retained
#'   in `(Y'Y)^-1/2` for `approach = "heritability"`.
#' @param n_dim Number of dimensions to return (all by default). `fraction` is
#'   always normalised over all dimensions.
#' @param scale Logical; if `TRUE`, standardises each trait by its residual
#'   standard deviation after `X`. `b`, scores, and summaries in `dims` reflect
#'   the standardised scale, while `G_markers` is always returned in the units
#'   of `Y`.
#' @param n_permutations Number of permutations for sequential dimension tests
#'   (`0` by default).
#' @param strata Optional factor aligned with rows of `Y` restricting
#'   permutations within levels.
#' @param cv Cross-validation scheme: `NULL` (none), integer number of folds,
#'   or `"loo"` for leave-one-out.
#' @param seed Optional seed for permutations and cross-validation folds; the
#'   caller's random state is restored afterwards.
#' @param cores Number of forked processes used for permutations and
#'   cross-validation (forced to 1 on Windows).
#' @param snp_info Optional data frame with one row per column of `genotypes`
#'   (for example `snp`, `chrom`, `pos`), carried into the output and used by
#'   `plot(type = "genetic")`.
#'
#' @return An object of class `indri_mgp` containing:
#'   * `dims`: data frame with one row per dimension, holding `singular_value`,
#'     the approach-specific criterion (`effect`, `genetic_variance`,
#'     `heritability`, or `covariance`), `fraction` (`lambda^2` divided by the
#'     sum over all dimensions), `phenotypic_variance` (`Var(Yb)`), `r2`
#'     (`Cor(Za, Yb)^2`), and (when requested) `p_value` and `r2_cv`;
#'   * `b`: traits-by-dimensions matrix of phenotypic coefficients;
#'   * `a`, `d`: SNPs-by-dimensions matrices of additive (and dominance)
#'     coefficients in units of the phenotypic latent variable per unit of
#'     genotype score;
#'   * `scores_genetic`, `scores_phenotypic`: individuals-by-dimensions
#'     matrices of `Za` and `Yb` on the residualised (and whitened) scale;
#'   * `G_markers`: under `"variance"`, the marker-implied genetic covariance
#'     matrix in the units of `Y`;
#'   * `n_components`, `component_variance` (proportion of genotype variation
#'     captured by retained components), `ridge`, `df`, `y_sd` (when `scale =
#'     TRUE`), `permuted_values` (permutations-by-dimensions matrix of test
#'     statistics), `snp_info`, `approach`, `dominance`, `traits`,
#'     `n_individuals`, and `call`.
#'
#'   Dimension signs are arbitrary and oriented so the largest-magnitude
#'   phenotypic coefficient in each dimension is positive.
#' @seealso [indri_locus_G()] for the genetic covariance implied by mapped
#'   loci, [indri_gwas()] for scans per SNP.
#' @references
#' Mitteroecker, P., Cheverud, J. M. and Pavlicev, M. (2016). Multivariate
#' analysis of genotype-phenotype association. Genetics 202, 1345-1363.
#' \doi{10.1534/genetics.115.181339}
#' @examples
#' set.seed(1)
#' N <- 300; M <- 40
#' geno <- matrix(stats::rbinom(N * M, 2, 0.5), N, M,
#'                dimnames = list(NULL, paste0("snp", 1:M)))
#' b_true <- c(1, 1, 1, 0, 0) / sqrt(3)
#' Y <- (geno[, 1:5] %*% rep(0.3, 5)) %*% t(b_true) +
#'   matrix(stats::rnorm(N * 5), N, 5)
#' colnames(Y) <- paste0("t", 1:5)
#' mgp <- indri_mgp(Y, geno, n_permutations = 99, seed = 1)
#' mgp
#' round(mgp$b[, 1], 2)
#' @export
indri_mgp <- function(Y, genotypes, X = NULL, A = NULL,
                      approach = c("variance", "effect", "heritability",
                                   "covariance"),
                      dominance = FALSE, n_components = NULL, ridge = NULL,
                      n_components_Y = NULL, n_dim = NULL, scale = FALSE,
                      n_permutations = 0L, strata = NULL, cv = NULL,
                      seed = NULL, cores = 1L, snp_info = NULL) {
  call <- match.call()
  approach <- match.arg(approach)
  if (!is.null(n_components))
    n_components <- .indri_count(n_components, "n_components")
  if (!is.null(n_components_Y)) {
    if (approach != "heritability")
      stop("`n_components_Y` applies to approach = \"heritability\" only.",
           call. = FALSE)
    n_components_Y <- .indri_count(n_components_Y, "n_components_Y")
  }
  if (!is.null(ridge) && (!is.numeric(ridge) || length(ridge) != 1L ||
                          !is.finite(ridge) || ridge < 0))
    stop("`ridge` must be a single number >= 0.", call. = FALSE)
  if (approach == "covariance" && (!is.null(n_components) || !is.null(ridge)))
    stop("approach = \"covariance\" (partial least squares) inverts no ",
         "matrix, so `n_components` and `ridge` do not apply.", call. = FALSE)
  if (!is.null(n_dim)) n_dim <- .indri_count(n_dim, "n_dim")
  for (arg in c("dominance", "scale")) {
    v <- get(arg)
    if (!is.logical(v) || length(v) != 1L || is.na(v))
      stop("`", arg, "` must be TRUE or FALSE.", call. = FALSE)
  }
  n_permutations <- .indri_count(n_permutations, "n_permutations", min = 0L)
  cores <- .indri_count(cores, "cores")

  Y <- .indri_gwas_matrix(Y, "Y")
  if (anyNA(Y) || any(!is.finite(Y)))
    stop("`Y` has missing or non-finite values; indri_mgp() needs complete ",
         "phenotypes.", call. = FALSE)
  N <- nrow(Y)
  P <- ncol(Y)
  if (is.null(colnames(Y))) colnames(Y) <- paste0("trait", seq_len(P))
  traits <- colnames(Y)

  genotypes <- .indri_gwas_matrix(genotypes, "genotypes")
  if (is.null(colnames(genotypes)))
    colnames(genotypes) <- paste0("snp", seq_len(ncol(genotypes)))
  genotypes <- .indri_gwas_rows(genotypes, rownames(Y), N, "genotypes")
  M <- ncol(genotypes)
  snps <- colnames(genotypes)

  if (is.null(X)) {
    X <- matrix(1, N, 1L)
  } else {
    X <- .indri_gwas_rows(.indri_gwas_matrix(X, "X"), rownames(Y), N, "X")
  }
  .indri_check_design(X)
  df <- N - ncol(X)
  if (df < 2L)
    stop("`X` leaves fewer than two residual degrees of freedom.",
         call. = FALSE)

  if (!is.null(A)) {
    A <- .indri_gwas_matrix(A, "A")
    if (is.null(rownames(A)) && !is.null(colnames(A))) rownames(A) <- colnames(A)
    if (is.null(colnames(A))) colnames(A) <- rownames(A)
    A <- .indri_gwas_rows(A, rownames(Y), N, "A")
    A <- t(.indri_gwas_rows(t(A), rownames(Y), N, "A"))
  }

  if (!is.null(snp_info)) {
    snp_info <- as.data.frame(snp_info)
    if (nrow(snp_info) != M)
      stop("`snp_info` must have one row per column of `genotypes` (", M,
           "), not ", nrow(snp_info), ".", call. = FALSE)
  } else {
    snp_info <- data.frame(snp = snps, stringsAsFactors = FALSE)
  }

  if (!is.null(strata)) {
    if (length(strata) != N)
      stop("`strata` must have one value per individual (", N, ").",
           call. = FALSE)
    if (anyNA(strata))
      stop("`strata` has missing values.", call. = FALSE)
    strata <- as.integer(factor(strata))
  }
  n_folds <- .indri_mgp_folds_arg(cv, N)

  Z <- genotypes
  if (dominance) {
    seen <- genotypes[!is.na(genotypes)]
    if (any(abs(seen - round(seen)) > 1e-8 | seen < 0 | seen > 2))
      stop("`dominance = TRUE` needs genotypes coded 0, 1 and 2 (the ",
           "heterozygote is genotype 1); these are dosages.", call. = FALSE)
    Z <- cbind(.indri_gwas_impute(genotypes),
               .indri_gwas_impute((genotypes == 1) * 1))
  } else {
    Z <- .indri_gwas_impute(genotypes)
  }

  # Covariates, scale and relatedness. The scale is the residual SD after X,
  # on the original rows; the whitening by A comes after it.
  y_sd <- NULL
  if (scale) {
    r <- qr.resid(qr(X), Y)
    y_sd <- sqrt(colSums(r^2) / df)
    if (any(y_sd < 1e-12))
      stop("A trait has no variation left after `X`.", call. = FALSE)
    names(y_sd) <- traits
    Y <- sweep(Y, 2L, y_sd, "/")
  }
  if (!is.null(A)) {
    L <- .indri_gwas_chol((A + t(A)) / 2, "A")
    Y <- forwardsolve(L, Y)
    Z <- forwardsolve(L, Z)
    X <- forwardsolve(L, X)
  }
  qx <- qr(X)
  Y <- qr.resid(qx, Y)
  Z <- qr.resid(qx, Z)
  dimnames(Y) <- list(NULL, traits)

  norms <- sqrt(colSums(Z^2))
  keep <- norms > 1e-8 * max(c(norms, 1e-300))
  n_flat <- sum(!keep[seq_len(M)])
  if (n_flat > 0L)
    warning(n_flat, " SNP(s) do not vary after `X` and get NA coefficients: ",
            paste(utils::head(snps[!keep[seq_len(M)]], 5L), collapse = ", "),
            if (n_flat > 5L) ", ...", call. = FALSE)
  if (!any(keep))
    stop("No genotype column varies after `X`.", call. = FALSE)
  Zk <- Z[, keep, drop = FALSE]

  core <- .indri_mgp_core(Zk, Y, approach, n_components, ridge, n_components_Y)
  if (!is.null(n_components) && n_components > core$K)
    warning("`n_components` (", n_components, ") is more than the ", core$K,
            " non-null components of the genotype scores; kept ", core$K, ".",
            call. = FALSE)
  if (approach != "covariance" && core$K >= df && (is.null(ridge) || ridge == 0))
    warning("The ", core$K, " retained components of the genotype scores ",
            "span all ", df, " residual dimensions, so they 'explain' every ",
            "trait combination perfectly. Set `n_components` or `ridge`, and ",
            "check with `cv`.", call. = FALSE)
  r <- length(core$values)
  if (r == 0L)
    stop("The association matrix is zero: no dimension to extract.",
         call. = FALSE)
  nd <- if (is.null(n_dim)) r else min(n_dim, r)
  lambda <- core$values
  keep_dims <- seq_len(nd)
  dim_names <- paste0("dim", keep_dims)

  a_all <- core$a[, keep_dims, drop = FALSE]
  b <- core$b[, keep_dims, drop = FALSE]
  dimnames(b) <- list(traits, dim_names)
  Za <- Zk %*% a_all
  Yb <- Y %*% b
  colnames(Za) <- colnames(Yb) <- dim_names
  rownames(Za) <- rownames(Yb) <- rownames(genotypes)

  cov_ab <- colSums(Za * Yb) / df
  var_a <- colSums(Za^2) / df
  var_b <- colSums(Yb^2) / df
  quantity <- switch(approach,
                     effect = lambda[keep_dims],
                     variance = lambda[keep_dims]^2 / df,
                     heritability = lambda[keep_dims]^2,
                     covariance = lambda[keep_dims] / df)
  q_name <- switch(approach, effect = "effect", variance = "genetic_variance",
                   heritability = "heritability", covariance = "covariance")
  dims <- data.frame(dim = keep_dims, singular_value = lambda[keep_dims])
  dims[[q_name]] <- quantity
  dims$fraction <- lambda[keep_dims]^2 / sum(lambda^2)
  dims$phenotypic_variance <- var_b
  dims$r2 <- cov_ab^2 / (var_a * var_b)

  coef_full <- matrix(NA_real_, ncol(Z), nd)
  coef_full[keep, ] <- a_all
  a <- coef_full[seq_len(M), , drop = FALSE]
  dimnames(a) <- list(snps, dim_names)
  d <- NULL
  if (dominance) {
    d <- coef_full[M + seq_len(M), , drop = FALSE]
    dimnames(d) <- list(snps, dim_names)
  }

  G_markers <- NULL
  if (approach == "variance") {
    G_markers <- core$b %*% (lambda^2 * t(core$b)) / df
    if (scale) G_markers <- G_markers * outer(y_sd, y_sd)
    G_markers <- (G_markers + t(G_markers)) / 2
    dimnames(G_markers) <- list(traits, traits)
  }

  # Random draws: permutations, then folds, from one seeded stream.
  perms <- NULL
  folds <- NULL
  if (n_permutations > 0L || !is.null(n_folds)) {
    restore <- .indri_use_seed(seed)
    if (n_permutations > 0L)
      perms <- vapply(seq_len(n_permutations),
                      function(i) .indri_mgp_permutation(N, strata),
                      integer(N))
    if (!is.null(n_folds))
      folds <- if (n_folds == N) seq_len(N) else
        sample(rep_len(seq_len(n_folds), N))
    restore()
  }
  run <- function(n, f) {
    if (cores > 1L && .Platform$OS.type != "windows") {
      parallel::mclapply(seq_len(n), f, mc.cores = cores)
    } else {
      lapply(seq_len(n), f)
    }
  }
  check <- function(res, what) {
    failed <- vapply(res, inherits, logical(1), "try-error")
    if (any(failed))
      stop("A ", what, " failed: ", as.character(res[[which(failed)[1]]]),
           call. = FALSE)
    res
  }

  permuted <- NULL
  if (n_permutations > 0L) {
    # Removing the trait directions of earlier dimensions is a product on
    # the right, so it applies to each permuted association matrix as is.
    Q <- core$Q
    permute <- function(i) {
      Mp <- core$cfac * .indri_gwas_rotate(core$U, Y[perms[, i], , drop = FALSE])
      if (!is.null(core$R)) Mp <- Mp %*% core$R
      .Call(C_indri_mgp_values, Mp, Q, as.integer(keep_dims))
    }
    permuted <- do.call(rbind, check(run(n_permutations, permute), "permutation"))
    permuted <- matrix(permuted, n_permutations, nd,
                       dimnames = list(NULL, dim_names))
    obs <- lambda[keep_dims]
    count <- colSums(permuted >= rep(obs, each = n_permutations) *
                       (1 - 1e-12), na.rm = TRUE)
    dims$p_value <- (1 + count) / (n_permutations + 1)
  }

  if (!is.null(n_folds)) {
    predict_fold <- function(f) {
      te <- which(folds == f)
      tr <- which(folds != f)
      Ztr <- Zk[tr, , drop = FALSE]
      Ytr <- Y[tr, , drop = FALSE]
      mz <- colMeans(Ztr)
      my <- colMeans(Ytr)
      Ztr <- sweep(Ztr, 2L, mz)
      Ytr <- sweep(Ytr, 2L, my)
      cf <- .indri_mgp_core(Ztr, Ytr, approach, n_components, ridge,
                            n_components_Y)
      k <- min(nd, length(cf$values))
      pred <- obs <- matrix(NA_real_, length(te), nd)
      if (k > 0L) {
        idx <- seq_len(k)
        s <- sign(colSums(cf$b[, idx, drop = FALSE] * b[, idx, drop = FALSE]))
        s[s == 0] <- 1
        af <- sweep(cf$a[, idx, drop = FALSE], 2L, s, "*")
        bf <- sweep(cf$b[, idx, drop = FALSE], 2L, s, "*")
        za <- Ztr %*% af
        slope <- colSums(za * (Ytr %*% bf)) / colSums(za^2)
        zte <- sweep(Zk[te, , drop = FALSE], 2L, mz)
        yte <- sweep(Y[te, , drop = FALSE], 2L, my)
        pred[, idx] <- sweep(zte %*% af, 2L, slope, "*")
        obs[, idx] <- yte %*% bf
      }
      list(te = te, pred = pred, obs = obs)
    }
    res <- check(run(n_folds, predict_fold), "cross-validation fold")
    pred <- obs <- matrix(NA_real_, N, nd)
    for (x in res) {
      pred[x$te, ] <- x$pred
      obs[x$te, ] <- x$obs
    }
    ss <- colSums(sweep(obs, 2L, colMeans(obs, na.rm = TRUE))^2, na.rm = TRUE)
    dims$r2_cv <- 1 - colSums((obs - pred)^2, na.rm = TRUE) / ss
  }
  rownames(dims) <- NULL

  out <- list(dims = dims, b = b, a = a, d = d,
              scores_genetic = Za, scores_phenotypic = Yb,
              G_markers = G_markers,
              n_components = core$K,
              component_variance = core$component_variance,
              ridge = ridge, df = df, y_sd = y_sd,
              permuted_values = permuted,
              n_permutations = n_permutations,
              cv = if (is.null(n_folds)) NULL else
                if (n_folds == N) "loo" else n_folds,
              relatedness = !is.null(A), snp_info = snp_info,
              approach = approach, dominance = dominance, traits = traits,
              n_individuals = N, call = call)
  structure(out, class = "indri_mgp")
}

# One fit of the paper's SVD, on columns already centred (or residualised).
# Z = Uz diag(dz) Vz' (thin SVD, K retained components); then every
# association matrix is Vz diag(cfac) Uz' Y [R], whose singular values and
# right vectors are those of the K x P matrix diag(cfac) Uz' Y [R]. Returns
# the singular values, `a` (columns of Z by dimensions) and `b`, and what the
# permutations need to recompute the singular values (U, cfac, R).
.indri_mgp_core <- function(Z, Y, approach, n_components = NULL, ridge = NULL,
                            n_components_Y = NULL) {
  s <- svd(Z)
  d_all <- s$d
  tol <- max(dim(Z)) * .Machine$double.eps * max(d_all, 0)
  K <- sum(d_all > tol)
  if (K == 0L) stop("The genotype scores have no variation.", call. = FALSE)
  if (!is.null(n_components) && approach != "covariance")
    K <- min(K, n_components)
  idx <- seq_len(K)
  U <- s$u[, idx, drop = FALSE]
  V <- s$v[, idx, drop = FALSE]
  d <- d_all[idx]
  g <- if (is.null(ridge)) 0 else ridge
  cfac <- switch(approach,
                 effect = d / (d^2 + g),
                 variance = , heritability = d / sqrt(d^2 + g),
                 covariance = d)
  afac <- switch(approach,
                 effect = , covariance = rep(1, K),
                 variance = , heritability = 1 / sqrt(d^2 + g))
  R <- NULL
  if (approach == "heritability") {
    sy <- svd(Y)
    ty <- max(dim(Y)) * .Machine$double.eps * max(sy$d, 0)
    m <- sum(sy$d > ty)
    if (!is.null(n_components_Y)) m <- min(m, n_components_Y)
    if (m == 0L) stop("`Y` has no variation.", call. = FALSE)
    Vy <- sy$v[, seq_len(m), drop = FALSE]
    R <- Vy %*% (t(Vy) / sy$d[seq_len(m)])
  }
  Mx <- cfac * crossprod(U, Y)
  if (!is.null(R)) Mx <- Mx %*% R
  sv <- svd(Mx)
  tv <- max(dim(Mx)) * .Machine$double.eps * max(sv$d, 0)
  r <- sum(sv$d > tv)
  if (!is.null(R)) r <- min(r, ncol(R))
  rd <- seq_len(r)
  Pm <- sv$u[, rd, drop = FALSE]
  Q <- sv$v[, rd, drop = FALSE]
  b <- if (is.null(R)) Q else R %*% Q
  a <- V %*% (afac * Pm)
  # Sign: the largest phenotypic coefficient of each dimension is positive.
  for (k in rd) {
    j <- which.max(abs(b[, k]))
    if (b[j, k] < 0) {
      b[, k] <- -b[, k]
      a[, k] <- -a[, k]
    }
  }
  list(values = sv$d[rd], a = a, b = b, U = U, cfac = cfac, R = R,
       Q = sv$v[, rd, drop = FALSE], K = K,
       component_variance = sum(d^2) / sum(d_all^2))
}

.indri_mgp_permutation <- function(N, strata) {
  if (is.null(strata)) return(sample.int(N))
  o <- seq_len(N)
  for (idx in split(seq_len(N), strata)) {
    if (length(idx) > 1L) o[idx] <- idx[sample.int(length(idx))]
  }
  o
}

.indri_mgp_folds_arg <- function(cv, N) {
  if (is.null(cv)) return(NULL)
  if (identical(cv, "loo")) return(N)
  if (!is.numeric(cv) || length(cv) != 1L || !is.finite(cv) || cv < 2 ||
      cv != round(cv) || cv > N)
    stop("`cv` must be NULL, \"loo\", or a whole number of folds between 2 ",
         "and the number of individuals.", call. = FALSE)
  as.integer(cv)
}

# ---------------------------------------------------------------------------
# Methods.

#' @export
print.indri_mgp <- function(x, n = 6L, ...) {
  cat("<indri multivariate genotype-phenotype map>\n")
  cat("  approach:      ", x$approach, " (",
      switch(x$approach, effect = "genetic effect",
             variance = "genetic variance, reduced-rank regression",
             heritability = "heritability, canonical correlation",
             covariance = "covariance, partial least squares"), ")\n", sep = "")
  cat("  individuals:   ", x$n_individuals,
      if (x$relatedness) " (generalised least squares on A)", "\n", sep = "")
  cat("  traits:        ", length(x$traits),
      if (!is.null(x$y_sd)) " (standardised)", "\n", sep = "")
  cat("  SNPs:          ", nrow(x$a),
      if (x$dominance) " (additive and dominance)", "\n", sep = "")
  if (x$approach != "covariance")
    cat("  components:    ", x$n_components, " (",
        round(100 * x$component_variance, 1), "% of the genotype variation)",
        if (!is.null(x$ridge)) paste0(", ridge ", signif(x$ridge, 3)), "\n",
        sep = "")
  if (x$n_permutations > 0L)
    cat("  permutations:  ", x$n_permutations, " (sequential)\n", sep = "")
  if (!is.null(x$cv))
    cat("  cross-validation: ",
        if (identical(x$cv, "loo")) "leave-one-out" else paste(x$cv, "folds"),
        "\n", sep = "")
  cat("\n")
  show <- utils::head(x$dims, n)
  num <- vapply(show, is.double, logical(1))
  show[num] <- lapply(show[num], signif, 3)
  print(show, row.names = FALSE)
  if (nrow(x$dims) > n) cat("  ... ", nrow(x$dims) - n, " more dimensions\n",
                            sep = "")
  invisible(x)
}

#' @export
summary.indri_mgp <- function(object, ...) {
  object$dims
}

#' Plot a multivariate genotype-phenotype map
#'
#' Plots dimensions from an [indri_mgp()] object using `ggplot2` and returns a
#' `ggplot` object that can be printed, saved, or modified.
#'
#' @param x An `indri_mgp` object returned by [indri_mgp()].
#' @param type `"scree"` (fraction of association per dimension),
#'   `"phenotypic"` (trait coefficients `b` faceted by dimension), or
#'   `"genetic"` (SNP coefficients along the genome, including dominance when
#'   present, faceted by dimension).
#' @param dims Integer vector of dimensions to plot for `"phenotypic"` and
#'   `"genetic"`.
#' @param ... Unused.
#' @return A `ggplot` object.
#' @details When `snp_info` contains `chrom`, the genetic plot orders
#'   chromosomes end to end using `pos`, `cM`, `bp`, or within-chromosome order
#'   (whichever is available first); otherwise SNPs are plotted in column
#'   order.
#' @export
plot.indri_mgp <- function(x, type = c("scree", "phenotypic", "genetic"),
                           dims = seq_len(min(3L, nrow(x$dims))), ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Plotting an indri_mgp fit needs ggplot2: ",
         "install.packages(\"ggplot2\").", call. = FALSE)
  type <- match.arg(type)
  aes <- ggplot2::aes
  theme <- ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold", hjust = 0))
  if (type == "scree") {
    return(ggplot2::ggplot(x$dims, aes(x = .data$dim, y = .data$fraction)) +
             ggplot2::geom_line(colour = "grey50") +
             ggplot2::geom_point(size = 2.2) +
             ggplot2::scale_x_continuous(breaks = x$dims$dim) +
             ggplot2::scale_y_continuous(limits = c(0, NA)) +
             ggplot2::labs(x = "dimension", y = "fraction of the association") +
             theme)
  }
  dims <- dims[dims <= nrow(x$dims)]
  if (!length(dims)) stop("No such dimension.", call. = FALSE)
  panel <- factor(paste("dimension", dims), levels = paste("dimension", dims))

  if (type == "phenotypic") {
    traits <- rownames(x$b)
    data <- data.frame(trait = factor(rep(traits, length(dims)), levels = traits),
                       dim = rep(panel, each = length(traits)),
                       value = c(x$b[, dims]))
    return(ggplot2::ggplot(data, aes(x = .data$trait, y = .data$value)) +
             ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
             ggplot2::geom_segment(aes(xend = .data$trait, y = 0,
                                       yend = .data$value), linewidth = 0.9) +
             ggplot2::geom_point(size = 2.2) +
             ggplot2::facet_wrap(~dim, ncol = 1, scales = "free_y") +
             ggplot2::labs(x = NULL, y = "phenotypic coefficient") +
             theme +
             ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(),
                            axis.text.x = ggplot2::element_text(angle = 45,
                                                                hjust = 1)))
  }

  info <- x$snp_info
  snps <- rownames(x$a)
  pos_col <- intersect(c("pos", "cM", "bp"), names(info))
  where <- if (!is.null(info$chrom)) {
    pos <- if (length(pos_col)) as.numeric(info[[pos_col[1]]]) else
      stats::ave(seq_along(snps), info$chrom, FUN = seq_along)
    .indri_gwas_positions(data.frame(chrom = info$chrom, pos = pos), snps)
  } else {
    .indri_gwas_positions(NULL, snps)
  }
  parts <- list(additive = x$a)
  if (!is.null(x$d)) parts$dominance <- x$d
  data <- do.call(rbind, lapply(names(parts), function(effect)
    do.call(rbind, lapply(seq_along(dims), function(j)
      data.frame(where, dim = panel[j], effect = effect,
                 value = parts[[effect]][, dims[j]])))))
  data <- data[!is.na(data$value) & !is.na(data$x), , drop = FALSE]
  data$group <- interaction(data$effect, data$chrom, drop = TRUE)
  plot <- ggplot2::ggplot(data, aes(x = .data$x, y = .data$value,
                                    colour = .data$effect,
                                    group = .data$group)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
    ggplot2::geom_line(linewidth = 0.5) +
    ggplot2::scale_colour_manual(values = c(additive = "#3b6fb6",
                                            dominance = "#c0392b"),
                                 name = NULL) +
    ggplot2::facet_wrap(~dim, ncol = 1, scales = "free_y") +
    ggplot2::labs(x = NULL, y = "genetic coefficient") +
    theme +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(),
                   legend.position = "top")
  if (!all(is.na(where$chrom))) {
    ticks <- tapply(where$x, where$chrom, mean)
    ticks <- ticks[order(suppressWarnings(as.numeric(names(ticks))))]
    starts <- tapply(where$x, where$chrom, min)
    plot <- plot +
      ggplot2::geom_vline(xintercept = sort(unname(starts))[-1],
                          colour = "grey88") +
      ggplot2::scale_x_continuous(breaks = unname(ticks),
                                  labels = names(ticks))
  }
  plot
}
