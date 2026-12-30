#' indri: scalable additive genetic covariance estimation
#'
#' Fits a multivariate animal model on overlapping trait subsets and reassembles
#' the subset estimates into a single positive semi-definite additive genetic
#' covariance matrix. See [fit_G()] for the main interface and
#' `DEVELOPMENT.md` in the repository for details on the estimator, engine
#' contract, and default settings.
#'
#' @references
#' Meyer, H. V., Casale, F. P., Stegle, O., and Birney, E. (2018). LiMMBo:
#' a simple, scalable approach for linear mixed models in high-dimensional
#' genetic association studies. bioRxiv, preprint.
#' \doi{10.1101/255497}
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom stats optim sd
#' @importFrom utils modifyList
#' @useDynLib indri, .registration = TRUE, .fixes = "C_"
NULL

# The ggplot2 data pronoun in plot.indri_gwas().
utils::globalVariables(".data")
