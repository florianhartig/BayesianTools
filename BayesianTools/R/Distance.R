#' Calculate the distance between two samples
#'
#' @description Calculates a distance between two samples, for example between the output of a sampler and a reference sample, to assess how well a sampler approximates the target distribution.
#'
#' @param sample1 a matrix or data.frame (rows = draws, columns = parameters). For distances that are not symmetric, this is the sample from the target (reference) distribution.
#' @param sample2 a matrix or data.frame with the same columns, the sample to be compared with sample1.
#' @param type the distance, see details. Default "D".
#'
#' @details The following distances are implemented:
#'
#' "KL": symmetric Kullback-Leibler distance, estimated with k-nearest neighbours by \code{FNN::KL.dist} (requires the package FNN). The value is the mean of the estimates for k = 1, ..., 10 neighbours. It is infinite (with a warning) if rows are repeated, as in MCMC output with rejected steps; remove them with unique(). For finite samples, large distances are underestimated.
#'
#' "BH": Bhattacharyya distance between multivariate normal approximations of both samples (the formula follows the function bhattacharyya.dist in the package fpc). "BHs" returns its two components separately: the part due to the difference of the means and the part due to the difference of the covariances.
#'
#' "D": normalized Euclidean distance between the means and standard deviations of the marginal distributions, eq. 10 in Laloy and Vrugt (2012), also used in Speich et al. (2021). Not symmetric; sample1 is the reference.
#'
#' @return the distance (for "BHs" a vector with two values)
#'
#' @seealso \code{\link{smcSampler}}, whose argument diagnostics can use this function to follow a run
#'
#' @references Laloy, E., & Vrugt, J. A. (2012). High-dimensional posterior exploration of hydrologic models using multiple-try DREAM(ZS) and high-performance computing. Water Resources Research, 48, W01526. \doi{10.1029/2011WR010608}
#'
#' Speich, M., Dormann, C. F., & Hartig, F. (2021). Sequential Monte-Carlo algorithms for Bayesian model calibration - A review and method comparison. Ecological Modelling, 455, 109608. \doi{10.1016/j.ecolmodel.2021.109608}
#'
#' @example /inst/examples/getSampleDistanceHelp.R
#' @family diagnostics
#' @author Florian Hartig
#' @export
getSampleDistance <- function(sample1, sample2, type = c("D", "KL", "BH", "BHs")){

  type <- match.arg(type)
  if(inherits(sample1, "bayesianOutput") || inherits(sample2, "bayesianOutput")) stop("getSampleDistance needs matrices; use getSample() to extract them from sampler output")

  sample1 <- as.matrix(sample1)
  sample2 <- as.matrix(sample2)
  if(ncol(sample1) != ncol(sample2)) stop("getSampleDistance: sample1 and sample2 must have the same number of columns")

  if(type == "KL"){
    if(!requireNamespace("FNN", quietly = TRUE)) stop("getSampleDistance: type = 'KL' requires the package FNN")
    out <- mean(FNN::KL.dist(sample1, sample2, k = 10))
    if(!is.finite(out)) warning("getSampleDistance: the KL distance is not finite because the samples contain repeated rows (within or between the samples), e.g. from rejected MCMC steps; use unique() on the samples")

  } else if(type %in% c("BH", "BHs")){
    Sigma1 <- stats::cov(sample1)
    Sigma2 <- stats::cov(sample2)
    aggregatesigma <- (Sigma1 + Sigma2) / 2
    # the tolerance avoids errors in solve() for very small covariances
    d1 <- stats::mahalanobis(colMeans(sample1), colMeans(sample2), aggregatesigma, tol = .Machine$double.xmin) / 8
    logDet <- function(S) as.numeric(determinant(S, logarithm = TRUE)$modulus) # det() underflows in high dimensions
    d2 <- (logDet(aggregatesigma) - (logDet(Sigma1) + logDet(Sigma2)) / 2) / 2
    out <- if(type == "BH") d1 + d2 else c(d1, d2)

  } else if(type == "D"){
    sd1 <- apply(sample1, 2, stats::sd)
    sd2 <- apply(sample2, 2, stats::sd)
    dev <- sum(((colMeans(sample1) - colMeans(sample2)) / sd1)^2 + ((sd1 - sd2) / sd1)^2)
    out <- sqrt(dev / (2 * ncol(sample1)))
  }

  return(out)
}
