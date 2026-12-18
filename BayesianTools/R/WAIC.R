# TODO - implement WAIC as AIC, can look at https://github.com/jrnold/mcmcStats/blob/master/R/waic.R, check against http://finzi.psych.upenn.edu/library/blmeco/html/WAIC.html, https://cran.r-project.org/web/packages/loo/index.html, http://stats.stackexchange.com/questions/173128/watanabe-akaike-widely-applicable-information-criterion-waic-using-pymc


#' Calculates the WAIC 
#' @author Florian Hartig
#' @param bayesianOutput an object of class BayesianOutput. Must implement a log-likelihood density function that can return point-wise log-likelihood values ("sum" argument).
#' @param numSamples the number of samples to calculate the WAIC
#' @param ... optional values passed on to \code{\link{getSample}}. By default, the burn-in of runMCMC output without burnin setting is discarded (start = "autoburnin"), see section "Burn-in and iteration labels" in \code{\link{getSample}}.
#' @note The function requires that the likelihood passed on to BayesianSetup contains the option sum = TRUE/FALSE, with default TRUE. With sum = FALSE, the likelihood for each data point must be returned. For a matrix of parameter vectors (one per row), the density of the likelihood object then returns a matrix with one row per observation and one column per parameter vector; a likelihood for parallel = "external" must return this orientation (see \code{\link{createLikelihood}}). 
#' @details
#'
#'
#' The WAIC is constructed as
#' \deqn{WAIC = -2 * (lppd - p_{WAIC})}
#'
#' The lppd (log pointwise predictive density), defined in Gelman et al., 2013, eq. 4 as
#' 
#' \deqn{lppd = \sum_{i=1}^n \log \left(\frac{1}{S} \sum_{s=1}^S p(y_i | \theta^s)\right)}
#' 
#'
#' The value of \eqn{p_WAIC} can be calculated in two ways. WAIC() returns a list with both results (WAIC1, WAIC2), the lppd and both penalties (pWAIC1, pWAIC2).
#'
#' Method 1 is defined as,
#' \deqn{p_{WAIC1} = 2 \sum_{i=1}^{n} (\log (\frac{1}{S} \sum_{s=1}^{S} p(y_i | \theta^s)) - \frac{1}{S} \sum_{s = 1}^{S} \log p(y_i | \theta^s))}
#' Method 2 is defined as,
#' \deqn{p_{WAIC2} = \sum_{i=1}^{n} V_{s=1}^{S} (\log p(y_i | \theta^s))}
#' where  \eqn{V_{s=1}^{S}} is the sample variance.
#' 
#' @references
#' 
#' Gelman, Andrew and Jessica Hwang and Aki Vehtari (2013), "Understanding Predictive Information Criteria for Bayesian Models," \doi{10.48550/arXiv.1307.5928}.
#'
#' Watanabe, S. (2010). "Asymptotic Equivalence of Bayes Cross Validation and Widely Applicable Information Criterion in Singular Learning Theory", Journal of Machine Learning Research, \url{https://www.jmlr.org/papers/v11/watanabe10a.html}.
#' @example /inst/examples/WAICHelp.R
#' @seealso \code{\link{DIC}}, \code{\link{MAP}}, \code{\link{marginalLikelihood}}
#' @export
WAIC <- function(bayesianOutput, numSamples = 1000, ...){

  x = getSample(bayesianOutput, parametersOnly = F,  ...)
  
  setup <- getSetup(bayesianOutput)
  if (!isTRUE(setup$pwLikelihood))
    stop("WAIC can only be applied if the likelihood density can be returned point-wise ('sum' argument, see examples).")
  nPars = setup$numPars
  llDensity <- setup$likelihood$density

  # x = getSample(bayesianOutput, parametersOnly = F)  
  
  i <- sample.int(nrow(x),numSamples,replace=TRUE) # should replace really be true?

  # Calculating log pointwise posterior predictive density, see Gelman et al., 2013, eq. 4
  # This is simply the mean likelihood of the posterior samples 
  
  pw <- llDensity(x[i, 1:nPars, drop = FALSE], sum = F) # drop = FALSE for one parameter (#294)
  if (is.null(dim(pw))) pw <- matrix(pw, ncol = numSamples) # a single observation or a single sample
  if (ncol(pw) != numSamples) stop("WAIC(): the point-wise likelihood (sum = FALSE) returned a ", nrow(pw), " x ", ncol(pw), " matrix for ", numSamples, " parameter vector(s); expected one row per observation and one column per parameter vector.", call. = FALSE) # #344
  pointWiseLikelihood = t(pw)
  
  lppd <- sum(apply(pointWiseLikelihood, 2, logSumExp, mean = T))

  # Calculating pWAIC options

  pWAIC1 <- 2 * sum(apply(pointWiseLikelihood, 2, function(y) logSumExp(y, mean = T) - mean(y)) )

  pWAIC2 <- sum(apply(pointWiseLikelihood, 2, var))
  out = list ( WAIC1 = -2 * (lppd - pWAIC1), WAIC2 = -2 * (lppd - pWAIC2),  lppd = lppd, pWAIC1 = pWAIC1, pWAIC2 = pWAIC2)
  return(out)
}