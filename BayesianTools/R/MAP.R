#' Maximum a posteriori (MAP) estimate from sampler output
#' @description Returns the parameter values with the highest posterior density found in the output of an MCMC or SMC sampler (the maximum a posteriori estimate, MAP), together with their log posterior, log likelihood and log prior.
#' @author Florian Hartig
#' @param bayesianOutput an object of class bayesianOutput, i.e. an mcmcSampler, smcSampler, mcmcSamplerList or smcSamplerList
#' @param start first row of each chain to search, see \code{\link{getSample}}. The default 1 searches all rows: unlike other estimates, the maximum is not distorted by burn-in samples, and a subset can never give a higher posterior. Thus MAP() does not use the default start = "autoburnin" of \code{\link{getSample}} (see section "Burn-in and iteration labels" there).
#' @param ... optional values passed on to \code{\link{getSample}}, e.g. end and whichParameters
#' @details Currently, this function simply returns the parameter combination with the highest posterior in the chain. A more refined option would be to take the MCMC sample and do additional calculations, e.g. use an optimizer, a kernel density estimator, or some other tool to search / interpolate around the best value in the chain.
#' @return A list with parametersMAP (parameter values of the sample with the highest posterior) and valuesMAP (its log posterior, log likelihood and log prior).
#' @family sampler output
#' @seealso \code{\link{WAIC}}, \code{\link{DIC}}, \code{\link{marginalLikelihood}}
#' @examples
#' ll <- generateTestDensityMultiNormal(sigma = "no correlation")
#' bayesianSetup <- createBayesianSetup(ll, lower = rep(-10, 3), upper = rep(10, 3))
#' out <- runMCMC(bayesianSetup, settings = list(iterations = 3000, message = FALSE))
#' MAP(out)
#' @export
MAP <- function(bayesianOutput, start = 1, ...){
  
  samples = getSample(bayesianOutput, parametersOnly = F, start = start, ...)
  
  nPars <- ncol(samples) - 3 # not setup$numPars, so that whichParameters works
  
  best = which.max(samples[,nPars + 1])
  if (length(best) == 0){ # all posterior values NA, e.g. convertCoda() without info
    warning("MAP: no posterior values in the sample, returning NA")
    best = NA_integer_
  }

  return(list(parametersMAP = samples[best, 1:nPars], valuesMAP = samples[best, (nPars + 1):(nPars + 3)] ))

}
  