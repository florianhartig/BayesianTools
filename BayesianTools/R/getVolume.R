#' Estimate the volume of a posterior sample
#' @description Estimates the volume of a posterior sample, i.e. how widely it spreads in parameter space, by the determinant of its covariance matrix (generalized variance), and optionally the same for a sample from the prior. Comparing the two shows how much the data reduce parameter uncertainty.
#' @author Florian Hartig
#' @param sampler sampler output (bayesianOutput) or any other object for which \code{\link{getSample}} is implemented, e.g. a matrix with samples as rows and parameters as columns; prior = TRUE needs sampler output
#' @param prior logical; if TRUE, the volume of 5000 draws from the prior is also calculated
#' @param method method for volume estimation. Currently, the only option is "MVN"
#' @param ... additional parameters to pass on to the \code{\link{getSample}}. By default, the burn-in of runMCMC output without burnin setting is discarded (start = "autoburnin"), see section "Burn-in and iteration labels" in \code{\link{getSample}}.
#' @details The volume can be used to compare the parameter uncertainty between prior and posterior, or between calibrations with different data. With method "MVN", the square root of the returned determinant is proportional to the volume of the probability ellipsoids of a multivariate normal approximation of the sample.
#' 
#' @return a single number, the determinant of the covariance matrix of the sample (generalized variance), see details; if prior = TRUE, a list with priorVol and postVol
#' @seealso \code{\link{marginalPlot}} to compare prior and posterior of each parameter
#' @family sampler output
#' @example /inst/examples/getVolume.R
#' @export
getVolume <- function(sampler, prior = F, method = "MVN", ...){
    
    x = getSample(sampler, ...)
    
    if(method == "MVN"){
      nPars = ncol(x)
      postVol = det(cov(x))
    }else stop("BayesianTools: unknown method argument in getVolume")
      
    if(prior == T){
      x = getSetup(sampler)$prior$sampler(5000)
      whichParameters = getWhichParameters(...)
      if(!is.null(whichParameters)){ # prior volume of the same parameters
        colnames(x) = getSetup(sampler)$names
        x = x[, whichParameters, drop = FALSE]
      }
      
      if(method == "MVN"){
        nPars = ncol(x)
        priorVol = det(cov(x))
      }else stop("BayesianTools: unknown method argument in getVolume")
      return(list(priorVol = priorVol, postVol = postVol))
    }else return(postVol)
}