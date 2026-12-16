#' Calculate posterior volume
#' @description Estimates the volume of a posterior sample, i.e. how widely it spreads in parameter space, by the determinant of its covariance matrix (generalized variance), and optionally the same for a sample from the prior. Comparing the two shows how much the data reduce parameter uncertainty.
#' @author Florian Hartig
#' @param sampler an object of superclass bayesianOutput or any other class that has implemented the getSample function (e.g. a matrix); prior = TRUE needs sampler output (bayesianOutput)
#' @param prior logical, should prior volume be calculated?
#' @param method method for volume estimation. Currently, the only option is "MVN"
#' @param ... additional parameters to pass on to the \code{\link{getSample}}. By default, the burn-in of runMCMC output without burnin setting is discarded (start = "autoburnin"), see section "Burn-in and iteration labels" in \code{\link{getSample}}.
#' @details One potential application is the overall reduction of parametric uncertainty between different data types, or between prior and posterior.  
#' 
#' Implemented methods for volume estimation:
#' 
#' Option "MVN" - in this option, the volume is calculated as the determinant of the covariance matrix of the prior / posterior sample. 
#' 
#' @return the posterior volume; if prior = TRUE, a list with priorVol (from 5000 prior draws) and postVol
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
      
      if(method == "MVN"){
        nPars = ncol(x)
        priorVol = det(cov(x))
      }else stop("BayesianTools: unknown method argument in getVolume")
      return(list(priorVol = priorVol, postVol = postVol))
    }else return(postVol)
}