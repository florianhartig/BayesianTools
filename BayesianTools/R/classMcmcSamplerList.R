#' Convenience function to create an object of class mcmcSamplerList from a list of mcmc samplers
#' @author Florian Hartig

#' @param mcmcList a list of objects of class mcmcSampler 
#' @description Combines a list of separately run MCMC outputs (mcmcSampler objects) into one mcmcSamplerList, so that they can be summarized, plotted and checked for convergence as independent chains, e.g. after running the chains in parallel.
#' @return Object of class "mcmcSamplerList"
#' 
#' @examples
#' ll <- generateTestDensityMultiNormal(sigma = "no correlation")
#' bayesianSetup <- createBayesianSetup(ll, lower = rep(-10, 3), upper = rep(10, 3))
#' settings <- list(iterations = 1000, message = FALSE)
#' out1 <- runMCMC(bayesianSetup, sampler = "Metropolis", settings = settings)
#' out2 <- runMCMC(bayesianSetup, sampler = "Metropolis", settings = settings)
#' outList <- createMcmcSamplerList(list(out1, out2))
#' summary(outList)
#' @export
#' 
createMcmcSamplerList <- function(mcmcList){
  # mcmcList <- list(mcmcList) -> This line didn't make any sense at all. Better would be to allow the user to simply provide several inputs without a list, but I guess the list option should be maintained, as this is convenient when scripting.
  for (i in 1:length(mcmcList)){
    if (! ("mcmcSampler" %in% class(mcmcList[[i]])) ) stop("list objects are not of class mcmcSampler")
  }
  class(mcmcList) = c("mcmcSamplerList", "bayesianOutput")
  return(mcmcList)
}

#' @author Stefan Paul
#' @method summary mcmcSamplerList
#' @describeIn summary.mcmcSampler summary for a list of MCMC samplers
#' @export
summary.mcmcSamplerList <- function(object, printCorrelation = "auto", ...){
  printSummary(summaryValues(object, ...), printCorrelation = isTRUE(printCorrelation) || identical(printCorrelation, "auto")) # fixes #279
}


#' @author Florian Hartig
#' @method print mcmcSamplerList
#' @describeIn print.mcmcSampler prints the available methods for a list of MCMC samplers
#' @export
print.mcmcSamplerList <- function(x, ...){
  cat("mcmcSamplerList - you can use the following methods to summarize, plot or reduce this class:\n")
  print(methods(class ="mcmcSamplerList"))
}

#' @method plot mcmcSamplerList
#' @describeIn plot.mcmcSampler trace plots for a list of MCMC samplers
#' @export
plot.mcmcSamplerList <- function(x, ...){
  tracePlot(x, ...)
}

#' @author Florian Hartig
#' @export
#' @rdname getSample
getSample.mcmcSamplerList <- function(sampler, parametersOnly = T, coda = F, start = "autoburnin", end = NULL, thin = 1, numSamples = NULL, whichParameters = NULL, reportDiagnostics = F, ...){
  selectSample(getSampleChains(sampler, parametersOnly), coda = coda, start = start, end = end, thin = thin, numSamples = numSamples, whichParameters = whichParameters, reportDiagnostics = reportDiagnostics)
}
