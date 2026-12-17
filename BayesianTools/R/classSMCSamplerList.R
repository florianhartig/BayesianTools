
#' Convenience function to create an object of class SMCSamplerList from a list of SMC samplers
#' @description Combines several separately run SMC outputs (smcSampler objects) into one smcSamplerList, so that they can be summarized and plotted together.
#' @author Florian Hartig
#' @param ... smcSampler objects, given as separate arguments (not as a list)
#' @return a list of class smcSamplerList with objects of smcSampler
#' @examples
#' ll <- generateTestDensityMultiNormal(sigma = "no correlation")
#' bayesianSetup <- createBayesianSetup(ll, lower = rep(-10, 3), upper = rep(10, 3))
#' settings <- list(initialParticles = 200, resamplingSteps = 3, message = FALSE)
#' out1 <- runMCMC(bayesianSetup, sampler = "SMC", settings = settings)
#' out2 <- runMCMC(bayesianSetup, sampler = "SMC", settings = settings)
#' outList <- createSmcSamplerList(out1, out2)
#' summary(outList)
#' @export
createSmcSamplerList <- function(...){
  smcList <- list(...)
  for (i in 1:length(smcList)){
    if (! ("smcSampler" %in% class(smcList[[i]])) ) stop("list objects are not of class smcSampler")
  }
  class(smcList) = c("smcSamplerList", "bayesianOutput")
  return(smcList)
}


#' @method summary smcSamplerList
#' @author Florian Hartig
#' @describeIn summary.smcSampler summary for a list of SMC samplers
#' @export
summary.smcSamplerList <- function(object, printCorrelation = FALSE, ...){
  printSummary(summaryValues(object, ...), printCorrelation = isTRUE(printCorrelation))
}

#' @method print smcSamplerList
#' @author Florian Hartig
#' @describeIn print.smcSampler print for a list of SMC samplers
#' @export
print.smcSamplerList <- function(x, ...){
  cat("smcSamplerList - you can use the following methods to summarize, plot or reduce this class:\n")
  print(methods(class ="smcSamplerList"))
}

#' @method plot smcSamplerList
#' @describeIn plot.smcSampler plot for a list of SMC samplers
#' @export
plot.smcSamplerList <- function(x, ...){
  marginalPlot(x, ...)
}

#' @rdname getSample
#' @export
getSample.smcSamplerList <- function(sampler, parametersOnly = T, coda = F, start = "autoburnin", end = NULL, thin = 1,
                                     numSamples = NULL, whichParameters = NULL, reportDiagnostics = FALSE, ...){
  selectSample(getSampleChains(sampler, parametersOnly), coda = coda, start = start, end = end, thin = thin, numSamples = numSamples, whichParameters = whichParameters, reportDiagnostics = reportDiagnostics)
}





