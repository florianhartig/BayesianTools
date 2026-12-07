# S3 Functions for class 'smcSampler'



#' @rdname getSample
#' @author Florian Hartig
#' @export
getSample.smcSampler <- function(sampler, parametersOnly = T, coda = F, start = 1, end = NULL, thin = 1, numSamples = NULL, whichParameters = NULL, reportDiagnostics = FALSE, ...){
  selectSample(getSampleChains(sampler, parametersOnly), coda = coda, start = start, end = end, thin = thin, numSamples = numSamples, whichParameters = whichParameters, reportDiagnostics = reportDiagnostics)
}

#' Summary for class 'smcSampler'
#' @description
#' Creates a summary table of a 'smcSampler' output
#' @param object object of class smcSampler or smcSamplerList
#' @param ... additional parameters
#' @author Florian Hartig
#' @method summary smcSampler
#' @export
summary.smcSampler<- function(object, ...){
  sampler <- object
  print("SMC sampler output")
  summary(getSample(sampler, ...))
}

#' Plots of smcSampler output
#' 
#' @description Plots smcSampler output
#' @param x object of class mcmcSampler or mcmcSamplerList
#' @param ... additional options passed to tracePlot
#' @method plot smcSampler
#' @export
#' 
plot.smcSampler<- function(x, ...){
  marginalPlot(x, ...)
}

#' Print of smcSampler output
#' @description
#' Print smcSampler output
#' @param x object of class mcmcSampler or mcmcSamplerList
#' @param ... additional options 
#' @author Florian Hartig
#' @method print smcSampler
#' @export
print.smcSampler <- function(x, ...){
  print("smcSampler - you can use the following methods to summarize, plot or reduce this class:")
  print(methods(class ="smcSampler"))
}


