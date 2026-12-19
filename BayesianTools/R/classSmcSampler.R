# S3 Functions for class 'smcSampler'



#' @rdname getSample
#' @author Florian Hartig
#' @export
getSample.smcSampler <- function(sampler, parametersOnly = T, coda = F, start = "autoburnin", end = NULL, thin = 1, numSamples = NULL, whichParameters = NULL, reportDiagnostics = FALSE, ...){
  selectSample(getSampleChains(sampler, parametersOnly), coda = coda, start = start, end = end, thin = thin, numSamples = numSamples, whichParameters = whichParameters, reportDiagnostics = reportDiagnostics)
}

#' @rdname summary.mcmcSampler
#' @order 3
#' @method summary smcSampler
#' @export
summary.smcSampler<- function(object, printCorrelation = FALSE, ...){
  printSummary(summaryValues(object, ...), printCorrelation = isTRUE(printCorrelation)) # fixes #127
}

#' @rdname plot.mcmcSampler
#' @order 3
#' @method plot smcSampler
#' @export
plot.smcSampler<- function(x, ...){
  marginalPlot(x, ...)
}

#' @rdname print.mcmcSampler
#' @order 3
#' @method print smcSampler
#' @export
print.smcSampler <- function(x, ...){
  cat("smcSampler - you can use the following methods to summarize, plot or reduce this class:\n")
  print(methods(class ="smcSampler"))
}


