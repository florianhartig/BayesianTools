# S3 Functions for class 'smcSampler'



#' @rdname getSample
#' @author Florian Hartig
#' @export
getSample.smcSampler <- function(sampler, parametersOnly = T, coda = F, start = "autoburnin", end = NULL, thin = 1, numSamples = NULL, whichParameters = NULL, reportDiagnostics = FALSE, ...){
  selectSample(getSampleChains(sampler, parametersOnly), coda = coda, start = start, end = end, thin = thin, numSamples = numSamples, whichParameters = whichParameters, reportDiagnostics = reportDiagnostics)
}

#' Summary for class 'smcSampler'
#' @description
#' Creates a summary table of a 'smcSampler' output, with the same parameter table as \code{\link{summary.mcmcSampler}}
#' @param object object of class smcSampler or smcSamplerList
#' @param printCorrelation if set to TRUE, prints correlation among particles
#' @param ... further arguments passed to \code{\link{getSample}}
#' @details Rejection rate, effective sample size and Gelman-Rubin diagnostics are not reported, because they require MCMC chains.
#' @return Invisibly, a list with the elements sampler, chains (number of SMC runs), iterations (tempering steps of the first run), particles (per run), logZ (log marginal likelihood per run), runtime (in seconds), parameters (matrix with the columns MAP, 2.5%, median and 97.5%), DIC and correlations, see \code{\link{summary.mcmcSampler}}.
#' @author Florian Hartig
#' @method summary smcSampler
#' @export
summary.smcSampler<- function(object, printCorrelation = FALSE, ...){
  printSummary(summaryValues(object, ...), printCorrelation = isTRUE(printCorrelation)) # fixes #127
}

#' Plots of smcSampler output
#' 
#' @description Plots smcSampler output
#' @param x object of class smcSampler or smcSamplerList
#' @param ... additional options passed to marginalPlot
#' @method plot smcSampler
#' @export
#' 
plot.smcSampler<- function(x, ...){
  marginalPlot(x, ...)
}

#' Print of smcSampler output
#' @description
#' Print smcSampler output
#' @param x object of class smcSampler or smcSamplerList
#' @param ... additional options 
#' @author Florian Hartig
#' @method print smcSampler
#' @export
print.smcSampler <- function(x, ...){
  cat("smcSampler - you can use the following methods to summarize, plot or reduce this class:\n")
  print(methods(class ="smcSampler"))
}


