# S3 Functions for class 'smcSampler'



#' @rdname getSample
#' @author Florian Hartig
#' @export
getSample.smcSampler <- function(sampler, parametersOnly = T, coda = F, start = "autoburnin", end = NULL, thin = 1, numSamples = NULL, whichParameters = NULL, reportDiagnostics = FALSE, ...){
  selectSample(getSampleChains(sampler, parametersOnly), coda = coda, start = start, end = end, thin = thin, numSamples = numSamples, whichParameters = whichParameters, reportDiagnostics = reportDiagnostics)
}

#' Summary for class 'smcSampler'
#' @description Prints a summary of the output of an SMC run (smcSampler or smcSamplerList): the number of runs and particles, the log marginal likelihood estimate, runtime, a table with the MAP, median and 95% credible interval of each parameter, and the DIC. The values are also returned invisibly.
#' @param object object of class smcSampler or smcSamplerList
#' @param printCorrelation if TRUE, prints the correlations between parameters
#' @param ... further arguments passed to \code{\link{getSample}}
#' @details Rejection rate, effective sample size and Gelman-Rubin diagnostics are not reported, because they require MCMC chains.
#' @return Invisibly, a list with the elements sampler, chains (number of SMC runs), iterations (tempering steps of the first run), particles (per run), logZ (log marginal likelihood per run), runtime (in seconds), parameters (matrix with the columns MAP, 2.5%, median and 97.5%), DIC and correlations, see \code{\link{summary.mcmcSampler}}.
#' @author Florian Hartig
#' @method summary smcSampler
#' @seealso \code{\link{smcSampler}}, \code{\link{getSample}}
#' @export
summary.smcSampler<- function(object, printCorrelation = FALSE, ...){
  printSummary(summaryValues(object, ...), printCorrelation = isTRUE(printCorrelation)) # fixes #127
}

#' Plots of smcSampler output
#' 
#' @description Plots the marginal posterior distribution of each parameter of an SMC run (smcSampler or smcSamplerList), together with the prior, using marginalPlot().
#' @param x object of class smcSampler or smcSamplerList
#' @param ... additional options passed to \code{\link{marginalPlot}}
#' @method plot smcSampler
#' @export
#' 
plot.smcSampler<- function(x, ...){
  marginalPlot(x, ...)
}

#' Print of smcSampler output
#' @description Prints the class of an smcSampler or smcSamplerList and the methods available for it, e.g. to summarize or plot it. For a summary of the results, use \code{\link{summary.smcSampler}}.
#' @param x object of class smcSampler or smcSamplerList
#' @param ... not used
#' @author Florian Hartig
#' @method print smcSampler
#' @export
print.smcSampler <- function(x, ...){
  cat("smcSampler - you can use the following methods to summarize, plot or reduce this class:\n")
  print(methods(class ="smcSampler"))
}


