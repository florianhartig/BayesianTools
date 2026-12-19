# Functions for class mcmcSampler
#' @rdname getSample
#' @author Florian Hartig
#' @export
getSample.mcmcSampler <- function(sampler, parametersOnly = T, coda = F, start = "autoburnin", end = NULL, thin = 1, numSamples = NULL, whichParameters = NULL, reportDiagnostics= F, ...){
  selectSample(getSampleChains(sampler, parametersOnly), coda = coda, start = start, end = end, thin = thin, numSamples = numSamples, whichParameters = whichParameters, reportDiagnostics = reportDiagnostics)
}



#' Summary of MCMC output
#' @description Prints a summary of the output of an MCMC run (mcmcSampler or mcmcSamplerList): the number of chains and samples, rejection rate, effective sample size and runtime, a table with the MAP, median and 95% credible interval of each parameter, the DIC and the Gelman-Rubin convergence diagnostic. The values are also returned invisibly.
#' @param object object of class mcmcSampler or mcmcSamplerList
#' @param printCorrelation TRUE or FALSE, or "auto"; if TRUE, prints the correlations between parameters. The default "auto" prints them for an mcmcSamplerList, but not for a single mcmcSampler.
#' @param ... further arguments passed to \code{\link{getSample}}, e.g. start and end; they apply to all reported values, except that the rejection rate ignores the thinning arguments thin and numSamples. By default, the burn-in of runMCMC output without burnin setting is discarded (start = "autoburnin"), see section "Burn-in and iteration labels" in \code{\link{getSample}}.
#' @details For a single run of a population sampler (DE, DEzs, DREAM, DREAMzs, Twalk), Gelman-Rubin diagnostics are not reported, because the internal chains are not independent, see \code{\link{gelmanDiagnostics}}.
#'
#' The rejection rate is the proportion of recorded steps in which the chain did not move, averaged over parameters and chains. It is not available if the chain was thinned during sampling (setting thin > 1) or before \code{\link{convertCoda}}, because the recorded chain then does not show the rejected steps between recorded samples.
#' @return Invisibly, a list with the elements sampler (name), chains (number of chains), iterations (samples per chain), rows (first and last row of each chain used), recorded (list with first and last iteration of the samples used and their unit, see section "Burn-in and iteration labels" in \code{\link{getSample}}; NULL if the iterations are not known), rejectionRate, effectiveSize (mean over parameters), runtime (in seconds), parameters (matrix with the columns psrf if available, MAP, 2.5%, median and 97.5%), DIC, convergence (multivariate psrf, NA if not computed) and correlations (also returned if not printed). Values are not rounded; the printed report rounds them. Values that cannot be computed are NA, values that do not exist for the sampler type are NULL.
#' @method summary mcmcSampler
#' @author Stefan Paul
#' @export
#' @seealso \code{\link{runMCMC}}, \code{\link{getSample}}
summary.mcmcSampler <- function(object, printCorrelation = "auto", ...){
  printSummary(summaryValues(object, ...), printCorrelation = isTRUE(printCorrelation))
}

#' Prints MCMC output
#' @description Prints the class of an mcmcSampler or mcmcSamplerList and the methods available for it, e.g. to summarize or plot it. For a summary of the results, use \code{\link{summary.mcmcSampler}}.
#' @param x object of class mcmcSampler or mcmcSamplerList
#' @param ... not used
#' @method print mcmcSampler
#' @export
#' @seealso \code{\link{summary.mcmcSampler}}
print.mcmcSampler <- function(x, ...){
  cat("mcmcSampler - you can use the following methods to summarize, plot or reduce this class:\n")
  print(methods(class ="mcmcSampler"))
}



#' Plots of MCMC output
#' @description Plots the output of an MCMC run (mcmcSampler or mcmcSamplerList) as trace and density plots of each parameter, using tracePlot().
#' @param x object of class mcmcSampler or mcmcSamplerList
#' @param ... additional options passed to \code{\link{tracePlot}}
#' @method plot mcmcSampler
#' @author Florian Hartig
#' @export
#' @seealso \code{\link{tracePlot}}, \code{\link{marginalPlot}}
plot.mcmcSampler <- function(x, ...){
  tracePlot(x, ...)
}

# runtime of a run; objects of older versions stored it in settings (#152)
getRuntime <- function(sampler){
  if(!is.null(sampler$info$runtime)) sampler$info$runtime else sampler$settings$runtime
}
