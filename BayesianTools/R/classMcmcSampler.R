# Functions for class mcmcSampler
#' @rdname getSample
#' @author Florian Hartig
#' @export
getSample.mcmcSampler <- function(sampler, parametersOnly = T, coda = F, start = "autoburnin", end = NULL, thin = 1, numSamples = NULL, whichParameters = NULL, reportDiagnostics= F, ...){
  selectSample(getSampleChains(sampler, parametersOnly), coda = coda, start = start, end = end, thin = thin, numSamples = numSamples, whichParameters = whichParameters, reportDiagnostics = reportDiagnostics)
}



#' Summaries of MCMC and SMC output
#' @description Prints a summary of the output of an MCMC run (mcmcSampler or mcmcSamplerList): the number of chains and samples, rejection rate, effective sample size and runtime, a table with the MAP, median and 95% credible interval of each parameter, the DIC and the Gelman-Rubin convergence diagnostic. For SMC output (smcSampler or smcSamplerList), it prints the number of runs and particles, the log marginal likelihood estimate, runtime, the parameter table and the DIC. The values are also returned invisibly.
#' @param object object of class mcmcSampler, mcmcSamplerList, smcSampler or smcSamplerList
#' @param printCorrelation TRUE or FALSE, or "auto"; if TRUE, prints the correlations between parameters. For MCMC output, the default "auto" prints them for an mcmcSamplerList, but not for a single mcmcSampler; for SMC output, the default is FALSE.
#' @param ... further arguments passed to \code{\link{getSample}}, e.g. start and end; they apply to all reported values, except that the rejection rate ignores the thinning arguments thin and numSamples. By default, the burn-in of runMCMC output without burnin setting is discarded (start = "autoburnin"), see section "Burn-in and iteration labels" in \code{\link{getSample}}.
#' @details For a single run of a population sampler (DE, DEzs, DREAM, DREAMzs, Twalk), Gelman-Rubin diagnostics are not reported, because the internal chains are not independent, see \code{\link{gelmanDiagnostics}}. For SMC output, rejection rate, effective sample size and Gelman-Rubin diagnostics are not reported, because they require MCMC chains. For runs with a burn-in (burnin > 0), the Gelman-Rubin diagnostics use the second half of the rows, all other values all rows, see \code{\link{gelmanDiagnostics}}.
#'
#' The rejection rate is the proportion of recorded steps in which the chain did not move, averaged over parameters and chains. It is not available if the chain was thinned during sampling (setting thin > 1, in a continued run also in an earlier part) or before \code{\link{convertCoda}}, because the recorded chain then does not show the rejected steps between recorded samples.
#' @return Invisibly, a list with the elements sampler (name), chains (number of chains), iterations (samples per chain), rows (first and last row of each chain used), recorded (list with first and last iteration of the samples used and their unit, see section "Burn-in and iteration labels" in \code{\link{getSample}}; NULL if the iterations are not known), rejectionRate, effectiveSize (mean over parameters), runtime (in seconds), parameters (matrix with the columns psrf if available, MAP, 2.5%, median and 97.5%), DIC, convergence (multivariate psrf, NA if not computed) and correlations (also returned if not printed). Values are not rounded; the printed report rounds them. Values that cannot be computed are NA, values that do not exist for the sampler type are NULL.
#'
#' For SMC output, the list has the elements sampler, chains (number of SMC runs), iterations (tempering steps of the first run), particles (per run), logZ (log marginal likelihood per run), runtime (in seconds), parameters (matrix with the columns MAP, 2.5%, median and 97.5%), DIC and correlations.
#' @method summary mcmcSampler
#' @order 1
#' @author Stefan Paul, Florian Hartig
#' @export
#' @family sampler output
#' @seealso \code{\link{runMCMC}}, \code{\link{smcSampler}}, \code{\link{getSample}}
#' @example /inst/examples/outputMethodsHelp.R
summary.mcmcSampler <- function(object, printCorrelation = "auto", ...){
  printSummary(summaryValues(object, ...), printCorrelation = isTRUE(printCorrelation))
}

#' Print methods for BayesianTools objects
#' @description Prints a short overview of an object:
#' * mcmcSampler, mcmcSamplerList, smcSampler, smcSamplerList: the class and the methods available for it, e.g. to summarize or plot it. For a summary of the results, use \code{\link{summary.mcmcSampler}}.
#' * BayesianSetup: a table with the lower and upper prior limits and the lower and upper plotting limits of each parameter.
#' * prior: a table with the lower and upper limits and the best value of each parameter.
#' * proposalGenerator: the settings of the proposal generator, see \code{\link{createProposalGenerator}}.
#' * calibrationTest: the test method, and the test statistic D and p-value of each test, see \code{\link{calibrationTest}}.
#' @param x the object to print
#' @param ... for calibrationTest, passed to \code{\link[base]{print}}; not used for the other classes
#' @return Invisibly: for sampler output, the list of available methods; for BayesianSetup and prior, the printed table (a data.frame); for calibrationTest, x; for proposalGenerator, NULL.
#' @method print mcmcSampler
#' @order 1
#' @author Florian Hartig, Maximilian Pichler
#' @export
#' @family sampler output
#' @seealso \code{\link{createBayesianSetup}}, \code{\link{createPrior}}
#' @example /inst/examples/outputMethodsHelp.R
print.mcmcSampler <- function(x, ...){
  cat("mcmcSampler - you can use the following methods to summarize, plot or reduce this class:\n")
  print(methods(class ="mcmcSampler"))
}



#' Plot MCMC and SMC output
#' @description Plots the output of an MCMC run (mcmcSampler or mcmcSamplerList) as trace and density plots of each parameter, using \code{\link{tracePlot}}, and the output of an SMC run (smcSampler or smcSamplerList) as the marginal posterior distribution of each parameter together with the prior, using \code{\link{marginalPlot}}.
#' @param x object of class mcmcSampler, mcmcSamplerList, smcSampler or smcSamplerList
#' @param ... additional options passed to \code{\link{tracePlot}} (MCMC output) or \code{\link{marginalPlot}} (SMC output)
#' @return No return value, called for side effects.
#' @method plot mcmcSampler
#' @order 1
#' @author Florian Hartig
#' @export
#' @family sampler output
#' @seealso \code{\link{tracePlot}}, \code{\link{marginalPlot}}, \code{\link{correlationPlot}}
#' @example /inst/examples/outputMethodsHelp.R
plot.mcmcSampler <- function(x, ...){
  tracePlot(x, ...)
}

# runtime of a run; objects of older versions stored it in settings (#152)
getRuntime <- function(sampler){
  if(!is.null(sampler$info$runtime)) sampler$info$runtime else sampler$settings$runtime
}
