#' Gelman Diagnostics
#' 
#' @description Calculates the Gelman-Rubin convergence diagnostic (potential scale reduction factor, psrf; Gelman & Rubin, 1992) for each parameter and its multivariate version (mpsrf; Brooks & Gelman, 1998) from several MCMC chains, by comparing the variance within and between chains. Optionally plots how the psrf develops over the iterations.
#' 
#' @author Florian Hartig
#' @param sampler an object of class mcmcSampler or mcmcSamplerList (SMC output is refused)
#' @param thin thinning interval, passed to \code{\link{getSample}}. Either an integer or "auto" (default), which keeps about 5000 samples per chain.
#' @param plot should a Gelman plot be generated
#' @param ... further arguments passed to \code{\link{getSample}}. By default, the burn-in of runMCMC output without burnin setting is discarded (start = "autoburnin"), see section "Burn-in and iteration labels" in \code{\link{getSample}}.
#' 
#' @details The function calls [coda::gelman.diag] to calculate Gelman-Rubin diagnostics [coda::gelman.plot] to produce the plots. 
#' 
#' The function uses the default \code{autoburnin = TRUE} of [coda::gelman.diag], i.e. the first half of each chain of the sample returned by \code{\link{getSample}} is discarded before the diagnostics (and the plot) are calculated, unless that sample already starts in its second half (counted in rows of the chain). With the default start = "autoburnin" of \code{\link{getSample}}, a run without burn-in thus loses the first half of its rows once, not twice (see section "Burn-in and iteration labels" in \code{\link{getSample}}). The Gelman plot counts rows on its x-axis.
#' 
#' The idea of these diagnostics is to compare within and between chain variance of several independent MCMC runs (Gelman & Rubin, 1992). The ratio of the 2 is called the potential scale reduction factor (psrf, also called Rhat). If psrf = 1, this suggest that the independent MCMC runs are essentially identical, and which in turn suggests that they have converged. In practice, values < 1.05, or sometimes < 1.1 for all parameters are considered acceptable. 
#' 
#' \figure{gelmanDiagnostics.png}{Trace plots of three chains. Left: the chains stay in different regions, the variance between chains is much larger than within chains, psrf = 5.2. Right: the chains overlap, psrf is close to 1.}
#'
#' To obtain reliable Gelman-Rubin diagnostics, the independent MCMCs should be started at different points of the parameter space, ideally overdispersed.
#' 
#' The diagnostics also calculate a multivariate version of the psrf (mpsrf, Brooks & Gelman 1998). In practice, values < 1.1 or < 1.2 are often considered acceptable. While useful as an overview, mpsrf < 1.1 does not necessarily mean that all individual psrf < 1.05, and thus I would in doubt recommend looking at the individual psrf and decide on a case-by-case basis if a lack of convergence for a particular parameter is a concern. 
#' 
#' Also, note that convergence is a continuum, and different aspects of a posterior estimation converge with different speed. The rules about 1.05 were obtained by looking at the error of the posterior median / mean. If the goal for the inference is a posterior quantity that is more unstable than the mean, for example tail probabilities or the DIC, one should try to obtain large posterior samples with smaller psrf values. 
#' 
#' **Note on the use of Gelman diagnostics for population MCMCs, in particular the DE sampler family**: the Gelman diagnostics were originally designed for being applied to the outcome of several independent MCMC runs. Technically, it can also be applied to a single population MCMC run that has several internal chains, such as DE, DEzs, DREAM, DREAMzs or T-Walk, but [summary.mcmcSampler] does not report it for such a run. As argued in ter Braak et al. (2008), the internal chains should be independent after burn-in. While this is likely correct, it also means that they are not completely independent before, and we observed this behavior in the use of the algorithms (i.e. that internal DEzs chains are more similar to each other than the chains of independent DEzs algorithms), see for example [BT issue 226](https://github.com/florianhartig/BayesianTools/issues/226). A concern is that this non-independence could lead to a failure to detect that the sampler hasn't converged yet, due to a wrong burn-in. We would therefore recommend to run several DEzs and check convergence with those, instead of running only one.  
#' 
#' @references
#' 
#' Gelman, A and Rubin, DB (1992) Inference from iterative simulation using multiple sequences, Statistical Science, 7, 457-511.
#' 
#' Brooks, SP. and Gelman, A. (1998) General methods for monitoring convergence of iterative simulations. Journal of Computational and Graphical Statistics, 7, 434-455.
#' 
#' ter Braak, Cajo JF, and Jasper A. Vrugt. "Differential evolution Markov chain with snooker updater and fewer chains." Statistics and Computing 18.4 (2008): 435-446.
#' 
#' @export
gelmanDiagnostics <- function(sampler, thin = "auto", plot = F, ...){
  if(inherits(sampler, c("smcSampler", "smcSamplerList"))) stop("gelmanDiagnostics() compares MCMC chains and cannot be applied to SMC output.")
  sample = asRows(getSample(sampler, coda = T, thin = thin, ...), sampler) # autoburnin on rows, as before 0.2.1 (#328)
  if(! ("mcmc.list" == class(sample))) stop("Trying to apply gelmanDiagnostics to an object that doesn't return an mcmc.list. Make sure you have a sampler that runs several chains, or an mcmcSamplerList")
  pars = ncol(sample[[1]])
  diag = NULL
  try({diag  = coda::gelman.diag(sample)}, silent = T)
  if(is.null(diag)){
    message("gelmanDiagnostics could not be calculated, possibly there is not enoug variance in your MCMC chains. Try running the sampler longer")
    diag = list()
    diag$psrf = matrix(nrow = pars, ncol = 2)
    rownames(diag$psrf) = colnames(sample)
    diag$mpsrf = NA  
  } 
  if(pars == 1) diag$mpsrf = NA  # fixes #221
  if(plot == T & ! is.na(diag$mpsrf)){
    # Wrapper around the gelman.plot to filter out getSample arguments from ...
    gP <- function(...,start, end, parametersOnly, coda, numSamples, whichParameters, reportDiagnostics) coda::gelman.plot(sample, ...)
    gP(...)
  } 
  return(diag)
}

