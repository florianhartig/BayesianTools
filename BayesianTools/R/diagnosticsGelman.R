#' Gelman-Rubin convergence diagnostics for several MCMC chains
#' 
#' @description Calculates the Gelman-Rubin convergence diagnostic (potential scale reduction factor, psrf; Gelman & Rubin, 1992) for each parameter and its multivariate version (mpsrf; Brooks & Gelman, 1998) from several MCMC chains, by comparing the variance within and between chains. Optionally plots how the psrf develops over the iterations.
#' 
#' @author Florian Hartig
#' @param sampler an object of class mcmcSampler or mcmcSamplerList (SMC output is refused)
#' @param thin thinning interval, passed to \code{\link{getSample}}. Either an integer or "auto" (default), which keeps about 5000 samples per chain.
#' @param plot should a Gelman plot be generated (not for a single free parameter; parameters fixed by lower == upper are left out)
#' @param ... further arguments passed to \code{\link{getSample}}. By default, the burn-in of runMCMC output without burnin setting is discarded (start = "autoburnin"), see section "Burn-in and iteration labels" in \code{\link{getSample}}.
#' 
#' @details The function calls [coda::gelman.diag] to calculate Gelman-Rubin diagnostics and [coda::gelman.plot] to produce the plots. 
#' 
#' The function uses the default \code{autoburnin = TRUE} of [coda::gelman.diag], i.e. the first half of each chain of the sample returned by \code{\link{getSample}} is discarded before the diagnostics (and the plot) are calculated, unless that sample already starts in its second half (counted in rows of the chain). With the default start = "autoburnin" of \code{\link{getSample}}, a run without burn-in thus loses the first half of its rows once, not twice (see section "Burn-in and iteration labels" in \code{\link{getSample}}). The Gelman plot counts rows on its x-axis.
#' 
#' The ratio of the variance between and within chains is called the potential scale reduction factor (psrf, also called Rhat). If psrf = 1, this suggests that the independent MCMC runs are essentially identical, which in turn suggests that they have converged. The threshold 1.1 is often used, but Vehtari et al. (2021) argue that the psrf can fall below 1.1 well before convergence and recommend using the sample only if their improved Rhat (not calculated here) is < 1.01. 
#' 
#' \figure{gelmanDiagnostics.png}{Trace plots of three chains. Left: the chains stay in different regions, the variance between chains is much larger than within chains, psrf = 6.1. Right: the chains overlap, psrf = 1.02.}
#'
#' To obtain reliable Gelman-Rubin diagnostics, the independent MCMCs should be started at different points of the parameter space, ideally overdispersed.
#' 
#' The diagnostics also calculate a multivariate version of the psrf (mpsrf, Brooks & Gelman 1998), which summarizes all parameters in one number. While useful as an overview, in doubt, we recommend looking at the individual psrf and decide on a case-by-case basis if a lack of convergence for a particular parameter is a concern. 
#' 
#' Also, note that convergence is a continuum, and different aspects of a posterior estimation converge with different speed. If the goal for the inference is a posterior quantity that is more unstable than the mean, for example tail probabilities or the DIC, one should try to obtain large posterior samples with smaller psrf values. 
#' 
#' **Note on the use of Gelman diagnostics for population MCMCs, in particular the DE sampler family**: the Gelman diagnostics were originally designed for being applied to the outcome of several independent MCMC runs. Technically, it can also be applied to a single population MCMC run that has several internal chains, such as DE, DEzs, DREAM, DREAMzs or T-Walk, but [summary.mcmcSampler] does not report it for such a run. As argued in ter Braak et al. (2008), the internal chains should be independent after burn-in. While this is likely correct, it also means that they are not completely independent before, and we observed this behavior in the use of the algorithms (i.e. that internal DEzs chains are more similar to each other than the chains of independent DEzs algorithms), see for example [BT issue 226](https://github.com/florianhartig/BayesianTools/issues/226). A concern is that this non-independence could lead to a failure to detect that the sampler hasn't converged yet, due to a wrong burn-in. We would therefore recommend to run several DEzs and check convergence with those, instead of running only one.  
#' 
#' @references
#' 
#' Gelman, A. & Rubin, D. B. (1992). Inference from iterative simulation using multiple sequences. Statistical Science, 7, 457-472. \doi{10.1214/ss/1177011136}
#'
#' Brooks, S. P. & Gelman, A. (1998). General methods for monitoring convergence of iterative simulations. Journal of Computational and Graphical Statistics, 7, 434-455. \doi{10.1080/10618600.1998.10474787}
#'
#' ter Braak, C. J. F. & Vrugt, J. A. (2008). Differential Evolution Markov Chain with snooker updater and fewer chains. Statistics and Computing, 18, 435-446. \doi{10.1007/s11222-008-9104-9}
#'
#' Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. & \enc{Bürkner}{Buerkner}, P.-C. (2021). Rank-normalization, folding, and localization: an improved Rhat for assessing convergence of MCMC (with discussion). Bayesian Analysis, 16, 667-718. \doi{10.1214/20-BA1221}
#'
#' @return The output of \code{\link[coda]{gelman.diag}}: a list with psrf (point estimates and upper confidence limits per parameter) and mpsrf (NA for a single free parameter, or if it cannot be calculated because parameters are constant or collinear). A constant parameter has no psrf (NaN); if it is fixed by lower == upper, it is left out of the mpsrf and the plot.
#' @family diagnostics
#' @seealso \code{\link{runMCMC}} (nrChains), \code{\link{summary.mcmcSampler}}, \code{\link{getSample}}
#' @examples
#' ll <- generateTestDensityMultiNormal(sigma = "no correlation")
#' bayesianSetup <- createBayesianSetup(ll, lower = rep(-10, 3), upper = rep(10, 3))
#' settings <- list(iterations = 2000, nrChains = 3, message = FALSE)
#' out <- runMCMC(bayesianSetup, sampler = "DEzs", settings = settings)
#' gelmanDiagnostics(out, plot = TRUE)
#' @export
gelmanDiagnostics <- function(sampler, thin = "auto", plot = F, ...){
  if(inherits(sampler, c("smcSampler", "smcSamplerList"))) stop("gelmanDiagnostics() compares MCMC chains and cannot be applied to SMC output.")
  sample = asRows(getSample(sampler, coda = T, thin = thin, ...), sampler) # autoburnin on rows, as before 0.2.1 (#328)
  if(! ("mcmc.list" == class(sample))) stop("Trying to apply gelmanDiagnostics to an object that doesn't return an mcmc.list. Make sure you have a sampler that runs several chains, or an mcmcSamplerList")
  # parameters fixed by lower == upper have no psrf, so they are left out
  free = setdiff(seq_len(ncol(sample[[1]])), fixedColumns(sampler, ...))
  names = colnames(sample[[1]])
  sample = sample[, free, drop = FALSE]
  diag = NULL
  try({diag  = coda::gelman.diag(sample)}, silent = T)
  if(is.null(diag)) try({ # the multivariate psrf fails for constant or collinear parameters
    diag = coda::gelman.diag(sample, multivariate = FALSE)
    diag$mpsrf = NA
  }, silent = T)
  if(!any(is.finite(diag$psrf))) diag = NULL
  if(is.null(diag)){
    message("gelmanDiagnostics could not be calculated, possibly there is not enough variance in your MCMC chains. Try running the sampler longer")
    diag = list()
    diag$psrf = matrix(nrow = length(free), ncol = 2)
    diag$mpsrf = NA  
  } 
  if(length(free) == 1) diag$mpsrf = NA  # fixes #221
  psrf = matrix(NaN, length(names), 2, dimnames = list(names, colnames(diag$psrf)))
  psrf[free, ] = diag$psrf
  diag$psrf = psrf
  if(plot == T & ! is.na(diag$mpsrf)){
    # Wrapper around the gelman.plot to filter out getSample arguments from ...
    gP <- function(...,start, end, parametersOnly, coda, numSamples, whichParameters, reportDiagnostics) coda::gelman.plot(sample, ...)
    gP(...)
  } 
  return(diag)
}

# columns of getSample(sampler, ...) with parameters fixed by lower == upper, which have no psrf
fixedColumns <- function(sampler, ...){
  if(!inherits(sampler, "bayesianOutput")) return(integer(0))
  setup <- getSetup(sampler)
  fixed <- stats::setNames(isFixed(setup), setup$names)
  selected <- getWhichParameters(...)
  which(if(is.null(selected)) fixed else fixed[selected])
}
