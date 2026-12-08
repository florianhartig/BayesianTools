# Functions for class mcmcSampler
#' @rdname getSample
#' @author Florian Hartig
#' @export
getSample.mcmcSampler <- function(sampler, parametersOnly = T, coda = F, start = 1, end = NULL, thin = 1, numSamples = NULL, whichParameters = NULL, reportDiagnostics= F, ...){
  selectSample(getSampleChains(sampler, parametersOnly), coda = coda, start = start, end = end, thin = thin, numSamples = numSamples, whichParameters = whichParameters, reportDiagnostics = reportDiagnostics)
}



#' Summmary of MCMC output
#' @description
#' Creates a summary table of a MCMC output
#' @param object object of class mcmcSampler or mcmcSamplerList
#' @param printCorrelation if set to TRUE, prints correlation among samples. The default "auto" prints them for an mcmcSamplerList, but not for a single mcmcSampler.
#' @param ... further arguments passed to \code{\link{getSample}}, e.g. start and end; they apply to all reported values, except that the rejection rate ignores the thinning arguments thin and numSamples
#' @details For a single run of a population sampler (DE, DEzs, DREAM, DREAMzs, Twalk), Gelman-Rubin diagnostics are not reported, because the internal chains are not independent, see \code{\link{gelmanDiagnostics}}.
#'
#' The rejection rate is the proportion of recorded steps in which the chain did not move, averaged over parameters and chains. It is not available if the sampler itself thinned the chain (setting thin > 1), because the recorded chain then does not show the rejected steps between recorded samples.
#' @return Invisibly, a list with the elements sampler (name), chains (number of chains), iterations (recorded samples per chain), rejectionRate, effectiveSize (mean over parameters), runtime (in seconds), parameters (matrix with the columns psf if available, MAP, 2.5%, median and 97.5%), DIC, convergence (multivariate psrf, NA if not computed) and correlations (also returned if not printed). Values are not rounded; the printed report rounds them. Values that cannot be computed are NA, values that do not exist for the sampler type are NULL.
#' @method summary mcmcSampler
#' @author Stefan Paul
#' @export
#' @seealso \code{\link{getSample.mcmcSampler}}
summary.mcmcSampler <- function(object, printCorrelation = "auto", ...){
  printSummary(summaryValues(object, ...), printCorrelation = isTRUE(printCorrelation))
}

# Computes the values reported by the summary() methods of all bayesianOutput classes,
# so that MCMC and SMC output share the same code (#168, #127)
summaryValues <- function(object, ...){
  smc <- inherits(object, c("smcSampler", "smcSamplerList"))
  samplers <- if(inherits(object, c("mcmcSamplerList", "smcSamplerList"))) object else list(object)
  first <- samplers[[1]]
  out <- list(sampler = first$settings$sampler)

  asList <- function(x) if(inherits(x, "mcmc.list")) as.list(x) else list(x)
  chain <- getSample(object, parametersOnly = TRUE, coda = TRUE, ...)
  chainList <- asList(chain)
  out$chains <- length(chainList)
  nrIter <- nrow(chainList[[1]])
  enough <- nrIter > 1 # fewer than 2 samples per chain allow no rejection rate, ESS or psrf

  notes <- list()
  if(!smc){
    out$iterations <- nrIter
    # rejection rate from the recorded chain, ignoring thinning in getSample; thinning
    # during sampling hides rejected steps, so the rate would be far too low
    samplerThin <- max(sapply(samplers, function(x) if(is.numeric(x$settings$thin)) x$settings$thin else 1))
    if(samplerThin > 1){
      out$rejectionRate <- NA
      notes$rejectionRate <- paste0("not available for chains thinned during sampling (thin = ", samplerThin, ")")
    } else {
      args <- list(...)
      rChain <- chainList
      if(!is.null(args$thin) || !is.null(args$numSamples)){
        args$thin <- args$numSamples <- NULL
        rChain <- asList(do.call(getSample, c(list(object, parametersOnly = TRUE, coda = TRUE), args)))
      }
      out$rejectionRate <- if(nrow(rChain[[1]]) > 1) mean(sapply(rChain, function(x) mean(coda::rejectionRate(x)))) else NA
    }
    out$effectiveSize <- if(enough) mean(coda::effectiveSize(chain)) else NA
  } else {
    if(length(first$info$exponents)) out$iterations <- length(first$info$exponents) # tempering steps, as before for SMC
    out$particles <- sapply(samplers, function(x) nrow(x$particles))
    out$logZ <- unlist(lapply(samplers, function(x) x$info$logZ))
  }

  runtime <- unlist(lapply(samplers, function(x) getRuntime(x)[3]))
  out$runtime <- if(length(runtime)) sum(runtime) else NULL # objects not created by runMCMC have no runtime (#152)

  x <- do.call(rbind, chainList) # all chains; the same rows as for the effective sample size
  q <- t(apply(x, 2, stats::quantile, probs = c(0.025, 0.5, 0.975)))
  parameters <- cbind(MAP(object, ...)$parametersMAP, q)
  colnames(parameters) <- c("MAP", "2.5%", "median", "97.5%")

  # Gelman-Rubin only for independent runs: mcmcSamplerList or chains from convertCoda() (no
  # sampler settings); the internal chains of one population sampler run are not independent (#295)
  if(!smc){
    convergence <- NA
    if(out$chains == 1) notes$convergence <- "Only one chain; convergence cannot be determined!"
    else if(!(inherits(object, "mcmcSamplerList") || is.null(out$sampler))) notes$convergence <- "not computed for the internal chains of one population sampler; run several independent samplers, see ?gelmanDiagnostics"
    else if(!enough) notes$convergence <- "not computed for fewer than 2 samples per chain"
    else {
      gelDiag <- gelmanDiagnostics(object, ...)
      parameters <- cbind(psf = gelDiag$psrf[,1], parameters)
      convergence <- gelDiag$mpsrf
    }
  }
  out$parameters <- parameters

  DInf <- tryCatch(DIC(object, ...), error = function(e) NULL)
  out$DIC <- if(is.null(DInf)) NA else DInf$DIC
  if(!smc) out$convergence <- convergence
  # a parameter that never moved has no correlation; the NA shows this, so cor()'s warning is not needed
  out$correlations <- if(nrow(x) > 1) suppressWarnings(stats::cor(x)) else NULL
  attr(out, "notes") <- notes
  out
}

# Prints the values from summaryValues(), returns them invisibly without the print notes
printSummary <- function(out, printCorrelation = FALSE){
  notes <- attr(out, "notes")
  attr(out, "notes") <- NULL
  smc <- !is.null(out$particles)
  r <- function(x, digits = 3) if(is.null(x)) x else round(x, digits)
  cat(rep("#", 25), "\n")
  cat(if(smc) "## SMC sampler summary ##" else "## MCMC chain summary ##","\n")
  cat(rep("#", 25), "\n", "\n")
  if(smc){
    cat("# SMC sampler: ", out$sampler, "\n")
    cat("# Nr. runs: ", out$chains, "\n")
    cat("# Particles: ", unique(out$particles), "\n")
    if(!is.null(out$iterations)) cat("# Iterations: ", out$iterations, "\n")
    if(length(out$logZ)) cat("# Log marginal likelihood (info$logZ): ", r(out$logZ), "\n")
  } else {
    cat("# MCMC sampler: ", out$sampler, "\n")
    cat("# Nr. Chains: ", out$chains, "\n")
    cat("# Iterations per chain: ", out$iterations, "\n")
    cat("# Rejection rate: ", if(is.null(notes$rejectionRate)) r(out$rejectionRate) else notes$rejectionRate, "\n")
    cat("# Effective sample size: ", r(out$effectiveSize, 0), "\n")
  }
  if(!is.null(out$runtime)) cat("# Runtime: ", out$runtime, " sec.","\n", "\n")
  cat("# Parameters\n")
  print(r(out$parameters))
  cat("\n")
  if(!is.na(out$DIC)) cat("## DIC: ", r(out$DIC), "\n")
  if(!smc) cat("## Convergence" ,"\n", "Gelman Rubin multivariate psrf: ", if(is.null(notes$convergence)) r(out$convergence) else notes$convergence, "\n","\n")
  if(printCorrelation && !is.null(out$correlations)){
    cat("## Correlations", "\n")
    print(r(out$correlations))
  }
  invisible(out)
}

#' Prints MCMC output
#' @description
#' Prints MCMC output
#' @param x object of class mcmcSampler or mcmcSamplerList
#' @param ... additional options 
#' @method print mcmcSampler
#' @export
#' @seealso \code{\link{getSample.mcmcSampler}}
print.mcmcSampler <- function(x, ...){
  print("mcmcSampler - you can use the following methods to summarize, plot or reduce this class:")
  print(methods(class ="mcmcSampler"))
}



#' Plots of MCMC output
#' @description
#' Plots MCMC output
#' @param x object of class mcmcSampler or mcmcSamplerList
#' @param ... additional options passed to tracePlot
#' @method plot mcmcSampler
#' @author Florian Hartig
#' @export
#' @seealso \code{\link{getSample.mcmcSampler}}
plot.mcmcSampler <- function(x, ...){
  tracePlot(x, ...)
}

# runtime of a run; objects of older versions stored it in settings (#152)
getRuntime <- function(sampler){
  if(!is.null(sampler$info$runtime)) sampler$info$runtime else sampler$settings$runtime
}
