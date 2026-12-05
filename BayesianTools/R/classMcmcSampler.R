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
#' @param printCorrelation if set to TRUE, prints correlation among samples
#' @param ... further arguments passed to \code{\link{getSample}}, e.g. start and end; they apply to all reported values
#' @details For a single run of a population sampler (DE, DEzs, DREAM, DREAMzs, Twalk), Gelman-Rubin diagnostics are not reported, because the internal chains are not independent, see \code{\link{gelmanDiagnostics}}.
#' @return Invisibly, a list with the sampler, chain and iteration counts,
#'   rejection rate, effective sample size, runtime, parameter summaries,
#'   DIC, convergence, and correlations (if requested).
#' @method summary mcmcSampler
#' @author Stefan Paul
#' @export
#' @seealso \code{\link{getSample.mcmcSampler}}
summary.mcmcSampler <- function(object, printCorrelation = "auto", ...){

  #codaChain = getSample(sampler, parametersOnly = parametersOnly, coda = T, ...)
  #summary(codaChain)
  #rejectionRate(sampler$codaChain)
  #effectiveSize(sampler$codaChain)
  #DIC(sampler)
  #max()
  #}
  
  sampler <- object
  
  DInf <- tryCatch(DIC(sampler, ...), error = function(e) NULL)
  MAPvals <- round(MAP(sampler, ...)$parametersMAP,3)
  psf <- FALSE
  
  mcmcsampler <- sampler$settings$sampler
  runtime <- getRuntime(sampler)[3]

  chain <- getSample(sampler, parametersOnly = T, coda = T, ...)
  # chain <- getSample(sampler, parametersOnly = T, coda = T)
  isList <- inherits(chain, "mcmc.list")
  npar <- sampler$setup$numPars
  if(isList){
    nrChain <- length(chain)
    nrIter <- nrow(chain[[1]])
    # The internal chains of one population sampler run (DE, DEzs, DREAM, DREAMzs, Twalk) share
    # the population and are not independent, so Gelman-Rubin is not reliable for them (#295).
    # Chains from convertCoda() (no sampler settings) are treated as independent runs.
    if(is.null(mcmcsampler)){
      psf <- TRUE
      gelDiag <- gelmanDiagnostics(sampler, ...)
      conv <- round(gelDiag$mpsrf, 3)
    } else conv <- "not computed for the internal chains of one population sampler; run several independent samplers, see ?gelmanDiagnostics"
    lowerq <- upperq <- numeric(npar)
    medi <- numeric(npar)
    parnames <- colnames(chain[[1]])
    
    # Shorthen parameter names
    for (i in 1:npar) {
      if (nchar(parnames[i]) > 8)
        parnames[i] <- paste(substring(parnames[i], 1, 6), "...", sep = "")
    }
    
    for (i in 1:npar) {
      tmp <- unlist(chain[, i])
      tmp <- quantile(tmp, probs = c(0.025, 0.5, 0.975))
      lowerq[i] <- round(tmp[1], 3)
      medi[i] <- round(tmp[2], 3)
      upperq[i] <- round(tmp[3], 3)
    }
    
  } else{
    nrChain <- 1
    nrIter <- nrow(chain)
    conv <- "Only one chain; convergence cannot be determined!"
    medi <- numeric(npar)
    lowerq <- upperq <- numeric(npar)
    parnames <- colnames(chain)
    for (i in 1:npar) {
      tmp <- quantile(chain[, i], probs = c(0.025, 0.5, 0.975))
      lowerq[i] <- round(tmp[1], 3)
      medi[i] <- round(tmp[2], 3)
      upperq[i] <- round(tmp[3], 3)
    }
    
  }
  
  parOutDF <- cbind(MAPvals, lowerq, medi, upperq)
  colnames(parOutDF) <- c("MAP", "2.5%", "median", "97.5%")
  if (psf == TRUE) {
    psf <- round(gelDiag$psrf[,1], 3)
    parOutDF <- cbind(psf, parOutDF)
  }
  row.names(parOutDF) <- parnames
  
  cat(rep("#", 25), "\n")
  cat("## MCMC chain summary ##","\n")
  cat(rep("#", 25), "\n", "\n")
  cat("# MCMC sampler: ",mcmcsampler, "\n")
  cat("# Nr. Chains: ", nrChain, "\n")
  cat("# Iterations per chain: ", nrIter, "\n")
  # coda::rejectionRate does not handle lists of one-parameter chains.
  rejection <- if (npar == 1 && isList) {
    mean(sapply(chain, coda::rejectionRate))
  } else {
    mean(coda::rejectionRate(chain))
  }
  rejection <- round(rejection, 3)
  effectiveSize <- round(mean(coda::effectiveSize(chain)), 0)
  cat("# Rejection rate: ", rejection, "\n")
  cat("# Effective sample size: ", effectiveSize, "\n")
  if(!is.null(runtime)) cat("# Runtime: ", runtime, " sec.","\n", "\n") # objects not created by runMCMC have no runtime (#152)
  cat("# Parameters\n")
  print(parOutDF)
  cat("\n")
  
  if (!is.null(DInf)) cat("## DIC: ", round(DInf$DIC, 3), "\n")
  cat("## Convergence" ,"\n", "Gelman Rubin multivariate psrf: ", conv, "\n","\n")
  correlations <- NULL
  if(printCorrelation == TRUE){
    correlations <- round(cor(getSample(sampler, ...)),3)
    cat("## Correlations", "\n")
    print(correlations)    
  }
  invisible(list(sampler = mcmcsampler, chains = nrChain, iterations = nrIter,
                 rejectionRate = rejection, effectiveSize = effectiveSize,
                 runtime = runtime, parameters = parOutDF,
                 DIC = DInf$DIC, convergence = conv,
                 correlations = correlations))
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
  #codaChain = getSample(sampler, coda = T, ...)
  #rejectionRate(sampler$codaChain)
  #effectiveSize(sampler$codaChain)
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
