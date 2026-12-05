# Functions for class mcmcSampler
#' @rdname getSample
#' @author Florian Hartig
#' @export
getSample.mcmcSampler <- function(sampler, parametersOnly = T, coda = F, start = 1, end = NULL, thin = 1, numSamples = NULL, whichParameters = NULL, reportDiagnostics= F, ...){
  
  if (inherits(sampler$chain, "matrix")){
    
    if(is.null(end)) end = nrow(sampler$chain)
    
    if(parametersOnly == T) {
      out = sampler$chain[start:end,1:sampler$setup$numPars, drop = F]
      if(!is.null(sampler$setup$names)) colnames(out) = sampler$setup$names
    }
    else {
      out = sampler$chain[start:end,, drop = F]
      if(!is.null(sampler$setup$names)) colnames(out) = c(sampler$setup$names, "Lposterior", "Llikelihood", "Lprior")
    }
    
    ########################
    # THINNING
    
    if (thin == "auto"){
      thin = max(floor(nrow(out) / 5000),1)
    }
    if(is.null(thin) || thin == F || thin < 1 || is.nan(thin)) thin = 1
    if(thin > nrow(out)) warning("thin is greater than the total number of samples!")
    if (! thin == 1){
      sel = seq(1,dim(out)[1], by = thin )
      out = out[sel,]
    }
    
    # Sample size
    if(thin == 1 && !is.null(numSamples)){
      out <- sampleEquallySpaced(out, numSamples)
    }
    
    # TODO - see matrix, need to check if both thing and numSamples is set
    
    #############
    
    if (!is.null(whichParameters)) out = out[,whichParameters, drop = F]
    if(coda == T) out = makeObjectClassCodaMCMC(out, start = start, end = end, thin = thin)
  }
  else if (inherits(sampler$chain, "mcmc.list")){
    
    out = list()
    
    
    for (i in 1:length(sampler$chain)){
      
      if(is.null(end)) end = nrow(sampler$chain[[1]])
      
      temp = sampler$chain[[i]][start:end,, drop = F]
      
      if(parametersOnly == T) {
        temp = temp[,1:sampler$setup$numPars, drop = F]
        if(class(temp)[1] == "numeric") temp = as.matrix(temp) # case 1 parameter
        if(!is.null(sampler$setup$names)) colnames(temp) = sampler$setup$names
      }
      else {
        if(!is.null(sampler$setup$names)) colnames(temp) = c(sampler$setup$names, "Lposterior", "Llikelihood", "Lprior")
      }
      
      ########################
      # THINNING
      if (thin == "auto"){
        thin = max(floor(nrow(temp) / 5000),1)
      }
      if(is.null(thin) || thin == F || thin < 1 || is.nan(thin)) thin = 1
      
      if(thin > nrow(temp)) warning("thin is greater than the total number of samples!")
      
      if (! thin == 1){
        sel = seq(1,dim(temp)[1], by = thin )
        temp = temp[sel,]
      }
      
      # Sample size
      if(thin == 1 && !is.null(numSamples)){
        nSamplesPerChain <- ceiling(numSamples/length(sampler$chain))
        
        if(i == 1){
          if(nSamplesPerChain*length(sampler$chain) > numSamples) message("Due to internal chains, numSamples was rounded to the next number divisble by the number of chains.", call. = FALSE)
        }
        
        temp <- sampleEquallySpaced(temp, nSamplesPerChain)
      }
      
      
      #############
      
      if (!is.null(whichParameters)) temp = temp[,whichParameters, drop = F]
      out[[i]] = makeObjectClassCodaMCMC(temp, start = start, end = end, thin = thin)
    }
    class(out) = "mcmc.list"
    
    #trueNumSamples <- sum(unlist(lapply(out, FUN = nrow)))
    #if (!is.null(numSamples) && trueNumSamples > numSamples) warning(paste(c("Could not draw ", numSamples, " samples due to rounding errors. Instead ", trueNumSamples," were drawn.")))
    
    if(coda == F){
      out = combineChains(out)
    }
    if(coda == T){
      out = out
    }
  }else stop("sampler appears not to be of class mcmcSampler")
  
  if(reportDiagnostics == T){
    return(list(chain = out, start = start, end = end, thin = thin))
  } else return(out)
}



#' Summmary of MCMC output
#' @description
#' Creates a summary table of a MCMC output
#' @param object object of class mcmcSampler or mcmcSamplerList
#' @param printCorrelation if set to TRUE, prints correlation among samples
#' @param ... not implemented  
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
  
  DInf <- tryCatch(DIC(sampler), error = function(e) NULL)
  MAPvals <- round(MAP(sampler)$parametersMAP,3)
  psf <- FALSE
  
  mcmcsampler <- sampler$settings$sampler
  runtime <- getRuntime(sampler)[3]

  chain <- getSample(sampler, parametersOnly = T, coda = T, ...)
  # chain <- getSample(sampler, parametersOnly = T, coda = T)
  isList <- inherits(chain, "mcmc.list")
  npar <- sampler$setup$numPars
  if(isList){
    psf <- TRUE
    nrChain <- length(chain)
    nrIter <- nrow(chain[[1]])
    diag <- coda::gelman.diag(chain, multivariate = npar > 1)
    conv <- round(if (npar > 1) diag$mpsrf else diag$psrf[1, 1], 3)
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
    psf <- round(gelmanDiagnostics(sampler)$psrf[,1], 3)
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
    correlations <- round(cor(getSample(sampler)),3)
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
