#' Function to combine chains
#' 
#' @param x a list of MCMC chains
#' @param merge logical; if TRUE, the rows of the chains are interleaved, otherwise the chains are stacked (rbind)
#' @return combined chains
#' @note to combine several chains to a single McmcSamplerList, see [createMcmcSamplerList]
#' @keywords internal
combineChains <- function(x, merge = T){
  
  if(merge == T){
    temp1 = as.matrix(x[[1]])
    
    names = colnames(temp1)
    
    sel = seq(1, by = length(x), len = nrow(temp1) )
    
    out = matrix(NA, nrow = length(x) * nrow(temp1), ncol = ncol(temp1))
    out[sel, ] = temp1
    if (length(x) > 1){
      for (i in 2:length(x)){
        out[sel+i-1, ] = as.matrix(x[[i]])
      }   
    } 
    
    colnames(out) = names
    
  } else{
    
    out = as.matrix(x[[1]])
    if (length(x) > 1){
      for (i in 2:length(x)){
        out = rbind(out, as.matrix(x[[i]]))
      }   
    } 
  }
  
  return(out)
}



#' Helper function to change an object to a coda mcmc class
#'
#' @param chain matrix or vector of samples
#' @param start iteration (coda time) of the first row
#' @param end iteration of the last row
#' @param thin thinning interval in coda time units
#' @return an object of class coda::mcmc
#' @details   Very similar to coda::mcmc but with less overhead
#' @keywords internal

makeObjectClassCodaMCMC <- function (chain, start = 1, end = numeric(0), thin = 1){
  attr(chain, "mcpar") <- c(start, end, thin)
  attr(chain, "class") <- "mcmc"
  chain
}


#' Convert a coda mcmc or mcmc.list object into an mcmcSampler
#' @description Converts an MCMC sample stored as a coda mcmc or mcmc.list object, e.g. from another MCMC software, into an mcmcSampler object, so that the plots, summaries and diagnostics of this package can be used on it.
#' @param sampler an object of class mcmc or mcmc.list 
#' @param names a vector with parameter names (optional)
#' @param info a matrix (or list with matrices for mcmc.list objects) with three columns containing log posterior, log likelihood and log prior of the sampler for each time step (optional; but see Details)
#' @param likelihood likelihood function used for sampling (see Details)
#' @details The parameter likelihood is optional for most functions but needed e.g. for \code{\link{DIC}}, which also needs the log likelihood column of info; without likelihood or info, DIC returns NA.
#' The thinning interval of the coda object is stored in settings$thin; \code{\link{summary.mcmcSampler}} uses it to decide whether a rejection rate can be computed.
#' Also, info is typically optional for most uses. However, for certain functions (e.g. \code{\link{MAP}}), the matrix or single columns (e.g. log posterior) are necessary for diagnostics.
#' @return an object of class mcmcSampler (superclass bayesianOutput)
#' @examples
#' # Samples from another program, here simulated as a coda mcmc.list
#' chains <- coda::mcmc.list(coda::mcmc(matrix(rnorm(2000), ncol = 2)),
#'                           coda::mcmc(matrix(rnorm(2000), ncol = 2)))
#' out <- convertCoda(chains, names = c("a", "b"))
#' class(out)
#' tracePlot(out)
#' @family sampler output
#' @seealso \code{\link{getSample}} with coda = TRUE for the conversion in the other direction
#' @export

convertCoda <- function(sampler, names = NULL, info = NULL, likelihood = NULL){
  
  likelihood <- list(density = likelihood)
  prior <- list(noSampler = TRUE) # marginalPlot() then shows no prior
  
  if(inherits(sampler, "mcmc")){
    
    if(is.null(names)){
      names <- paste("Par",1:coda::nvar(sampler))
    }
    setup <- list(names = names, numPars = coda::nvar(sampler), prior = prior, likelihood = likelihood)
    
    if(is.null(info)) info <- matrix(NA, nrow = coda::niter(sampler), ncol = 3)
    out <- list(chain = cbind(sampler,info), setup = setup, settings = list(thin = coda::thin(sampler)), # thin, for the rejection rate in summary()
                info = list(recording = coda::mcpar(sampler))) # iteration labels for getSample(coda = TRUE) (#194)
    class(out) = c("mcmcSampler", "bayesianOutput")
    
    
  }else{ if(inherits(sampler, "mcmc.list")){
    
    if(is.null(names)){
      names <- paste("Par",1:coda::nvar(sampler))
    }
    setup <- list(names = names, numPars = coda::nvar(sampler), prior = prior, likelihood = likelihood)
    
    if(is.null(info)){
      info <- list()
      for(i in 1:length(sampler)) info[[i]] <- matrix(NA, nrow = coda::niter(sampler), ncol = 3)
    } 
    
    chain <- list()
    for(i in 1:length(sampler)){
      chain[[i]] <- cbind(sampler[[i]], info[[i]])
    }
    class(chain) = "mcmc.list"
    out <- list(chain  = chain, setup = setup, settings = list(thin = coda::thin(sampler)), info = list(recording = coda::mcpar(sampler[[1]])))
    class(out) = c("mcmcSampler", "bayesianOutput")
  }else stop("sampler must be of class 'coda::mcmc' or 'coda::mcmc.list'")
  }
  return(out)
}