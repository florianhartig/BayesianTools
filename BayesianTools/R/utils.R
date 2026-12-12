#' Function to get the setup from a bayesianOutput
#' @param x bayesianOutput
#' @return bayesianSetup
#' @author Tankred Ott
#' @keywords internal
getSetup <- function(x) {
  classes <- class(x)
  if (any(c('mcmcSampler', 'smcSampler') %in% classes)) x$setup
  else if (any(c('mcmcSamplerList', 'smcSamplerList') %in% classes)) x[[1]]$setup
  else stop('Can not get setup from x')
}


#' Function to scale matrices
#' @param mat matrix to scale
#' @param min minimum value
#' @param max maximum value
#' @return scaled matrix
#' @keywords internal
scaleMatrix <- function(mat, min, max){
  if(class(mat)[1] %in% c("matrix", "data.frame")){
    for(i in 1:ncol(mat)){
      mat[,i] <- (mat[,i] - min[i]) / (max[i] - min[i])
    }    
  }else if (is.vector(mat)){
    mat = (mat - min) / (max - min)
  }else stop("wrong class")
  return(mat)
}


#' Iterations recorded by an MCMC sampler
#' @param iterations number of iterations of this call
#' @param burnin number of iterations of this call that are not recorded
#' @param thin thinning interval
#' @param done number of iterations of previous calls (when a run is continued)
#' @return logical vector of length iterations; element k says whether iteration done + k is recorded. A continued run thus keeps the thinning of one long run.
#' @keywords internal
recordSchedule <- function(iterations, burnin = 0, thin = 1, done = 0){
  k <- seq_len(iterations)
  k > burnin & (done + k) %% thin == 0
}


#' Function to calculate the metropolis ratio
#' @author Florian Hartig
#' @param LP2 log posterior old position
#' @param LP1 log posterior of proposal
#' @param tempering value for tempering
#' @keywords internal
metropolisRatio <- function(LP2, LP1, tempering = 1){
  # this catches two -Inf cases / I wonder if we should throw a warning in this case
  if( is.na(LP2 - LP1)) out = -Inf
  else out =   min(exp( (LP2 - LP1) / tempering), 1)
  return(out)
} 


#' getPanels
#' 
#' Calculates the argument x for par(mfrow = x) for a desired number of panels
#' 
#' @author Florian Hartig
#' @param x the desired number of panels 
#' @export
getPanels <- function(x){
  if (x <= 0) stop("number can't be < 1")
  
  lower = floor(sqrt(x))
  upper = ceiling(sqrt(x))
  
  if (lower == upper) return(c(lower, lower))
  else{
    if (lower * upper >= x) return(c(lower, upper))
    else return(c(upper, upper))    
  }
}  

#' Gets n equally spaced samples (rows) from a matrix or vector
#' @author Tankred Ott
#' @param x matrix or vector
#' @param numSamples number of samples (rows) to be drawn
#' @details Gets n equally spaced samples (rows) from a matrix and returns a new matrix (or vector) containing those samples
#' @keywords internal
sampleEquallySpaced <- function(x, numSamples) {
  # wrong input: x is neither vector nor matrix
  if (!is.matrix(x) && !is.vector(x)) {
    stop("Expected matrix or vector for x!")
  }
  # wrong input: numSamples is not single numeric value
  if (!is.vector(numSamples) || !is.numeric(numSamples) || length(numSamples) > 1) {
    stop("Expected a single numeric value for numSamples!")
  }
  
  len = 0
  if (is.matrix(x)) {
    len = nrow(x)
  } else {
    len = length(x)
  }
  
  if (len == 1) {
    return(x)
  }
  
  # wrong input: numSamples > total number of samples
  if (numSamples > len) {
    numSamples = len
    warning("numSamples is greater than the total number of samples! All samples were selected.")
  # wrong input: numsaples 0 or negative
  } else if (numSamples < 1) { 
    numSamples = 1;
    warning("numSamples is less than 1! Only the first sample was selected.")
  }
  
  sel <- seq(1, len, len = numSamples) 
  if (is.matrix(x)) {
    out <- x[sel, , drop=F]
  } else {
    out <- x[sel]
  }
  
  return(out)
}

#' Checks if thin is consistent with nTotalSamples samples and if not corrects it.
#' @author Tankred Ott
#' @param nTotalSamples total number of rows/samples 
#' @param thin thinning parameter
#' @param nAuto number of samples used for thin = "auto", which keeps about 5000 of them
#' @details Checks if the thin argument is consistent with the data consisting of nTotalSamples samples/rows and corrects thin if not.
#' @author Tankred Ott
# #' @export
#' @keywords internal
correctThin <- function(nTotalSamples, thin, nAuto = nTotalSamples) {
  if (identical(thin, "auto")){
    thin = max(floor(nAuto / 5000), 1)
  } else if (is.null(thin) || thin == F || thin < 1 || is.nan(thin)) {
    thin = 1
  } else {
    thin = floor(thin) # integer interval, so that coda time attributes are integers
    if (thin > nTotalSamples) {
      warning("thin is greater than the total number of samples! Only the first sample/row was selected.")
      thin = nTotalSamples
    }
  }
  
  return(thin)
}

#' @title Rescale
#' @description Rescales values in the interval "from" (lower, upper) to the new interval "to" (lower, upper).
#' @param x vector of values to be scaled
#' @param from vector of length 2, original interval (lower, upper)
#' @param to vector of length 2, target interval (lower, upper)
#' 
#' @keywords internal
#' @author Tankred Ott
rescale <- function (x, from, to) {
  # scale x from 0 to 1
  x <- (x - from[1]) / (from[2] - from[1])
  # scale to new interval
  return(x * (to[2] - to[1]) + to[1])
}



# fixes #329: a run in which no recorded sample has a finite posterior (e.g. a likelihood that returns NaN everywhere)
# returned a chain of -Inf; chain: matrix (Metropolis) or list of matrices with column "LP"
checkFinitePosterior <- function(chain){
  lp <- if (is.matrix(chain)) chain[, "LP"] else unlist(lapply(chain, function(x) x[, "LP"]))
  if(length(lp) > 0 && !any(is.finite(lp))) stop("The posterior density was not finite for any recorded sample. Check that the likelihood returns finite values for parameters inside the prior, or choose other start values.", call. = FALSE)
}
