
#' Multivariate normal likelihood 
#' @author Florian Hartig
#' @description Creates the log density function of a three-dimensional multivariate normal distribution, with strongly correlated or uncorrelated parameters, or with sample = TRUE a function that draws from it. For testing samplers.
#' @param mean vector with the three mean values of the distribution
#' @param sigma either a covariance matrix, or "strongcorrelation", or "no correlation"
#' @param sample logical; if TRUE, a function(n) that draws n samples is returned instead of the log density
#' @param n not used; the number of samples is the argument of the returned sampling function
#' @param throwErrors for testing: probability (0 to 1) that this function stops with an error when it is called
#' @return a function(x) returning the log density, or with sample = TRUE a function(n) returning an n x 3 matrix of draws
#' @details 3-d multivariate normal density function with the given mean (default 0, 0, 0) and either strong correlation (default), or no correlation.  
#' @export
#' @seealso \code{\link{testDensityBanana}} \cr
#'          \code{\link{testLinearModel}}
#' @example inst/examples/generateTestDensityMultiNormalHelp.R
#' 
# @param x TODO not fully implemented yet! either the parameter vector if the function is used for density, or the number of replicates when sampling

generateTestDensityMultiNormal <- function(mean = c(0,0,0), sigma = "strongcorrelation", sample = F, n = 1, throwErrors = -1){
  # for test purposes
  if(runif(1) < throwErrors ){
    stop("TestError")
  }
  
  if (identical(sigma, "strongcorrelation")){  # identical() so that a matrix can be given (#341)
    m <- c(0.2, 0.3, 0.3503)
    sigma = emulator::corr.matrix(cbind(m),scales=1)    
  }else if (identical(sigma, "no correlation")){
    sigma = diag(rep(1,3))
  }
  if (sample == F){
    out <- function(x) mvtnorm::dmvnorm(x, mean = mean, sigma = sigma, log=T)
    return(out)
  }else{
     out_sample <- function(n) mvtnorm::rmvnorm(n=n, mean = mean, sigma = sigma)
     return(out_sample)
  }
}


#' Banana-shaped density function 
#' @description A test log density in two dimensions whose high-density region is a curved, banana-shaped ridge (a correlated bivariate normal after shifting the second parameter by p1^2 + 1). For testing samplers on strongly non-linear correlations.
#' @author Florian Hartig
#' @param p parameter vector of length 2
#' @return the log density
#' @note Inspired by the example in modMCMC of package FME, which goes back to Laine, M. (2008). Adaptive MCMC methods with applications in environmental and geophysical models. Finnish Meteorological Institute Contributions 69. ISBN 978-951-697-662-7.
#' @export
#' @seealso \code{\link{generateTestDensityMultiNormal}} \cr
#'          \code{\link{testLinearModel}}
testDensityBanana <- function (p){
  if (length(p) != 2) stop("testDensityBanana needs a vector of 2 parameters")
  P <- c(p[1], p[2] - (p[1]^2+1))
  Cov <- matrix(nrow = 2, data = c(1, 0.9, 0.9, 1))
  return(mvtnorm::dmvnorm(P, mean = rep(0, length(P)), sigma = Cov, log = T))
}

#' GelmanMeng test function
#' 
#' A non-elliptical, bivariate density function proposed by Gelman and Meng (1991). 
#' 
#' @param x parameter vector
#' @param A function parameter
#' @param B function parameter
#' @param C1 function parameter
#' @param C2 function parameter
#' @param log logical; if TRUE (default), the log density (unnormalized) is returned
#' @return numeric vector with one (log) density value per row of x
#' @references Gelman, A. & Meng, X.-L. (1991). A note on bivariate distributions that are conditionally normal. The American Statistician, 45, 125-126. \doi{10.1080/00031305.1991.10475784}
#' @keywords internal
testDensityGelmanMeng <- function(x, A = 1, B = 0, C1 = 3, C2 = 3, log = TRUE) {
  if (is.vector(x)) x <- matrix(x, nrow = 1)
  r <- -0.5 * (A * x[,1]^2 * x[,2]^2 + x[,1]^2 + x[,2]^2
      - 2 * B * x[,1] * x[,2] - 2 * C1 * x[,1] - 2 * C2 * x[,2])
  if (!log) r <- exp(r)
  as.vector(r)
}


#' Normal likelihood
#' @description A test log density: the sum of the standard normal log densities of all elements of a parameter vector of any length, or the point-wise values with sum = FALSE. For testing samplers and examples.
#' @author Florian Hartig
#' @param x a parameter vector of arbitrary length
#' @param sum logical; if TRUE, the sum of the log densities is returned, otherwise one value per element of x
#' @return the summed log density, or a vector of log densities if sum = FALSE
#' @export
testDensityNormal <- function(x, sum = T){
  if(sum == T) return(sum(dnorm(x, log = T)))
  else return(dnorm(x, log = T))
}


#' 3d Multivariate Normal likelihood
#' @description A test log density: a three-dimensional multivariate normal distribution with mean zero and either strongly correlated or uncorrelated parameters. For testing samplers on correlated targets.
#' @param x a parameter vector of length 3, or a matrix with 3 columns
#' @return the log density, one value per row of x
#' @param sigma either a covariance matrix, or "strongcorrelation", or "no correlation"
#' @export
testDensityMultiNormal <- function(x, sigma = "strongcorrelation"){
  if (identical(sigma, "strongcorrelation")){
    m <- c(0.2, 0.3, 0.3503)
    sigma = emulator::corr.matrix(cbind(m),scales=1)    
  }else if (identical(sigma, "no correlation")){
    sigma = diag(rep(1,3))
  }
  return(mvtnorm::dmvnorm(x, mean = c(0,0,0), sigma = sigma, log=T))

}




#' Fake model, returns a ax + b linear response to 2-param vector
#' @description A test model: returns the linear response a * env + b for a parameter vector (a, b) and an environmental covariate env (by default 20 values from -3 to 3). For examples and tests of model calibration.
#' @author Florian Hartig
#' @param x 2-dim parameter vector
#' @param env optional, environmental covariate
#' @return numeric vector `x[1] * env + x[2]`, one value per element of env
#' @example /inst/examples/testLinearModel.R
#' @export
#' @seealso \code{\link{generateTestDensityMultiNormal}} \cr
#'          \code{\link{testDensityBanana}}
testLinearModel <- function(x, env = NULL){
  if (is.null(env)) env = seq(-3,3,len = 20)
  x[1] * env + x[2]
}


#' Test function infinity ragged
#' @description A test log density that is constant except on a disc around the origin and on narrow concentric rings around it, where it is -Inf (or, with error = TRUE, gives an error). For testing how samplers handle zero posterior density and errors in the target function.
#' @author Florian Hartig
#' @param x 2-dim parameter vector
#' @param error logical; if TRUE, the function stops with an error instead of returning -Inf in the regions of zero density
#' @return 1, or -Inf in the regions of zero density
#' @export
#' @seealso \code{\link{generateTestDensityMultiNormal}} \cr
#'          \code{\link{testDensityBanana}}
testDensityInfinity <- function(x, error = F){
  if( error == F) return(ifelse ((3*sum(x^2) %% 3) < 0.3, -Inf, 1))
  else return(ifelse ((3*sum(x^2) %% 3) < 0.3, stop("testerror"), 1))
}
