
#' Test densities for samplers
#' @name testDensities
#' @description Log density functions with known shape, for testing samplers and for examples. They can be used directly as likelihood in \code{\link{createBayesianSetup}}.
#'
#' * `testDensityNormal()`: any dimension; independent standard normal. Basic test for any number of parameters.
#' * `testDensityMultiNormal()`: 3 dimensions; multivariate normal with mean 0, strongly correlated (default) or uncorrelated. Tests correlated parameters.
#' * `generateTestDensityMultiNormal()`: 3 dimensions by default; as `testDensityMultiNormal()`, with a chosen mean. Returns the density function, or a function that draws exact samples from it (for comparison with sampler output); can throw random errors (throwErrors) to test error handling.
#' * `testDensityBanana()`: 2 dimensions; curved, banana-shaped ridge. Tests strongly non-linear correlations.
#' * `testDensityInfinity()`: 2 dimensions; constant, but -Inf (or an error) on a disc around the origin and on narrow concentric rings. Tests zero posterior density and errors in the target function.
#'
#' @details With sigma = "strongcorrelation", the multivariate normal densities have unit variances and correlations of 0.990, 0.978 and 0.997 between parameters 1-2, 1-3 and 2-3. With sigma = "no correlation", the covariance matrix is the identity matrix. In `generateTestDensityMultiNormal()`, a covariance matrix of another dimension can be given together with a mean of the same length.
#'
#' `testDensityBanana()` is a correlated bivariate normal density (correlation 0.9) of p1 and p2 - (p1^2 + 1). `testDensityInfinity()` is -Inf where the squared distance r^2 = sum(x^2) from the origin has a fractional part below 0.1, i.e. for r^2 < 0.1 and on the rings k <= r^2 < k + 0.1 for k = 1, 2, ...; elsewhere it is 1.
#' @param x parameter vector: any length for `testDensityNormal()`, length 3 (or a matrix with 3 columns, one parameter vector per row) for `testDensityMultiNormal()`, length 2 for `testDensityInfinity()`
#' @param p parameter vector of length 2 (other lengths give an error)
#' @param sigma either a covariance matrix, or "strongcorrelation", or "no correlation" (see Details)
#' @return
#' * `testDensityNormal()`: the summed log density, or with sum = FALSE a vector with one log density per element of x.
#' * `testDensityMultiNormal()`: the log density, one value per row of x.
#' * `generateTestDensityMultiNormal()`: a function(x) returning the log density (as `testDensityMultiNormal()`), or with sample = TRUE a function(n) returning an n x d matrix of draws (d = 3 by default).
#' * `testDensityBanana()`: the log density.
#' * `testDensityInfinity()`: 1, or -Inf in the regions of zero density.
#' @references Laine, M. (2008) Adaptive MCMC methods with applications in environmental and geophysical models. Finnish Meteorological Institute Contributions 69. ISBN 978-951-697-662-7 (origin of the banana-shaped density, via the example of modMCMC in package FME).
#' @author Florian Hartig
#' @family test densities
#' @example inst/examples/testDensitiesHelp.R
NULL

#' @rdname testDensities
#' @param mean vector with the three mean values of the distribution
#' @param sample logical; if TRUE, a function(n) that draws n samples is returned instead of the log density
#' @param n not used; the number of samples is the argument of the returned sampling function
#' @param throwErrors for testing: probability (0 to 1) that this function stops with an error when it is called
#' @export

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


#' @rdname testDensities
#' @export
testDensityBanana <- function (p){
  if (length(p) != 2) stop("testDensityBanana needs a vector of 2 parameters")
  P <- c(p[1], p[2] - (p[1]^2+1))
  Cov <- matrix(nrow = 2, data = c(1, 0.9, 0.9, 1))
  return(mvtnorm::dmvnorm(P, mean = rep(0, length(P)), sigma = Cov, log = T))
}

#' Bivariate test density of Gelman and Meng (1991)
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


#' @rdname testDensities
#' @param sum logical; if TRUE, the sum of the log densities is returned, otherwise one value per element of x
#' @export
testDensityNormal <- function(x, sum = T){
  if(sum == T) return(sum(dnorm(x, log = T)))
  else return(dnorm(x, log = T))
}


#' @rdname testDensities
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




#' Linear test model with two parameters
#' @description A test model: returns the linear response a * env + b for a parameter vector (a, b) and an environmental covariate env (by default 20 values from -3 to 3). For examples and tests of model calibration.
#' @author Florian Hartig
#' @param x 2-dim parameter vector
#' @param env optional, environmental covariate
#' @return numeric vector `x[1] * env + x[2]`, one value per element of env
#' @example /inst/examples/testLinearModel.R
#' @family test densities
#' @export
testLinearModel <- function(x, env = NULL){
  if (is.null(env)) env = seq(-3,3,len = 20)
  x[1] * env + x[2]
}


#' @rdname testDensities
#' @param error logical; if TRUE, the function stops with an error instead of returning -Inf in the regions of zero density
#' @export
testDensityInfinity <- function(x, error = F){
  if( error == F) return(ifelse ((3*sum(x^2) %% 3) < 0.3, -Inf, 1))
  else return(ifelse ((3*sum(x^2) %% 3) < 0.3, stop("testerror"), 1))
}
