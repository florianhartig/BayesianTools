#' Creates a standardized likelihood class
#' 
#' @author Florian Hartig
#' @param likelihood log likelihood density
#' @param names parameter names (optional)
#' @param parallel parallelization , either i) no parallelization --> F, ii) native R parallelization --> T / "auto" will select n-1 of your available cores, or provide a number for how many cores to use (parallel = 1 creates a cluster with one worker, i.e. no speed-up), or iii) external parallelization --> "external". External means that the likelihood is already able to execute parallel runs in the form of a matrix (one row per parameter vector); with sum = FALSE, it must then return a matrix with one row per observation and one column per parameter vector, as the other options do (see [WAIC]). 
#' @param catchDuplicates logical, determines whether unique parameter combinations should only be evaluated once. This is only applicable when the likelihood accepts a matrix with parameters as columns. With sum = FALSE (point-wise values), duplicates are evaluated, not copied. 
#' @param parallelOptions a list with the elements "packages" (the R packages necessary to run the likelihood function), "variables" (the objects in the global environment needed to run the likelihood function) and "dlls" (for details see [createBayesianSetup]).
#' 
#' @param sampler sampler
#' @details Without parallel evaluation (and for a single parameter vector), the likelihood is evaluated within error catching: if it gives an error, or returns NA, NaN or +Inf, the value is set to -Inf and a message is shown, and a likelihood that returns more than one value gives an error, except for point-wise values requested with sum = FALSE (see [WAIC]). With parallel = TRUE or a number of cores, an error on a worker also gives -Inf with a message. For a parameter matrix evaluated in parallel (TRUE, a number of cores or "external"), NA, NaN and +Inf are set to -Inf; with "external", errors in the likelihood are not caught. A likelihood returning more than one value per parameter vector also gives an error with parallel evaluation (except for sum = FALSE).
#' @seealso \code{\link{likelihoodIidNormal}} \cr
#'          \code{\link{likelihoodAR1}} \cr
#' @example /inst/examples/createLikelihoodHelp.R
#' @export
createLikelihood <- function(likelihood, names = NULL, parallel = F, catchDuplicates=T, 
                             sampler = NULL, parallelOptions = NULL){
  
  # check if point-wise likelihood available
  pwLikelihood = if ("sum" %in% names(as.list(args(likelihood)))) TRUE else FALSE
  
  multiValueError <- function(returned) stop("The likelihood must return a single value (the summed log-likelihood) per parameter vector, but returned ", returned, ". If point-wise values are needed (e.g. for WAIC), give the likelihood an argument sum = TRUE and return point-wise values only for sum = FALSE (see ?WAIC).", call. = FALSE)
  
  catchingLikelihood <- function(x, ...){
    out <- tryCatch(
    {
      y = likelihood(x, ...)
      if (any(y == Inf | is.nan(y) | is.na(y) | !is.numeric(y))){
        message("BayesianTools warning: positive Inf or NA / nan values, or non-numeric values occurred in the likelihood. Setting likelihood to -Inf.\n Original value was ", paste(y, collapse = ", "), " for parameters ", paste(x, collapse = ", "))
        y[is.infinite(y) | is.nan(y) | is.na(y) | !is.numeric(y)] = -Inf
      }
      y 
    },
    error=function(cond){
      message("Problem encountered in the calculation of the likelihood with parameters ", paste(x, collapse = ", "), ".\n Error message was: ", conditionMessage(cond), "\n Setting result of the parameter evaluation to -Inf.")
      return(-Inf)
    }
        )
    if (length(out) > 1 && !isFALSE(list(...)$sum)) multiValueError(paste(length(out), "values"))
    return(out)
  }

  # initalize cl 
  cl <- NULL
  
  if (parallel == T | parallel == "auto" | is.numeric(parallel)) {
    tmp <- generateParallelExecuter(likelihood, parallel, parallelOptions) 
    parallelLikelihood <- tmp$parallelFun
    cl <- tmp$cl
    parallel = T
  }

  
  parallelDensity<- function(x, ...){
    if (is.vector(x)) return(catchingLikelihood(x, ...))
    else if(is.matrix(x)){
      # a single row is evaluated serially with error catching, as a vector was before the posterior kept matrix input
      if (parallel == T && nrow(x) == 1) return(catchingLikelihood(x[1, ], ...))
      evaluate <- function(m, ...){
        res <- if (parallel == "external") likelihood(m, ...)
        else if (parallel == T) { r <- parallelLikelihood(m, ...); if (is.matrix(r)) t(r) else r } # fixes #344 (sum = FALSE: one column per parameter vector, as serially)
        else { r <- apply(m, 1, catchingLikelihood, ...); if (is.list(r)) do.call(cbind, r) else r } # sum = FALSE with errors: -Inf recycled to a column (#344)
        if (length(res) != nrow(m) && !isFALSE(list(...)$sum)) multiValueError(paste(length(res), if (length(res) == 1) "value for" else "values for", nrow(m), "parameter vectors")) # fixes #329 for parallel evaluation
        res
      }
      if(catchDuplicates == TRUE && !isFALSE(list(...)$sum)){ # pointwise values (sum = FALSE) are a matrix and are not copied
        # evaluate unique rows only and copy the values to duplicates by the first occurrence (#313);
        # "%a" gives an exact text key for each value
        key <- apply(x, 1, function(r) paste(sprintf("%a", as.numeric(r)), collapse = " "))
        wn <- which(!duplicated(key))
        out <- evaluate(x[wn, , drop = FALSE], ...)[match(key, key[wn])]
      } else out <- evaluate(x, ...)
      # fixes #313: NA, NaN and +Inf from matrix evaluation are set to -Inf, as for a single parameter vector
      bad <- is.na(out) | out == Inf
      if (any(bad)){
        message("BayesianTools warning: positive Inf or NA / nan values occurred in the likelihood for ", sum(bad), " value(s). Setting likelihood to -Inf.")
        out[bad] <- -Inf
      }
      return(out)
    }
    else stop("parameter must be vector or matrix")
  }
  out<- list(density = parallelDensity, sampler = sampler, cl = cl, pwLikelihood = pwLikelihood, parNames = names, parallel = parallel)
  class(out) <- "likelihood"
  return(out)
}



#library(mvtnorm)
#library(sparseMVN)

#' Normal / Gaussian Likelihood function
#' @author Florian Hartig
#' @param predicted vector of predicted values
#' @param observed vector of observed values
#' @param sd standard deviation of the i.i.d. normal likelihood
#' @export
likelihoodIidNormal <- function(predicted, observed, sd){
  notNAvalues = !is.na(observed)
  if (sd <= 0) return (-Inf)
  else return(sum(dnorm(predicted[notNAvalues], mean = observed[notNAvalues], sd = sd, log = T)))
}

# TODO - gibbs sample out the error terms 

#' AR1 type likelihood function
#' @author Florian Hartig
#' @param predicted vector of predicted values
#' @param observed vector of observed values
#' @param sd standard deviation of the innovations (the iid normal white noise E), not of the residuals themselves. The marginal (stationary) standard deviation of the residuals is sd / sqrt(1 - a^2).
#' @param a temporal correlation in the AR1 model
#' @note The AR1 model considers the process: \cr y(t) = a y(t-1) + E \cr E = i.i.d. N(0,sd) \cr |a| < 1 \cr At the moment, no NAs are allowed in the time series.
#' @export
likelihoodAR1 <- function(predicted, observed, sd, a){
  if (any(is.na(observed))) stop("AR1 likelihood cannot work with NAs included, split up the likelihood")
  if (sd <= 0) return (-Inf)
  if (abs(a) >= 1) return (-Inf)
  
  n = length(observed)
  
  res = predicted - observed

  # this calculates the unconditional LL for this data, see e.g. http://stat.unicas.it/downloadStatUnicas/seminari/2008/Julliard0708_1.pdf

  ll =  0.5 * (  - n * log(2*pi)
                 - n * log(sd^2) 
                 + log( 1- a^2 )
                 - (1- a^2) / sd^2 * res[1]^2
                 - 1 / sd^2 * sum( (res[2:n] - a * res[1:(n-1)])^2)
                )
  return(ll)
}
# Tests
# library(stats)
# data<-arima.sim(n=1000,model = list(ar=0.9))
# x <- ar(data, aic = F, order.max = 1)
# opt <- function(par){
#   -likelihoodAR1(data, rep(0,1000), sd = par[1], a = par[2] )
# }
# optim(c(1.1,0.7), opt  )









