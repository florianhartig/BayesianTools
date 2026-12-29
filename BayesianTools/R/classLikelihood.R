#' Create a likelihood object from a log likelihood function
#' @description Creates a likelihood object from a log likelihood function. The object evaluates the function for a parameter vector or a matrix of parameter vectors, catches errors and NA, NaN or +Inf values (see Details), and can evaluate a matrix in parallel; createBayesianSetup() combines it with a prior.
#' 
#' @author Florian Hartig
#' @param likelihood log likelihood density
#' @param names parameter names (optional)
#' @inheritParams createBayesianSetup
#' @param parallelOptions list with the elements "packages", "variables" and "dlls", which determine what is loaded on the workers of the R cluster (see \code{\link{createBayesianSetup}}). Elements that are not given keep their defaults (all attached packages, all objects of the global environment, no DLLs); this also holds for parallelOptions = NULL, the default here.
#' @param parallel parallelization option, as in \code{\link{createBayesianSetup}}: FALSE, TRUE or "auto", a number of workers, or "external". With "external", the likelihood receives a matrix with one parameter vector per row and returns one value per row; with sum = FALSE, the likelihood must return a matrix with one row per observation and one column per parameter vector, as the other options do (see \code{\link{WAIC}}).
#' 
#' @param sampler optional function that simulates data from the likelihood (stored in the object, not used by the samplers)
#' @return An object of class likelihood: a list with the function density (log likelihood for a parameter vector or matrix), sampler, cl (the cluster, if parallel), pwLikelihood (TRUE if the likelihood has an argument sum), parNames and parallel (the parallel setting; TRUE for a cluster).
#' @details Without parallel evaluation (and for a single parameter vector), the likelihood is evaluated within error catching: if it gives an error, or returns NA, NaN or +Inf, the value is set to -Inf and a message is shown, and a likelihood that returns no value or more than one value gives an error, except for point-wise values requested with sum = FALSE (see [WAIC]). With parallel = TRUE or a number of cores, an error on a worker also gives -Inf with a message. For a parameter matrix evaluated in parallel (TRUE, a number of cores or "external"), NA, NaN and +Inf are set to -Inf; with "external", errors in the likelihood are not caught. A single parameter vector is passed to a likelihood for "external" as a matrix with one row; if this gives an error, the likelihood is called again with the vector. A likelihood returning more than one value per parameter vector also gives an error with parallel evaluation (except for sum = FALSE). During a call of \code{\link{runMCMC}}, repeated messages are not shown (nor more than four different errors); if there are more, their numbers are given at the end of the run.
#' @family BayesianSetup
#' @example /inst/examples/createLikelihoodHelp.R
#' @export
createLikelihood <- function(likelihood, names = NULL, parallel = F, catchDuplicates=T, 
                             sampler = NULL, parallelOptions = NULL){
  
  if (is.character(parallel) && !(parallel %in% c("auto", "external")) || is.numeric(parallel) && !isTRUE(parallel >= 1)) stop("parallel must be TRUE, FALSE, \"auto\", \"external\" or a number of cores")

  # check if point-wise likelihood available
  pwLikelihood = if ("sum" %in% names(as.list(args(likelihood)))) TRUE else FALSE
  
  multiValueError <- function(returned) stop("The likelihood must return a single value (the summed log-likelihood) per parameter vector, but returned ", returned, ". If point-wise values are needed (e.g. for WAIC), give the likelihood an argument sum = TRUE and return point-wise values only for sum = FALSE (see ?WAIC).", call. = FALSE)
  
  # fixes #181 (likelihoods for "external" that only take a matrix): a vector is passed as a matrix with one row;
  # if this fails, as a vector (e.g. the cluster used for matrices was stopped after the run)
  likelihoodVector <- if (!identical(parallel, "external")) likelihood else function(x, ...){
    tryCatch(likelihood(t(x), ...), error = function(cond){
      y <- tryCatch(likelihood(x, ...), error = function(e) stop(cond))
      if (length(y) > 1 && !isFALSE(list(...)$sum)) stop(cond) # e.g. as.matrix(x) of a vector: one value per parameter
      y
    })
  }

  catchingLikelihood <- function(x, ...){
    out <- tryCatch(
    {
      y = likelihoodVector(x, ...)
      if (any(y == Inf | is.nan(y) | is.na(y) | !is.numeric(y))){
        likelihoodMessage("value", 1, "BayesianTools warning: positive Inf or NA / nan values, or non-numeric values occurred in the likelihood. Setting likelihood to -Inf.\n Original value was ", paste(y, collapse = ", "), " for parameters ", paste(x, collapse = ", "))
        y[is.infinite(y) | is.nan(y) | is.na(y) | !is.numeric(y)] = -Inf
      }
      y 
    },
    error=function(cond){
      likelihoodMessage("error", 1, "Problem encountered in the calculation of the likelihood with parameters ", paste(x, collapse = ", "), ".\n Error message was: ", conditionMessage(cond), "\n Setting result of the parameter evaluation to -Inf.", text = conditionMessage(cond))
      return(-Inf)
    }
        )
    if (length(out) == 0) multiValueError("nothing (NULL or a vector of length 0)")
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
        likelihoodMessage("value", sum(bad), "BayesianTools warning: positive Inf or NA / nan values occurred in the likelihood for ", sum(bad), " value(s). Setting likelihood to -Inf.")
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



# Messages about likelihood values that are set to -Inf: during a call of runMCMC(), each error text (at most four) and the
# first NA, NaN or +Inf are shown once, and countLikelihoodMessages() gives their numbers at the end
likelihoodProblems <- new.env()

likelihoodMessage <- function(type, n, ..., text = type){
  if(is.null(likelihoodProblems$n)) return(message(...))
  likelihoodProblems$n[type] <- likelihoodProblems$n[type] + n
  text <- paste(text, collapse = " ")
  if(text %in% likelihoodProblems$shown || (type == "error" && length(setdiff(likelihoodProblems$shown, "value")) >= 4)) return(invisible())
  likelihoodProblems$shown <- c(likelihoodProblems$shown, text)
  message(..., if(length(likelihoodProblems$shown) == 1) "\n Repeated messages are not shown; if there are more, their number is given at the end of the run.")
}

countLikelihoodMessages <- function(){
  n <- likelihoodProblems$n
  likelihoodProblems$n <- likelihoodProblems$shown <- NULL
  what <- c("error(s) in the likelihood", "value(s) of the likelihood that were NA, NaN, +Inf or not numeric")
  if(any(n > 1)) message("runMCMC: ", paste(n[n > 0], what[n > 0], collapse = " and "), "; the likelihood was set to -Inf for these parameters")
}


#library(mvtnorm)
#library(sparseMVN)

#' Log likelihood for independent normal errors
#' @description Calculates the log likelihood of observed values given predicted values under independent normal errors with a common standard deviation, i.e. the sum of the normal log densities of the residuals. Missing observations are left out. A helper for writing likelihood functions, e.g. for createBayesianSetup().
#' @author Florian Hartig
#' @param predicted vector of predicted values
#' @param observed vector of observed values, of the same length as predicted, or a single value
#' @param sd standard deviation of the i.i.d. normal likelihood
#' @return the log likelihood (a single value); -Inf if sd <= 0
#' @family BayesianSetup
#' @examples
#' predicted <- 1:10
#' observed <- predicted + rnorm(10, sd = 0.5)
#' likelihoodIidNormal(predicted, observed, sd = 0.5)
#' @export
likelihoodIidNormal <- function(predicted, observed, sd){
  if (length(predicted) != length(observed) && length(observed) != 1) stop("likelihoodIidNormal: predicted and observed must have the same length")
  notNAvalues = !is.na(observed)
  if (sd <= 0) return (-Inf)
  else return(sum(dnorm(predicted[notNAvalues], mean = observed[notNAvalues], sd = sd, log = T)))
}

# TODO - gibbs sample out the error terms 

#' Log likelihood for first-order autoregressive (AR1) errors
#' @description Calculates the exact log likelihood of observed values given predicted values when the residuals follow a stationary first-order autoregressive (AR1) process with normal innovations. A helper for writing likelihood functions for time series with autocorrelated errors.
#' @author Florian Hartig
#' @param predicted vector of predicted values, of the same length as observed, or a single value
#' @param observed vector of observed values
#' @param sd standard deviation of the innovations (the iid normal white noise E), not of the residuals themselves. The marginal (stationary) standard deviation of the residuals is sd / sqrt(1 - a^2).
#' @param a temporal correlation in the AR1 model
#' @return the log likelihood (a single value); -Inf if sd <= 0 or |a| >= 1
#' @note The AR1 model considers the residuals r = predicted - observed as the process: \cr r(t) = a r(t-1) + E \cr E = i.i.d. N(0,sd) \cr |a| < 1 \cr A single observation has the stationary density N(0, sd / sqrt(1 - a^2)). At the moment, no NAs are allowed in the time series.
#' @family BayesianSetup
#' @seealso \code{\link{likelihoodIidNormal}} for independent errors, which gives the same value as a = 0
#' @examples
#' predicted <- 1:10
#' observed <- predicted + rnorm(10, sd = 0.5)
#' likelihoodAR1(predicted, observed, sd = 0.5, a = 0.3)
#' @export
likelihoodAR1 <- function(predicted, observed, sd, a){
  if (length(predicted) != length(observed) && (length(predicted) != 1 || length(observed) == 0)) stop("likelihoodAR1: predicted and observed must have the same length")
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
                 - 1 / sd^2 * sum( (res[-1] - a * res[-n])^2) # empty for n = 1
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









