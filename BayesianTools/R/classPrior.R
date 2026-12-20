#' Creates a user-defined prior class
#' 
#' @description Creates a prior object from a log density function, an optional sampler and optional lower and upper bounds. The object evaluates the log prior density for a parameter vector or a matrix of parameter vectors (-Inf outside the bounds), draws from the prior, and stores bounds and best values for start values and plots. For common distributions, the specialized functions listed in Details are easier to use. 
#' 
#' @author Florian Hartig
#' @param density prior density (log). If NULL, a uniform density on lower / upper is used, normalised if the bounds are finite
#' @param sampler Sampling function for density (optional). If NULL but finite lower and upper are given: uniform draws between lower and upper if no density is given; otherwise draws from the density between lower and upper by tempered SMC (see [smcSampler]), run once when the sampler is first used (a message is shown). This evaluates the density about 60 to 500 times for each of 1000 particles, i.e. seconds to minutes for a fast density, much longer for a slow one. Later draws are taken from these 1000 particles (with replacement if more are requested), so the cost does not grow with the number of draws, but estimates based on more than 1000 draws (e.g. marginalLikelihood with method "Prior") contain no more information than 1000. The SMC uses a fixed internal seed and does not change the random numbers of the session. Parameters with lower == upper are kept fixed. The draws are only approximately independent. SMC can miss modes of the density, also entirely, in particular modes of different width in more than a few (about 8) dimensions, and gives an error if the density is zero for all uniform start particles. Provide your own sampler for slow densities, multimodal densities, many parameters or when many independent draws are needed
#' @param lower vector with lower bounds of parameters
#' @param upper vector with upper bounds of parameter
#' @param best vector with "best" parameter values; if NULL and lower and upper are given, (lower + upper) / 2
#' @return An object of class prior: a list with the elements density (log prior density for a parameter vector, or for a matrix with one parameter vector per row), sampler (a function(n = NULL) that returns one draw as a vector, or n draws as a matrix with one row per draw), lower, upper, best, originalDensity (the density as provided) and further elements for internal use. If density is an object of class bayesianOutput, the result of \code{\link{createPriorDensity}}.
#' 
#' @details This is the general prior generator (factory) in BayesianTools.
#' 
#' A prior encodes the information on the model parameters that is available a priori, i.e. before confronting the model with observed data. Thus, if one knows very little about a parameter, one will tend to set a wide prior, whereas in the case of detailed information, one will set a narrow prior. 
#' 
#' To specify a prior in BT, you have to provide a n-dimensional density functions, and optionally, but highly recommended, a sampler function that generates draws from the prior density. This sampler function is used to generate start values in the MCMCs. If no sampler is provided and lower and upper are finite, draws are taken from the density by SMC (slow, see argument sampler); otherwise the user will have to provide explicit starting values for many of the MCMC samplers. 
#' 
#' The prior constructors of the package (bounds: lower and upper); if your prior fits one of the specialized functions, their use is preferred:
#'
#' | Function | Specified by | Sampler | Typical use |
#' |:--|:--|:--|:--|
#' | [createPrior()] | log density, bounds | given or SMC | any other prior |
#' | [createUniformPrior()] | finite bounds | exact | little information |
#' | [createBetaPrior()] | a, b, bounds (0, 1) | exact | fixed interval |
#' | [createTruncatedNormalPrior()] | mean, sd, bounds | exact | guess with an error |
#' | [createPriorDensity()] | a sample, bounds | exact | previous posterior |
#'
#' createPrior calls \code{\link{createPriorDensity}} if density is an object of class bayesianOutput. This facilitates the Bayesian cycle of a past posterior being a new prior.
#'
#' @note lower and upper truncate a user-provided density, but do not re-normalize it (so, if a pdf that integrated to one is truncated, the integral will in general be smaller than one). For MCMC sampling, this doesn't make a difference, but if absolute values of the prior density are a concern, one should provide a truncated density function for the prior; this is the case for the marginal likelihood methods "Chib" and "Bridge" (see the details of \code{\link{marginalLikelihood}}). Without density, the uniform prior on finite lower and upper is normalised. If the density returns NA or NaN, or gives an error, the prior is set to -Inf with a warning; +Inf gives an error. 
#' @export
#' @seealso \code{\link{createPriorDensity}} \cr
#'          \code{\link{createBetaPrior}} \cr
#'          \code{\link{createUniformPrior}} \cr
#'          \code{\link{createTruncatedNormalPrior}}\cr
#'          \code{\link{createBayesianSetup}}\cr
#'          \code{\link{print.prior}}\cr
#' @example /inst/examples/createPrior.R
createPrior <- function(density = NULL, sampler = NULL, lower = NULL, upper = NULL, best = NULL){
  
  # case density is a Bayesian Posterior
  if(inherits(density,"bayesianOutput")) return(createPriorDensity(density, lower = lower, upper = upper, best = best))
  
  if(! is.null(lower) & ! is.null(upper)){
    len = getPriorLength(lower, upper)
    lower = rep(lower, length.out = len)
    upper = rep(upper, length.out = len)
    if(any(lower > upper)) stop("prior with lower values > upper")
  }
  
  if(is.null(best) & ! is.null(lower) & ! is.null(upper)) best = (upper + lower) / 2
  
  uniformDensity <- is.null(density)
  userSampler <- !is.null(sampler)
  # if no density is provided: uniform on lower / upper, normalised if the bounds are finite
  if (is.null(density)){
    logDensity = 0
    if(! is.null(lower) & ! is.null(upper)){
      range = upper - lower
      if(all(is.finite(range))) logDensity = - sum(log(range[range > 0])) # fixed parameters (lower == upper) are not normalised
    }
    density <- function(x){
      return(logDensity) 
    }
  }

  catchingPrior <- function(x){
    
    # check if bounds are respected
    if(!is.null(lower)){
      if (any(x < lower)) return(-Inf)
    } 
    if(!is.null(upper)){
      if (any(x > upper)) return(-Inf)
    }
    
    # calculate prior density within try-catch statement
    out <- tryCatch(
    {
      density(x)
    },
    error=function(cond) {
      warning("Problem in the prior", cond)
      return(-Inf)
    }
    )
    # extra check
    if (is.na(out)){ # NA or NaN, as in the likelihood wrapper
      warning("BayesianTools: NA or NaN returned by the prior density; set to -Inf")
      return(-Inf)
    }
    if (out == Inf) stop("Inf encountered in prior")

    return(out)
  }
  
  parallelDensity<- function(x){
    if (is.vector(x)) return(catchingPrior(x))
    else if(is.matrix(x)) return(apply(x, 1, catchingPrior))
    else stop("parameter must be vector or matrix")
  }
  
  # Check and parallelize the sampler
  # if no sampler is passed, but finite lower and upper, sample from the density within the bounds
  fallbackSampler <- is.null(sampler) && !is.null(lower) && !is.null(upper) && all(is.finite(c(lower, upper)))
  smcFallback <- fallbackSampler && !uniformDensity
  smcPending <- function() FALSE
  if (fallbackSampler && uniformDensity) sampler <- function() runif(length(lower), lower, upper) # one value per parameter, not one in total
  if (smcFallback) { # tempered SMC from uniform on the box to the density (#63), run when the sampler is first used; draws are taken from the resulting particles
    free <- lower < upper # fixed parameters are not sampled
    pool <- NULL
    smcPending <- function() any(free) && is.null(pool) # TRUE as long as drawing would start the SMC run
    buildPool <- function(){
      message("createPrior: no sampler provided, sampling from the prior density by SMC (about 6*10^4 to 5*10^5 density evaluations, seconds to minutes, approximate); provide a sampler to createPrior() to avoid this")
      # fixed seed, global random number state restored: the pool does not depend on, and does not change, the random numbers of the session
      oldSeed <- if (exists(".Random.seed", globalenv(), inherits = FALSE)) get(".Random.seed", globalenv())
      on.exit(if (is.null(oldSeed)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", oldSeed, globalenv()))
      set.seed(1, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
      # a density that always fails or returns a vector gives its own error, not an SMC failure
      v <- lapply(1:5, function(i) tryCatch(density(runif(length(lower), lower, upper)), error = function(e) e))
      failed <- vapply(v, inherits, NA, "error")
      if (all(failed)) stop("density failed: ", conditionMessage(v[[1]]), call. = FALSE)
      if (!all(vapply(v[!failed], function(z) length(z) == 1 && (is.numeric(z) || is.na(z)), NA))) stop("density must return a single number", call. = FALSE)
      target <- function(x){ y <- lower; y[free] <- x; catchingPrior(y) }
      x <- tryCatch(suppressWarnings(smcSampler(createBayesianSetup(target, prior = createUniformPrior(lower[free], upper[free])), initialParticles = 1000, ess.limit = 0.9, lastMutateSteps = max(20, 4 * sum(free)), message = FALSE)$particles),
        error = function(e) if (grepl("time limit", conditionMessage(e))) stop(e) else
          stop("Sampling from the prior density between lower and upper failed (", conditionMessage(e), "); check the density or provide a sampler to createPrior()", call. = FALSE))
      full <- matrix(lower, nrow(x), length(lower), byrow = TRUE)
      full[, free] <- x
      full
    }
    smcDraw <- function(n){
      if (!any(free)) return(matrix(lower, n, length(lower), byrow = TRUE))
      if (is.null(pool)) pool <<- buildPool()
      pool[sample.int(nrow(pool), n, replace = n > nrow(pool)), , drop = FALSE]
    }
    sampler <- function() smcDraw(1)[1, ]
  }
  
  npar <- NULL
  if(!is.null(sampler)){
    npar <- if (fallbackSampler) length(lower) else length(sampler()) # the fallback is not called at creation
    parallelSampler <- function(n=NULL){
      if(is.null(n)) out = sampler()
      else{
        if (smcFallback) out = smcDraw(n)
        else if (npar == 1) out = matrix(replicate(n, sampler()))
        else if (npar >1) out = t(replicate(n, sampler(), simplify = T))
        else stop("sampler provided doesn't work")
      } 
      return(out)
    }
  } else parallelSampler = function(n = NULL){
   stop("Attempt to call the sampling function of the prior, although this function has not been provided in the Bayesian setup. A likely cause of this error is that you use a function or sampling algorithm that tries to sample from the prior. Either change the settings of your function, or provide a sampling function in your BayesianSetup (see ?createBayesianSetup, and ?createPrior)") 
  }
  
  checkPrior <- function(x = NULL, z = FALSE){
    userValues <- !is.null(x)
    if(is.null(x)) { if(smcFallback) return(invisible()); x <- parallelSampler(1000) } # draws of the fallback sampler are inside the bounds by construction (and slow to get)
    if(is.function(x)) x <- x()
    # a single start vector is checked as a one-row matrix (#293); other non-matrix values (e.g. the number of chains or Z rows for DE / DREAM) check the prior sampler instead
    if(!z && is.numeric(x) && is.null(dim(x)) && isTRUE(length(x) == npar)) x <- matrix(x, nrow = 1)
    if(!is.matrix(x)) { if(smcFallback) return(invisible()); x <- parallelSampler(1000); userValues <- FALSE }
    check <- parallelDensity(x)
      if(any(is.infinite(check))) {
        if(z) warning("Z matrix values outside prior range", call. = FALSE)
        # fixes #329 (a start value outside the prior has posterior -Inf)
        else if(userValues) stop("Start values outside the prior range or where the prior density is zero, in row(s) ", paste(which(is.infinite(check)), collapse = ", "), " of startValue; choose start values inside the prior", call. = FALSE)
        else warning("Start values outside prior range", call. = FALSE)
      }
    invisible(if(userValues) NULL else x) # the prior draws, used to detect discrete parameters (#339)
  }
  

  
  out<- list(density = parallelDensity, sampler = parallelSampler, lower = lower, upper = upper, best = best, originalDensity = density, checkStart = checkPrior, npar = npar, smcPending = smcPending, userSampler = userSampler)
  # exact prior of a subset of the parameters, used by fixParameters()
  if(uniformDensity && !userSampler && !is.null(lower) && !is.null(upper)) out$subset <- function(i) createPrior(lower = lower[i], upper = upper[i], best = best[i])
  class(out) <- "prior"
  return(out)
}


#' Convenience function to create a simple uniform prior distribution
#' @description Creates a prior object with independent uniform distributions between lower and upper for all parameters, including a sampler. The bounds must be finite, and lower must be smaller than upper.
#' @author Florian Hartig
#' @param lower vector of lower prior range for all parameters
#' @param upper vector of upper prior range for all parameters
#' @param best vector with "best" values for all parameters; if NULL, (lower + upper) / 2
#' @return An object of class prior, see \code{\link{createPrior}}.
#' @details Arguments of length 1 are recycled to the number of parameters.
#' @note for details see \code{\link{createPrior}}
#' @seealso \code{\link{createPriorDensity}}, \code{\link{createPrior}}, \code{\link{createBetaPrior}}, \code{\link{createTruncatedNormalPrior}}, \code{\link{createBayesianSetup}} 
#' @example /inst/examples/createPrior.R
#' @export
createUniformPrior<- function(lower, upper, best = NULL){
  if(any(!is.finite(c(lower, upper)))) stop("createUniformPrior requires finite lower and upper bounds")
  len = getPriorLength(lower, upper)
  if(!isTRUE(all(lower < upper))) stop("createUniformPrior: lower must be smaller than upper for all parameters; for fixed parameters, use createPrior(lower = , upper = )")
  density <- function(x){
    if (length(x) != len) stop("parameter vector does not match prior")
    else return(sum(dunif(x, min = lower, max = upper, log = T)))
  }
  out <- createPrior(density = density, sampler = function() runif(len, lower, upper), lower = lower, upper = upper, best = best) # explicit sampler: no SMC needed
  out$subset <- function(i) createUniformPrior(out$lower[i], out$upper[i], out$best[i])
  return(out)
}


#' Convenience function to create a truncated normal prior
#' @description Creates a prior object with independent normal distributions for all parameters, truncated to lower and upper and normalised between them, including a sampler (density and draws from package msm).
#' @author Florian Hartig
#' @param mean mean of the normal distribution before truncation, for each parameter. This is the mode of the prior if it lies between lower and upper, but in general not the mean of the truncated distribution.
#' @param sd standard deviation of the normal distribution before truncation
#' @param lower vector of lower prior range for all parameters
#' @param upper vector of upper prior range for all parameters
#' @return An object of class prior, see \code{\link{createPrior}}. Its best values are (lower + upper) / 2 (NaN or infinite if a bound is infinite), not mean.
#' @details Arguments of length 1 are recycled to the number of parameters.
#' 
#' \figure{priorTruncatedNormal.png}{Density of a normal distribution with mean = 0 and sd = 1 (dashed) and of the truncated normal prior with the same mean and sd and lower = -1, upper = 2 (solid). The prior is zero outside the limits and scaled up between them, so that it integrates to one.}
#' @note for details see \code{\link{createPrior}}
#' @seealso \code{\link{createPriorDensity}} \cr
#'          \code{\link{createPrior}} \cr
#'          \code{\link{createBetaPrior}} \cr
#'          \code{\link{createUniformPrior}} \cr
#'          \code{\link{createBayesianSetup}} \cr
#' @export
#' @example /inst/examples/createPrior.R
createTruncatedNormalPrior<- function(mean, sd, lower, upper){
  len = getPriorLength(mean, sd, lower, upper)
  lower = rep(lower, length.out = len)
  upper = rep(upper, length.out = len)
  if(any(!(sd > 0 & is.finite(sd))) || any(!is.finite(mean))) stop("createTruncatedNormalPrior: sd must be positive and finite, mean must be finite")
  if(!isTRUE(all(lower < upper))) stop("createTruncatedNormalPrior: lower must be smaller than upper for all parameters")
  density <- function(x){
    if (length(x) != len) stop("parameter vector does not match prior")
    else return(sum(msm::dtnorm(x, mean = mean, sd = sd, lower = lower, upper = upper, log = T)))
  }
  sampler <- function(){
    msm::rtnorm(n = len, mean = mean, sd = sd, lower = lower, upper = upper)
  }
  out <- createPrior(density = density, sampler = sampler, lower = lower, upper = upper)
  out$subset <- function(i) createTruncatedNormalPrior(rep(mean, length.out = len)[i], rep(sd, length.out = len)[i], lower[i], upper[i])
  return(out)
}


#' Convenience function to create a beta prior
#' @author Florian Hartig
#' @param a shape1 of the beta distribution 
#' @param b shape2 of the beta distribution 
#' @param upper upper values for the parameters
#' @param lower lower values for the parameters
#' @description Creates a prior object with independent beta distributions for all parameters, rescaled from the interval 0 to 1 to the interval between lower and upper, including a sampler.
#' @return An object of class prior, see \code{\link{createPrior}}. Its best values are (lower + upper) / 2.
#' @note for details see \code{\link{createPrior}}
#' @details The beta distribution with shape parameters a and b is calculated relative to the interval between lower and upper (default 0 and 1), and the density is normalised on this interval. Arguments of length 1 are recycled to the number of parameters.
#' 
#' \figure{priorBeta.png}{Density of the beta prior between lower = 0 and upper = 1 for a = 1, b = 1 (uniform), a = 2, b = 5 (most mass near the lower limit) and a = 10, b = 3 (most mass near the upper limit).}
#' @seealso \code{\link{createPriorDensity}} \cr
#'          \code{\link{createPrior}} \cr
#'          \code{\link{createTruncatedNormalPrior}} \cr
#'          \code{\link{createUniformPrior}} \cr
#'          \code{\link{createBayesianSetup}} \cr
#' @example /inst/examples/createPrior.R
#' @export
createBetaPrior<- function(a, b, lower=0, upper=1){
  len = getPriorLength(a, b, lower, upper)
  lower = rep(lower, length.out = len)
  upper = rep(upper, length.out = len)
  if(any(!(a > 0 & b > 0 & is.finite(a) & is.finite(b)))) stop("createBetaPrior: the shape parameters a and b must be positive and finite")
  if(!isTRUE(all(lower < upper))) stop("createBetaPrior: lower must be smaller than upper for all parameters")
  range = upper - lower
  logRange = sum(log(range)) # Jacobian of the rescaling to [0, 1], normalises the density on [lower, upper] (#293)
  density <- function(x){
    if (length(x) != len) stop("parameter vector does not match prior")
    x = (x - lower) / range
    return(sum( dbeta(x, shape1 = a, shape2 = b, log=T) ) - logRange)
  }
  sampler <- function(){
    out = rbeta(n = len, shape1 = a, shape2 = b)
    out = (out * range) + lower
    return(out)
  }
  out <- createPrior(density = density, sampler = sampler, lower = lower, upper = upper)
  out$subset <- function(i) createBetaPrior(rep(a, length.out = len)[i], rep(b, length.out = len)[i], lower[i], upper[i])
  return(out)
}


# Number of parameters of a prior from its arguments; arguments of length 1 are recycled, NULL arguments are ignored
getPriorLength <- function(...){
  lens = lengths(Filter(Negate(is.null), list(...)))
  len = max(lens)
  if(! all(lens %in% c(1, len))) stop("prior arguments must have length 1 or the number of parameters")
  return(len)
}


#' Fits a density function to a multivariate sample
#' 
#' @description Fits a multivariate normal distribution (mean and covariance of the sample, truncated to lower and upper) to a sample, typically a posterior sample from \code{\link{runMCMC}}, and returns it as a prior object with density and sampler (package tmvtnorm). This turns the posterior of one analysis into the prior of a new one.
#' 
#' @author Florian Hartig
#' @export
#' @param sampler an object of class bayesianOutput or a matrix 
#' @param method method to generate prior - default and currently only option is multivariate
#' @param eps a small number that is added to the variances (the diagonal of the covariance matrix of the sample), multiplied by the variance if it is larger than 1, to avoid a singular covariance matrix, e.g. for parameters that are identical in the sample
#' @param lower vector with lower bounds of parameter for the new prior, independent of the input sample
#' @param upper vector with upper bounds of parameter for the new prior, independent of the input sample
#' @param best vector with "best" values of parameter for the new prior; if NULL, (lower + upper) / 2, or the mean of the sample (within the bounds) where this is not finite
#' @param scaling optional scaling factor for the covariance. If scaling > 1 will create a prior wider than the posterior, < 1 a prior more narrow than the posterior. Scaling is linear to the posterior width, i.e. scaling = 2 will create a prior with 2x the sd of the original posterior. 
#' @param ... parameters to pass on to the getSample function. By default, the burn-in of runMCMC output without burnin setting is discarded (start = "autoburnin"), see section "Burn-in and iteration labels" in \code{\link{getSample}}.
#' 
#' @details This function fits a density estimator to a multivariate (typically a posterior) sample. The main purpose is to summarize a posterior sample as a pdf, in order to include it as a prior in a new analysis, for example when new data becomes available, or to calculate a fractional Bayes factor (see \code{\link{marginalLikelihood}}).
#' 
#' The only density estimator implemented is the multivariate normal, so information is lost if the posterior is not approximately multivariate normal, which is likely with weak data. More generally, reliable density estimates in high-dimensional parameter spaces are difficult to obtain with any method. 
#'  
#' For that reason, it is usually recommended to not update the posterior with this option, but rather:
#' 
#' 1. If the full dataset is available, to make a single, or infrequent updates, recompute the entire model with the full / updated data
#' 
#' 2. For frequent updates, consider using SMC instead of MCMC sampling. SMC sampling doesn't require an analytical summary of the posterior. 
#' 
#' @return An object of class prior (see \code{\link{createPrior}}) with a truncated multivariate normal density and sampler. Without lower and upper, the bounds are -Inf and Inf. If best is not given, the best values are (lower + upper) / 2, or the means of the sample (within the bounds) where a bound is infinite.
#' 
#' @seealso \code{\link{createPrior}} \cr
#'          \code{\link{createBetaPrior}} \cr
#'          \code{\link{createTruncatedNormalPrior}} \cr
#'          \code{\link{createUniformPrior}} \cr
#'          \code{\link{createBayesianSetup}} \cr
#' @example /inst/examples/createPrior.R
createPriorDensity <- function(sampler, method = "multivariate", eps = 1e-10, lower = NULL, upper = NULL, best = NULL, scaling = 1, ...){
  
  if(method != "multivariate") stop("method must be \"multivariate\"") # other methods returned NULL
  x = getSample(sampler, ...)

  if(method == "multivariate"){
    nPars = ncol(x)
    covar = cov(x) * scaling^2
    covar = covar + diag(eps * pmax(diag(covar), 1), nPars) # on the diagonal only and relative to large variances, so that a singular covariance becomes positive definite
    mean = apply(x, 2, mean)
    getPriorLength(mean, lower, upper) # checks the lengths of lower / upper
    if(!is.null(lower)) lower = rep(lower, length.out = nPars)
    if(!is.null(upper)) upper = rep(upper, length.out = nPars)
    if(is.null(lower)) lower = rep(-Inf, length = length(mean))
    if(is.null(upper)) upper = rep(Inf, length = length(mean))
    if(is.null(best)){ # the mean (within the bounds) where (lower + upper) / 2 is not finite, which gave NaN
      best = (lower + upper) / 2
      best[!is.finite(best)] = pmin(pmax(mean, lower), upper)[!is.finite(best)]
    }
    
    density = function(par){
      dens = tmvtnorm::dtmvnorm(x = par, mean = mean, sigma = covar, log = T, lower = lower, upper = upper)
      return(dens)
    }
    
    sampler = function(n=1){
      par <- tmvtnorm::rtmvnorm(n = n, mean = mean, sigma = covar, lower = lower, upper = upper, algorithm = "rejection")
      if (n == 1) par = as.vector(par)
      return(par)
    }

    out <- createPrior(density = density, sampler = sampler, lower = lower, upper = upper, best = best)
    return(out)
  }
}



#' Print object of prior class
#' @description Prints a table with the lower and upper limits and the best value of each parameter of a prior.
#' @param x object of a prior
#' @param ... additional parameters
#' @return The printed table (a data.frame), invisibly.
#' @author Maximilian Pichler
#' @export
#' @seealso [createPrior]
#' 
print.prior <- function(x, ...){
  cat('Prior: \n\n')
  
  prior = x
  info = c( "lower", "upper","best")
  maxPar =  max(length(prior$lower),length(prior$upper))
  if(maxPar == 0) maxPar = length(prior$sampler())
  priorInfo = data.frame(matrix(NA, ncol = 3, nrow = maxPar))
  colnames(priorInfo) = info
  for(i in 1:3) if(!is.null(prior[[info[i]]])) priorInfo[,i] <- prior[[info[i]]]
  rownames(priorInfo) <- sapply(1:maxPar, FUN = function(x) return(paste("par",x)))
  print(priorInfo)
}
