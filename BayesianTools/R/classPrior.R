#' Create a prior from a log density, a sampler and bounds
#' 
#' @description Creates a prior object from a log density function, an optional sampler and optional lower and upper bounds. The object evaluates the log prior density for a parameter vector or a matrix of parameter vectors (-Inf outside the bounds), draws from the prior, and stores bounds and best values for start values and plots. For common distributions, the specialized functions listed in Details are easier to use. 
#' 
#' @author Florian Hartig
#' @param density prior density (log). If NULL, a uniform density on lower / upper is used, normalised if the bounds are finite
#' @param sampler Sampling function for density (optional). Draws outside lower and upper are drawn again, so that the draws follow the density between the bounds (an error if hardly any draw, less than about 0.1 %, is inside). If NULL but finite lower and upper are given: uniform draws between lower and upper if no density is given; otherwise draws from the density between lower and upper by tempered SMC (see [smcSampler]), run once when the sampler is first used (a message is shown). This evaluates the density about 60 to 500 times for each of 1000 particles, i.e. seconds to minutes for a fast density, much longer for a slow one. Later draws are taken from these 1000 particles (with replacement if more are requested), so the cost does not grow with the number of draws, but estimates based on more than 1000 draws (e.g. marginalLikelihood with method "Prior") contain no more information than 1000. The SMC uses a fixed internal seed and does not change the random numbers of the session. Parameters with lower == upper are kept fixed. The draws are only approximately independent. SMC can miss modes of the density, also entirely, in particular modes of different width in more than a few (about 8) dimensions, and gives an error if the density is zero for all uniform start particles. Provide your own sampler for slow densities, multimodal densities, many parameters or when many independent draws are needed
#' @param lower vector with lower bounds of parameters
#' @param upper vector with upper bounds of parameter
#' @param best vector with "best" parameter values; if NULL and lower and upper are given, (lower + upper) / 2
#' @return An object of class prior: a list with the elements density (log prior density for a parameter vector, or for a matrix with one parameter vector per row), sampler (a function(n = NULL) that returns one draw as a vector, or n draws as a matrix with one row per draw), lower, upper, best, originalDensity (the density as provided) and further elements for internal use. If density is an object of class bayesianOutput, the result of \code{\link{createPriorDensity}}.
#' 
#' @details This is the general prior generator (factory) in BayesianTools.
#' 
#' A prior encodes the information on the model parameters that is available a priori, i.e. before confronting the model with observed data. Thus, if one knows very little about a parameter, one will tend to set a wide prior, whereas in the case of detailed information, one will set a narrow prior. 
#' 
#' To specify a prior in BT, you have to provide a n-dimensional density functions, and optionally, but highly recommended, a sampler function that generates draws from the prior density. This sampler function is used to generate start values in the MCMCs. If no sampler is provided and lower and upper are finite, draws are taken from the density by SMC (slow, see argument sampler); otherwise the setting startValue (for DEzs and DREAMzs also Z) must be given in \code{\link{runMCMC}} (for SMC, a matrix as initialParticles), and functions that draw from the prior cannot be used. The number of parameters is then taken from lower, upper or best, which need one entry per parameter, or, without them, from the argument names in \code{\link{createBayesianSetup}}. 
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
#' @note lower and upper truncate a user-provided density, but do not re-normalize it (so, if a pdf that integrated to one is truncated, the integral will in general be smaller than one). For MCMC sampling, this doesn't make a difference, but if absolute values of the prior density are a concern, one should provide a truncated density function for the prior; this is the case for the marginal likelihood methods "Chib" and "Bridge" (see the details of \code{\link{marginalLikelihood}}). Without density, the uniform prior on finite lower and upper is normalised. If the density returns NA or NaN, or gives an error, the prior is set to -Inf with a warning; +Inf or more than one value gives an error. 
#' @export
#' @family priors
#' @seealso \code{\link{createBayesianSetup}} to combine the prior with a likelihood \cr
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
      warning("Problem in the prior density, set to -Inf: ", conditionMessage(cond), call. = FALSE)
      return(-Inf)
    }
    )
    # extra check
    if (length(out) != 1) stop("the prior density must return a single number (the summed log density) per parameter vector, but returned ", length(out), " values", call. = FALSE)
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
    # fixed seed, global random number state restored: the pool does not depend on, and does not change, the random numbers of the session
    buildPool <- function() withSeed({
      message("createPrior: no sampler provided, sampling from the prior density by SMC (about 6*10^4 to 5*10^5 density evaluations, seconds to minutes, approximate); provide a sampler to createPrior() to avoid this")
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
    })
    smcDraw <- function(n){
      if (!any(free)) return(matrix(lower, n, length(lower), byrow = TRUE))
      if (is.null(pool)) pool <<- buildPool()
      pool[sample.int(nrow(pool), n, replace = n > nrow(pool)), , drop = FALSE]
    }
    sampler <- function() smcDraw(1)[1, ]
  }
  
  # without sampler, the number of parameters is only known from the bounds or best
  npar <- if(length(c(lower, upper, best))) max(length(lower), length(upper), length(best))
  if(!is.null(sampler)){
    npar <- if (fallbackSampler) length(lower) else length(sampler()) # the fallback is not called at creation
    drawSampler <- function(n=NULL){
      if(is.null(n)) out = sampler()
      else{
        if (smcFallback) out = smcDraw(n)
        else if (isTRUE(attr(sampler, "vectorised"))) out = matrix(sampler(floor(n)), nrow = floor(n), ncol = npar) # set by createPriorDensity(); user samplers may ignore n
        else if (npar == 1) out = matrix(replicate(n, sampler()))
        else if (npar >1) out = t(replicate(n, sampler(), simplify = T))
        else stop("sampler provided doesn't work")
      } 
      return(out)
    }
    # draws outside lower / upper, where the density is zero, are drawn again
    parallelSampler <- function(n = NULL){
      out <- drawSampler(n)
      x <- if(is.null(n)) as.matrix(as.vector(out)) else t(out) # one column per draw
      drawn <- ncol(x)
      while(length(bad <- which(colSums(rbind(x < lower, x > upper), na.rm = TRUE) > 0))){
        if(drawn >= 10000 && (ncol(x) - length(bad)) / drawn < 0.001) stop("createPrior: hardly any draw of the sampler lies between lower and upper; check the bounds or the sampler", call. = FALSE)
        x[, bad] <- if(is.null(n)) drawSampler() else t(drawSampler(length(bad)))
        out[] <- if(is.null(n)) x else t(x)
        drawn <- drawn + length(bad)
      }
      return(out)
    }
  } else parallelSampler = function(n = NULL){
   stop("Attempt to call the sampling function of the prior, although this function has not been provided in the Bayesian setup. A likely cause of this error is that you use a function or sampling algorithm that tries to sample from the prior. Either change the settings of your function, or provide a sampling function in your BayesianSetup (see ?createBayesianSetup, and ?createPrior)") 
  }
  
  if(!is.null(npar)){ # values of length 1 hold for all parameters
    if(uniformDensity && length(lower) == 1 && length(upper) == 1) logDensity <- logDensity * npar
    if(length(lower) == 1) lower <- rep(lower, npar)
    if(length(upper) == 1) upper <- rep(upper, npar)
    if(length(best) == 1) best <- rep(best, npar)
  }
  
  checkPrior <- function(x = NULL, z = FALSE){
    userValues <- !is.null(x)
    if(is.null(x)) { if(smcFallback || is.null(sampler)) return(invisible()); x <- parallelSampler(1000) } # draws of the fallback sampler are inside the bounds by construction (and slow to get)
    # a single start vector is checked as a one-row matrix (#293); other non-matrix values (e.g. the number of chains or Z rows for DE / DREAM) check the prior sampler instead
    if(!z && is.numeric(x) && is.null(dim(x)) && (is.null(npar) || length(x) == npar)) x <- matrix(x, nrow = 1)
    if(!is.matrix(x)) { if(smcFallback || is.null(sampler)) return(invisible()); x <- parallelSampler(1000); userValues <- FALSE }
    check <- parallelDensity(x)
      if(any(is.infinite(check))) {
        if(z) warning("Z matrix values outside prior range", call. = FALSE)
        # fixes #329 (a start value outside the prior has posterior -Inf)
        else if(userValues) stop("Start values outside the prior range or where the prior density is zero, in row(s) ", paste(which(is.infinite(check)), collapse = ", "), " of startValue; choose start values inside the prior", call. = FALSE)
        else warning("Start values outside prior range", call. = FALSE)
      }
    invisible(if(userValues) NULL else x) # the prior draws, used to detect discrete parameters (#339)
  }
  

  
  out<- list(density = parallelDensity, sampler = parallelSampler, lower = lower, upper = upper, best = best, originalDensity = density, checkStart = checkPrior, npar = npar, smcPending = smcPending, userSampler = userSampler, noSampler = is.null(sampler))
  # exact prior of a subset of the parameters, used by fixParameters()
  if(uniformDensity && !userSampler && !is.null(lower) && !is.null(upper)) out$subset <- function(i) createPrior(lower = lower[i], upper = upper[i], best = best[i])
  class(out) <- "prior"
  return(out)
}


#' Create a uniform prior between lower and upper bounds
#' @description Creates a prior object with independent uniform distributions between lower and upper for all parameters, including a sampler. The bounds must be finite, and lower must be smaller than upper.
#' @author Florian Hartig
#' @param lower vector of lower prior range for all parameters
#' @param upper vector of upper prior range for all parameters
#' @param best vector with "best" values for all parameters; if NULL, (lower + upper) / 2
#' @return An object of class prior, see \code{\link{createPrior}}.
#' @details Arguments of length 1 are recycled to the number of parameters.
#' @note for details see \code{\link{createPrior}}
#' @family priors
#' @seealso \code{\link{createBayesianSetup}} to combine the prior with a likelihood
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


#' Create a truncated normal prior
#' @description Creates a prior object with independent normal distributions for all parameters, truncated to lower and upper and normalised between them, including a sampler (draws from package msm).
#' @author Florian Hartig
#' @param mean mean of the normal distribution before truncation, for each parameter. This is the mode of the prior if it lies between lower and upper, but in general not the mean of the truncated distribution.
#' @param sd standard deviation of the normal distribution before truncation
#' @param lower vector of lower prior range for all parameters
#' @param upper vector of upper prior range for all parameters
#' @return An object of class prior, see \code{\link{createPrior}}. Its best values are (lower + upper) / 2, or mean (within the bounds) where a bound is infinite.
#' @details Arguments of length 1 are recycled to the number of parameters.
#' 
#' \figure{priorTruncatedNormal.png}{Density of a normal distribution with mean = 0 and sd = 1 (dashed) and of the truncated normal prior with the same mean and sd and lower = -1, upper = 2 (solid). The prior is zero outside the limits and scaled up between them, so that it integrates to one.}
#' @note for details see \code{\link{createPrior}}
#' @family priors
#' @seealso \code{\link{createBayesianSetup}} to combine the prior with a likelihood
#' @export
#' @example /inst/examples/createPrior.R
createTruncatedNormalPrior<- function(mean, sd, lower, upper){
  len = getPriorLength(mean, sd, lower, upper)
  lower = rep(lower, length.out = len)
  upper = rep(upper, length.out = len)
  if(any(!(sd > 0 & is.finite(sd))) || any(!is.finite(mean))) stop("createTruncatedNormalPrior: sd must be positive and finite, mean must be finite")
  if(!isTRUE(all(lower < upper))) stop("createTruncatedNormalPrior: lower must be smaller than upper for all parameters")
  logMass = log(pnorm(upper, mean, sd) - pnorm(lower, mean, sd))
  # far in a tail, this difference is inaccurate or 0 (density Inf), so it is calculated from log probabilities in the lower tail
  a = (lower - mean) / sd
  b = (upper - mean) / sd
  far = a > 5 | b < -37
  logUpper = pnorm(ifelse(a > 0, -a, b), log.p = TRUE)
  logLower = pnorm(ifelse(a > 0, -b, a), log.p = TRUE)
  logMass[far] = (logUpper + log(-expm1(logLower - logUpper)))[far]
  density <- function(x){
    if (length(x) != len) stop("parameter vector does not match prior")
    if (any(x < lower | x > upper)) return(-Inf)
    return(sum(dnorm(x, mean = mean, sd = sd, log = TRUE) - logMass))
  }
  sampler <- function(){
    msm::rtnorm(n = len, mean = mean, sd = sd, lower = lower, upper = upper)
  }
  out <- createPrior(density = density, sampler = sampler, lower = lower, upper = upper, best = defaultBest(lower, upper, mean))
  out$subset <- function(i) createTruncatedNormalPrior(rep(mean, length.out = len)[i], rep(sd, length.out = len)[i], lower[i], upper[i])
  return(out)
}


#' Create a beta prior rescaled to lower and upper bounds
#' @author Florian Hartig
#' @param a shape1 of the beta distribution 
#' @param b shape2 of the beta distribution 
#' @param upper upper values for the parameters, must be finite
#' @param lower lower values for the parameters, must be finite
#' @description Creates a prior object with independent beta distributions for all parameters, rescaled from the interval 0 to 1 to the interval between lower and upper, including a sampler.
#' @return An object of class prior, see \code{\link{createPrior}}. Its best values are (lower + upper) / 2.
#' @note for details see \code{\link{createPrior}}
#' @details The beta distribution with shape parameters a and b is calculated relative to the interval between lower and upper (default 0 and 1), and the density is normalised on this interval. Arguments of length 1 are recycled to the number of parameters.
#' 
#' \figure{priorBeta.png}{Density of the beta prior between lower = 0 and upper = 1 for a = 1, b = 1 (uniform), a = 2, b = 5 (most mass near the lower limit) and a = 10, b = 3 (most mass near the upper limit).}
#' @family priors
#' @seealso \code{\link{createBayesianSetup}} to combine the prior with a likelihood
#' @example /inst/examples/createPrior.R
#' @export
createBetaPrior<- function(a, b, lower=0, upper=1){
  len = getPriorLength(a, b, lower, upper)
  lower = rep(lower, length.out = len)
  upper = rep(upper, length.out = len)
  if(any(!(a > 0 & b > 0 & is.finite(a) & is.finite(b)))) stop("createBetaPrior: the shape parameters a and b must be positive and finite")
  if(!isTRUE(all(lower < upper))) stop("createBetaPrior: lower must be smaller than upper for all parameters")
  if(any(!is.finite(c(lower, upper)))) stop("createBetaPrior requires finite lower and upper bounds")
  range = upper - lower
  logRange = sum(log(range)) # Jacobian of the rescaling to [0, 1], normalises the density on [lower, upper] (#293)
  density <- function(x){
    if (length(x) != len) stop("parameter vector does not match prior")
    x = (x - lower) / range
    return(sum( dbeta(x, shape1 = a, shape2 = b, log=T) ) - logRange)
  }
  sampler <- function(){
    out = rbeta(n = len, shape1 = a, shape2 = b)
    return(insideBounds((out * range) + lower, lower, upper))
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

# Rounding can put draws from a prior on the open interval between lower and upper on or outside a bound, where the density is
# zero or infinite, or so close to upper that rescaling to [0, 1] gives 1; these draws are moved just inside. x is a parameter vector or a matrix with one parameter vector per row
insideBounds <- function(x, lower, upper){
  X = matrix(x, ncol = length(lower))
  gap <- function(bound) max(2 * .Machine$double.eps * abs(bound[is.finite(bound)]), .Machine$double.xmin)
  for(j in seq_along(lower)){
    if(is.finite(lower[j])) X[X[, j] <= lower[j], j] = lower[j] + gap(lower[j])
    if(is.finite(upper[j])) X[X[, j] >= upper[j] | (is.finite(lower[j]) & (X[, j] - lower[j]) / (upper[j] - lower[j]) >= 1), j] = upper[j] - gap(c(lower[j], upper[j]))
  }
  x[] = X # keeps names
  return(x)
}

# (lower + upper) / 2, or the mean (within the bounds) where this is not finite, which gave NaN or Inf
defaultBest <- function(lower, upper, mean){
  best = (lower + upper) / 2
  best[!is.finite(best)] = pmin(pmax(mean, lower), upper)[!is.finite(best)]
  return(best)
}


#' Create a prior from a posterior sample by fitting a density
#'
#' @description Fits a density to a sample, typically a posterior sample from \code{\link{runMCMC}}, and returns it as a prior object with density and sampler, truncated to lower and upper and normalised. This turns the posterior of one analysis into the prior of a new one.
#'
#' @author Florian Hartig
#' @export
#' @param sampler an object of class bayesianOutput or a matrix
#' @param method "multivariate" (default): a multivariate normal with the mean and covariance of the sample. "mixture": a mixture of multivariate normals, fitted by the EM algorithm, with the number of components chosen from \code{components} by BIC. "flexible": as "mixture", but each parameter is first transformed to normal scores by its own mixture of 1 to 5 normals; parameters with finite bounds are always transformed as with \code{transform = TRUE} (see Details).
#' @param eps a small number that avoids a singular covariance matrix, e.g. for perfectly correlated parameters: each variance (the diagonal of the covariance matrix of the sample) is increased by eps times its value. Parameters that are constant in the sample (variance 0, apart from rounding error) get the variance eps
#' @param lower vector with lower bounds of parameter for the new prior, independent of the input sample
#' @param upper vector with upper bounds of parameter for the new prior, independent of the input sample
#' @param best vector with "best" values of parameter for the new prior; if NULL, (lower + upper) / 2, or the mean of the sample (within the bounds) where this is not finite
#' @param scaling optional scaling factor for the covariance. If scaling > 1 will create a prior wider than the posterior, < 1 a prior more narrow than the posterior. Scaling is linear to the posterior width, i.e. scaling = 2 will create a prior with 2x the sd of the original posterior. For "mixture", the sample is stretched around its mean by this factor before fitting. With transform = TRUE or "flexible", scaling applies on the transformed scale, so the sd of the parameters is not multiplied exactly by this factor and can increase much more.
#' @param shrink if FALSE (default), the sample covariance is used as it is; TRUE shrinks the correlations of the sample towards zero by an amount estimated from the sample, recommended if there are only few draws per parameter and no strong correlations (about 0.9 or more; see Details)
#' @param transform if TRUE, parameters with finite bounds are transformed to an unbounded scale (logit for two finite bounds, log for one) before fitting, and the density includes the Jacobian of the transformation. Recommended if the posterior is skewed or has much mass near a bound. All sample values must then lie strictly inside the bounds. Always the case for "flexible".
#' @param components for method = "mixture" and "flexible", the numbers of components to compare by BIC; only numbers K with at least 10 draws per component and parameter (nrow(sample) / K >= 10 * ncol(sample)) are used. Does not affect the mixtures of the single parameters in "flexible"
#' @param ... parameters to pass on to the getSample function. By default, the burn-in of runMCMC output without burnin setting is discarded (start = "autoburnin"), see section "Burn-in and iteration labels" in \code{\link{getSample}}.
#'
#' @details This function fits a density estimator to a multivariate (typically a posterior) sample. The main purpose is to summarize a posterior sample as a pdf, in order to include it as a prior in a new analysis, for example when new data becomes available, or to calculate a partial Bayes factor (see \code{\link{marginalLikelihood}}).
#'
#' \strong{Estimators.} The default multivariate normal loses information if the posterior is not approximately multivariate normal. \code{transform = TRUE} captures skewness from bounds, e.g. for positive parameters close to zero, at no extra cost and in any dimension. \code{method = "mixture"} can represent multimodal or curved posteriors in low dimensions (up to about 20 parameters with 10^4 draws); in more dimensions, BIC usually selects one component, i.e. the multivariate normal. Fitting a mixture to 10^4 draws takes seconds to a few minutes. No density estimator reliably represents non-normal dependence between many parameters (about 50 or more) with the sample sizes of typical MCMC runs; simulations comparing estimators for 5 to 1000 parameters are summarised at \url{https://github.com/florianhartig/BayesianTools/blob/master/Development/Issues/88.md}.
#'
#' \code{method = "flexible"} describes the shape of each parameter separately, which needs fewer draws than describing all parameters jointly. Each parameter is transformed so that it is standard normal (normal scores), and the normal mixture of "mixture" is fitted to the transformed sample to describe the dependence between the parameters. It is meant for skewed, heavy-tailed or multimodal parameters.
#'
#' In our simulations of updates with new data (1000 draws each), "flexible" was on average the most accurate option for 11 posteriors from publications: compared with "flexible", the errors of the updated medians were 2.3 times as large with the default and 1.5 times as large with \code{transform = TRUE, method = "mixture"}. For 13 posteriors of the database posteriordb, these factors were 1.4 and 1.0.
#'
#' The other options can be better in these cases: (1) three or more non-normal parameters have a strong linear relation (e.g. a nearly fixed sum): the default and "mixture" preserve it, but not "flexible" or \code{transform = TRUE}; (2) there are only a few parameters and many draws, or a standard deviation controls the spread of other parameters, as in some hierarchical models: use \code{transform = TRUE, method = "mixture"}; (3) the posterior is nearly normal: the default is as good and much faster. Fitting "flexible" takes about 0.5 to 1 second per parameter in addition to the mixture, and an evaluation of the density about a millisecond, at least 10 times as long as with the default.
#'
#' \strong{Shrinkage.} With shrink = TRUE, the covariances (not the variances) are multiplied by 1 - lambda, where lambda is estimated from the sample as in Schaefer & Strimmer (2005). For samples much larger than the number of parameters, lambda is small for correlated parameters, but the density can still change noticeably; for independent parameters, lambda is large (close to 1 for ten or more parameters). When the sample is not much larger than the number of parameters, the sample covariance is nearly singular and the shrunk covariance gives a much better density. If parameters are strongly correlated (about 0.9 or more), however, shrinkage distorts the density, and shrink = FALSE is better already from a few draws per parameter; for very strong correlations (e.g. 0.99), it is much better, also with many draws. For "mixture" and "flexible", shrinkage applies only to the one-component fit.
#'
#' \strong{Normalisation and sampler.} The density is normalised on the box between lower and upper. For normal components, the normalising constant is calculated once when the prior is created (with \code{\link[mvtnorm]{pmvnorm}}, which takes seconds for some tens of bounded parameters and allows at most 1000 parameters with finite bounds near the sample; bounds far from the sample, where the normal has less than 10^-12 mass outside, need no calculation). With transform = TRUE or "flexible", no truncation is needed. The sampler draws from the normal or mixture and rejects draws outside the bounds; createPriorDensity() warns if less than 1% of the fitted density lies between the bounds, and stops if less than 10^-6 does. Lower must be smaller than upper for all parameters. The mixture is not suited for discrete parameters: fits in which a component collapses onto single values are discarded.
#'
#' \strong{Recursive updating.} Reliable density estimates in high-dimensional parameter spaces are difficult to obtain with any method. For updating a posterior with new data, consider these alternatives, which need no density estimate of the old posterior:
#'
#' 1. If the full dataset is available, to make a single, or infrequent updates, recompute the entire model with the full / updated data.
#'
#' 2. If the likelihood of the old data is still available: SMC (\code{\link{smcSampler}}) started from the old run, with the likelihood of the new data (see section "Updating with new data" in \code{\link{smcSampler}}). The tempering then covers only the new data. The result is exact; repeated updates work the same way.
#'
#' 3. Proposal recursive Bayes (Hooten et al. 2021): a Metropolis-Hastings sampler that proposes draws of the old posterior sample, chosen at random, and accepts them with the likelihood ratio of the new data only (see the example). It needs no density estimate and only the likelihood of the new data, assuming that old and new data are independent given the parameters. It can only return values contained in the old sample, so the old sample must be large, and with informative new data few proposals are accepted and the result contains few distinct values.
#'
#' @references Schaefer, J., & Strimmer, K. (2005). A shrinkage approach to large-scale covariance matrix estimation and implications for functional genomics. Statistical Applications in Genetics and Molecular Biology, 4(1). \doi{10.2202/1544-6115.1175}
#'
#' Hooten, M. B., Johnson, D. S., & Brost, B. M. (2021). Making recursive Bayesian inference accessible. The American Statistician, 75(2), 185-194. \doi{10.1080/00031305.2019.1665584}
#'
#' @return An object of class prior (see \code{\link{createPrior}}) with a density normalised on the box between lower and upper and a sampler. Without lower and upper, the bounds are -Inf and Inf. If best is not given, the best values are (lower + upper) / 2, or the means of the sample (within the bounds) where a bound is infinite.
#'
#' @family priors
#' @seealso \code{\link{createBayesianSetup}}, which accepts the output of \code{\link{runMCMC}} as prior and calls this function
#' @example /inst/examples/createPriorDensityHelp.R
createPriorDensity <- function(sampler, method = "multivariate", eps = 1e-10, lower = NULL, upper = NULL, best = NULL, scaling = 1, shrink = FALSE, transform = FALSE, components = 1:5, ...){

  if(!isTRUE(method %in% c("multivariate", "mixture", "flexible"))) stop("method must be \"multivariate\", \"mixture\" or \"flexible\"") # other methods returned NULL
  x = getSample(sampler, ...)
  nPars = ncol(x)
  mean = apply(x, 2, mean)
  getPriorLength(mean, lower, upper) # checks the lengths of lower / upper
  if(!is.null(lower)) lower = rep(lower, length.out = nPars)
  if(!is.null(upper)) upper = rep(upper, length.out = nPars)
  if(is.null(lower)) lower = rep(-Inf, length = length(mean))
  if(is.null(upper)) upper = rep(Inf, length = length(mean))
  if(any(lower >= upper)) stop("createPriorDensity: lower must be smaller than upper for all parameters") # as tmvtnorm, which stopped for lower == upper
  if(is.null(best)) best = defaultBest(lower, upper, mean)

  if(transform || method == "flexible"){
    tr = boundTransform(lower, upper)
    if(any((sweep(x, 2, lower, "<=") | sweep(x, 2, upper, ">="))[, tr$ix])) stop("createPriorDensity: with transform = TRUE or method = \"flexible\", all sample values must lie strictly inside lower and upper")
    if(method == "flexible"){
      tr = flexibleMargins(tr, x)
      method = "mixture"
    }
    fit = fitSampleDensity(tr$forward(x), method, eps, scaling, shrink, components, rep(-Inf, nPars), rep(Inf, nPars))
    density = function(par){
      if(any(is.infinite(par) | par <= lower & tr$ix | par >= upper & tr$ix)) return(-Inf)
      fit$density(tr$forward(par)) + tr$logJacobian(par)
    }
    sampler = function(n = 1){
      par = insideBounds(tr$backward(fit$sampler(n)), lower, upper)
      if (n == 1) par = as.vector(par)
      return(par)
    }
  } else {
    fit = fitSampleDensity(x, method, eps, scaling, shrink, components, lower, upper)
    density = fit$density
    sampler = fit$sampler
  }

  out <- createPrior(density = density, sampler = structure(sampler, vectorised = TRUE), lower = lower, upper = upper, best = best)
  return(out)
}

# Fits a normal (one component) or a normal mixture to the sample x and returns its log density and sampler, truncated to lower / upper.
# For one component without shrinkage, density and sampler give the same values and use the same random numbers as tmvtnorm::dtmvnorm(log = TRUE) and
# tmvtnorm::rtmvnorm(n = 1, algorithm = "rejection") with tmvtnorm 1.7, except that the normalising constant is calculated once (#340).
fitSampleDensity <- function(x, method, eps, scaling, shrink, components, lower, upper){
  n = nrow(x); nPars = ncol(x)
  normalFit <- function(){
    covar = cov(x) * scaling^2
    if(shrink && nPars > 1) covar = shrinkCovariance(x, covar)
    center = apply(x, 2, mean)
    list(w = 1, mean = list(center), sigma = list(addEps(covar, eps, center)))
  }
  fit = normalFit()
  if(method == "mixture"){
    components = components[n / components >= 10 * nPars]
    if(any(components > 1)){
      bic <- function(f) -2 * sum(logMixture(xs, f)) + (length(f$w) * (nPars + nPars * (nPars + 1) / 2) + length(f$w) - 1) * log(n)
      xs = sweep(sweep(x, 2, fit$mean[[1]]) * scaling, 2, fit$mean[[1]], "+") # stretched by scaling around the mean
      fits = c(if(1 %in% components) list(fit), withSeed(lapply(components[components > 1], function(K) fitNormalMixture(xs, K, eps)))) # k-means starts: deterministic, session random numbers unchanged
      fits = Filter(Negate(is.null), fits)
      if(length(fits) > 0) fit = fits[[which.min(sapply(fits, bic))]]
    }
  }
  fit$dec = lapply(fit$sigma, chol)
  logZ = log(max(0, sum(fit$w * mapply(normalBoxMass, fit$mean, fit$sigma, MoreArgs = list(lower = lower, upper = upper))))) # a tiny mass can be slightly negative
  alpha = exp(logZ)
  if(!isTRUE(alpha >= 1e-6)) stop("createPriorDensity: less than 1e-6 of the fitted density lies between lower and upper, too little for the rejection sampler; check the bounds, or use transform = TRUE")

  density = function(par){
    if(any(!is.finite(par)) || any(par < lower | par > upper)) return(-Inf)
    logMixture(matrix(par, nrow = 1), fit) - logZ
  }
  if (alpha <= 0.01) warning(sprintf("createPriorDensity: only a fraction %s of the fitted density lies between lower and upper, so the rejection sampler is slow; consider transform = TRUE", signif(alpha, 3)))
  blockSize = ceiling(max(1 / alpha, 10))
  sampler = function(n = 1){ # rejection sampling; each draw is the first accepted proposal of a block, so that n draws equal n single draws
    Y = matrix(NA, n, nPars); numAccepted = 0
    while(numAccepted < n){
      nproposals = blockSize * min(n - numAccepted, max(1, 1e6 %/% (blockSize * nPars))) # at most about 1e6 values at once
      if(length(fit$w) == 1) X = rmvnormScaled(nproposals, fit$mean[[1]], fit$sigma[[1]])
      else {
        k = sample.int(length(fit$w), nproposals, replace = TRUE, prob = fit$w)
        X = matrix(NA, nproposals, nPars)
        for(j in unique(k)) X[k == j, ] = rmvnormScaled(sum(k == j), fit$mean[[j]], fit$sigma[[j]])
      }
      ind = which(rowSums(X < rep(lower, each = nproposals) | X > rep(upper, each = nproposals)) == 0)
      ind = ind[!duplicated((ind - 1) %/% blockSize)]
      Y[numAccepted + seq_along(ind), ] = X[ind, ]
      numAccepted = numAccepted + length(ind)
    }
    if (n == 1) Y = as.vector(Y)
    return(Y)
  }
  list(density = density, sampler = sampler)
}

# mvtnorm::rmvnorm(), but if the sds differ by more than 10^5, drawn on the correlation scale: the rounding error of the
# eigenvalues is relative to the largest variance and would dominate the smallest one
rmvnormScaled <- function(n, mean, sigma){
  s = sqrt(diag(sigma))
  if(max(s) < 1e5 * min(s)) return(mvtnorm::rmvnorm(n, mean = mean, sigma = sigma))
  rep(mean, each = n) + mvtnorm::rmvnorm(n, sigma = sigma / tcrossprod(s)) * rep(s, each = n)
}

# Adds eps times the variance to the diagonal, so that a singular covariance becomes positive definite at any scale of the parameters;
# parameters that are constant in the sample (variance 0 or only rounding error of the mean) get the variance eps
addEps <- function(covar, eps, mean){
  v = diag(covar)
  covar + diag(eps * ifelse(v <= (1e-13 * abs(mean))^2, 1, v), length(v))
}

# log density of a normal mixture (fit with w, mean, sigma, dec = chol(sigma)) for the rows of X; for one component as in mvtnorm::dmvnorm
logMixture <- function(X, fit){
  if(is.null(fit$dec)) fit$dec = lapply(fit$sigma, chol)
  L = sapply(seq_along(fit$w), function(k){
    tmp = backsolve(fit$dec[[k]], t(X) - fit$mean[[k]], transpose = TRUE)
    -sum(log(diag(fit$dec[[k]]))) - 0.5 * ncol(X) * log(2 * pi) - 0.5 * colSums(tmp^2)
  })
  if(length(fit$w) == 1) return(as.vector(L))
  L = sweep(matrix(L, nrow(X)), 2, log(fit$w), "+")
  logRowSums(L)
}

# log(rowSums(exp(L))) without underflow
logRowSums <- function(L){
  m = L[cbind(seq_len(nrow(L)), max.col(L, "first"))] # row maxima, much faster than apply()
  m + log(rowSums(exp(L - m)))
}

# Gaussian mixture with K components fitted by EM, started from k-means on the standardised sample; NULL if a component collapses
fitNormalMixture <- function(x, K, eps, maxit = 200){
  n = nrow(x); nPars = ncol(x)
  v = apply(x, 2, var)
  cl = tryCatch(stats::kmeans(scale(x, scale = sqrt(v) + (v == 0)), K, nstart = 5, iter.max = 50)$cluster, error = function(e) NULL) # standardised: parameter scales can differ by orders of magnitude
  if(is.null(cl)) return(NULL) # e.g. fewer distinct values than components
  R = outer(cl, 1:K, "==") * 1
  llOld = -Inf
  for(it in 1:maxit){
    nk = colSums(R)
    if(any(nk < nPars + 1)) return(NULL)
    fit = list(w = nk / n,
               mean = lapply(1:K, function(k) colSums(x * R[, k]) / nk[k]),
               sigma = lapply(1:K, function(k) crossprod(sweep(x, 2, colSums(x * R[, k]) / nk[k]) * sqrt(R[, k])) / nk[k]))
    if(any(sapply(fit$sigma, function(S) any(diag(S) < 1e-8 * v)))) return(NULL) # a component collapsed onto (nearly) one value of a parameter, e.g. a discrete one
    fit$sigma = lapply(1:K, function(k) addEps(fit$sigma[[k]], eps, fit$mean[[k]]))
    fit$dec = lapply(fit$sigma, chol)
    L = sapply(1:K, function(k) log(fit$w[k]) + logMixture(x, list(w = 1, mean = fit$mean[k], dec = fit$dec[k])))
    ll = logRowSums(L)
    R = exp(L - ll)
    if(abs(sum(ll) - llOld) < 1e-6 * abs(sum(ll))) break
    llOld = sum(ll)
  }
  fit$dec = NULL
  fit
}

# Covariance with the correlations shrunk towards zero, intensity lambda estimated as in Schaefer & Strimmer (2005), variances unchanged
shrinkCovariance <- function(x, covar){
  n = nrow(x)
  s = sqrt(diag(cov(x)))
  if(n < 3 || all(s == 0)) return(covar)
  Xs = scale(x, scale = s + (s == 0)) # constant parameters give zero columns
  R = crossprod(Xs) / (n - 1)
  varR = n / (n - 1)^3 * (crossprod(Xs^2) - (n - 1)^2 * R^2 / n)
  off = row(R) != col(R)
  lambda = if(sum(R[off]^2) > 0) min(1, max(0, sum(varR[off]) / sum(R[off]^2))) else 0
  covar[off] = (1 - lambda) * covar[off]
  covar
}

# Mass of a normal distribution between lower and upper, calculated with a fixed seed that does not change the random numbers of the session
normalBoxMass <- function(mean, sigma, lower, upper){
  if(all(!is.finite(c(lower, upper)))) return(1)
  sd = sqrt(diag(sigma))
  if(length(mean) > 2 && sum(pnorm(lower, mean, sd) + pnorm(upper, mean, sd, lower.tail = FALSE)) < 1e-12) return(1) # 1 - sum of the marginal tail masses <= mass <= 1
  b = if(length(mean) > 2) is.finite(lower) | is.finite(upper) else TRUE # the other parameters are integrated out exactly
  if(sum(b) > 1000) stop("createPriorDensity: more than 1000 parameters with finite bounds close to the sample; use transform = TRUE")
  withSeed(as.numeric(mvtnorm::pmvnorm(lower = lower[b], upper = upper[b], mean = mean[b], sigma = sigma[b, b, drop = FALSE], algorithm = mvtnorm::GenzBretz(maxpts = 1e6, abseps = 1e-6, releps = 1e-4))))
}

# Evaluates expr with a fixed seed and restores the random number state of the session afterwards
withSeed <- function(expr, seed = 1){
  oldSeed <- if (exists(".Random.seed", globalenv(), inherits = FALSE)) get(".Random.seed", globalenv())
  on.exit(if (is.null(oldSeed)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", oldSeed, globalenv()))
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  expr
}

# logit (two finite bounds) or log (one finite bound) transformation of bounded parameters to an unbounded scale; ix marks transformed parameters
boundTransform <- function(lower, upper){
  lo = is.finite(lower) & lower < upper; up = is.finite(upper) & lower < upper
  both = lo & up; onlyLo = lo & !up; onlyUp = up & !lo
  forward = function(x){
    X = matrix(x, ncol = length(lower))
    X[, both] = qlogis(sweep(sweep(X[, both, drop = FALSE], 2, lower[both]), 2, upper[both] - lower[both], "/"))
    X[, onlyLo] = log(sweep(X[, onlyLo, drop = FALSE], 2, lower[onlyLo]))
    X[, onlyUp] = log(-sweep(X[, onlyUp, drop = FALSE], 2, upper[onlyUp]))
    if(is.matrix(x)) X else as.vector(X)
  }
  backward = function(y){
    Y = matrix(y, ncol = length(lower))
    Y[, both] = sweep(sweep(plogis(Y[, both, drop = FALSE]), 2, upper[both] - lower[both], "*"), 2, lower[both], "+")
    Y[, onlyLo] = sweep(exp(Y[, onlyLo, drop = FALSE]), 2, lower[onlyLo], "+")
    Y[, onlyUp] = -sweep(exp(Y[, onlyUp, drop = FALSE]), 2, -upper[onlyUp], "+")
    if(is.matrix(y)) Y else as.vector(Y)
  }
  logJacobian = function(x){ # log |d forward / dx| for a parameter vector
    u = (x[both] - lower[both]) / (upper[both] - lower[both])
    - sum(log(u * (1 - u) * (upper[both] - lower[both]))) - sum(log(x[onlyLo] - lower[onlyLo])) - sum(log(upper[onlyUp] - x[onlyUp]))
  }
  list(forward = forward, backward = backward, logJacobian = logJacobian, ix = lo | up)
}

# For method = "flexible": describes each parameter of the sample x, after the bound transformation tr, by a mixture of 1 to 5 normals and maps it to standard
# normal scores, so that the joint density only has to describe the dependence. Returns tr combined with this mapping, with the same interface
flexibleMargins <- function(tr, x){
  fits = apply(tr$forward(x), 2, fitMargin, simplify = FALSE)
  pad <- function(e, fill) t(sapply(fits, function(f) c(f[[e]], rep(fill, 5 - length(f$w))))) # one row per parameter
  logW = log(pad("w", 0)); mean = pad("mean", 0); sd = pad("sd", 1)
  logSum <- function(f, v, j, ...){ # log density (f = dnorm) or probability (f = pnorm) of the values v of the parameters j
    L = logW[j, , drop = FALSE] + f(v, mean[j, , drop = FALSE], sd[j, , drop = FALSE], ...)
    logRowSums(L)
  }
  score <- function(v, j){ # from the nearer tail, which is exact also far out
    p = pmin(logSum(pnorm, v, j, log.p = TRUE), 0)
    q = pmin(logSum(pnorm, v, j, lower.tail = FALSE, log.p = TRUE), 0)
    ifelse(p < q, qnorm(p, log.p = TRUE), qnorm(q, lower.tail = FALSE, log.p = TRUE))
  }
  inverse = lapply(seq_along(fits), function(j){ # interpolated on a grid around each component, linear beyond; used by the sampler only
    v = sort(unique(as.vector(outer(seq(-12, 12, length.out = 1000), fits[[j]]$sd) + rep(fits[[j]]$mean, each = 1000))))
    z = score(v, rep(j, length(v)))
    v = v[is.finite(z)]; z = z[is.finite(z)]
    ok = z > c(-Inf, cummax(z)[-length(z)]) # increasing also where rounding error is larger than the slope
    splinefun(z[ok], v[ok], method = "monoH.FC")
  })
  forward = function(x){
    y = tr$forward(x)
    y[] = score(as.vector(y), if(is.matrix(y)) as.vector(col(y)) else seq_along(y))
    y
  }
  backward = function(z){
    Z = matrix(z, ncol = length(inverse))
    for(j in seq_along(inverse)) Z[, j] = inverse[[j]](Z[, j])
    tr$backward(if(is.matrix(z)) Z else as.vector(Z))
  }
  logJacobian = function(x){
    y = tr$forward(x); j = seq_along(y)
    tr$logJacobian(x) + sum(logSum(dnorm, y, j, log = TRUE) - dnorm(score(y, j), log = TRUE))
  }
  list(forward = forward, backward = backward, logJacobian = logJacobian, ix = tr$ix)
}

# Mixture of 1 to 5 normals for one parameter, fitted by EM, number of components by BIC (at least 10 draws for each). The sds are at least 5% of the sd of the sample, so that no component collapses
fitMargin <- function(v){
  if(var(v) <= (1e-13 * abs(mean(v)))^2) return(list(w = 1, mean = mean(v), sd = 1)) # constant parameter, as in addEps
  if(length(v) > 2000) v = as.vector(quantile(v, (1:2000 - 0.5) / 2000)) # enough for the shape of one parameter
  n = length(v)
  fits = lapply(1:max(1, min(5, n %/% 10)), function(K){
    f = list(w = rep(1 / K, K), mean = as.vector(quantile(v, (1:K - 0.5) / K)), sd = rep(sd(v) / K, K), logL = -Inf)
    for(it in 1:200){
      L = matrix(rep(log(f$w), each = n) + dnorm(v, rep(f$mean, each = n), rep(f$sd, each = n), log = TRUE), n)
      logL = logRowSums(L)
      R = exp(L - logL)
      nk = colSums(R) + 1e-8
      old = f$logL
      f = list(w = nk / sum(nk), mean = colSums(v * R) / nk, logL = sum(logL))
      f$sd = pmax(sqrt(colSums(outer(v, f$mean, "-")^2 * R) / nk), 0.05 * sd(v))
      if(f$logL - old < 1e-6 * abs(f$logL)) break
    }
    f
  })
  fits[[which.min(sapply(fits, function(f) -2 * f$logL + (3 * length(f$w) - 1) * log(n)))]]
}


#' @rdname print.mcmcSampler
#' @order 6
#' @export
print.prior <- function(x, ...){
  cat('Prior: \n\n')
  
  prior = x
  info = c( "lower", "upper","best")
  maxPar =  max(length(prior$lower),length(prior$upper))
  if(maxPar == 0 && isTRUE(prior$noSampler) && is.null(prior$npar)) return(cat('no bounds, best values or sampler\n'))
  if(maxPar == 0) maxPar = if(is.null(prior$npar)) length(prior$sampler()) else prior$npar
  priorInfo = data.frame(matrix(NA, ncol = 3, nrow = maxPar))
  colnames(priorInfo) = info
  for(i in 1:3) if(!is.null(prior[[info[i]]])) priorInfo[,i] <- prior[[info[i]]]
  rownames(priorInfo) <- sapply(1:maxPar, FUN = function(x) return(paste("par",x)))
  print(priorInfo)
}
