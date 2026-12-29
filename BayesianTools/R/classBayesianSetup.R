
#' Create a BayesianSetup from a likelihood and a prior
#' @description Combines a prior and a likelihood into a BayesianSetup, the object that \code{\link{runMCMC}} and the other functions of the package sample from or evaluate. The setup contains the prior, the likelihood and the posterior (log prior plus log likelihood) as objects with density functions for a parameter vector or a matrix of parameter vectors, together with the parameter names, the plotting ranges and the parallelization setting. The prior can be given as a prior object, a density function or as lower and upper bounds; a likelihood function is turned into a likelihood object with error catching and optional parallel evaluation.
#' @author Florian Hartig, Tankred Ott
#' @param likelihood either a log likelihood function, or an object of class likelihood created by \code{\link{createLikelihood}}. A function is turned into a likelihood object using the arguments parallel, parallelOptions and catchDuplicates. For a likelihood object, parallelOptions and catchDuplicates are ignored (see Details for parallel).
#' @param prior the prior, see the table in Details
#' @param priorSampler if prior is a density function, an optional function that returns one draw from the prior (see argument sampler of \code{\link{createPrior}})
#' @param lower vector with lower prior limits; used if prior is NULL, or a function without priorSampler
#' @param upper vector with upper prior limits; used if prior is NULL, or a function without priorSampler
#' @param best vector with best prior values; used if prior is NULL, or a function without priorSampler
#' @param names optional vector with parameter names; must have one entry per parameter, otherwise an error is given. They are used in summaries and plots; the parameter vectors passed to likelihood and prior have no names, so use positions there (\code{p[1]}, not \code{p["a"]}). Needed for a prior without sampler, bounds and best values, to know the number of parameters. If NULL, the names of a likelihood object (argument names of \code{\link{createLikelihood}}) are used, otherwise "par 1", "par 2", ...
#' @param parallel parallelization option. FALSE (default): no parallelization. TRUE or "auto": an R cluster with n-1 of the n detected cores. A number: an R cluster with this number of workers (parallel = 1 creates a cluster with one worker, i.e. no speed-up). "external": the likelihood function evaluates a matrix of parameter vectors itself. See Details.
#' @param parallelOptions list with the elements "packages", "variables" and "dlls", which determine what is loaded on the workers of the R cluster (parallel = TRUE, "auto" or a number of cores; see Details):
#' * "packages": names of the R packages needed to run the likelihood function; "all" (default) loads all attached packages.
#' * "variables": names of the objects in the global environment needed to run the likelihood function; "all" (default) copies all objects of the global environment.
#' * "dlls": paths of the DLLs needed to run the likelihood function, loaded with dyn.load(); "all" loads all loaded DLLs, NULL (default) none.
#' 
#' Elements that are not given keep their default, and an element set to NULL loads nothing. parallelOptions = NULL sets all three elements to "all".
#' @param catchDuplicates logical; if TRUE, identical parameter vectors (rows) in a matrix of parameters are evaluated only once, and the value is copied to the duplicates. This applies whenever the likelihood is evaluated for a matrix, in serial or in parallel, except for point-wise values (sum = FALSE, see \code{\link{WAIC}}).
#' @param plotLower vector with lower limits for plotting, or one value for all parameters; default: the lower limits of the prior
#' @param plotUpper vector with upper limits for plotting, or one value for all parameters; default: the upper limits of the prior
#' @param plotBest vector with best values for plotting, or one value for all parameters; default: the best values of the prior
#' 
#' @returns An object of class BayesianSetup: a list with the elements prior, likelihood and posterior (objects of class prior, likelihood and posterior, each with a function density for a parameter vector or matrix; see \code{\link{createPrior}}, \code{\link{createLikelihood}}, \code{\link{createPosterior}}), names (parameter names), numPars (number of parameters), parallel (the parallelization setting; "auto" is stored as TRUE), pwLikelihood (TRUE if the likelihood has an argument sum for point-wise values), info (prior and plotting limits, best values and names) and model (currently not used, NULL). Implemented S3 generics include \code{\link{print.BayesianSetup}}.
#' 
#' @details \strong{Prior.} The prior can be given in five ways; the other prior arguments are ignored (with a warning for lower, upper, best or priorSampler together with a prior object, and for lower, upper or best together with a prior function and priorSampler or with the output of runMCMC()):
#'
#' | prior | Arguments used | The prior is created by |
#' |:--|:--|:--|
#' | object of class prior | - | (used as it is, e.g. from [createPrior()]) |
#' | output of [runMCMC()] | - | `createPriorDensity(prior)` |
#' | function | priorSampler | `createPrior(prior, priorSampler)` |
#' | function | lower, upper, best | `createPrior(prior, lower = lower, ...)` |
#' | NULL | lower, upper, best | `createUniformPrior(lower, upper, best)` |
#'
#' With a function and lower and upper, but without priorSampler, the sampler is generated by SMC at the first draw, which is slow (see the argument sampler of \code{\link{createPrior}}).
#'
#' \strong{Parallelization.} Several samplers evaluate many parameter vectors at once: SMC (\code{\link{smcSampler}}) all particles, \code{\link{DEzs}} and \code{\link{DREAMzs}} the proposals of all internal chains (with parallel other than FALSE). The posterior then receives a matrix with one parameter vector per row. \code{\link{DE}} and \code{\link{DREAM}} evaluate the start population as a matrix and the proposals one vector at a time; the Metropolis samplers, \code{\link{Twalk}} and functions such as \code{\link{DIC}} evaluate single parameter vectors. How a matrix is evaluated depends on the setting parallel (figure). With parallel = FALSE, its rows are evaluated one after the other.
#' 
#' \figure{parallelOptions.png}{Two diagrams. Left, parallel = TRUE, auto or a number of cores: a population sampler (DEzs, DREAMzs or SMC) proposes a matrix with one parameter vector per row, and the rows are distributed to the workers of an R cluster, each of which evaluates the likelihood for one row at a time. Right, parallel = external: the whole matrix is passed to the likelihood, and the code of the user runs the rows in parallel.}
#' 
#' With parallel = TRUE, "auto" or a number of cores, the likelihood function is evaluated for the rows of the matrix on a socket cluster created by \code{\link{generateParallelExecuter}}. The packages, objects and DLLs given in parallelOptions are loaded on the workers; listing them explicitly is faster than copying the whole workspace. The likelihood must be well encapsulated, i.e. several copies must be able to run at the same time without interfering with each other (e.g. no shared files). Close the cluster with \code{\link{stopParallel}} when it is no longer needed.
#'
#' Use parallel = "external" only if the parallelization of the R cluster is not possible (e.g. because DLLs are not thread-safe or write to a shared disk), or for complicated parallel architectures. The likelihood function must return one value per row of the matrix and run these evaluations in parallel in a way chosen by the user. The samplers and functions listed above that evaluate single parameter vectors pass a matrix with one row. A likelihood f for one parameter vector becomes a likelihood for "external" by applying it to the rows, e.g. function(x) apply(x, 1, f), with apply replaced by a parallel version such as parallel::parApply (see the examples).
#'
#' If likelihood is an object from \code{\link{createLikelihood}}, the cluster (if any) was created there. Its parallel setting is used if parallel is not given here; a parallel value given here does not create a cluster (with a warning if the likelihood object is not parallel), it only changes whether the samplers pass matrices to the likelihood. The samplers take their setting parallel from the BayesianSetup, so it does not need to be given in the sampler settings; a number given in the sampler settings neither creates a cluster nor changes the number of workers. Note also that independent chains (nrChains in \code{\link{runMCMC}}) are not run in parallel.
#'
#' For errors and non-finite values of the likelihood, see the details of \code{\link{createLikelihood}}; for the prior, see the note in \code{\link{createPrior}}.
#'
#' For examples of parallelization, see the section "Speed and parallel computing" in vignette("InterfacingAModel", package = "BayesianTools").
#' 
#' @export
#' @family BayesianSetup
#' @seealso \code{\link{runMCMC}} to sample from the setup \cr
#'          \code{\link{createPrior}} and the related functions to specify the prior \cr
#'          \code{\link{fixParameters}} to fix some of the parameters \cr
#'          \code{\link{stopParallel}} to close the cluster \cr
#'        
#' @example /inst/examples/classBayesianSetup.R
#' 
#' 
#@param model TODO
createBayesianSetup <- function(likelihood, 
                                prior = NULL,
                                priorSampler = NULL,
                                parallel = FALSE,
                                lower= NULL,
                                upper = NULL,
                                best = NULL,
                                names = NULL,
                                parallelOptions = list(variables = "all", packages = "all", dlls = NULL), 
                                catchDuplicates = FALSE,
                                plotLower = NULL,
                                plotUpper = NULL,
                                plotBest = NULL
){
  
  # TODO implement parameter "model" (function that makes predictions from the model)
  model <- NULL
  
  
  # INPUTS CHECKS
  if(is.null(prior) && (is.null(lower) || is.null(upper))) stop("createBayesianSetup: without prior, both lower and upper are needed")
  # if(!is.null(lower) || !is.null(upper) || !is.null(best)) print("DEPRECATED: lower/upper/best arguments for createBayesianSetup are deprecated and will be removed in a future update. Pass those arguments in the info parameter instead or use createUnformPrior.")
  if(("prior" %in% class(prior)) && (!is.null(lower) || !is.null(upper) || !is.null(best))) warning("Prior object and boundary or best values provided to createBayesiansetup, the latter will be ignored")
  if(inherits(prior, "bayesianOutput") && (!is.null(lower) || !is.null(upper) || !is.null(best))) warning("createBayesianSetup: lower, upper and best are ignored if prior is the output of runMCMC(); use prior = createPriorDensity(prior, lower = , upper = )")
  if(("prior" %in% class(prior)) && (!is.null(priorSampler))) warning("Prior object and priorSampler provided to createBayesiansetup, the latter will be ignored")
  
  if(is.null(parallelOptions)) parallelOptions <- list(variables = "all", packages = "all", dlls = "all")
  
  
  # PRIOR CHECKS
  priorClass = NULL
  if ("prior" %in% class(prior)) {
    priorClass = prior
    
  } else if (inherits(prior,"bayesianOutput")) {
    priorClass = createPriorDensity(prior)
    
  } else if ("function" %in% class(prior)) {
    if ("function" %in% class(priorSampler)) {
      if (!is.null(lower) || !is.null(upper) || !is.null(best)) warning("prior function and priorSampler provided to createBayesianSetup, lower/upper/best will be ignored")
      priorClass = createPrior(prior, priorSampler)
    }
    else if (!is.null(lower) && !is.null(upper)) priorClass = createPrior(prior, lower=lower, upper=upper, best=best)
    else stop("If prior is a function, priorSampler or lower/upper is required")
    
  } else if (is.null(prior)) {
    # TODO: deprecate this
    # checks for NULL for lower/upper are already done at begin of function
    priorClass = createUniformPrior(lower = lower, upper = upper, best = best)
    
  } else stop("wrong input for prior")
  
  
  # LIKELIHOOD CHECKS
  if ("likelihood" %in% class(likelihood)) {
    likelihoodClass = likelihood
    if (missing(parallel) && !is.null(likelihood$parallel)) parallel = likelihood$parallel # the parallel setting of a likelihood object was ignored
    else if (!isFALSE(parallel) && isFALSE(likelihood$parallel)) warning("the likelihood object was created with parallel = FALSE; parallel in createBayesianSetup does not change how it evaluates (set parallel in createLikelihood)")
  } else if ("function" %in% class(likelihood)) {
    likelihoodClass = createLikelihood(likelihood, parallel = parallel, parallelOptions = parallelOptions, catchDuplicates = catchDuplicates)
  } else {
    stop("likelihood must be an object of class likelihood or a function")
  }
  if (identical(parallel, "auto")) parallel = TRUE # the samplers compare parallel with TRUE; "auto" left DEzs and DREAMzs serial
  pwLikelihood = likelihoodClass$pwLikelihood
  
  # GET NUMBER OF PARAMETERS
  if (is.null(priorClass$npar) && isTRUE(priorClass$noSampler) && is.null(names)) stop("the number of parameters is not known, because the prior has no sampler, bounds or best values; give one of them in createPrior(), or names in createBayesianSetup()")
  numPars = if (!is.null(priorClass$npar)) priorClass$npar else if (isTRUE(priorClass$noSampler)) length(names) else length(priorClass$sampler()) # no sampling: the SMC sampler of createPrior() is slow (#63)
  
  # CREATE POSTERIOR
  posteriorClass = createPosterior(priorClass,likelihoodClass)
  
  # CHECK FOR PLOTTING PARAMETERS
  if (is.null(plotLower)) plotLower <- priorClass$lower
  if (is.null(plotUpper)) plotUpper <- priorClass$upper
  if (is.null(plotBest)) plotBest <- priorClass$best
  if (length(plotLower) == 1) plotLower <- rep(plotLower, numPars)
  if (length(plotUpper) == 1) plotUpper <- rep(plotUpper, numPars)
  if (length(plotBest) == 1) plotBest <- rep(plotBest, numPars)
  
  if (is.null(plotLower) | is.null(plotUpper) | is.null(plotBest))
    message("Info is missing upper/lower/best. This can cause plotting and sensitivity analysis functions to fail. If you want to use those functions provide (plot)upper/lower/best either in createBayesianSetup or prior")
  
  # CHECK NAMES
  if (is.null(names)) {
    if (!is.null(priorClass$parNames)) names = priorClass$parNames
    else if (!is.null(likelihoodClass$parNames)) names = likelihoodClass$parNames
    else if (numPars > 0) names = paste("par", 1:numPars)
  }
  if (!is.null(names) && length(names) != numPars) stop("names has ", length(names), if (length(names) == 1) " entry" else " entries", ", but the model has ", numPars, if (numPars == 1) " parameter." else " parameters.")
  
  # CONSTRUCT OUTPUT
  info <- list(priorLower = priorClass$lower, priorUpper = priorClass$upper, priorBest = priorClass$best,
               plotLower = plotLower, plotUpper = plotUpper, plotBest = plotBest,
               parNames = names, numPars = numPars)
  out <- list(prior = priorClass, likelihood = likelihoodClass, posterior = posteriorClass,
              names = names, numPars = numPars, model = model, parallel = parallel, pwLikelihood = pwLikelihood, info = info)
  class(out) <- "BayesianSetup"
  
  return(out)
}
# 
# #' Generates initial sample TODO
# #' @param n TODO
# #' @param checkInf TODO
# #' @param overdispersed TODO
# #' @param maxIterations TODO
# #' @export 
# generateInitialSamples <- function(n, checkInf = T, overdispersed = F, maxIterations = 5){
#     if(is.null(sampler)) stop("sampling not implemented")
#     done = F
#     
#     stop("to implement")
#     
#     # check infinity of likelihood / create overdispersion
#     
#   }

#TODO: FH I wonder if we should keep this function option alive - seems better to me to explicitly do 
# this with the createBayesianSetup 

#' Check a BayesianSetup against the parallel setting of a sampler
#' @author Florian Hartig
#' @description Internal check used by the samplers: returns a BayesianSetup unchanged, and gives an error if parallel = TRUE is requested but the BayesianSetup was created with parallel = FALSE, or if the input is not a BayesianSetup (create it with \code{\link{createBayesianSetup}}).
#' @param bayesianSetup an object of class BayesianSetup
#' @param parallel the parallelization requested in the sampler settings; NULL or FALSE skips the check. Only parallel = TRUE is checked against the BayesianSetup.
#' @return the BayesianSetup, unchanged
#' @note In the samplers, parallel is NULL by default, so that the check is skipped and the sampler then takes the parallel setting from the BayesianSetup.
#' @family BayesianSetup
#' @examples
#' setup <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = -5, upper = 5)
#' identical(checkBayesianSetup(setup), setup)
#' # error: parallel = TRUE requested, but the setup was created with parallel = FALSE
#' try(checkBayesianSetup(setup, parallel = TRUE))
#' @export
checkBayesianSetup <- function(bayesianSetup, parallel = F){
  
  if(!inherits(bayesianSetup, "BayesianSetup")) stop("bayesianSetup must be of class BayesianSetup; create it with createBayesianSetup()")
  if(!is.null(parallel)) if(parallel == T & bayesianSetup$parallel == F) stop("parallel requested in the sampler settings, but the BayesianSetup was created with parallel = FALSE. Set parallel in createBayesianSetup(); the samplers then use it by default (see ?createBayesianSetup)")
  
  return(bayesianSetup)
}


#' Stop the parallel cluster of a BayesianSetup
#' @author Stefan Paul
#' @description Stops the R cluster that \code{\link{createBayesianSetup}} or \code{\link{createLikelihood}} created for parallel = TRUE, "auto" or a number of cores, and frees its workers. Errors are ignored. For a BayesianSetup without own cluster, it does nothing. After stopping, the setup can no longer evaluate the likelihood in parallel; only when \code{\link{runMCMC}} continues a previous run of this setup (a bayesianOutput or a checkpoint file) does it create a new cluster with the same settings.
#' @param  bayesianSetup object of class BayesianSetup
#' @return No return value, called for its side effect.
#' @family BayesianSetup
#' @examples
#' \donttest{
#' ll <- function(x) sum(dnorm(x, log = TRUE))
#' setup <- createBayesianSetup(ll, lower = c(-5, -5), upper = c(5, 5), parallel = 2,
#'                              parallelOptions = list(packages = NULL, variables = NULL))
#' setup$likelihood$density(matrix(0, nrow = 3, ncol = 2)) # three rows on two workers
#' stopParallel(setup)
#' }
#' @export
stopParallel <- function(bayesianSetup){
  
  ## Stop cluster
  if(!is.null(bayesianSetup$likelihood$cl)) try(parallel::stopCluster(bayesianSetup$likelihood$cl), silent = TRUE) # stopCluster(NULL) unregistered the user's default cluster
  
  ## Remove object
  # pos <- -1
  #  if(is.null(envir)) envir <- as.environment(pos)
  
  # .Internal(remove(deparse(substitute(bayesianSetup)), envir = envir, inherits = FALSE))
  
}


#' @rdname print.mcmcSampler
#' @order 5
#' @export
print.BayesianSetup <- function(x, ...){
  cat('BayesianSetup: \n\n')
  
  bayesianSetup = x
  info = c( "priorLower", "priorUpper", "plotLower", "plotUpper")
  parInfo = data.frame(matrix(NA, ncol = 4, nrow = bayesianSetup$info$numPars))
  colnames(parInfo) = info
  rownames(parInfo) = bayesianSetup$info$parNames
  for(i in 1:4) if(!is.null(bayesianSetup$info[[info[i]]])) parInfo[,i] <- bayesianSetup$info[[info[i]]]
  print(parInfo)
  
}
