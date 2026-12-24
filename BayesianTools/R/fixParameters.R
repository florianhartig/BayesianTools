#' Fix a subset of the parameters of a BayesianSetup
#'
#' Returns a BayesianSetup for the remaining (free) parameters, with the
#' selected parameters fixed at given values. Useful to calibrate only some
#' parameters of a model, or to calibrate in phases (first a few parameters,
#' then more).
#'
#' @param bayesianSetup a BayesianSetup (see \code{\link{createBayesianSetup}}),
#'   possibly already returned by \code{fixParameters}.
#' @param which the parameters to fix: names (as in \code{bayesianSetup$names})
#'   or indices. Can be omitted if \code{values} is a named vector.
#' @param values values of these parameters, one per parameter in \code{which}.
#'   Default (\code{NULL}): the best values of the prior
#'   (\code{bayesianSetup$prior$best}).
#'
#' @details
#' \strong{Likelihood.} The likelihood of the returned setup inserts the fixed
#' values into the full parameter vector (or into every row of a parameter
#' matrix) and calls the original likelihood. Parallel likelihoods
#' (\code{parallel = TRUE}, a number of cores or \code{"external"}) and the
#' point-wise likelihood (\code{sum = FALSE}) therefore work as before, with
#' the same cluster. Lower, upper, best, plot limits and names are
#' reduced to the free parameters; the names stay those of the full setup (e.g.
#' "par 1", "par 3" if parameter 2 of an unnamed setup is fixed).
#'
#' \strong{Prior.} For \code{\link{createUniformPrior}},
#' \code{\link{createBetaPrior}}, \code{\link{createTruncatedNormalPrior}} and
#' uniform priors from lower and upper (\code{createPrior(lower = , upper = )}),
#' the prior of the free parameters is exact. For other priors
#' (e.g. from \code{\link{createPrior}} or \code{\link{createPriorDensity}}), the
#' prior density of the free parameters is the full prior density at the fixed
#' values. This is the prior conditional on the fixed values, up to a constant
#' that shifts \code{\link{marginalLikelihood}}. Such a prior has no conditional
#' sampler: if it has a sampler, draws of the free parameters are taken from it
#' with the fixed parameters dropped, which is exact only if fixed and free
#' parameters are independent in the prior (a message says so). Otherwise,
#' such draws can lie where the conditional prior is zero (then give
#' \code{startValue} to the sampler) and are not suitable for
#' \code{marginalLikelihood(method = "Prior")}. Without a sampler, the
#' fallback of \code{\link{createPrior}} (finite lower and upper needed)
#' samples the conditional prior approximately.
#'
#' \strong{Sampler settings.} Settings that depend on the number of parameters
#' (e.g. startValue, Z, a proposalGenerator) must be given for the free
#' parameters.
#'
#' \strong{Phases.} Applied to a setup returned by \code{fixParameters}, the
#' function fixes further parameters; indices then refer to the position
#' among the free parameters of that setup.
#' \code{setup$fixed$fullSetup} gives back the full setup, and
#' \code{setup$fixed$expand} turns free parameters into full parameter vectors
#' (e.g. start values for the next phase or predictions).
#'
#' \strong{Integrating over the fixed parameters.} To integrate parameters out
#' of the posterior, calibrate all parameters and use only the others, e.g.
#' with \code{getSample(out, whichParameters = )}; the data then also inform
#' the integrated parameters. If these parameters should instead follow their
#' prior, unchanged by the data (the "cut" distribution, Plummer 2015), run
#' one MCMC for each of a number of prior draws, with the parameters fixed at
#' that draw, and pool the samples (see examples). Its cost is that of one
#' calibration per draw. A single MCMC that redraws these parameters from the
#' prior at every iteration does not give this distribution (Plummer 2015).
#'
#' @return A BayesianSetup for the free parameters, with an additional element
#'   \code{fixed}: a list with \code{which} (indices in the full setup),
#'   \code{values}, \code{fullSetup} and \code{expand}, a function that turns a
#'   vector or matrix (one row per parameter vector) of free parameters into
#'   full parameter vectors.
#'
#' @references Plummer, M. (2015) Cuts in Bayesian graphical models. Statistics
#'   and Computing 25, 37-43. \doi{10.1007/s11222-014-9503-z}
#'
#' @family BayesianSetup
#' @seealso \code{\link{runMCMC}}
#' @example /inst/examples/fixParametersHelp.R
#' @export
fixParameters <- function(bayesianSetup, which = names(values), values = NULL){
  if(!inherits(bayesianSetup, "BayesianSetup")) stop("fixParameters: bayesianSetup must be a BayesianSetup")
  if(is.null(which)) stop("fixParameters: which must be given (or values as a named vector)")
  n <- bayesianSetup$numPars
  idx <- if(is.character(which)) match(which, bayesianSetup$names) else which
  if(is.character(which) && anyNA(idx)) stop("fixParameters: unknown parameter name(s) ", paste(which[is.na(idx)], collapse = ", "), "; the parameters are ", paste(bayesianSetup$names, collapse = ", "))
  if(!is.numeric(idx) || anyNA(idx) || any(idx < 1 | idx > n | idx %% 1 != 0) || anyDuplicated(idx)) stop("fixParameters: which must be distinct parameter names or indices between 1 and ", n)
  if(length(idx) == n) stop("fixParameters: all parameters would be fixed; at least one must remain free")
  if(!is.null(names(values)) && !identical(names(values), bayesianSetup$names[idx])) stop("fixParameters: the names of values differ from which")
  if(is.null(values)) values <- bayesianSetup$prior$best[idx]
  if(is.null(values)) stop("fixParameters: the prior has no best values; provide values")
  if(!is.numeric(values) || length(values) != length(idx) || anyNA(values)) stop("fixParameters: values must contain one number per parameter in which")
  values <- unname(values)
  pr <- bayesianSetup$prior
  if((!is.null(pr$lower) && any(values < pr$lower[idx])) || (!is.null(pr$upper) && any(values > pr$upper[idx]))) stop("fixParameters: values outside lower / upper of the prior")

  # setup from an earlier call: fix the additional parameters in the full setup
  if(!is.null(bayesianSetup$fixed)){
    f <- bayesianSetup$fixed
    free <- setdiff(seq_len(f$fullSetup$numPars), f$which)
    return(fixParameters(f$fullSetup, c(f$which, free[idx]), c(f$values, values)))
  }

  free <- setdiff(seq_len(n), idx)
  template <- numeric(n)
  template[idx] <- values
  expand <- function(x){
    if(is.matrix(x)){ out <- matrix(template, nrow(x), n, byrow = TRUE); out[, free] <- x }
    else { out <- template; out[free] <- x }
    out
  }

  # likelihood: wrap the density of the likelihood object, so that the cluster, error catching and sum = FALSE are kept
  likelihood <- bayesianSetup$likelihood
  fullDensity <- likelihood$density
  likelihood$density <- function(x, ...) fullDensity(expand(x), ...)
  likelihood$sampler <- NULL # takes full parameter vectors; not used by the package
  likelihood$parNames <- bayesianSetup$names[free]
  likelihood$parallel <- bayesianSetup$parallel # also for likelihood objects saved without $parallel

  # prior: exact for built-in priors, otherwise the full density at the fixed values
  prior <- if(is.function(pr$subset)) pr$subset(free) else {
    sampler <- NULL
    if(isTRUE(pr$userSampler)){
      message("fixParameters: draws for the remaining parameters are taken from the prior sampler with the fixed parameters dropped; this is exact only if fixed and remaining parameters are independent in the prior; otherwise give startValue to the sampler")
      sampler <- structure(function(n = 1) pr$sampler(n)[, free], vectorised = TRUE)
    }
    createPrior(density = function(x) pr$density(expand(x)), sampler = sampler,
                lower = pr$lower[free], upper = pr$upper[free], best = pr$best[free])
  }

  out <- createBayesianSetup(likelihood, prior, names = bayesianSetup$names[free],
                             plotLower = bayesianSetup$info$plotLower[free], plotUpper = bayesianSetup$info$plotUpper[free],
                             plotBest = bayesianSetup$info$plotBest[free])
  out$fixed <- list(which = idx, values = values, fullSetup = bayesianSetup, expand = expand)
  out
}
