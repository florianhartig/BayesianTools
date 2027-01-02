#' Create a Metropolis-type MCMC with options for covariance adaptation, delayed rejection, Metropolis-within-Gibbs, and tempering
#' @description A Metropolis-Hastings MCMC sampler (Metropolis et al., 1953; Hastings, 1970) with optional adaptation of the proposal covariance (AM; Haario et al., 2001), delayed rejection (DR; Green & Mira, 2001), both combined (DRAM; Haario et al., 2006), Metropolis-within-Gibbs updates and tempering.
#' @seealso \code{\link{runMCMC}} to run the sampler, \code{\link{createProposalGenerator}} for user-defined proposals
#' @family samplers
#' @author Florian Hartig
#' @param bayesianSetup an object of class BayesianSetup created by \code{\link{createBayesianSetup}}
#' @param settings a list of settings - possible options follow 
#' @param startValue start value for the MCMC and the optimization (if optimize = TRUE): a vector, or a function returning one. If not provided, it is drawn from the prior (again if the log posterior is -Inf, see \code{\link{runMCMC}})
#' @param optimize logical, determines whether an optimization for start values and proposal function should be run before starting the sampling (skipped for a proposalGenerator with otherDistribution). With one parameter, the start value is kept if the optimizer ends at a lower posterior density
#' @param proposalGenerator optional, proposal generator object (see \code{\link{createProposalGenerator}}). With optimize = TRUE (the default), its covariance is replaced by the one from the optimization; set optimize = FALSE to use it as given
#' @param proposalScaling additional scaling parameter for the proposals that controls the different scales of the proposals after delayed rejection (typically, after a rejection, one would want to try a smaller scale). Needs to be as long as DRlevels. Defaults to 0.5^(0:(DRlevels - 1)), i.e. c(1, 0.5) for DRlevels = 2.
#' @param burnin number of iterations treated as burn-in. These iterations are not recorded in the chain. Without burn-in, the start value is the first row of the chain.
#' @param thin thinning parameter. Determines the interval in which values are recorded.
#' @param consoleUpdates interval (in iterations) at which the progress bar is updated
#' @param adapt logical, determines whether an adaptive algorithm should be implemented. Default in runMCMC() is FALSE (TRUE for AM and DRAM); a direct call of Metropolis() without settings uses adapt = TRUE. The proposal covariance is estimated from the recorded chain, i.e. after burn-in and thinning.
#' @param adaptationInterval integer, determines the interval of the adaptation if adapt = TRUE.
#' @param adaptationDepth integer, number of most recent recorded samples used to adapt the proposal covariance (default: adaptationNotBefore)
#' @param adaptationNotBefore integer, iteration after which the adaptation starts if adapt = TRUE. For a new run, burnin must be smaller than adaptationNotBefore.
#' @param DRlevels integer, determines the number of levels for a delayed rejection sampler. Default is 1, which means no delayed rejection is used; at most 2 levels are implemented.
#' @param temperingFunction function of the iteration number that returns a temperature (>= 1); the difference of the log posteriors in the acceptance ratio is divided by it, so that proposals are accepted more easily while the temperature is high.
#' @param gibbsProbabilities vector with one entry per parameter that defines the relative probabilities of the number of parameters to be changed simultaneously. Cannot be combined with delayed rejection (DRlevels > 1).
#' @param message logical, determines whether the sampler's progress should be printed
#' @details Usually run through \code{\link{runMCMC}} with sampler = "Metropolis" (or "AM", "DR", "DRAM"), which can run several independent chains (nrChains) and continue a run; the settings described here are given as the settings list of runMCMC().
#'
#' \figure{samplerMetropolis.png}{Four panels on a correlated 2-d posterior. Metropolis: a proposal is drawn from a fixed normal distribution around the current state. AM: the covariance of this distribution is adapted to the past samples. DR: after a rejected first proposal, a second proposal is drawn from a smaller distribution. Gibbs: only a subset of the parameters, here one, is changed in a step.}
#'
#' The sampler proposes a new state from a normal distribution around the current state and accepts it with the Metropolis-Hastings ratio (figure, first panel). With adapt = TRUE ("AM"), the covariance of the proposal is estimated from the past samples (second panel); with DRlevels = 2 ("DR"), a rejected proposal is followed by a second, smaller one before the chain stays where it is (third panel); "DRAM" combines both. With gibbsProbabilities, each step changes only a random subset of the parameters, whose size is drawn with these probabilities (Metropolis-within-Gibbs, fourth panel). By default, runMCMC() starts from an optimization (optimize = TRUE) that also sets the proposal covariance.
#'
#' For discrete parameters, see the section on discrete parameters in \code{\link{createProposalGenerator}}; they cannot be combined with delayed rejection.
#' @import coda
#' @example /inst/examples/MetropolisHelp.R
#' @export
#' @return An object of class mcmcSampler (superclass bayesianOutput) that has not sampled yet: a list with the BayesianSetup (setup), the settings with the defaults filled in, the chain (a matrix with the start value as the only row, and the columns LP, LL and LPr for the log posterior, log likelihood and log prior), the current state (current, currentLP, currentEval), the proposal generator (proposalGenerator), and the counters iterationsDone, funEvals and acceptanceRate. \code{\link{runMCMC}} samples it with \code{\link{sampleMetropolis}}.
#' @references Green, P. J. & Mira, A. (2001). Delayed rejection in reversible jump Metropolis-Hastings. Biometrika, 88, 1035-1053. \doi{10.1093/biomet/88.4.1035}
#'
#' Haario, H., Saksman, E. & Tamminen, J. (2001). An adaptive Metropolis algorithm. Bernoulli, 7, 223-242. \doi{10.2307/3318737}
#'
#' Haario, H., Laine, M., Mira, A. & Saksman, E. (2006). DRAM: efficient adaptive MCMC. Statistics and Computing, 16, 339-354. \doi{10.1007/s11222-006-9438-0}
#'
#' Hastings, W. K. (1970). Monte Carlo sampling methods using Markov chains and their applications. Biometrika, 57, 97-109. \doi{10.1093/biomet/57.1.97}
#'
#' Metropolis, N., Rosenbluth, A. W., Rosenbluth, M. N., Teller, A. H. & Teller, E. (1953). Equation of state calculations by fast computing machines. The Journal of Chemical Physics, 21, 1087-1092. \doi{10.1063/1.1699114}
Metropolis <- function(bayesianSetup, 
                       settings = list(startValue = NULL, 
                                       optimize = T, 
                                       proposalGenerator = NULL, 
                                       consoleUpdates=100, 
                                       burnin = 0,
                                       thin = 1, 
                                       parallel = NULL,
                                       adapt = T,
                                       adaptationInterval= 500,
                                       adaptationNotBefore = 3000,
                                       DRlevels = 1 ,
                                       proposalScaling = NULL,
                                       adaptationDepth = NULL,
                                       temperingFunction = NULL,
                                       gibbsProbabilities = NULL,
                                       message = TRUE
                                       )){
  
  ## General setup - this template should be similar for all MCMC algorithms
  
  setup <- checkBayesianSetup(bayesianSetup, parallel = settings$parallel) # calling parallel will check if requested parallelization in settings is provided by the BayesianSetup
  if(is.null(settings$parallel)) settings$parallel = bayesianSetup$parallel # checking back - if no parallelization is provided, we use the parallelization in the BayesianSetup. We could also set parallel = F, but I feel it makes more sense to use the Bayesiansetup as default
  
  settings = applySettingsDefault(settings, sampler = "Metropolis")
  
  if(is.function(settings$startValue)){
    settings$startValue = settings$startValue()
  }
  
  ## Parameter consistency checks 

  if(settings$DRlevels > 1 && !is.null(settings$gibbsProbabilities)) stop("Metropolis: delayed rejection (DRlevels > 1) cannot be combined with gibbsProbabilities") # #288 point 2
  if(settings$DRlevels > 1 && !is.null(settings$proposalGenerator$otherDistribution)) stop("Metropolis: delayed rejection (DRlevels > 1) cannot be combined with a proposalGenerator with otherDistribution") # #206: checked before sampling
  # checked only for new runs; a continued run adapts from the rows recorded before
  if(settings$adapt && settings$burnin >= settings$adaptationNotBefore) stop("Metropolis: setting burnin must be smaller than setting adaptationNotBefore, because the proposal is adapted from the recorded samples")

  if(is.null(settings$adaptationDepth)){
    settings$adaptationDepth = settings$adaptationNotBefore
  } 
  
  # Decreasing scaling for DRAM by default
  if (is.null(settings$proposalScaling)) settings$proposalScaling = 0.5^(- 0:(settings$DRlevels -1))
  
  start = NULL
  if(is.null(settings$startValue)){
    settings$startValue = bayesianSetup$prior$sampler()
    # before the optimization, which cannot leave a region with zero posterior density
    start = redrawStart(matrix(settings$startValue, nrow = 1), rbind(setup$posterior$density(settings$startValue, returnAll = T)), setup)
    settings$startValue[] = start$X
  }

  tmp <- setupStartProposal(proposalGenerator = settings$proposalGenerator, bayesianSetup = bayesianSetup, settings = settings)
  settings = tmp$settings
  proposalGenerator = tmp$proposalGenerator

  ####### CREATE CHAIN
  
  chain = array(dim = c(1,bayesianSetup$numPars+3))
  chain[1,1:bayesianSetup$numPars] = settings$startValue
  colnames(chain) = c(1:bayesianSetup$numPars, "LP", "LL", "LPr")
  # the density of the drawn start value is reused if the optimization has not changed it
  chain[1, (bayesianSetup$numPars+1):(bayesianSetup$numPars+3)] = if(identical(as.vector(settings$startValue), as.vector(start$X))) start$eval else setup$posterior$density(settings$startValue, returnAll = T)
  
  current = settings$startValue
  currentLP = as.numeric(chain[1, (bayesianSetup$numPars+1)])
  
  ##### Sampling
  
  classFields = list(
    setup = setup,
    settings = settings,
    current = current,
    currentLP = currentLP,
    currentEval = chain[1, (bayesianSetup$numPars+1):(bayesianSetup$numPars+3)],
    iterationsDone = 0,
    chain = chain, 
    proposalGenerator = proposalGenerator,
    funEvals = 0,
    acceptanceRate = 0
  )
  
  class(classFields) <- c("mcmcSampler", "bayesianOutput")
  return(classFields)
}


#' Run a sampler created by Metropolis() for further iterations
#' @author Florian Hartig
#' @param mcmcSampler an mcmcSampler created by \code{\link{Metropolis}}, or the output of a previous call of this function
#' @param iterations number of iterations to run
#' @return The mcmcSampler, with the recorded samples appended to its chain (a matrix) and the current state, the proposal generator (if adapted), iterationsDone, funEvals and acceptanceRate updated. Unlike the output of \code{\link{runMCMC}}, it contains no info element (runtime, burn-in).
#' @description Runs an mcmcSampler created by \code{\link{Metropolis}} for the given number of iterations and appends the recorded samples to its chain. Called by \code{\link{runMCMC}}; see \code{\link{Metropolis}} for the algorithms and references.
#' @details Usually not called directly: \code{\link{runMCMC}} calls it, and continues a run when given its output.
#' @seealso \code{\link{runMCMC}}, which also continues a run, \code{\link{Metropolis}}
#' @example inst/examples/sampleMetropolisHelp.R
#' @export
#' @keywords internal
sampleMetropolis <- function(mcmcSampler, iterations){
  
  burnin <- mcmcSampler$settings$burnin
  thin <- mcmcSampler$settings$thin
  
  CounterFunEvals = mcmcSampler$funEvals
  CounterAccept = CounterFunEvals*mcmcSampler$acceptanceRate
  
  if (mcmcSampler$settings$DRlevels > 2) stop("DRlevels > 2 currently not implemented")
  if (length(mcmcSampler$settings$proposalScaling) < mcmcSampler$settings$DRlevels) stop("the setting proposalScaling needs one value for each of the ", mcmcSampler$settings$DRlevels, " DRlevels; if a run is continued with more DRlevels, give both, e.g. proposalScaling = c(1, 0.5)")
  
  # objects created before version 0.2.0 store neither the full current state nor the iterations done
  if(is.null(mcmcSampler$currentEval)) mcmcSampler$currentEval = mcmcSampler$setup$posterior$density(mcmcSampler$current, returnAll = T)
  done <- if(is.null(mcmcSampler$iterationsDone)) nrow(mcmcSampler$chain) else mcmcSampler$iterationsDone

  # the start value (row 1) is only kept without burn-in (#289)
  if(done == 0 && burnin > 0) mcmcSampler$chain = mcmcSampler$chain[0, , drop = FALSE]

  # Increase chain
  record <- recordSchedule(iterations, burnin, thin, done)
  counter <- nrow(mcmcSampler$chain)
  mcmcSampler$chain = rbind(mcmcSampler$chain, array(dim = c(sum(record), mcmcSampler$setup$numPars+3)))
  
  fixed <- isFixed(mcmcSampler$setup)
  if (any(fixed) && is.null(mcmcSampler$proposalGenerator$otherDistribution)) { # delayed rejection needs a proposal density without correlations with fixed parameters
    S <- mcmcSampler$proposalGenerator$covariance
    S[fixed,] <- S[,fixed] <- 0
    diag(S)[fixed] <- 1
    mcmcSampler$proposalGenerator$covariance <- S
    mcmcSampler$proposalGenerator <- updateProposalGenerator(mcmcSampler$proposalGenerator)
  }
  alpha = rep(NA, mcmcSampler$settings$DRlevels)
  proposalEval = matrix( nrow = mcmcSampler$settings$DRlevels, ncol = 3)
  proposal = matrix( nrow = mcmcSampler$settings$DRlevels, ncol = mcmcSampler$setup$numPars)
  
  if(mcmcSampler$settings$message) progress <- progressBar(mcmcSampler$settings$sampler, iterations)
  first <- resumeState(1)
  for (k in seq_len(iterations - first + 1) + first - 1){
    saveState(k) # checkpoint file (#284)
  
    i <- done + k # counts the iterations of all calls, as in one long run (#306)
    accepted = F
    
    if(is.null(mcmcSampler$settings$temperingFunction)) tempering = 1 else tempering = mcmcSampler$settings$temperingFunction(i)
    
    if(tempering < 1) warning("Tempering option < 1. This usually doesn't make sense!")
    
    for (j in 1:mcmcSampler$settings$DRlevels){
      
      proposal[j,] = mcmcSampler$proposalGenerator$returnProposal(x = mcmcSampler$current, scale = mcmcSampler$settings$proposalScaling[j])
      proposal[j,fixed] = mcmcSampler$current[fixed] # lower == upper; the adapted covariance has a small variance (eps) for them
      proposalEval[j,] <- mcmcSampler$setup$posterior$density(proposal[j,], returnAll = T)
      CounterFunEvals <- CounterFunEvals+1
      
      # case j = 1 (normal MH-MCMC)
      if (j == 1){
        alpha[j] = metropolisRatio(proposalEval[j,1], mcmcSampler$currentLP, tempering)
        jumpProbab = alpha[1]
        # case j = 2 (first delayed rejection)
      } else if (j == 2){
        # delayed rejection (Tierney & Mira 1999): only the whole ratio is capped at 1,
        # with the reverse first-stage acceptance a1(y2, y1) (fixes #288 point 2)
        if (proposalEval[2,1] == -Inf) jumpProbab = 0 else {
          dens <- mcmcSampler$proposalGenerator$returnDensity
          scale1 <- mcmcSampler$settings$proposalScaling[1]
          logRatio <- (proposalEval[2,1] - mcmcSampler$currentLP) / tempering +
            dens(proposal[1,], proposal[2,], scale = scale1) - dens(proposal[1,], mcmcSampler$current, scale = scale1)
          jumpProbab = min(1, exp(logRatio) * (1 - metropolisRatio(proposalEval[1,1], proposalEval[2,1], tempering)) / (1 - alpha[1]))
          if (is.na(jumpProbab)) jumpProbab = 0 # current state and first proposal both -Inf
        }
      }
      
      if (runif(1) < jumpProbab){
        accepted = T
        mcmcSampler$current = proposal[j,]
        mcmcSampler$currentLP = proposalEval[j,1]
        mcmcSampler$currentEval = proposalEval[j,]
        break
      }
    }
    # record the current state, not the last recorded row (fixes #288 for thin > 1)
    if(record[k]){
      counter <- counter + 1
      mcmcSampler$chain[counter,] = c(mcmcSampler$current, mcmcSampler$currentEval)
    } 
    if(accepted == T) CounterAccept <- CounterAccept+1
    
    # Proposal update (from the recorded chain, also with thin > 1)
    
    if(mcmcSampler$settings$adapt  == T & i > mcmcSampler$settings$adaptationNotBefore & i %% mcmcSampler$settings$adaptationInterval == 0 & counter > 1){
      start = max(1, counter - mcmcSampler$settings$adaptationDepth)
      mcmcSampler$proposalGenerator = updateProposalGenerator(proposal = mcmcSampler$proposalGenerator, chain = mcmcSampler$chain[start:counter,1:mcmcSampler$setup$numPars], message = F)
    }
    
    # Console update
    
    if(mcmcSampler$settings$message && (k %% mcmcSampler$settings$consoleUpdates == 0 || k == iterations)) progress(k, mcmcSampler$currentLP)
  }
  
  mcmcSampler$iterationsDone <- done + iterations
  mcmcSampler$funEvals <- CounterFunEvals
  mcmcSampler$acceptanceRate <- CounterAccept/CounterFunEvals
  return(mcmcSampler)
}