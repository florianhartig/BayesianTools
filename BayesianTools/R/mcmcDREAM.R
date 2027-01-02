### DREAM algorithm

#' DREAM sampler: differential-evolution MCMC with adaptive randomized subspace sampling
#' @description Samples the posterior with DREAM, the differential evolution adaptive Metropolis of Vrugt et al. (2009). As in \code{\link{DE}}, each internal chain proposes a jump along differences between other internal chains (here the sum over DEpairs pairs), but changes only a random subset of the parameters (crossover, randomized subspace sampling). During an adaptation phase at the start, the crossover probabilities are tuned and outlier chains are replaced. Usually run through \code{\link{runMCMC}} with sampler = "DREAM", which can run several independent chains (nrChains) and continue a run; the settings described here are given as the settings list of runMCMC().
#' @author Stefan Paul
#' @param bayesianSetup a BayesianSetup with the posterior density function to be sampled from, or the output of a previous DREAM run to continue it
#' @param settings list with the settings described below; settings that are not given take their defaults from \code{\link{applySettingsDefault}} (sampler = "DREAM")
#' @param iterations number of posterior evaluations, summed over all internal chains; the number of generations (updates of the whole population) is iterations divided by the number of internal chains. It must be larger than the number of internal chains.
#' @param nCR number of crossover values CR = 1/nCR, 2/nCR, ..., 1. In each proposal, a chain changes each parameter with probability CR (at least one parameter). If nCR = 1, all parameters are updated jointly.
#' @param updateInterval number of generations after which the crossover values are drawn anew; during the adaptation phase, the crossover probabilities are then updated and outlier chains replaced
#' @param f scaling factor of the jump rate gamma = f / sqrt(2 * DEpairs * d), where d is the number of parameters updated in the proposal (Vrugt et al. 2009). f / 2.38 corresponds to beta0 in Vrugt (2016); decrease f to increase the acceptance rate. With probability 0.2, gamma is set to 1 to allow jumps between modes. A setting gamma is not used (with a warning).
#' @param eps standard deviation of a normal term added to each updated parameter of the proposal
#' @param e the jump in each updated parameter is multiplied by 1 + u, with u drawn from U(-e, e) (Vrugt et al. 2009)
#' @param discrete parameters that only take whole-number values, given by index, by name or as a logical vector (default NULL: none). In these parameters, the jump of a proposal is rounded to a whole number at random (up or down, with probabilities that keep its expected value), and with probability 0.1 a step of -1 or +1 is added; the proposal stays symmetric, so the posterior is sampled correctly. Start values must be whole numbers in these parameters, and the prior should be zero between them. Other discrete grids can be mapped to whole numbers in the likelihood. Without this setting, runMCMC warns if start values are drawn from the prior and these draws are all whole numbers in a parameter.
#' @param pCRupdate logical, if TRUE, the crossover probabilities are adapted during the adaptation phase (see the section on the adaptation phase)
#' @param burnin number of iterations treated as burn-in. These iterations are not recorded in the chain. Without burn-in, the start population is the first row of the chains.
#' @param thin thinning parameter. Determines the interval in which values are recorded.
#' @param adaptation number of iterations, or if < 1 fraction of the iterations, at the start of the run during which the crossover probabilities are adapted and outlier chains are replaced (see the section on the adaptation phase)
#' @param DEpairs number of pairs of chains whose differences are summed to generate the jump. All chains of the pairs are different, which needs 2 * DEpairs + 1 internal chains; with fewer chains (e.g. the default 4 chains for one or two parameters), fewer pairs are used, also in the formula for gamma (see f)
#' @param startValue either a matrix containing the start values (one row per internal chain, one column per parameter), an integer to define the number of internal chains of this one run (sampled from the prior), a function that returns such a matrix or NULL - in which case the values are sampled from the prior (default: the larger of 4 and 2 times the number of parameters). Start values drawn from the prior with a log posterior of -Inf are drawn again (see \code{\link{runMCMC}}). The number of chains must be at least DEpairs + 2 (4 for the default DEpairs = 2; with fewer than 2 * DEpairs + 1 chains, fewer pairs are used, see DEpairs); otherwise the sampler stops with the error "DEpairs too large for number of chains". Note that nrChains (see \code{\link{runMCMC}}) is something else: it sets the number of independent runs of the whole sampler, each with its own population.
#' @param consoleUpdates interval (in generations) at which the progress bar is updated; the bar counts iterations, i.e. posterior evaluations summed over the internal chains. Default 100.
#' @param message logical, determines whether the sampler's progress should be printed
#' @return A list with the elements chains (an mcmc.list with one element per internal chain, with the parameters and the log posterior, log likelihood and log prior in the columns LP, LL and LPr), X (the last population), pCR (the crossover probabilities) and generationsDone. \code{\link{runMCMC}} with sampler = "DREAM" returns the result as an object of class mcmcSampler (superclass bayesianOutput).
#' @references Vrugt, J. A., ter Braak, C. J. F., Diks, C. G. H., Robinson, B. A., Hyman, J. M. & Higdon, D. (2009). Accelerating Markov chain Monte Carlo simulation by differential evolution with self-adaptive randomized subspace sampling. International Journal of Nonlinear Sciences and Numerical Simulation, 10, 273-290. \doi{10.1515/IJNSNS.2009.10.3.273}
#'
#' Vrugt, J. A. (2016). Markov chain Monte Carlo simulation using the DREAM software package: Theory, concepts, and MATLAB implementation. Environmental Modelling & Software, 75, 273-316. \doi{10.1016/j.envsoft.2015.08.013}
#' @details In each generation, every internal chain i selects the parameters to change with its crossover value CR and proposes, in these parameters, x_i + (1 + U(-e, e)) * gamma * (sum of DEpairs differences x_a - x_b of other internal chains, all different) + eps * N(0, 1); see the fourth panel of the figure in \code{\link{DE}}. The chains are updated one after the other, so DREAM does not evaluate its proposals in parallel (see \code{\link{createBayesianSetup}}).
#'
#' Instead of a BayesianSetup, the function can take the output of a previous run to continue the sampler from the last iteration (only the output of DREAM; without a new adaptation phase).
#' @inheritSection DE Settings of DE, DEzs, DREAM and DREAMzs
#' @section Adaptation phase:
#' During the adaptation phase, DREAM runs two mechanisms to enhance the sampler's efficiency.
#' First, if pCRupdate = TRUE, the distribution of crossover values is tuned to favor large jumps in the parameter space.
#' The crossover probabilities determine how many parameters are updated simultaneously.
#' Second, outlier chains are replaced as they can largely deteriorate the sampler's performance:
#' every updateInterval generations, a chain whose mean log posterior over the last half of the generations is below
#' Q1 - 2 * IQR of these means over all chains is moved to the current state of the best chain (Vrugt et al. 2009),
#' unless this would reduce the number of different values of a continuous parameter to fewer than three; then no chain is moved (only in DREAM, which jumps along differences between the current states and could otherwise get stuck in this parameter).
#' However, these steps destroy the detailed balance of the chain. Consequently these parts of the chain
#' should be discarded when summarizing posterior moments. This can be done automatically during the
#' sampling process (i.e. burn-in > adaptation) or subsequently by the user. We chose to distinguish between
#' the burn-in and adaptation phase to allow the user more flexibility in the sampler's settings.
#' @section Differences to the original algorithm:
#' The algorithm implemented here does not have an automatic stopping criterion. Hence, it will
#' always run the number of iterations specified by the user. Also, convergence is not
#' monitored and left to the user, e.g. with \code{\link{gelmanDiagnostics}}.
#' Furthermore, the delayed rejection step proposed in Vrugt et al. (2009) is not implemented here,
#' and DREAM leaves out some replacements of outlier chains (see the section on the adaptation phase).
#' @example /inst/examples/DREAMHelp.R
#' @family samplers
#' @seealso \code{\link{DREAMzs}}, which samples from past states and needs fewer internal chains, \code{\link{DE}}, \code{\link{runMCMC}}
#' @export
DREAM <- function(bayesianSetup,   settings = list(
  iterations = 10000,
  nCR = 3,
  f = 2.38,
  eps = 0,
  e = 5e-2, 
  pCRupdate = TRUE, 
  updateInterval = 10,
  burnin = 0,
  thin = 1,
  adaptation = 0.2,
  parallel = NULL,
  DEpairs = 2, 
  consoleUpdates = 100, 
  startValue = NULL,
  currentChain = 1,
  discrete = NULL,
  message = TRUE))
{
  
  if("bayesianOutput" %in% class(bayesianSetup)){
    restart <- TRUE
  } else restart <- FALSE
  
  
  if(restart){
    settings <- applySettingsDefault(settings = if(is.null(settings)) bayesianSetup$settings else settings, sampler = "DREAM")
    
    settings$adaptation <- 0 # set adaptation to 0 if restart because it has already been
    # applied in chain that is restarted and destroys detailed balance.
    
    }else{
    # If nothing provided use default settings
    settings <- applySettingsDefault(settings = settings, sampler = "DREAM")
  }
  
  if(!restart){ 
    setup <- bayesianSetup
  }else{
    setup <- bayesianSetup$setup
  } 
  
  
  setup <- checkBayesianSetup(setup, parallel = settings$parallel) # calling parallel will check if requested parallelization in settings is provided by the BayesianSetup
  if(is.null(settings$parallel)) settings$parallel = setup$parallel # checking back - if no parallelization is provided, we use the parallelization in the BayesianSetup. We could also set parallel = F, but I feel it makes more sense to use the Bayesiansetup as default
  
  if(!restart){
    if(is.null(settings$startValue)){
      parLen = length(bayesianSetup$prior$sampler(1))
      X = bayesianSetup$prior$sampler(max(4,2 * parLen))
    }
    if(is.function(settings$startValue)){
      X = settings$startValue()
    }
    if(is.numeric(settings$startValue) && !is.matrix(settings$startValue)){
      X = bayesianSetup$prior$sampler(settings$startValue)
    }
    if(is.matrix(settings$startValue)) X <- settings$startValue
  }else{
    X <- bayesianSetup$X
  }
  
  # X = startValue
  if (!is.matrix(X)) stop("wrong starting values")
  
  
  FUN = setup$posterior$density
  if(!is.null(settings$gamma)) warning("setting gamma is not used by DREAM; use f to scale the jump rate")
  
  pCRupdate <- settings$pCRupdate
  nCR <- settings$nCR
  Npar <- ncol(X)
  Npop <- nrow(X)
  disc <- getDiscrete(settings$discrete, Npar, setup$names, X)
  fixed <- isFixed(setup)
  
  # Check for consistency of DEpairs
  checkPositiveWhole(settings, c("DEpairs", "nCR", "updateInterval"))
  if(settings$DEpairs > (Npop-2)) stop("DEpairs too large for number of chains")
  DEpairs <- min(settings$DEpairs, (Npop - 1) %/% 2) # fixes #352 (each chain is used in only one pair)

  # Set adaptation if percentage is supplied
  if(settings$adaptation <1) settings$adaptation <- settings$adaptation*settings$iterations
  
  # Set number of iterations and initialize chain
  n.iter <- ceiling(settings$iterations/Npop)
  if (n.iter < 2) stop("iterations (", settings$iterations, ") must be larger than the number of internal chains (", Npop, "), because they are counted over all internal chains")  
  
  settings$burnin <- settings$burnin/Npop
  settings$adaptation <- settings$adaptation/Npop # in generations, as the burn-in
  done <- if(restart && !is.null(bayesianSetup$generationsDone)) bayesianSetup$generationsDone else 0 # thinning continues in a continued run (#306)
  rec <- recordSchedule(n.iter, settings$burnin, settings$thin, done) # generation 1 is the start population
  firstIter <- if(restart) 1 else 2 # a continued run adds n.iter generations (#306)
  keepStart <- !restart && settings$burnin == 0 # start values are only recorded without burn-in (#289)
  pChain <- array(NA, dim=c(keepStart + sum(rec[firstIter:n.iter]), Npar+3, Npop))
  colnames(pChain) <- c(setup$names, "LP", "LL", "LPr")
  
  # Evaluate start values and write them in the chain
  logfitness_X <- FUN(X, returnAll = T)
  if(!restart && !is.matrix(settings$startValue) && !is.function(settings$startValue)){ # drawn from the prior
    start <- redrawStart(X, logfitness_X, setup)
    X <- start$X
    logfitness_X <- start$eval
  }
  if(keepStart) pChain[1,,] <- t(cbind(X,logfitness_X))
  # log posterior of all generations, used to detect outlier chains (independent of burn-in and thinning, #193)
  lpHist <- matrix(NA, nrow = n.iter, ncol = Npop)
  lpHist[1,] <- logfitness_X[,1]
  
  # Set counter
  counter <- as.integer(keepStart)
  iseq <- 1:Npop
  
  
  
  # delta initialization
  delta <- rep(0, settings$nCR)
  
  funevals <- 0
  
  #### pCR update
  if(!restart){
    pCR = rep(1/nCR, nCR)
  }else{
    pCR <- bayesianSetup$pCR
  }
  lCR <- rep(0,nCR)
  CR <- generateCRvalues(pCR, settings, Npop)
  
  # helper counter for CR value index
  counter_update <- 0
  
  
  ##  eps and e
  eps <- settings$eps
  e <- settings$e
  
  
  ##################### Start iterations ##############################
  if(settings$message) progress <- progressBar("DREAM", n.iter*Npop)
  for(iter in resumeState(firstIter):n.iter){
    saveState(iter) # checkpoint file (#284)
    
    xOld <- X
    counter_update <- counter_update +1
    
    for(i in 1:Npop){
      
      rr <- sample((1:Npop)[-i], 2 * DEpairs)

      # Get indices of parameters that are updated = indX
      rn <- runif(Npar)
      indX <- which(rn>(1-CR[i, counter_update]))
      
      # Make sure at least one dimension is updated
      if(length(indX) == 0) indX <- sample(1:Npar, 1)
      
      # First update proposal
      x_prop <- X[i,]
      

      # Calculate gamma based on DEpairs and number of dimensions 
      # that are updated simulateously.
      # To jump between modes gamma is set to 1 every fifth iteration.
      if(runif(1)>4/5){ 
        gamma <- 1
        }else{
      gamma <- settings$f/sqrt(2*DEpairs*length(indX)) # Vrugt et al. 2009, Eq. 4
        }
      
      
      # Replace with new proposal for indX
      x_prop[indX] <- X[i,indX] + (1+runif(length(indX), -e, e))*gamma*(colSums(X[rr[1:DEpairs],indX,drop=FALSE]) - colSums(X[rr[-(1:DEpairs)],indX,drop=FALSE])) + eps*rnorm(length(indX),0,1)
      x_prop <- roundDiscrete(x_prop, X[i,], indX[disc[indX]])
      x_prop[fixed] <- X[i,fixed] # lower == upper, moved by the noise
      
      
      
      
      logfitness_x_prop <- FUN(x_prop, returnAll = T)
      if(!is.na(logfitness_x_prop[1] - logfitness_X[i,1])){ # To catch possible error
        if ((logfitness_x_prop[1] - logfitness_X[i,1] ) > log(runif(1))){
          X[i,] <- x_prop
          logfitness_X[i,] <- logfitness_x_prop
        }
        
      }
      
    } #Npop
    
    
    
    ## Write values in chain
    lpHist[iter,] <- logfitness_X[,1]
    
    if(rec[iter]){
    counter <- counter+1
    pChain[counter,,] <- t(cbind(X,logfitness_X))
    }
    
    if(iter <= settings$adaptation){
      
      ## Calculate delta, this is (unlike the update) done every iteration
      if(pCRupdate) delta <- updateDelta(delta, xOld, X[,1:Npar,drop=FALSE], CR[,counter_update], settings$nCR)
      
      if(counter_update == settings$updateInterval){
        
        if(pCRupdate){
          tmp <- AdaptpCR(CR, delta, lCR, settings, Npop, pCR)
          pCR <- tmp$pCR
          lCR <- tmp$lCR
        }
        
        ## remove outliers: replace the state of outlier chains, not the recorded sample (fixes #193)
        tmp <- replaceOutlierChains(X, logfitness_X, lpHist, iter, check = !disc & !fixed)
        X <- tmp$X
        logfitness_X <- tmp$logfitness_X
        lpHist <- tmp$lpHist
      }
    }
    
    if(counter_update == settings$updateInterval){
      counter_update <- 0 # set counter back to zero
      CR <- generateCRvalues(pCR, settings, Npop)  
    }
    
    if(settings$message && (iter %% settings$consoleUpdates == 0 || iter == n.iter)) progress(iter*Npop, logfitness_X[,1])
    
    
  } # niter
  
  ################ End of iterations ################
  
  
  if(restart){ # Combine chains
    newchains <- array(NA, dim = c((counter+nrow(bayesianSetup$chain[[1]])), (Npar+3), Npop), dimnames = list(NULL, colnames(pChain), NULL))
    
    for(i in 1:Npop){
      for(k in 1:(Npar+3)){
        newchains[,k,i] <- c(bayesianSetup$chain[[i]][,k],pChain[,k,i])
      }
    }
    pChain <- newchains
  }
  
  pChain<- coda::as.mcmc.list(lapply(1:Npop,function(i) coda::as.mcmc(matrix(pChain[,1:(Npar+3),i], ncol = Npar+3, dimnames = dimnames(pChain)[1:2])))) # a single recorded row stays a matrix
  
  
  return(list(chains = pChain, X = as.matrix(X[,1:Npar]), pCR = pCR, generationsDone = done + n.iter))
  
}





