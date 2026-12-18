### DREAM algorithm

#' DREAM
#' @description DREAM sampler (Vrugt et al., 2009). Usually run through \code{\link{runMCMC}} with sampler = "DREAM", which can run several independent chains (nrChains) and continue a run; the settings described here are given as the settings list of runMCMC().
#' @author Stefan Paul
#' @param bayesianSetup object of class 'bayesianSetup' or 'bayesianOutput'.
#' @param settings list with parameter values
#' @param iterations number of model evaluations
#' @param nCR parameter determining the number of cross-over proposals. If nCR = 1 all parameters are updated jointly.
#' @param updateInterval number of generations after which the crossover values are drawn anew; during the adaptation phase, the crossover probabilities are then updated and outlier chains replaced
#' @param f scaling factor of the jump rate gamma = f / sqrt(2 * DEpairs * d), where d is the number of parameters updated in the proposal (Vrugt et al. 2009). f / 2.38 corresponds to beta0 in Vrugt (2016); decrease f to increase the acceptance rate. With probability 0.2, gamma is set to 1 to allow jumps between modes. A setting gamma is not used (with a warning).
#' @param eps standard deviation of a normal term added to each updated parameter of the proposal
#' @param e the jump in each updated parameter is multiplied by 1 + u, with u drawn from U(-e, e) (Vrugt et al. 2009)
#' @param discrete parameters that only take whole-number values, given by index, by name or as a logical vector (default NULL: none). In these parameters, the jump of a proposal is rounded to a whole number at random (up or down, with probabilities that keep its expected value), and with probability 0.1 a step of -1 or +1 is added; the proposal stays symmetric, so the posterior is sampled correctly. Start values must be whole numbers in these parameters, and the prior should be zero between them. Other discrete grids can be mapped to whole numbers in the likelihood. Without this setting, runMCMC warns if start values are drawn from the prior and these draws are all whole numbers in a parameter.
#' @param pCRupdate logical, if TRUE, the crossover probabilities are adapted during the adaptation phase (see Details)
#' @param burnin number of iterations treated as burn-in. These iterations are not recorded in the chain. Without burn-in, the start population is the first row of the chains.
#' @param thin thinning parameter. Determines the interval in which values are recorded.
#' @param adaptation number of iterations, or if < 1 fraction of the iterations, at the start of the run during which the crossover probabilities are adapted and outlier chains are replaced (see Details)
#' @param DEpairs number of pairs used to generate proposal
#' @param startValue either a matrix containing the start values (see details), an integer to define the number of internal chains of this one run (sampled from the prior), a function to sample the start values or NULL - in which case the values are sampled from the prior (default: the larger of 4 and 2 times the number of parameters chains). The number of chains must be at least DEpairs + 2 (4 for the default DEpairs = 2); otherwise the sampler stops with the error "DEpairs too large for number of chains". Note that nrChains (see \code{\link{runMCMC}}) is something else: it sets the number of independent runs of the whole sampler, each with its own population.
#' @param consoleUpdates interval at which the sampling progress is printed to the console
#' @param message logical, determines whether the sampler's progress should be printed
#' @return a list with the elements chains, X, pCR and generationsDone. \code{\link{runMCMC}} with sampler = "DREAM" returns the result as an object of class mcmcSampler (superclass bayesianOutput).
#' @references Vrugt, Jasper A., et al. "Accelerating Markov chain Monte Carlo simulation by differential evolution with self-adaptive randomized subspace sampling." International Journal of Nonlinear Sciences and Numerical Simulation 10.3 (2009): 273-290.
#' @references Vrugt, J. A. (2016). Markov chain Monte Carlo simulation using the DREAM software package: Theory, concepts, and MATLAB implementation. Environmental Modelling & Software 75, 273-316. https://doi.org/10.1016/j.envsoft.2015.08.013
#' @details Instead of a bayesianSetup, the function can take the output of a previous run to restart the sampler
#' from the last iteration. Due to the sampler's internal structure you can only use the output of DREAM.
#' If you provide a matrix with start values, the number of rows determines the number of chains that will be run.
#' The number of columns must be equivalent to the number of parameters in your bayesianSetup. \cr\cr
#' There are several small differences in the algorithm presented here compared to the original paper by Vrugt et al. (2009). Mainly
#' The algorithm implemented here does not have an automatic stopping criterion. Hence, it will
#' always run the number of iterations specified by the user. Also, convergence is not
#' monitored and left to the user. This can easily be done with coda::gelman.diag(chain).
#' Furthermore, the delayed rejection step proposed in Vrugt et al. (2009) is not implemented here.\cr\cr
#'
#' During the adaptation phase DREAM is running two mechanisms to enhance the sampler's efficiency.
#' First, the distribution of crossover values is tuned to favor large jumps in the parameter space.
#' The crossover probabilities determine how many parameters are updated simultaneously.
#' Second, outlier chains are replaced as they can largely deteriorate the sampler's performance:
#' every updateInterval generations, a chain whose mean log posterior over the last half of the generations is below
#' Q1 - 2 * IQR of these means over all chains is moved to the current state of the best chain (Vrugt et al. 2009).
#' However, these steps destroy the detailed balance of the chain. Consequently these parts of the chain
#' should be discarded when summarizing posterior moments. This can be done automatically during the
#' sampling process (i.e. burn-in > adaptation) or subsequently by the user. We chose to distinguish between
#' the burn-in and adaptation phase to allow the user more flexibility in the sampler's settings.
#'
#'
#' @example /inst/examples/DREAMHelp.R
#' @seealso \code{\link{runMCMC}}, \code{\link{DREAMzs}}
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
  consoleUpdates = 10, 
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
  
  currentChain  = settings$currentChain
  
  FUN = setup$posterior$density
  if(!is.null(settings$gamma)) warning("setting gamma is not used by DREAM; use f to scale the jump rate")
  
  pCRupdate <- settings$pCRupdate
  nCR <- settings$nCR
  Npar <- ncol(X)
  Npop <- nrow(X)
  disc <- getDiscrete(settings$discrete, Npar, setup$names, X)
  
  # Check for consistency of DEpairs
  if(settings$DEpairs > (Npop-2)) stop("DEpairs too large for number of chains")

  # Set adaptation if percentage is supplied
  if(settings$adaptation <1) settings$adaptation <- settings$adaptation*settings$iterations
  
  # Set number of iterations and initialize chain
  n.iter <- ceiling(settings$iterations/Npop)
  if (n.iter < 2) stop ("The total number of iterations must be greater than the number of parameters to fit times 2.")  
  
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
  for(iter in firstIter:n.iter){
    
    xOld <- X
    counter_update <- counter_update +1
    
    for(i in 1:Npop){
      
      selectedChains1 <- sample((1:Npop)[-i], settings$DEpairs, replace = FALSE)
      selectedChains2 <- numeric(settings$DEpairs)
      
      # Avoid that selected chains are identical
      for(k in 1:settings$DEpairs){
        candidates <- (1:Npop)[-c(i,selectedChains1[k],selectedChains2[1:k])]
        selectedChains2[k] <- candidates[sample.int(length(candidates), 1)] # sample(x, 1) fails for length(x) == 1
      }
      
 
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
      gamma <- settings$f/sqrt(2*settings$DEpairs*length(indX)) # Vrugt et al. 2009, Eq. 4
        }
      
      
      # Replace with new proposal for indX
      x_prop[indX] <- X[i,indX] + (1+runif(length(indX), -e, e))*gamma*(apply(as.matrix(X[selectedChains1,indX]),2,sum)- 
                                                 apply(as.matrix(X[selectedChains2,indX]),2,sum)) + eps*rnorm(length(indX),0,1)
      x_prop <- roundDiscrete(x_prop, X[i,], indX[disc[indX]])
      
      
      
      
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
        tmp <- replaceOutlierChains(X, logfitness_X, lpHist, iter)
        X <- tmp$X
        logfitness_X <- tmp$logfitness_X
        lpHist <- tmp$lpHist
      }
    }
    
    if(counter_update == settings$updateInterval){
      counter_update <- 0 # set counter back to zero
      CR <- generateCRvalues(pCR, settings, Npop)  
    }
    
    if(settings$message){  
      if( (iter %% settings$consoleUpdates == 0) | (iter == n.iter)) cat("\r","Running DREAM-MCMC, chain ", currentChain, 
                                                                         "iteration" ,iter*Npop,"of",n.iter*Npop,". Current logp ",
                                                                         logfitness_X[,1],
                                                                         "Please wait!","\r")
      flush.console()
    }
    
    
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





