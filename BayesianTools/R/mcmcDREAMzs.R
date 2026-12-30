### DREAMzs algorithm

#' DREAMzs sampler: DREAM with sampling from past states and snooker update
#' @description Samples the posterior with DREAMzs, the version of \code{\link{DREAM}} that draws the differences from a growing archive of past states (the Z matrix) and proposes snooker updates (Vrugt et al., 2009; ter Braak & Vrugt, 2008). It thus combines the crossover of DREAM, which changes only a random subset of the parameters, with the sampling from past states of \code{\link{DEzs}}, and works with few internal chains (3 by default). Usually run through \code{\link{runMCMC}} with sampler = "DREAMzs", which can run several independent chains (nrChains) and continue a run; the settings described here are given as the settings list of runMCMC().
#' @author Stefan Paul
#' @param bayesianSetup a BayesianSetup with the posterior density function to be sampled from, or the output of a previous DREAMzs run to continue it
#' @param settings list with the settings described below; settings that are not given take their defaults from \code{\link{applySettingsDefault}} (sampler = "DREAMzs")
#' @param iterations number of posterior evaluations, summed over all internal chains; the number of generations (updates of the whole population) is iterations divided by the number of internal chains. It must be larger than the number of internal chains.
#' @param nCR number of crossover values CR = 1/nCR, 2/nCR, ..., 1. In each proposal, a chain changes each parameter with probability CR (at least one parameter). If nCR = 1, all parameters are updated jointly.
#' @param updateInterval number of generations after which the crossover values are drawn anew; during the adaptation phase, the crossover probabilities are then updated and outlier chains replaced
#' @param f scaling factor of the jump rate gamma = f / sqrt(2 * DEpairs * d), where d is the number of parameters updated in the proposal (Vrugt et al. 2009). f / 2.38 corresponds to beta0 in Vrugt (2016); decrease f to increase the acceptance rate. With probability 0.2, gamma is set to 1 to allow jumps between modes. A setting gamma is not used (with a warning).
#' @param eps standard deviation of a normal term added to each updated parameter of the proposal
#' @param e the jump in each updated parameter is multiplied by 1 + u, with u drawn from U(-e, e) (Vrugt et al. 2009)
#' @param discrete parameters that only take whole-number values, given by index, by name or as a logical vector (default NULL: none). In these parameters, the jump of a proposal is rounded to a whole number at random (up or down, with probabilities that keep its expected value), and with probability 0.1 a step of -1 or +1 is added; the proposal stays symmetric, so the posterior is sampled correctly. Snooker updates move only the continuous parameters. Start values (and Z) must be whole numbers in these parameters, and the prior should be zero between them. Other discrete grids can be mapped to whole numbers in the likelihood. Without this setting, runMCMC warns if start values are drawn from the prior and these draws are all whole numbers in a parameter.
#' @param pCRupdate logical, if TRUE, the crossover probabilities are adapted during the adaptation phase (see the section on the adaptation phase)
#' @param burnin number of iterations treated as burn-in. These iterations are not recorded in the chain. Without burn-in, the start population is the first row of the chains.
#' @param thin thinning parameter. Determines the interval in which values are recorded.
#' @param adaptation number of iterations, or if < 1 fraction of the iterations, at the start of the run during which the crossover probabilities are adapted and outlier chains are replaced (see the section on the adaptation phase)
#' @param DEpairs number of pairs of rows of Z whose differences are summed to generate the jump
#' @param ZupdateFrequency number of generations after which the current states are added to Z (also during the burn-in)
#' @param pSnooker probability of a snooker update instead of a normal DREAM proposal
#' @param Z starting Z matrix of past states (a matrix, a number of rows to sample from the prior, or a function), with at least DEpairs + 1 rows, and at least 3 if pSnooker > 0. Default: 10 times the number of parameters rows, sampled from the prior.
#' @param parallel whether the proposals of a generation are evaluated in parallel: NULL (default, the setting of the BayesianSetup), FALSE, TRUE, a number of cores (treated as TRUE) or "external" (see Details)
#' @param startValue either a matrix containing the start values (one row per internal chain, one column per parameter), an integer to define the number of internal chains of this one run (sampled from the prior), a function that returns such a matrix or NULL - in which case the values are sampled from the prior (default: 3 internal chains). As proposals are generated from the Z matrix, even a single internal chain works. Note that nrChains (see \code{\link{runMCMC}}) is something else: it sets the number of independent runs of the whole sampler, each with its own population and Z matrix.
#' @param consoleUpdates interval (in generations) at which the progress bar is updated; the bar counts iterations, i.e. posterior evaluations summed over the internal chains. Default 100.
#' @param message logical, determines whether the sampler's progress should be printed. Default TRUE.
#' @return A list with the elements chains (an mcmc.list with one element per internal chain, with the parameters and the log posterior, log likelihood and log prior in the columns LP, LL and LPr), X (the last population), Z (the Z matrix), pCR (the crossover probabilities) and generationsDone. \code{\link{runMCMC}} with sampler = "DREAMzs" returns the result as an object of class mcmcSampler (superclass bayesianOutput).
#' @references Vrugt, J. A., ter Braak, C. J. F., Diks, C. G. H., Robinson, B. A., Hyman, J. M. & Higdon, D. (2009). Accelerating Markov chain Monte Carlo simulation by differential evolution with self-adaptive randomized subspace sampling. International Journal of Nonlinear Sciences and Numerical Simulation, 10, 273-290. \doi{10.1515/IJNSNS.2009.10.3.273}
#'
#' Vrugt, J. A. (2016). Markov chain Monte Carlo simulation using the DREAM software package: Theory, concepts, and MATLAB implementation. Environmental Modelling & Software, 75, 273-316. \doi{10.1016/j.envsoft.2015.08.013}
#'
#' ter Braak, C. J. F. & Vrugt, J. A. (2008). Differential Evolution Markov Chain with snooker updater and fewer chains. Statistics and Computing, 18, 435-446. \doi{10.1007/s11222-008-9104-9}
#' @details In each generation, every internal chain i selects the parameters to change with its crossover value CR and proposes, in these parameters, x_i + (1 + U(-e, e)) * gamma * (sum of DEpairs differences z_a - z_b of rows of Z) + eps * N(0, 1). With probability pSnooker, a snooker update as in \code{\link{DEzs}} is used instead, on all continuous parameters. After every ZupdateFrequency generations, the current population is appended to Z. The figure in \code{\link{DE}} shows these moves (second to fourth panel).
#'
#' Parallel evaluation of the proposals works as in \code{\link{DEzs}}.
#'
#' Instead of a BayesianSetup, the function can take the output of a previous run to continue the sampler from the last iteration (only the output of DREAMzs; without a new adaptation phase). By default (pCRupdate = FALSE), the adaptation phase of DREAMzs only replaces outlier chains; this needs at least four internal chains (default: 3).
#' @inheritSection DE Settings of DE, DEzs, DREAM and DREAMzs
#' @inheritSection DREAM Adaptation phase
#' @inheritSection DREAM Differences to the original algorithm
#' @example /inst/examples/DREAMzsHelp.R
#' @family samplers
#' @seealso \code{\link{DREAM}}, \code{\link{DEzs}}, \code{\link{runMCMC}}
#' @export
DREAMzs <- function(bayesianSetup,
                    settings = list(iterations = 10000,
                                    nCR = 3,
                                    f = 2.38,
                                    eps = 0,
                                    e = 5e-2,
                                    pCRupdate = FALSE, 
                                    updateInterval = 10,
                                    burnin = 0,
                                    thin = 1,
                                    adaptation = 0.2,
                                    parallel = NULL,
                                    
                                    Z = NULL,
                                    ZupdateFrequency = 10,
                                    pSnooker = 0.1,
                                    
                                    
                                    DEpairs = 2, 
                                    consoleUpdates = 100,
                                    startValue = NULL,
                                    currentChain = 1,
                                    discrete = NULL,
                                    message = TRUE)) {
  
  
  
  if("bayesianOutput" %in% class(bayesianSetup)){
    restart <- TRUE
  } else restart <- FALSE
  
  
  if(restart){
    settings <- applySettingsDefault(settings = if(is.null(settings)) bayesianSetup$settings else settings, sampler = "DREAMzs")
    
    settings$adaptation <- 0 # set burnIn to 0 if restart because it has already been
    # applied in chain that is restarted and destroys detailed balance.
    
  }else{
    # If nothing provided use default settings
    settings <- applySettingsDefault(settings = settings, sampler = "DREAMzs")
  }
  
  if(!restart){ 
    setup <- bayesianSetup
  } else setup <- bayesianSetup$setup
  
  setup <- checkBayesianSetup(setup, parallel = settings$parallel) # calling parallel will check if requested parallelization in settings is provided by the BayesianSetup
  if(is.null(settings$parallel)) settings$parallel = setup$parallel # checking back - if no parallelization is provided, we use the parallelization in the BayesianSetup. We could also set parallel = F, but I feel it makes more sense to use the Bayesiansetup as default
  
  if(!restart){
    if(is.null(settings$startValue)){
      parLen = length(bayesianSetup$prior$sampler(1))
      X = bayesianSetup$prior$sampler(3)
    }
    if(is.function(settings$startValue)){
      X = settings$startValue()
    }
    if(is.numeric(settings$startValue) && !is.matrix(settings$startValue)){
      X = bayesianSetup$prior$sampler(settings$startValue)
    }
    
    if(is.matrix(settings$startValue)) X <- settings$startValue
    
    if(is.null(settings$Z)){
      parLen = length(bayesianSetup$prior$sampler(1))
      Z = bayesianSetup$prior$sampler(parLen * 10)
    } 
    if(is.function(settings$Z)){
      Z = settings$Z()
    }
    
    if(is.numeric(settings$Z) && !is.matrix(settings$Z)){
      Z = bayesianSetup$prior$sampler(settings$Z)
    }
    if(is.matrix(settings$Z)) Z <- settings$Z
    
  }else{
    X <- matrix(bayesianSetup$X, ncol = setup$numPars) # up to 0.2.0, a single internal chain was stored as a column
    Z <- bayesianSetup$Z
    if(is.vector(Z)) Z = as.matrix(Z)
  }
  
  
  if (! is.matrix(X)) stop("wrong starting values")
  if (! is.matrix(Z)) stop("wrong Z values")
  
  
  FUN = setup$posterior$density
  if(!is.null(settings$gamma)) warning("setting gamma is not used by DREAMzs; use f to scale the jump rate")
  checkPositiveWhole(settings, c("DEpairs", "nCR", "updateInterval"))
  if(!isTRUE(settings$ZupdateFrequency > 0)) stop("ZupdateFrequency must be a positive number")
  
  pCRupdate <- settings$pCRupdate
  nCR <- settings$nCR
  Npar <- ncol(X)
  
  disc <- getDiscrete(settings$discrete, Npar, setup$names, rbind(X, Z))
  fixed <- isFixed(setup)
  Npar12 <- max(sum(!disc & !fixed) - 1, 0)/2  # factor for Metropolis ratio DE Snooker update (snooker moves only the continuous parameters, #339, that are not fixed by lower == upper)
  
  parallel <- settings$parallel
  if(!is.null(parallel)){
  if(is.numeric(parallel) | parallel == "external") parallel <- TRUE
  }else parallel <- FALSE
  
  pCRupdate <- settings$pCRupdate
  nCR <- settings$nCR
  Npar <- ncol(X)
  Npop <- nrow(X)
  
  
  # Set adaptation if percentage is supplied
  if(settings$adaptation <1) settings$adaptation <- settings$adaptation*settings$iterations
  
  # Determine number of iterations and initialize chain
  n.iter <- ceiling(settings$iterations/Npop)
  if (n.iter < 2) stop("iterations (", settings$iterations, ") must be larger than the number of internal chains (", Npop, "), because they are counted over all internal chains")
  settings$burnin <- settings$burnin/Npop
  settings$adaptation <- settings$adaptation/Npop # in generations, as the burn-in
  done <- if(restart && !is.null(bayesianSetup$generationsDone)) bayesianSetup$generationsDone else 0 # thinning continues in a continued run (#306)
  rec <- recordSchedule(n.iter, settings$burnin, settings$thin, done) # generation 1 is the start population
  firstIter <- if(restart) 1 else 2 # a continued run adds n.iter generations (#306)
  keepStart <- !restart && settings$burnin == 0 # start values are only recorded without burn-in (#289)
  pChain <- array(NA, dim=c(keepStart + sum(rec[firstIter:n.iter]), Npar+3, Npop))

  
  # assign memory for Z and write first values in Z
  M <- nrow(Z[complete.cases(Z),,drop = FALSE])
  minRows <- max(settings$DEpairs + 1, if(settings$pSnooker > 0) 3)
  if(M < minRows) stop("DREAMzs with DEpairs = ", settings$DEpairs, " needs a Z matrix with at least ", minRows, " rows, but Z has ", M)
  Zold <- Z[complete.cases(Z),,drop = FALSE]
  Z <- matrix(NA, nrow= M + floor((n.iter) /settings$ZupdateFrequency) * Npop, ncol=Npar)
  Z[1:M,] <- Zold
  
  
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
  
  
  
  
  ## delta initialization
  delta <- rep(0, settings$nCR)
  
  funevals <- 0
  #### pCR update
  # Initialization 
  if(!restart){
    pCR = rep(1/nCR, nCR)
  }else{
    pCR <- bayesianSetup$pCR
  }
  lCR <- rep(0,nCR)
  CR <- generateCRvalues(pCR, settings, Npop)
  
  
  # helper counter for CR value index
  counter_update <- 0
  
  
  ## eps and e
  eps <- settings$eps
  e <- settings$e
  
  
  ##################### Start iterations ##############################
  if(settings$message) progress <- progressBar("DREAMzs", n.iter*Npop)
  for(iter in resumeState(firstIter):n.iter){
    saveState(iter) # checkpoint file (#284)
    
    xOld <- X
    counter_update <- counter_update + 1 # column of CR used in this generation
    
    
    if(parallel == TRUE){
      x_prop <- matrix(NA, nrow= Npop, ncol=Npar)
      r_extra <- numeric(Npop)
      
      for(i in 1:Npop){
        
        if(runif(1)>settings$pSnooker){
          selectedChains1 <- sample((1:M), settings$DEpairs, replace = FALSE)
          selectedChains2 <- numeric(settings$DEpairs)
          
          # Avoid that selected chains are identical
          for(k in 1:settings$DEpairs){
            free <- (1:M)[-c(selectedChains1[k],selectedChains2[1:k])]
            selectedChains2[k] <- free[sample.int(length(free), 1)] # not sample(free, 1), which draws from 1:free if one row is left
          }
          
          # Get indices of parameters that are updated = indX
          rn <- runif(Npar)
          indX <- which(rn>(1-CR[i, counter_update]))
          
          # Make sure at least one dimension is updated
          if(length(indX) == 0) indX <- sample(1:Npar, 1)
          
          # First update proposal
          x_prop[i,] <- X[i,]
          
          # Calculate gamma based on DEpairs and number of dimensions 
          # that are updated simulateously.
          # To jump between modes gamma is set to 1 every fifth iteration.
          if(runif(1)>4/5){ 
            gamma <- 1
          }else{
            gamma <- settings$f/sqrt(2*settings$DEpairs*length(indX)) # Vrugt et al. 2009, Eq. 4
          }
          
          # No snooker update
          # Replace with new proposal for indX
          x_prop[i,indX] <- X[i,indX] + (1+runif(length(indX), -e, e))*gamma*(colSums(Z[selectedChains1,indX,drop=FALSE])- 
                                                     colSums(Z[selectedChains2,indX,drop=FALSE])) + eps*rnorm(length(indX),0,1)
          x_prop[i,] <- roundDiscrete(x_prop[i,], X[i,], indX[disc[indX]])
          x_prop[i,fixed] <- X[i,fixed] # lower == upper, moved by the noise
          r_extra[i] <- 0
          
        }else{ # Make proposal using snooker update
          selectSnooker <-  sample((1:M),replace = FALSE, 3)
          
          z <- Z[selectSnooker[3],] # reference point must differ from the difference points
          x_z <- X[i,] - z  
          x_z[disc] <- 0
          D2 <- max(sum(x_z*x_z), 1.0e-300)
          projdiff <- sum((Z[selectSnooker[1],] -Z[selectSnooker[2],]) * x_z)/D2 # inner_product of difference with x_z / squared norm x_z
          gamma_snooker <- runif(1, min=1.2,max=2.2)
          
          x_prop[i,] <-  X[i,] + gamma_snooker * projdiff * x_z
          x_z <- x_prop[i,] - z
          x_z[disc] <- 0
          D2prop <- max(sum(x_z*x_z), 1.0e-300)
          r_extra[i] <- Npar12 * (log(D2prop) - log(D2))
          
        }
      } # Npop
        
        
        # run proposals
        logfitness_x_prop <- FUN(x_prop, returnAll = T)
        
        # evaluate acceptance
        for(i in 1:Npop){
          if(!is.na(logfitness_x_prop[i,1] - logfitness_X[i,1])){
            if ((logfitness_x_prop[i,1] - logfitness_X[i,1] + r_extra[i]) > log(runif(1))){
              # accept <- accept + 1 
              X[i,] <- x_prop[i,]
              logfitness_X[i,] <- logfitness_x_prop[i,]
            }
          }
        }
        
    
      }else{   ## If not parallel
    for(i in 1:Npop){
      
      if(runif(1)>settings$pSnooker){
        selectedChains1 <- sample((1:M), settings$DEpairs, replace = FALSE)
        selectedChains2 <- numeric(settings$DEpairs)
        
        # Avoid that selected chains are identical
        for(k in 1:settings$DEpairs){
          free <- (1:M)[-c(selectedChains1[k],selectedChains2[1:k])]
          selectedChains2[k] <- free[sample.int(length(free), 1)]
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
        
        # No snooker update
        # Replace with new proposal for indX
        x_prop[indX] <- X[i,indX] + (1+runif(length(indX), -e, e))*gamma*(colSums(Z[selectedChains1,indX,drop=FALSE])- 
                                                   colSums(Z[selectedChains2,indX,drop=FALSE])) + eps*rnorm(length(indX),0,1)
        x_prop <- roundDiscrete(x_prop, X[i,], indX[disc[indX]])
        x_prop[fixed] <- X[i,fixed] # lower == upper, moved by the noise
        r_extra <- 0
        
      }else{ # Make proposal using snooker update
        selectSnooker <-  sample((1:M),replace = FALSE, 3)
        
        z <- Z[selectSnooker[3],] # reference point must differ from the difference points
        x_z <- X[i,] - z  
        x_z[disc] <- 0
        D2 <- max(sum(x_z*x_z), 1.0e-300)
        projdiff <- sum((Z[selectSnooker[1],] -Z[selectSnooker[2],]) * x_z)/D2 # inner_product of difference with x_z / squared norm x_z
        gamma_snooker <- runif(1, min=1.2,max=2.2)
        
        x_prop <-  X[i,] + gamma_snooker * projdiff * x_z
        x_z <- x_prop - z
        x_z[disc] <- 0
        D2prop <- max(sum(x_z*x_z), 1.0e-300)
        r_extra <- Npar12 * (log(D2prop) - log(D2))
        
      }
      
      
      logfitness_x_prop <- FUN(x_prop, returnAll = T)
      
      if(!is.na(logfitness_x_prop[1] - logfitness_X[i,1])){ # To catch possible error
        if ((logfitness_x_prop[1] - logfitness_X[i,1] + r_extra) > log(runif(1))){
          X[i,] <- x_prop
          logfitness_X[i,] <- logfitness_x_prop
        }
        
      }
      
    } #Npop
    
      } # not parallel
    
    
    ## Write values in chain
    lpHist[iter,] <- logfitness_X[,1]
    
    if(rec[iter]){
      counter <- counter+1
      pChain[counter,,] <- t(cbind(X,logfitness_X))
    }
    
    # Update Z
    if(iter%%settings$ZupdateFrequency == 0){ # by generation, also during the burn-in (#193)
      Z[(M+1):(M+Npop),] <- X
      M <- M+Npop
      
    }
    
    ###################################
    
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
    ###############################
    
    
    
    if(settings$message && (iter %% settings$consoleUpdates == 0 || iter == n.iter)) progress(iter*Npop, logfitness_X[,1])
    
    
  } # niter
  
  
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
  
  
  list(chains = pChain, X = X, Z = Z, pCR = pCR, generationsDone = done + n.iter)

}
