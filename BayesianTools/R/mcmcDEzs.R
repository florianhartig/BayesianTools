#TODO: long-term - consider combinining DE and DE.ZS

#' Differential-evolution MCMC with sampling from past states and snooker update
#' @description Samples the posterior with the differential-evolution MCMC with sampling from past states and snooker update of ter Braak & Vrugt (2008), the default sampler of \code{\link{runMCMC}}. As in \code{\link{DE}}, each internal chain proposes a jump along the difference of two states, but these are drawn from a growing archive of past states (the Z matrix). The sampler therefore works with few internal chains (3 by default) and adapts its proposals to the scale and correlation of the posterior without tuning. With probability pSnooker, a snooker update is proposed instead, which helps with nonlinear and multimodal posteriors. Usually run through \code{\link{runMCMC}} with sampler = "DEzs", which can run several independent chains (nrChains) and continue a run; the settings described here are given as the settings list of runMCMC().
#' @author Francesco Minunno and Stefan Paul
#' @param bayesianSetup a BayesianSetup with the posterior density function to be sampled from, or the output of a previous DEzs run to continue it
#' @param settings list with the settings described below; settings that are not given take their defaults from \code{\link{applySettingsDefault}} (sampler = "DEzs")
#' @param startValue (optional) either a matrix with the start population (one row per internal chain), a number defining the number of internal chains of this one DEzs run (sampled from the prior), or a function that returns such a matrix. Default: 3 internal chains. As proposals are generated from the Z matrix, a single internal chain is possible, but it can get stuck at one point; 3 or more are recommended. Note that nrChains (see \code{\link{runMCMC}}) is something else: it sets the number of independent runs of the whole sampler, each with its own population and Z matrix.
#' @param Z starting Z matrix of past states (a matrix, a number of rows to sample from the prior, or a function), with at least 3 rows. Default: 10 times the number of parameters rows, sampled from the prior.
#' @param zUpdateFrequency number of generations after which the current population is added to Z (also during the burn-in)
#' @param iterations number of posterior evaluations, summed over all internal chains; the number of generations (updates of the whole population) is iterations divided by the number of internal chains. It must be larger than the number of internal chains.
#' @param pSnooker probability of a snooker update instead of a normal DE proposal
#' @param burnin number of iterations treated as burn-in. These iterations are not recorded in the chain. Without burn-in, the start population is the first row of the chains.
#' @param thin thinning parameter. Determines the interval in which values are recorded.
#' @param f scaling factor of the jump rate gamma = f / sqrt(2 * d), where d is the number of parameters (ter Braak & Vrugt 2008)
#' @param parallel whether the proposals of a generation are evaluated in parallel: NULL (default, the setting of the BayesianSetup), FALSE, TRUE, a number of cores (treated as TRUE) or "external" (see Details)
#' @param pGamma1 probability that gamma is set to 1 (allows jumps between modes)
#' @param eps.mult multiplicative random term: gamma is multiplied in each dimension by a factor drawn from U(1 - eps.mult, 1 + eps.mult)
#' @param eps.add additive random term: standard deviation of a normal term added to each dimension of the proposal
#' @param discrete parameters that only take whole-number values, given by index, by name or as a logical vector (default NULL: none). In these parameters, the jump of a proposal is rounded to a whole number at random (up or down, with probabilities that keep its expected value), and with probability 0.1 a step of -1 or +1 is added; the proposal stays symmetric, so the posterior is sampled correctly. Snooker updates move only the continuous parameters. Start values (and Z) must be whole numbers in these parameters, and the prior should be zero between them. Other discrete grids can be mapped to whole numbers in the likelihood. Without this setting, runMCMC warns if start values are drawn from the prior and these draws are all whole numbers in a parameter.
#' @param blockUpdate list determining whether parameters should be updated in blocks. For possible settings see the section on block updates.
#' @param consoleUpdates interval (in generations) at which the progress bar is updated; the bar counts iterations, i.e. posterior evaluations summed over the internal chains
#' @param message logical, specifies whether to print the progress of the sampler.
#' @return A list with the elements Draws (an mcmc.list with one element per internal chain, with the parameters and the log posterior, log likelihood and log prior in the columns LP, LL and LPr), X (the last population), Z (the Z matrix) and generationsDone. \code{\link{runMCMC}} with sampler = "DEzs" returns the result as an object of class mcmcSampler (superclass bayesianOutput).
#' @references ter Braak, C. J. F. & Vrugt, J. A. (2008). Differential Evolution Markov Chain with snooker updater and fewer chains. Statistics and Computing, 18, 435-446. \doi{10.1007/s11222-008-9104-9}
#' @export
#' @family samplers
#' @example /inst/examples/DEzsHelp.R
#' @seealso \code{\link{DE}}, \code{\link{DREAMzs}}, \code{\link{runMCMC}}
#' @details In each generation, every internal chain i proposes x_i + gamma * (z_a - z_b) + eps.add * N(0, 1), where z_a and z_b are two randomly chosen rows of Z (see the second panel of the figure in \code{\link{DE}}). With probability pSnooker, the snooker update is used instead (third panel): a third row z of Z defines the line through x_i and z, the difference z_a - z_b is projected on this line, and the proposal moves along the line by this projection times a factor drawn from U(1.2, 2.2); the acceptance probability contains the corresponding correction. If all internal chains (2 or more) are at the same point (in the continuous parameters of the current block), for example after copying each other's states with gamma = 1, the factor gamma is multiplied by 10^u, with u drawn from U(-6, 0), so that they can separate again; jumps with gamma = 1 and snooker updates are not changed. After every zUpdateFrequency generations, the current population is appended to Z.
#'
#' With parallel evaluation (see \code{\link{createBayesianSetup}}), all proposals of a generation are created first and evaluated as one matrix; with block updates, the block is then drawn once per generation for all internal chains. Snooker updates are restricted to the selected block.
#' @inheritSection DE Settings of DE, DEzs, DREAM and DREAMzs
#' @inheritSection DE Block updates
DEzs <- function(bayesianSetup, 
                    settings = list(iterations=10000, 
                                    Z = NULL, 
                                    startValue = NULL,
                                    pSnooker = 0.1, 
                                    burnin = 0, 
                                    thin = 1,
                                    f = 2.38,
                                    parallel = NULL,
                                    pGamma1 = 0.1,
                                    eps.mult =0.2,
                                    eps.add = 0,
                                    consoleUpdates = 100,
                                    zUpdateFrequency = 1,
                                    currentChain = 1,
                                    discrete = NULL,
                                    blockUpdate = list("none", k = NULL, h = NULL, pSel = NULL, pGroup = NULL, 
                                                         groupStart = 1000, groupIntervall = 1000)
                                    ,message = TRUE))
                                    {  
  
  
#  X = startValue
  
  
  if("bayesianOutput" %in% class(bayesianSetup)){
    restart <- TRUE
  } else restart <- FALSE
  
  
  if(restart){
    if(is.null(settings)) settings <- bayesianSetup$settings
    else  settings <- applySettingsDefault(settings = settings, sampler = "DEzs")
  }else{
    # If nothing provided use default settings
    settings <- applySettingsDefault(settings = settings, sampler = "DEzs")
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
  
  if(is.null(settings$parallel)) parallel = setup$parallel else parallel <- settings$parallel
  if(is.numeric(parallel)) parallel <- TRUE # number of cores; converted as in runMCMC()
  checkBayesianSetup(setup, parallel) # again, for a number of cores

  ## Initialize blockUpdate parameters and settings
  blockdefault <- list("none", k = NULL, h = NULL, pSel = NULL, pGroup = NULL, 
                       groupStart = 1000, groupIntervall = 1000)
  
  if(!is.null(settings$blockUpdate)){
    blockUpdate <- modifyList(blockdefault, settings$blockUpdate)
    blockUpdate[[1]] <- settings$blockUpdate[[1]] # to catch first argument
    if(blockUpdate[[1]] == "none"){
      blockUpdateType <- "none"
      blocks = FALSE
      BlockStart = FALSE
    }else{
    groupStart <- blockUpdate$groupStart
    groupIntervall <- blockUpdate$groupIntervall
    blockUpdateType = blockUpdate[[1]] 
    blocks = TRUE
    ## Initialize BlockStart
    BlockStart = FALSE
    nextGroupUpdate = groupStart
    }
  }else{
    blockUpdateType <- "none"
    blocks = FALSE
    BlockStart = FALSE
  }
  
  
  # Initialize parameter values. Because they are called in
  # the loop this saves time in comparison to referencing them 
  # every iteration using settings$...
  iterations <- settings$iterations
  pSnooker <- settings$pSnooker
  zUpdateFrequency <- settings$zUpdateFrequency
  if(!isTRUE(zUpdateFrequency > 0)) stop("zUpdateFrequency must be a positive number")
  pGamma1 <- settings$pGamma1
  eps.mult <- settings$eps.mult
  eps.add <- settings$eps.add
  
  
  Npar <- ncol(X)
  disc <- getDiscrete(settings$discrete, Npar, setup$names, rbind(X, Z))
  fixed <- isFixed(setup)
  
  # M0 is initial population size of Z is the size of Z, it's the same number, only kept 2 to stay consistent with the ter Brakk & Vrugt 2008 
  M = M0 = nrow(Z)
  if(M < 3) stop("DEzs needs a Z matrix with at least 3 rows, but Z has ", M)
  Npop <- nrow(X)
  
  F2 = settings$f/sqrt(2*Npar)
  F1 = 1.0
  rr = NULL
  r_extra = 0
  
  #if(burnin != 0) stop("burnin option is currently not implemented")
  
  burnin <- settings$burnin/Npop
  n.iter <- ceiling(settings$iterations/Npop)
  if (n.iter < 2) stop("iterations (", settings$iterations, ") must be larger than the number of internal chains (", Npop, "), because they are counted over all internal chains")
  
  done <- if(restart && !is.null(bayesianSetup$generationsDone)) bayesianSetup$generationsDone else 0 # thinning continues in a continued run (#306)
  rec <- recordSchedule(n.iter, burnin, settings$thin, done) # generation 1 is the start population
  firstIter <- if(restart) 1 else 2 # a continued run adds n.iter generations (#306)
  keepStart <- !restart && burnin == 0 # start values are only recorded without burn-in (#289)

  pChain <- array(NA, dim=c(keepStart + sum(rec[firstIter:n.iter]), Npar+3, Npop))
  
  colnames(pChain) <- c(setup$names, "LP", "LL", "LPr")
  
  
  # Print adjusted iterations
#  cat("Iterations adjusted to", n.iter*Npop,"to fit settings", "\n")
  
  
  # assign memory for Z
  Zold <- Z
  Z <- matrix(NA, nrow= M0 + sum((firstIter:n.iter) %% zUpdateFrequency == 0) * Npop, ncol=Npar) # fixes #299 (one row block per Z update)
  
  Z[1:M,] <- Zold
  
  
  counter <- as.integer(keepStart)
  counterZ <- 0

 # accept.prob <- 0
  logfitness_X <- FUN(X, returnAll = T)
  
  
  # Write first values in chain
  if(keepStart) pChain[1,,] <- t(cbind(X,logfitness_X))
  
  
  
  if(settings$message) progress <- progressBar("DEzs", n.iter*Npop)
  for (iter in resumeState(firstIter):n.iter) {
    saveState(iter) # checkpoint file (#284)
    #accept <- 0
    
    
    if(blocks){
      ### Update the groups. 
      # fixes #209: correlation groups are postponed until 3 samples (after the burn-in) are recorded
      if(iter >= nextGroupUpdate && (blockUpdateType != "correlation" || counter >= 3)){
        blockSettings <- updateGroups(chain = pChain[seq_len(counter),, , drop = FALSE], blockUpdate)
        BlockStart <- TRUE
        nextGroupUpdate <- if(groupIntervall > 0) groupStart + (floor((iter - groupStart)/groupIntervall) + 1)*groupIntervall else Inf # groupIntervall = 0: groups are computed once
      }
    }
    
    
    if(parallel == TRUE | parallel == "external"){
      x_prop <- matrix(NA, nrow= Npop, ncol=Npar)
      r_extra <- numeric(Npop)
      # one block for all chains of this generation, drawn before the proposals (snooker needs it)
      Member <- if(BlockStart) getBlock(blockSettings) else 1:Npar
      
      for(i in 1:Npop){
        # select to random different individuals (and different from i) in rr, a 2-vector
        rr <- sample.int(M, 3, replace = FALSE)
        if(runif(1) < pSnooker) {
          z <- Z[rr[3],]
          x_z <- X[i,] - z  
          snk <- seq_len(Npar) %in% Member & !disc & !fixed # fixes #283 and #339 (snooker move restricted to the block and the continuous parameters; parameters with lower == upper do not count)
          x_z[!snk] <- 0
          D2 <- max(sum(x_z*x_z), 1.0e-300)
          projdiff <- sum((Z[rr[1],] -Z[rr[2],]) * x_z)/D2 # inner_product of difference with x_z / squared norm x_z
          gamma_snooker <- runif(1, min=1.2,max=2.2)
          
          x_prop[i,] <-  X[i,] + gamma_snooker * projdiff * x_z
          x_z <- x_prop[i,] - z
          x_z[!snk] <- 0
          D2prop <- max(sum(x_z*x_z), 1.0e-300)
          r_extra[i] <- max(sum(snk) - 1, 0)/2 * (log(D2prop) - log(D2))
          
        } else {
          if ( runif(1)< pGamma1 ) { gamma_par = F1 # to be able to jump between modes
          } else {
            gamma_par = F2 * runif(Npar, min=1-eps.mult, max=1+eps.mult)    # multiplicative error to be applied to the difference
            gamma_par <- shrinkCollapsed(gamma_par, X, Member[!disc[Member]])
            # gamma_par = F2 
          }
          rr = sample.int(M, 2, replace = FALSE)
          if (eps.add ==0) {  # avoid generating normal random variates if possible
            x_prop[i,] = X[i,] + gamma_par * (Z[rr[1],]-Z[rr[2],]) 
            if(identical(gamma_par, F1)) x_prop[i,] <- exactCopy(x_prop[i,], X[i,], Z[rr[1],], Z[rr[2],])
          } else {
            x_prop[i,] = X[i,] + gamma_par * (Z[rr[1],]-Z[rr[2],])  +  eps.add*rnorm(Npar,0,1)
          }
          x_prop[i,] <- roundDiscrete(x_prop[i,], X[i,], which(disc))
          x_prop[i,fixed] <- X[i,fixed] # lower == upper, moved by the noise
        }
      }
      # end proposal creation
      
      if(BlockStart){
        # restrict the proposal to the current block
        x_prop[,-Member] <- X[,-Member]
        ####
      }
      
      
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
      
    } else{
    # if not parallel
      
      for (i in 1:Npop){
        Member <- if(BlockStart) getBlock(blockSettings) else 1:Npar
        # select to random different individuals (and different from i) in rr, a 2-vector
        rr <- sample.int(M, 3, replace = FALSE)
        if(runif(1) < pSnooker) {
          z <- Z[rr[3],]
          x_z <- X[i,] - z  
          snk <- seq_len(Npar) %in% Member & !disc & !fixed
          x_z[!snk] <- 0
          D2 <- max(sum(x_z*x_z), 1.0e-300)
          projdiff <- sum((Z[rr[1],] -Z[rr[2],]) * x_z)/D2 # inner_product of difference with x_z / squared norm x_z
          gamma_snooker <- runif(1, min=1.2,max=2.2)
          x_prop <- X[i,] + gamma_snooker * projdiff * x_z
          x_z <- x_prop - z
          x_z[!snk] <- 0
          D2prop <- max(sum(x_z*x_z), 1.0e-300)
          r_extra <- max(sum(snk) - 1, 0)/2 * (log(D2prop) - log(D2))
        } else {
          
          if ( runif(1)< pGamma1 ) { gamma_par = F1 # to be able to jump between modes
          } else {
            gamma_par = F2 * runif(Npar, min=1-eps.mult, max=1+eps.mult)    # multiplicative error to be applied to the difference
            gamma_par <- shrinkCollapsed(gamma_par, X, Member[!disc[Member]])
            # gamma_par = F2 
          }
          rr = sample.int(M, 2, replace = FALSE)
          if (eps.add ==0) {  # avoid generating normal random variates if possible
            x_prop = X[i,] + gamma_par * (Z[rr[1],]-Z[rr[2],])
            if(identical(gamma_par, F1)) x_prop <- exactCopy(x_prop, X[i,], Z[rr[1],], Z[rr[2],]) } else {
              x_prop = X[i,] + gamma_par * (Z[rr[1],]-Z[rr[2],])  +  eps.add*rnorm(Npar,0,1)
            }
          x_prop <- roundDiscrete(x_prop, X[i,], which(disc))
          x_prop[fixed] <- X[i,fixed] # lower == upper, moved by the noise
          r_extra = 0
          
        }
        if(BlockStart){
          # restrict the proposal to the current block
          x_prop[-Member] <- X[i,-Member]
          ####
        }
        
        
        # evaluate proposal - can this be mixed with the parallel above?
        logfitness_x_prop <- FUN(x_prop, returnAll = T)
        
        # evaluate acceptance
        if(!is.na(logfitness_x_prop[1] - logfitness_X[i,1])){
        if ((logfitness_x_prop[1] - logfitness_X[i,1] + r_extra) > log(runif(1))){
         # accept <- accept + 1 
          X[i,] <- x_prop
          logfitness_X[i,] <- logfitness_x_prop
        }
      }
      } # for Npop
      
      
    }
    
    if(rec[iter]){ # retain sample
      counter <- counter+1
      pChain[counter,,] <- t(cbind(X,logfitness_X))
      
    }
    
    if (iter%%zUpdateFrequency == 0) { # update history

      Z[( M0 + (counterZ*Npop) + 1 ):( M0 + (counterZ+1)*Npop),] <- X
      counterZ <- counterZ +1
      M <- M + Npop
    }
    # Console update
    
    if(settings$message && (iter %% settings$consoleUpdates == 0 || iter == n.iter)) progress(iter*Npop, logfitness_X[,1])
  } # n.iter


  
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
  
  

  list(Draws = pChain,  X = X, Z = Z, generationsDone = done + n.iter)
}

# fixes #357 (all internal chains at one point: they try smaller jumps, otherwise they may never move again)
# idx: continuous parameters updated in this proposal; no random number is drawn unless all chains are equal in them
shrinkCollapsed <- function(gamma_par, X, idx){
  if(nrow(X) > 1 && length(idx) > 0 && all(t(X[, idx, drop = FALSE]) == X[1, idx])) gamma_par <- gamma_par * 10^runif(1, -6, 0)
  gamma_par
}

# for x == z2, x + (z1 - z2) equals z1 only up to rounding, so copy z1 exactly: with rounding errors, shrinkCollapsed() would miss
# equal chains, and the snooker update could take the error between two copies as its direction and accept far worse points
exactCopy <- function(x_prop, x, z1, z2) ifelse(x == z2, z1, x_prop)
