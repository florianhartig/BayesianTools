#TODO: long-term - consider combinining DE and DE.ZS

#' Differential-Evolution MCMC zs
#' @description Differential-Evolution MCMC with sampling from past states and snooker update (ter Braak & Vrugt, 2008). Usually run through \code{\link{runMCMC}} with sampler = "DEzs", which can run several independent chains (nrChains) and continue a run; the settings described here are given as the settings list of runMCMC().
#' @author Francesco Minunno and Stefan Paul
#' @param bayesianSetup a BayesianSetup with the posterior density function to be sampled from
#' @param settings list with parameter settings
#' @param startValue (optional) either a matrix with the start population (one row per internal chain), a number defining the number of internal chains of this one DEzs run (sampled from the prior), or a function that samples a start population. Default: 3 internal chains. As proposals are generated from the Z matrix, even a single internal chain works. Note that nrChains (see \code{\link{runMCMC}}) is something else: it sets the number of independent runs of the whole sampler, each with its own population and Z matrix.
#' @param Z starting Z population (a matrix, a number of rows to sample from the prior, or a function). Default: 10 times the number of parameters rows, sampled from the prior.
#' @param iterations number of iterations to run
#' @param pSnooker probability of Snooker update
#' @param burnin number of iterations treated as burn-in. These iterations are not recorded in the chain. Without burn-in, the start population is the first row of the chains.
#' @param thin thinning parameter. Determines the interval in which values are recorded.
#' @param f scaling factor for gamma
#' @param parallel whether parallel computing should be attempted: FALSE, TRUE, a number of cores or "external" (see details)
#' @param pGamma1 probability determining the frequency with which the scaling is set to 1 (allows jumps between modes)
#' @param eps.mult multiplicative random term: gamma is multiplied in each dimension by a factor drawn from U(1 - eps.mult, 1 + eps.mult)
#' @param eps.add additive random term: standard deviation of a normal term added to each dimension of the proposal
#' @param discrete parameters that only take whole-number values, given by index, by name or as a logical vector (default NULL: none). In these parameters, the jump of a proposal is rounded to a whole number at random (up or down, with probabilities that keep its expected value), and with probability 0.1 a step of -1 or +1 is added; the proposal stays symmetric, so the posterior is sampled correctly. Snooker updates move only the continuous parameters. Start values (and Z) must be whole numbers in these parameters, and the prior should be zero between them. Other discrete grids can be mapped to whole numbers in the likelihood. Without this setting, runMCMC warns if start values are drawn from the prior and these draws are all whole numbers in a parameter.
#' @param blockUpdate list determining whether parameters should be updated in blocks. For possible settings see Details.
#' @param message logical, specifies whether to print the progress of the sampler.
#' @references ter  Braak C. J. F., and Vrugt J. A. (2008). Differential Evolution Markov Chain with snooker updater and fewer chains. Statistics and Computing http://dx.doi.org/10.1007/s11222-008-9104-9 
#' @export
#' @example /inst/examples/DEzsHelp.R
#' @seealso \code{\link{runMCMC}}, \code{\link{DE}}
#' @details For parallel computing, the likelihood density in the bayesianSetup needs to be parallelized, i.e., it needs to be able to operate on a matrix of proposals
#' 
#' For blockUpdate the first element in the list determines the type of blocking.
#' Possible choices are
#' \describe{
#'  \item{"none"}{ (default), no blocking of parameters}
#'  \item{"correlation"}{ blocking based on correlation of parameters. Using h or k (see below)}
#'  \item{"random"}{ random blocking. Using k (see below)}
#'  \item{"user"}{ user defined groups. Using groups (see below)}
#'  }
#'  Further, seven parameters can be specified. "k" defines the number of groups, "h" the strength
#'  of the correlation used to group parameter and "groups" is used for user defined groups.
#'  If neither k nor h is given, "correlation" uses h = 0.5 (groups are formed such that all parameters
#'  within a group have an absolute correlation of at least 0.5) and "random" uses k = 2.
#'  "groups" is a vector containing the group number for each parameter. E.g. for three parameters 
#'  with the first two in one group, "groups" would be c(1,1,2).
#'  Moreover, pSel and pGroup can be used to influence the choice of groups. In the sampling process
#'  a number of groups is drawn at random and updated. pSel is a vector containing relative probabilities
#'  for updating the respective number of groups. E.g. To update one group at a time pSel = 1.
#'  For updating one or two groups with the same probability pSel = c(1,1). By default all numbers
#'  have the same probability.
#'  The same principle is used in pGroup. Here, the user can influence the probability of each group
#'  to be updated, in the order of the sorted group numbers. By default all groups have the same probability.
#'  Finally, "groupStart" defines the generation at which block updating starts (before, all parameters are
#'  updated together) and "groupIntervall" the number of generations after which the groups are recomputed
#'  (relevant for "correlation" and "random"; 0 computes them only once). A generation is one update of all internal chains, i.e. the number
#'  of iterations divided by the number of internal chains (3 by default). The groups to be updated are drawn
#'  anew for every proposal (with parallel computing, once per generation for all internal chains).
#'  For "correlation", the groups are computed from the samples recorded so far (after the burn-in) of a
#'  randomly chosen internal chain; the first computation is postponed until at least 3 samples (after the
#'  burn-in) have been recorded. Choose groupStart well after the burn-in to base
#'  the groups on more samples. Snooker updates (pSnooker) are restricted to the selected block.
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
    X <- bayesianSetup$X
    Z <- bayesianSetup$Z
    if(is.vector(Z)) Z = as.matrix(Z)
  }
  

  if (! is.matrix(X)) stop("wrong starting values")
  if (! is.matrix(Z)) stop("wrong Z values")
   
     
  FUN = setup$posterior$density
  
  if(is.null(settings$parallel)) parallel = setup$parallel else parallel <- settings$parallel
  if(is.numeric(parallel)) parallel <- TRUE # number of cores; converted as in runMCMC()
  if(parallel == T & setup$parallel == F) stop("parallel = T requested in DEzs but BayesianSetup does not support parallelization. See help of BayesianSetup on how to enable parallelization") 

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
  currentChain <- settings$currentChain
  pSnooker <- settings$pSnooker
  zUpdateFrequency <- settings$zUpdateFrequency
  pGamma1 <- settings$pGamma1
  eps.mult <- settings$eps.mult
  eps.add <- settings$eps.add
  
  
  Npar <- ncol(X)
  disc <- getDiscrete(settings$discrete, Npar, setup$names, rbind(X, Z))
  
  # M0 is initial population size of Z is the size of Z, it's the same number, only kept 2 to stay consistent with the ter Brakk & Vrugt 2008 
  M = M0 = nrow(Z)
  Npop <- nrow(X)
  
  F2 = settings$f/sqrt(2*Npar)
  F1 = 1.0
  rr = NULL
  r_extra = 0
  
  #if(burnin != 0) stop("burnin option is currently not implemented")
  
  burnin <- settings$burnin/Npop
  n.iter <- ceiling(settings$iterations/Npop)
  if (n.iter < 2) stop ("The total number of iterations must be greater than 3")
  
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
  
  
  
  for (iter in firstIter:n.iter) {
    f <- ifelse(iter%%10 == 0, 0.98, F1)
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
          snk <- seq_len(Npar) %in% Member & !disc # fixes #283 and #339 (snooker move restricted to the block and the continuous parameters)
          x_z[!snk] <- 0
          D2 <- max(sum(x_z*x_z), 1.0e-300)
          projdiff <- sum((Z[rr[1],] -Z[rr[2],]) * x_z)/D2 # inner_product of difference with x_z / squared norm x_z
          gamma_snooker <- runif(1, min=1.2,max=2.2)
          
          x_prop[i,] <-  X[i,] + gamma_snooker * projdiff * x_z
          x_z <- x_prop[i,] - z
          x_z[!snk] <- 0
          D2prop <- max(sum(x_z*x_z), 1.0e-300)
          r_extra[i] <- (sum(snk) - 1)/2 * (log(D2prop) - log(D2))
          
        } else {
          if ( runif(1)< pGamma1 ) { gamma_par = F1 # to be able to jump between modes
          } else {
            gamma_par = F2 * runif(Npar, min=1-eps.mult, max=1+eps.mult)    # multiplicative error to be applied to the difference
            # gamma_par = F2 
          }
          rr = sample.int(M, 2, replace = FALSE)
          if (eps.add ==0) {  # avoid generating normal random variates if possible
            x_prop[i,] = X[i,] + gamma_par * (Z[rr[1],]-Z[rr[2],]) 
          } else {
            x_prop[i,] = X[i,] + gamma_par * (Z[rr[1],]-Z[rr[2],])  +  eps.add*rnorm(Npar,0,1)
          }
          x_prop[i,] <- roundDiscrete(x_prop[i,], X[i,], which(disc))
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
          snk <- seq_len(Npar) %in% Member & !disc
          x_z[!snk] <- 0
          D2 <- max(sum(x_z*x_z), 1.0e-300)
          projdiff <- sum((Z[rr[1],] -Z[rr[2],]) * x_z)/D2 # inner_product of difference with x_z / squared norm x_z
          gamma_snooker <- runif(1, min=1.2,max=2.2)
          x_prop <- X[i,] + gamma_snooker * projdiff * x_z
          x_z <- x_prop - z
          x_z[!snk] <- 0
          D2prop <- max(sum(x_z*x_z), 1.0e-300)
          r_extra <- (sum(snk) - 1)/2 * (log(D2prop) - log(D2))
        } else {
          
          if ( runif(1)< pGamma1 ) { gamma_par = F1 # to be able to jump between modes
          } else {
            gamma_par = F2 * runif(Npar, min=1-eps.mult, max=1+eps.mult)    # multiplicative error to be applied to the difference
            # gamma_par = F2 
          }
          rr = sample.int(M, 2, replace = FALSE)
          if (eps.add ==0) {  # avoid generating normal random variates if possible
            x_prop = X[i,] + gamma_par * (Z[rr[1],]-Z[rr[2],]) } else {
              x_prop = X[i,] + gamma_par * (Z[rr[1],]-Z[rr[2],])  +  eps.add*rnorm(Npar,0,1)
            }
          x_prop <- roundDiscrete(x_prop, X[i,], which(disc))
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
    
    if(settings$message){
    if( (iter %% settings$consoleUpdates == 0) | (iter == n.iter)) cat("\r","Running DEzs-MCMC, chain ", currentChain, 
                                                                       "iteration" ,iter*Npop,"of",n.iter*Npop,". Current logp ",
                                                                       logfitness_X[,1],". Please wait!","\r")
    flush.console()
    }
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
  
  

  list(Draws = pChain,  X = as.matrix(X[,1:Npar]), Z = Z, generationsDone = done + n.iter)
}
