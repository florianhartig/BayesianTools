#' Differential-evolution MCMC sampler
#' @description Samples the posterior with the differential-evolution MCMC of ter Braak (2006). A population of internal chains is updated in turn: each chain proposes a jump along the difference of two other, randomly chosen chains of the population, scaled by a factor gamma, and accepts it with the Metropolis ratio. The proposals thus adapt to the scale and correlation of the posterior without tuning. Usually run through \code{\link{runMCMC}} with sampler = "DE", which can run several independent chains (nrChains) and continue a run; the settings described here are given as the settings list of runMCMC().
#' @author Francesco Minunno and Stefan Paul
#' @param bayesianSetup a BayesianSetup with the posterior density function to be sampled from, or the output of a previous DE run to continue it
#' @param settings list with the settings described below; settings that are not given take their defaults from \code{\link{applySettingsDefault}} (sampler = "DE")
#' @param startValue (optional) either a matrix with the start population (one row per internal chain), a number defining the population size, i.e. the number of internal chains of this one DE run (sampled from the prior), or a function that returns such a matrix. Default: 3 times the number of parameters. Start values drawn from the prior with a log posterior of -Inf are drawn again (see \code{\link{runMCMC}}). At least 3 internal chains are needed. As DE proposes only from differences between the current states of the internal chains, the sampler cannot leave the space spanned by the start population (at most N - 1 dimensions for N chains, as eps = 0 by default), and with N equal to the number of parameters + 1, the volume between the chains never changes, so that the population cannot adapt to the posterior. Without block updates, N must therefore be at least the number of parameters + 2 (otherwise a warning is given), and a few times the number of parameters is recommended. Note that nrChains (see \code{\link{runMCMC}}) is something else: it sets the number of independent runs of the whole sampler, each with its own population.
#' @param iterations number of posterior evaluations, summed over all internal chains; the number of generations (updates of the whole population) is iterations divided by the number of internal chains. It must be larger than the number of internal chains.
#' @param burnin number of iterations treated as burn-in. These iterations are not recorded in the chain. Without burn-in, the start population is the first row of the chains.
#' @param thin thinning parameter. Determines the interval in which values are recorded.
#' @param f scaling factor of the jump rate gamma = abs(f) / sqrt(2 * d), where d is the number of parameters (ter Braak 2006). The sign of f matters: for negative f, gamma is set to 0.98 in every 10th generation to allow jumps between modes; for positive f, gamma is never changed.
#' @param eps standard deviation of a normal term added to each parameter of the proposal
#' @param discrete parameters that only take whole-number values, given by index, by name or as a logical vector (default NULL: none). In these parameters, the jump of a proposal is rounded to a whole number at random (up or down, with probabilities that keep its expected value), and with probability 0.1 a step of -1 or +1 is added; the proposal stays symmetric, so the posterior is sampled correctly. Start values must be whole numbers in these parameters, and the prior should be zero between them. Other discrete grids can be mapped to whole numbers in the likelihood. Without this setting, runMCMC warns if start values are drawn from the prior and these draws are all whole numbers in a parameter.
#' @param blockUpdate list determining whether parameters should be updated in blocks. For possible settings see the section on block updates.
#' @param consoleUpdates interval (in generations) at which the progress bar is updated; the bar counts iterations, i.e. posterior evaluations summed over the internal chains
#' @param message logical, specifies whether to print the progress of the sampler.
#' @return A list with the elements Draws (an mcmc.list with one element per internal chain, with the parameters and the log posterior, log likelihood and log prior in the columns LP, LL and LPr), X (the last population) and generationsDone. \code{\link{runMCMC}} with sampler = "DE" returns the result as an object of class mcmcSampler (superclass bayesianOutput).
#' @references ter Braak, C. J. F. (2006). A Markov Chain Monte Carlo version of the genetic algorithm Differential Evolution: easy Bayesian computing for real parameter spaces. Statistics and Computing, 16, 239-249. \doi{10.1007/s11222-006-8769-1}
#' @export
#' @family samplers
#' @example /inst/examples/DEHelp.R
#' @seealso \code{\link{DEzs}}, which samples from past states and needs fewer internal chains, \code{\link{DREAM}}, \code{\link{runMCMC}}
#' @details \figure{samplerDE.png}{Four panels on a correlated 2-d posterior. DE: the proposal adds the scaled difference of two other members of the population to the current state. DEzs: the two members are drawn from the past states in the Z matrix. Snooker update: the difference of two past states is projected on the line through the current state and a third past state z, and the proposal moves along this line. DREAM: only a subset of the parameters, here parameter 1, is changed.}
#'
#' In each generation, every internal chain i proposes x_i + gamma * (x_a - x_b) + eps * N(0, 1), where x_a and x_b are the current states of two other, randomly chosen internal chains (figure, first panel); the other panels show the variants of \code{\link{DEzs}} and \code{\link{DREAM}}. The chains are updated one after the other, so DE does not evaluate its proposals in parallel (see \code{\link{createBayesianSetup}}).
#'
#' DE has no memory (see \code{\link{DEzs}}), which is why it needs a larger population than DEzs.
#' @section Settings of DE, DEzs, DREAM and DREAMzs:
#' The proposal settings of the four differential-evolution samplers with their defaults in \code{\link{runMCMC}} ("-": the sampler does not have this setting). Settings with the same role can have different names (eps and eps.add, zUpdateFrequency and ZupdateFrequency). For blockUpdate, the table shows its first element (the type of block update) and its elements groupStart and groupIntervall; see the section on block updates in \code{\link{DE}}. The common settings (iterations, startValue, ...) are described in \code{\link{runMCMC}}.
#'
#' ```{r, echo = FALSE, results = "asis"}
#' cat(docSettingsTable(c("DE", "DEzs", "DREAM", "DREAMzs"), c(
#'   f = "jump scale",
#'   eps = "normal noise on the jump",
#'   eps.add = "as eps",
#'   eps.mult = "random factor on gamma",
#'   e = "random factor on the jump",
#'   pGamma1 = "probability of gamma = 1",
#'   DEpairs = "differences summed",
#'   pSnooker = "probability of snooker",
#'   Z = "initial archive",
#'   zUpdateFrequency = "generations per Z update",
#'   ZupdateFrequency = "as zUpdateFrequency",
#'   nCR = "crossover values",
#'   pCRupdate = "adapt crossover",
#'   adaptation = "adaptation phase",
#'   updateInterval = "generations per CR update",
#'   discrete = "whole-number parameters",
#'   "blockUpdate$1" = "type of block update",
#'   "blockUpdate$groupStart" = "start of block updates",
#'   "blockUpdate$groupIntervall" = "generations per regrouping"
#' )))
#' ```
#' @section Block updates:
#' For blockUpdate the first element in the list determines the type of blocking.
#' Possible choices are
#' * "none" - (default), no blocking of parameters
#' * "correlation" - blocking based on correlation of parameters. Using h or k (see below)
#' * "random" - random blocking. Using k (see below)
#' * "user" - user defined groups. Using groups (see below)
#'
#' Further, seven parameters can be specified. "k" defines the number of groups, "h" the strength of the correlation used to group the parameters and "groups" is used for user defined groups. "groups" is a vector containing the group number for each parameter. E.g. for three parameters with the first two in one group, "groups" would be c(1,1,2). If neither k nor h is given, "correlation" uses h = 0.5 (groups are formed such that all parameters within a group have an absolute correlation of at least 0.5) and "random" uses k = 2.
#'
#' Moreover, pSel and pGroup can be used to influence the choice of groups. In the sampling process a number of groups is drawn at random and updated. pSel is a vector containing relative probabilities for updating the respective number of groups. E.g. To update one group at a time pSel = 1. For updating one or two groups with the same probability pSel = c(1,1). By default all numbers have the same probability. The same principle is used for pGroup. Here the user can influence the probability of each group to be updated, in the order of the sorted group numbers. By default all groups have the same probability.
#'
#' Finally, "groupStart" defines the generation at which block updating starts (before, all parameters are updated together) and "groupIntervall" the number of generations after which the groups are recomputed (relevant for "correlation" and "random"; 0 computes them only once). A generation is one update of all internal chains, i.e. the number of iterations divided by the number of internal chains. The groups to be updated are drawn anew for every proposal. For "correlation", the groups are computed from the samples recorded so far (after the burn-in) of a randomly chosen internal chain; the first computation is postponed until at least 3 samples (after the burn-in) have been recorded. Choose groupStart well after the burn-in to base the groups on more samples.

DE <- function(bayesianSetup, 
                  settings = list(
                    startValue = NULL, 
                    iterations = 10000, 
                    f = -2.38, 
                    burnin = 0, 
                    thin = 1,
                    eps = 0, 
                    consoleUpdates = 100, 
                    blockUpdate = list("none", k = NULL, h = NULL, pSel = NULL, pGroup = NULL, 
                    groupStart = 1000, groupIntervall = 1000), 
                    currentChain = 1,
                    discrete = NULL,
                    message = TRUE
                  )
               ){

  if("bayesianOutput" %in% class(bayesianSetup)){
    restart <- TRUE
  } else restart <- FALSE
  
  
  if(restart){
    if(is.null(settings)) settings <- bayesianSetup$settings
    else settings <- applySettingsDefault(settings = settings, sampler = "DE")
    
  }else{
    # If nothing provided use default settings
    settings <- applySettingsDefault(settings = settings, sampler = "DE")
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
      X = bayesianSetup$prior$sampler(3 * parLen)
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
 if (nrow(X) < 3) stop("DE needs at least 3 internal chains, but startValue gives ", nrow(X),
                       "; use a start population of at least 3 and at least the number of parameters + 2")
 fixed <- isFixed(setup)
 nFree <- sum(!fixed)
 if (!restart && nrow(X) < nFree + 2 && identical(settings$blockUpdate[[1]], "none") && !isTRUE(settings$currentChain > 1)) warning("DE: ", nrow(X), " internal chains are too few for ", nFree, " parameters (without fixed ones), the samples can be far from the posterior; use at least the number of these parameters + 2 (", nFree + 2, "), better 3 times the number of parameters (setting startValue)", call. = FALSE)

  FUN = setup$posterior$density
  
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
  
  
 
  Npar <- ncol(X)
  Npop <- nrow(X)
  disc <- getDiscrete(settings$discrete, Npar, setup$names, X)
  burnin <- settings$burnin/Npop
  n.iter <- ceiling(settings$iterations/Npop)
  
  if (n.iter < 2) stop("iterations (", settings$iterations, ") must be larger than the number of internal chains (", Npop, "), because they are counted over all internal chains")
  
  done <- if(restart && !is.null(bayesianSetup$generationsDone)) bayesianSetup$generationsDone else 0 # thinning continues in a continued run (#306)
  rec <- recordSchedule(n.iter, burnin, settings$thin, done) # generation 1 is the start population
  firstIter <- if(restart) 1 else 2 # a continued run adds n.iter generations (#306)
  keepStart <- !restart && burnin == 0 # start values are only recorded without burn-in (#289)
  #pChain <- array(NA, dim=c(n.iter*Npop, Npar+3))
  
  pChain <- array(NA, dim=c(keepStart + sum(rec[firstIter:n.iter]), Npar+3, Npop))
  
  
  colnames(pChain) <- c(setup$names, "LP", "LL", "LPr")
  
  counter <- as.integer(keepStart)
  iseq <- 1:Npop

  
  F2 = abs(settings$f)/sqrt(2*Npar)
  if (settings$f>0) F1 = F2 else F1 = 0.98
  
  logfitness_X <- FUN(X, returnAll = T)
  if(!restart && !is.matrix(settings$startValue) && !is.function(settings$startValue)){ # drawn from the prior
    start <- redrawStart(X, logfitness_X, setup)
    X <- start$X
    logfitness_X <- start$eval
  }
  
  # Write first values in chain
  if(keepStart) pChain[1,,] <- t(cbind(X,logfitness_X))
  
  # Print adjusted iterations
 # cat("Iterations adjusted to", n.iter*Npop,"to fit settings", "\n")

  ####
  eps <- settings$eps
  iterations <- settings$iterations
  
  if(settings$message) progress <- progressBar("DE", n.iter*Npop)
  for (iter in resumeState(firstIter):n.iter) {
    saveState(iter) # checkpoint file (#284)
    
    if (iter%%10) F_cur = F2 else F_cur = F1

    
    if(blocks){
      ### Update the groups. 
      # fixes #209: correlation groups are postponed until 3 samples (after the burn-in) are recorded
      if(iter >= nextGroupUpdate && (blockUpdateType != "correlation" || counter >= 3)){
        blockSettings <- updateGroups(chain = pChain[seq_len(counter),, , drop = FALSE], blockUpdate)
        BlockStart <- TRUE
        nextGroupUpdate <- if(groupIntervall > 0) groupStart + (floor((iter - groupStart)/groupIntervall) + 1)*groupIntervall else Inf # groupIntervall = 0: groups are computed once
      }
    }
   ####
     
    for (i in iseq){
      # select to random different individuals (and different from i) in rr, a 2-vector
      
      rr <- sample(iseq[-i], 2, replace = FALSE)
      x_prop <- X[i,] + F_cur * (X[rr[1],]-X[rr[2],]) + eps * rnorm(Npar,0,1)
      x_prop <- roundDiscrete(x_prop, X[i,], which(disc))
      x_prop[fixed] <- X[i,fixed] # lower == upper, moved by the noise
      
      if(BlockStart){
        # Get the current group and update the proposal accordingly
        Member <- getBlock(blockSettings)
        x_prop[-Member] <- X[i,-Member]
        ####
      }
      
      logfitness_x_prop <- FUN(x_prop, returnAll = T)
      if(!is.na(logfitness_x_prop[1] - logfitness_X[i,1])){ # To catch possible error
        if ((logfitness_x_prop[1] - logfitness_X[i,1] ) > log(runif(1))){
          X[i,] <- x_prop
          logfitness_X[i,] <- logfitness_x_prop
        }
      }
    } #iseq
    if(rec[iter]){ # retain sample
      counter <- counter+1
      pChain[counter,,] <- t(cbind(X,logfitness_X))
      
    }
    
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
  
  
  list(Draws = pChain, X = as.matrix(X[,1:Npar]), generationsDone = done + n.iter)
  }

# parameters fixed by lower == upper in the prior, as a logical vector
isFixed <- function(setup) if(is.null(setup$prior$lower) || is.null(setup$prior$upper)) rep(FALSE, setup$numPars) else rep_len(setup$prior$lower == setup$prior$upper, setup$numPars) # setups of older versions can have bounds of length 1

# Discrete parameters in DE, DEzs, DREAM and DREAMzs (#339)

# returns a logical vector marking the discrete parameters given in the setting discrete (indices, names or a logical vector)
getDiscrete <- function(discrete, Npar, names, values){
  if(is.null(discrete)) return(rep(FALSE, Npar))
  idx <- if(is.logical(discrete) && length(discrete) == Npar) which(discrete) else if(is.character(discrete)) match(discrete, names) else discrete
  if(!length(discrete) || anyNA(discrete) || !is.numeric(idx) || anyNA(idx) || !all(idx %in% seq_len(Npar))) stop("setting discrete must give parameters by index, by name or as a logical vector of length ", Npar)
  disc <- seq_len(Npar) %in% idx
  if(any(values[, disc] %% 1 != 0, na.rm = TRUE)) stop("discrete parameters need whole numbers in the start values (and Z or initialParticles), whether given in the settings or drawn from the prior sampler")
  disc
}

# rounds the jump x_prop - x in the updated discrete dimensions idx to whole numbers: stochastic rounding (unbiased, also for jumps below 0.5) plus a step of -1 or +1 with probability 0.1, so that the discrete values cannot get stuck when the chains agree. The rounded jump of -j has the distribution of minus the rounded jump of j, so a symmetric DE proposal stays symmetric.
roundDiscrete <- function(x_prop, x, idx){
  k <- length(idx)
  if(k) x_prop[idx] <- x[idx] + floor(x_prop[idx] - x[idx] + runif(k)) + (runif(k) < 0.1) * sample(c(-1, 1), k, replace = TRUE)
  x_prop
}
