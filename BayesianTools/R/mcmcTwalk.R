#' T-walk MCMC sampler with two interacting walkers
#' @description Samples the posterior with the t-walk of Christen & Fox (2010). The sampler runs two walkers; in each iteration, one of them proposes a move whose size and direction depend on the position of the other walker (walk, traverse, blow or hop move), so that the proposals adapt to the scale of the posterior without tuning. Usually run through \code{\link{runMCMC}} with sampler = "Twalk", which can run several independent chains (nrChains) and continue a run; the settings described here are given as the settings list of runMCMC().
#' @seealso \code{\link{runMCMC}}, \code{\link{DEzs}} for a sampler that evaluates proposals in parallel
#' @author Stefan Paul
#' @param bayesianSetup a BayesianSetup with the posterior density function to be sampled from, or the output of a previous Twalk run to continue it
#' @param settings list with the settings described below; settings that are not given take their defaults from \code{\link{applySettingsDefault}} (sampler = "Twalk")
#' @param iterations number of samples, summed over both walkers: the sampler runs iterations / 2 steps; in each, one randomly chosen walker proposes a move (one posterior evaluation), and both walkers are recorded
#' @param at parameter of the traverse move
#' @param aw parameter of the walk move
#' @param pn1 probability with which each parameter is changed in a move; default (NULL): min(d, 4) / d for d parameters, i.e. on average at most 4 parameters are changed
#' @param Ptrav probability of traverse moves
#' @param Pwalk probability of walk moves
#' @param Pblow probability of blow moves
#' @param burnin number of iterations treated as burn-in. These iterations are not recorded in the chain. Twalk runs two walkers with iterations / 2 steps each, and burnin counts the steps of each walker: burnin = 1000 removes the first 1000 steps of both walkers, i.e. 2000 samples.
#' @param thin thinning parameter. Determines the interval in which values are recorded; like burnin, it counts the steps of each walker. A continued run starts from the last recorded row, and the thinning starts again there
#' @param startValue matrix with two rows, the start values of the two walkers (further rows are ignored), or a function that returns such a matrix, e.g. function() bayesianSetup$prior$sampler(2) (if the function has arguments, it is called with 2 as the first argument). Default: two values sampled from the prior; values with a log posterior of -Inf are drawn again (see \code{\link{runMCMC}}). Note that nrChains (see \code{\link{runMCMC}}) is something else: it sets the number of independent Twalk runs, each with its own two walkers.
#' @param consoleUpdates interval (in steps per walker) at which the progress bar is updated; the bar counts iterations, i.e. 2 per step
#' @param message logical, determines whether the sampler's progress should be printed
#' @details \figure{samplerTwalk.png}{Four panels on a correlated 2-d posterior with two walkers. Walk: the moving walker proposes a point near itself, moving each coordinate towards or away from the other walker. Traverse: it jumps to the other side of the other walker. Blow: the proposal is drawn from a normal distribution around the other walker, scaled by the distance of the walkers. Hop: the proposal is drawn from a normal distribution around the moving walker, scaled by a third of this distance.}
#'
#' In each iteration, one of the two walkers, chosen at random, proposes one of four moves (figure), with the probabilities given in the settings:
#'
#' \tabular{lll}{
#'   \strong{Move (setting)} \tab \strong{Default probability} \tab \strong{Proposal (default setting)} \cr
#'   walk (Pwalk) \tab 0.4918 \tab near the moving walker (aw = 1.5) \cr
#'   traverse (Ptrav) \tab 0.4918 \tab beyond the other walker (at = 6) \cr
#'   blow (Pblow) \tab 0.0082 \tab normal around the other walker \cr
#'   hop \tab the rest, 0.0082 \tab normal around the moving walker
#' }
#'
#' Each move changes only a random subset of the parameters (see pn1). The standard deviation of the blow move is the largest distance of the two walkers in the changed parameters, that of the hop move a third of it. The proposal is accepted with the Metropolis-Hastings ratio of Christen & Fox (2010).
#'
#' Twalk does not evaluate its proposals in parallel (see \code{\link{createBayesianSetup}}) and does not support discrete parameters (see \code{\link{runMCMC}}).
#' @return An object of class mcmcSampler (superclass bayesianOutput) with the elements chain (an mcmc.list with one element per walker, with the parameters and the log posterior, log likelihood and log prior in the columns LP, LL and LPr), settings and iterationsDone (steps per walker); \code{\link{runMCMC}} adds the BayesianSetup and the sampler name.
#' @references Christen, J. A. & Fox, C. (2010). A general purpose sampling algorithm for continuous distributions (the t-walk). Bayesian Analysis, 5, 263-281. \doi{10.1214/10-BA603}
#' @family samplers
#' @example /inst/examples/TwalkHelp.R
#' @export
Twalk <- function (bayesianSetup, settings = list(iterations = 10000, at = 6, aw = 1.5, 
                                                  pn1 = NULL, Ptrav = 0.4918, Pwalk = 0.4918, 
                                                  Pblow = 0.0082, burnin = 0, thin= 1, startValue = NULL, consoleUpdates = 100,
                                                  message = TRUE)) 
{
  if("bayesianOutput" %in% class(bayesianSetup)){
    restart <- TRUE
    setup <- bayesianSetup$setup
    if(is.null(settings)) settings <- bayesianSetup$settings
  }else{
    restart <- FALSE
    setup <- bayesianSetup
  }
  settings <- applySettingsDefault(settings = settings, sampler = "Twalk") # fixes #350 (partial settings in direct calls)

  setup <- checkBayesianSetup(setup, parallel = settings$parallel) # calling parallel will check if requested parallelization in settings is provided by the BayesianSetup
  if(is.null(settings$parallel)) settings$parallel = setup$parallel # checking back - if no parallelization is provided, we use the parallelization in the BayesianSetup. We could also set parallel = F, but I feel it makes more sense to use the Bayesiansetup as default
  
  
  aw <- settings$aw
  at <- settings$at
  Npar <- setup$numPars
  iterations <- floor(settings$iterations/2) # Divided by 2 because two chains are run
  free <- !isFixed(setup) # parameters with lower == upper are left out of the moves, whose acceptance ratio depends on the number of moved parameters
  if(!any(free)) free[] <- TRUE
  nFree <- sum(free)
  if(is.null(settings$pn1)) pn1 <- min(nFree,4)/nFree
  else pn1 <- settings$pn1
  Ptrav <- settings$Ptrav
  if(is.null(settings$Pwalk)) Pwalk <-  0.4918
  else Pwalk <- settings$Pwalk
  if(is.null(settings$Pblow)) Pblow <- 0.0082
  else Pblow <- settings$Pblow
  
  
  # Set burnin and thin
  burnin <- settings$burnin
  thin <- settings$thin
  if(!isTRUE(thin > 0)) stop("thin must be a positive number")
  
  # Set Phop
  Phop <- 1-(Ptrav+Pwalk+Pblow)
  
  # Check for consistency of move probabilities
  if((Pwalk + Ptrav + Pblow) > 1) stop("Move probabilities larger one")
  
  
  
  FUN <- setup$posterior$density
  
  if(!restart){
  # Initialize x and x2
    
  drawn <- is.null(settings$startValue)
  if(drawn){
      settings$startValue = setup$prior$sampler(2)
    }
    if(is.function(settings$startValue)){
      settings$startValue = callStart(settings$startValue, 2)
    }
  x <- settings$startValue[1,]
  x2 <- settings$startValue[2,]
  
  # Evaluate 
  Eval <- FUN(x, returnAll = T) 
  Eval2 <- FUN(x2, returnAll = T)
  if(drawn){
    start <- redrawStart(settings$startValue, rbind(Eval, Eval2), setup)
    settings$startValue <- start$X
    x <- start$X[1,]
    x2 <- start$X[2,]
    Eval <- start$eval[1,]
    Eval2 <- start$eval[2,]
  }
  }else{
    x <- bayesianSetup$chain[[1]][nrow(bayesianSetup$chain[[1]]), 1:Npar]
    x2 <- bayesianSetup$chain[[2]][nrow(bayesianSetup$chain[[2]]), 1:Npar]
    
    Eval <- bayesianSetup$chain[[1]][nrow(bayesianSetup$chain[[1]]), (Npar+1):(Npar+3)]
    Eval2 <- bayesianSetup$chain[[2]][nrow(bayesianSetup$chain[[2]]), (Npar+1):(Npar+3)]
    
  }
  
  FUNfree <- function(p, ...){
    par <- x
    par[free] <- p
    FUN(par, ...)
  }
  
  # Initialize chains
  nKeep <- floor(iterations/thin) - floor(burnin/thin)
  if(nKeep < 1) stop("Twalk: no samples are retained. Note that burnin and thin count the iterations of each of the two walkers (iterations / 2).")
  chain <- matrix(NA, nrow = nKeep, ncol = Npar+3)
  chain2 <-  matrix(NA, nrow = nKeep, ncol = Npar+3)
  
  # Fill first values in chain
  chain[1,] <- c(x,Eval)
  chain2[1,] <- c(x2,Eval2)
  
  # Initialize counter for acceptance rate
  acceptance <- 0

  # Initialize counter
  counter <- 0
  
  
  if(settings$message) progress <- progressBar("Twalk", iterations*2)
  for (i in resumeState(1):iterations) {
    saveState(i) # checkpoint file (#284)
    
    move <- TwalkMove(Npar = nFree, FUN = FUNfree, x = x[free], 
                 Eval = Eval, x2 = x2[free], Eval2 = Eval2, 
                 at = at, aw = aw, pn1 = pn1, Ptrav = Ptrav, 
                 Pwalk = Pwalk, Pblow = Pblow, Phop = Phop)
    
    if(!is.na(move$alpha)){
      if (runif(1) < move$alpha) {
        x[free] <- move$y
        Eval<- move$val
        x2[free] <- move$y2
        Eval2 <- move$val2
      }
    }
    
    if((i > burnin) && (i %% thin == 0) ){ # retain sample
      counter <- counter + 1
      chain[counter,] <- c(x, Eval)
      chain2[counter,] <- c(x2, Eval2)
    }
    
    if(settings$message && (i %% settings$consoleUpdates == 0 || i == iterations)) progress(i*2, c(Eval[1], Eval2[1]))
  }
  colnames(chain) <- c(setup$names,"LP", "LL", "LPr")
  colnames(chain2) <- c(setup$names,"LP", "LL", "LPr")
  
  # Make sure chains have the right size
  chain <- chain[seq_len(counter), , drop = FALSE]
  chain2 <- chain2[seq_len(counter), , drop = FALSE]
  
  if(restart){ # Combine chains (after truncation, fixes #291)
    chain <- rbind(bayesianSetup$chain[[1]], chain)
    chain2 <- rbind(bayesianSetup$chain[[2]], chain2)
  }
  
  chain <- coda::mcmc.list(coda::mcmc(chain), coda::mcmc(chain2))
  
  # per walker, for the iteration labels of getSample(coda = TRUE) (#194); NA for continued objects of older versions
  done <- if(!restart) 0 else if(is.null(bayesianSetup$iterationsDone)) NA else bayesianSetup$iterationsDone
  out <- list(chain = chain, settings = settings, iterationsDone = done + iterations)
  class(out) <- c("mcmcSampler", "bayesianOutput")
  return(out)
}

