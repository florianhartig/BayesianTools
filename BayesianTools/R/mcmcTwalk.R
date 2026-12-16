#' T-walk MCMC
#' @description T-walk MCMC (Christen & Fox, 2010). Usually run through \code{\link{runMCMC}} with sampler = "Twalk", which can run several independent chains (nrChains) and continue a run; the settings described here are given as the settings list of runMCMC().
#' @seealso \code{\link{runMCMC}}
#' @author Stefan Paul
#' @param bayesianSetup object of class 'BayesianSetup' or 'BayesianOutput'.
#' @param settings  list with parameter values. 
#' @param iterations number of model evaluations
#' @param at "traverse" move proposal parameter. Default to 6
#' @param aw "walk" move proposal parameter. Default to 1.5
#' @param pn1 probability determining the number of parameters that are changed
#' @param Ptrav move probability of "traverse" moves, default to 0.4918
#' @param Pwalk move probability of "walk" moves, default to 0.4918
#' @param Pblow move probability of "blow" moves, default to 0.0082
#' @param burnin number of iterations treated as burn-in. These iterations are not recorded in the chain. Twalk runs two walkers with iterations / 2 steps each, and burnin counts the steps of each walker: burnin = 1000 removes the first 1000 steps of both walkers, i.e. 2000 samples.
#' @param thin thinning parameter. Determines the interval in which values are recorded; like burnin, it counts the steps of each walker.
#' @param startValue matrix with two rows, the start values of the two walkers (further rows are ignored), or a function that returns such a matrix when called with argument 2 and without argument, e.g. function(n = 2) bayesianSetup$prior$sampler(n). Default: two values sampled from the prior. Note that nrChains (see \code{\link{runMCMC}}) is something else: it sets the number of independent Twalk runs, each with its own two walkers.
#' @param consoleUpdates interval in which the sampling progress is printed to the console
#' @param message logical, determines whether the sampler's progress should be printed
#' @details  
##' The probability of "hop" moves is 1 minus the sum of all other probabilities.
#' Twalk does not support discrete parameters (see \code{\link{runMCMC}}).
#' @return Object of class bayesianOutput.
#' @references Christen, J. Andres, and Colin Fox. "A general purpose sampling algorithm for continuous distributions (the t-walk)." Bayesian Analysis 5.2 (2010): 263-281.
#' @export
Twalk <- function (bayesianSetup, settings = list(iterations = 10000, at = 6, aw = 1.5, 
                                                  pn1 = NULL, Ptrav = 0.4918, Pwalk = 0.4918, 
                                                  Pblow = 0.0082, burnin = 0, thin= 1, startValue = NULL, consoleUpdates = 100,
                                                  message = TRUE)) 
{
  if("bayesianOutput" %in% class(bayesianSetup)){
    restart <- TRUE
    setup <- bayesianSetup$setup
  }else{
    restart <- FALSE
    setup <- bayesianSetup
  }
  
  setup <- checkBayesianSetup(setup, parallel = settings$parallel) # calling parallel will check if requested parallelization in settings is provided by the BayesianSetup
  if(is.null(settings$parallel)) settings$parallel = setup$parallel # checking back - if no parallelization is provided, we use the parallelization in the BayesianSetup. We could also set parallel = F, but I feel it makes more sense to use the Bayesiansetup as default
  
  
  aw <- settings$aw
  at <- settings$at
  Npar <- setup$numPars
  iterations <- floor(settings$iterations/2) # Divided by 2 because two chains are run
  if(is.null(settings$pn1)) pn1 <- min(Npar,4)/Npar
  else pn1 <- settings$pn1
  Ptrav <- settings$Ptrav
  if(is.null(settings$Pwalk)) Pwalk <-  0.4918
  else Pwalk <- settings$Pwalk
  if(is.null(settings$Pblow)) Pblow <- 0.0082
  else Pblow <- settings$Pblow
  
  
  # Set burnin and thin
  burnin <- settings$burnin
  thin <- settings$thin
  
  # Set Phop
  Phop <- 1-(Ptrav+Pwalk+Pblow)
  
  # Check for consistency of move probabilities
  if((Pwalk + Ptrav + Pblow) > 1) stop("Move probabilities larger one")
  
  consoleUpdates <- settings$consoleUpdates
  
  
  FUN <- setup$posterior$density
  
  if(!restart){
  # Initialize x and x2
    
  if(is.null(settings$startValue)){
      settings$startValue = setup$prior$sampler(2)
    }
    if(is.function(settings$startValue)){
      settings$startValue = settings$startValue(2)
    }
  x <- settings$startValue[1,]
  x2 <- settings$startValue[2,]
  
  # Evaluate 
  Eval <- FUN(x, returnAll = T) 
  Eval2 <- FUN(x2, returnAll = T)
  }else{
    x <- bayesianSetup$chain[[1]][nrow(bayesianSetup$chain[[1]]), 1:Npar]
    x2 <- bayesianSetup$chain[[2]][nrow(bayesianSetup$chain[[2]]), 1:Npar]
    
    Eval <- bayesianSetup$chain[[1]][nrow(bayesianSetup$chain[[1]]), (Npar+1):(Npar+3)]
    Eval2 <- bayesianSetup$chain[[2]][nrow(bayesianSetup$chain[[2]]), (Npar+1):(Npar+3)]
    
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
  
  
  for (i in 1:iterations) {
    
    move <- TwalkMove(Npar = Npar, FUN = FUN, x = x, 
                 Eval = Eval, x2 = x2, Eval2 = Eval2, 
                 at = at, aw = aw, pn1 = pn1, Ptrav = Ptrav, 
                 Pwalk = Pwalk, Pblow = Pblow, Phop = Phop)
    
    if(!is.na(move$alpha)){
      if (runif(1) < move$alpha) {
        x <- move$y
        Eval<- move$val
        x2 <- move$y2
        Eval2 <- move$val2
      }
    }
    
    if((i > burnin) && (i %% thin == 0) ){ # retain sample
      counter <- counter + 1
      chain[counter,] <- c(x, Eval)
      chain2[counter,] <- c(x2, Eval2)
    }
    
    if(settings$message){
    if( (i %% consoleUpdates == 0) | (i == iterations)) {
      cat("\r","Running Twalk-MCMC, chain ", settings$currentChain ,  "iteration" ,(i*2),"of",(iterations*2),
          ". Current logp ", Eval[1], Eval2[1]  ,". Please wait!","\r")
    flush.console()
    }
  }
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

