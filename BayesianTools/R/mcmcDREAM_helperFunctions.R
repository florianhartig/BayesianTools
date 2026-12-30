# stops if one of the given settings is not a whole number >= 1
checkPositiveWhole <- function(settings, names){
  for(s in names){
    x <- settings[[s]]
    if(!is.numeric(x) || length(x) != 1 || !isTRUE(x >= 1 && x %% 1 == 0)) stop(s, " must be a positive whole number, but is ", paste(x, collapse = ", "), call. = FALSE)
  }
}


#' Draw the crossover values of the chains in DREAM and DREAMzs
#' @description Draws the crossover value of each chain for the next updateInterval generations of DREAM and DREAMzs, from the values 1/nCR, ..., 1 with probabilities pCR.
#' @param pCR vector of crossover probabilities. Needs to be of length nCR.
#' @param settings list of settings (uses nCR and updateInterval)
#' @param Npop number of chains
#' @return A matrix with one row per chain and updateInterval columns (one per generation) with the crossover values.
#' @keywords internal
generateCRvalues <- function(pCR,settings, Npop){
  # one crossover value per chain and generation, drawn with probabilities pCR
  # (before, categories with zero count received one value, i.e. values with pCR = 0 were used)
  CR <- sample((1:settings$nCR)/settings$nCR, Npop*settings$updateInterval, replace = TRUE, prob = pCR)
  return(matrix(CR,Npop,settings$updateInterval))
}


#' Adapt the crossover probabilities in DREAM and DREAMzs
#' @description Sets the crossover probabilities of DREAM proportional to the mean standardized squared jump distance that each crossover value has produced so far (Vrugt et al. 2009).
#' @param CR matrix of crossover values used since the last update (chains x generations)
#' @param delta vector with the summed standardized squared jump distances per crossover value
#' @param lCR number of times each crossover value was used so far
#' @param settings list of settings
#' @param Npop number of chains.
#' @param pCR current crossover probabilities, returned unchanged until every crossover value has produced a jump
#' @return list with the new pCR and lCR
#' @keywords internal
AdaptpCR <- function(CR, delta ,lCR, settings, Npop, pCR){
  
  ##  how many times a CR value is used. This is used to weight delta
  for (k in 1:settings$nCR) lCR[k] <- lCR[k] + sum(c(CR) == k/settings$nCR)
  
  # adapt only once every crossover value has produced a jump: avoids an error when no chain
  # has moved (fixes #235) and a value getting probability 0 for the rest of the run
  if(all(delta > 0)){

    ## Adapt pCR
    pCR <- Npop * (delta / lCR) / sum(delta)

    ## Normalize values
    pCR <- pCR/sum(pCR)
    
  }
  return(list(pCR=pCR,lCR=lCR))
} ##AdaptpCR


#' Adds the standardized squared jump distances of one generation to delta
#' @param delta summed jump distances per crossover value
#' @param xOld,X states before and after the generation (chains x parameters)
#' @param CR crossover values the chains used in this generation (fixes #205)
#' @param nCR number of crossover values
#' @noRd
updateDelta <- function(delta, xOld, X, CR, nCR){
  jumps <- ((xOld - X)/rep(apply(X, 2, sd), each = nrow(X)))^2
  jumps[!is.finite(jumps)] <- 0 # fixes #235 (parameters with sd 0 across chains)
  jumps <- rowSums(jumps)
  for (k in 1:nCR) delta[k] <- delta[k] + sum(jumps[abs(CR - k/nCR) < 1e-5])
  return(delta)
}


#' Replaces outlier chains in DREAM and DREAMzs
#' @param X current states (chains x parameters)
#' @param logfitness_X posterior values of the current states (chains x 3)
#' @param lpHist log posterior of each chain in every generation so far (generations x chains)
#' @param iter current generation
#' @param check logical vector, parameters whose number of different values must not fall below 3 (default: none)
#' @details A chain is an outlier if the mean log posterior over the last 50% of its generations is below
#' Q1 - 2 * IQR of these means over all chains (Vrugt et al. 2009). The current state, posterior values and
#' log posterior history of an outlier chain are replaced by those of the chain with the highest current posterior.
#' Nothing is replaced if this would reduce the number of different values of a parameter in check to fewer than 3.
#' @return list with X, logfitness_X and lpHist
#' @keywords internal
replaceOutlierChains <- function(X, logfitness_X, lpHist, iter, check = rep(FALSE, ncol(X))){
  omega <- colMeans(lpHist[ceiling(iter/2):iter, , drop = FALSE])
  if(!anyNA(omega)){
    IQR <- quantile(omega, probs = c(0.25, 0.75))
    outlierChain <- which(omega < IQR[1] - 2*(IQR[2]-IQR[1]))
    if(length(outlierChain) > 0){
      best <- which.max(logfitness_X[,1])
      Xnew <- X
      Xnew[outlierChain,] <- rep(X[best,], each = length(outlierChain))
      # DREAM jumps along differences of the current states: with fewer than 3 different values
      # of a parameter, the chains can get stuck in this parameter
      nValues <- function(M) apply(M[, check, drop = FALSE], 2, function(x) length(unique(x)))
      if(all(nValues(Xnew) >= pmin(nValues(X), 3))){
        X <- Xnew
        logfitness_X[outlierChain,] <- rep(logfitness_X[best,], each = length(outlierChain))
        lpHist[, outlierChain] <- lpHist[, best]
      }
    }
  }
  list(X = X, logfitness_X = logfitness_X, lpHist = lpHist)
}
