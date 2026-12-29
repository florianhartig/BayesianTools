#' Plot a one-factor-at-a-time sensitivity analysis of the posterior
#' 
#' @description Performs a one-factor-at-a-time sensitivity analysis of the log posterior of a BayesianSetup: each parameter is varied over its plotting range (20 evenly spaced values between plotLower and plotUpper of \code{\link{createBayesianSetup}}, by default the prior bounds) while the others are kept at their best values (plotBest, by default best of the prior), and the log posterior is plotted (a vertical line marks the best value) and returned.
#' 
#' @author Florian Hartig
#' @param bayesianSetup An object of class BayesianSetup
#' @param selection indices of selected parameters (default: all)
#' @param equalScale logical; if TRUE, the y axes of all panels have the same scale
#' @note This function can also be used for sensitivity analysis of an arbitrary output - just create a BayesianSetup with this output. 
#' @details By default, the y axes of all panels have the same scale. If one parameter is far more sensitive than the others, its range then hides the response to the others:
#' 
#' \figure{plotSensitivity-ScaleDontMatch.png}{Log posterior along each parameter with the same y scale for all panels; the response of a very sensitive parameter hides the response to the other parameters.}
#' 
#' With equalScale = FALSE, each panel has its own y scale:
#' 
#' \figure{plotSensitivity-ScaleFalse.png}{Log posterior along each parameter with a separate y scale per panel; the response to each parameter is visible.}
#' 
#' @return A list with one data frame per selected parameter (named by the parameter names), with columns par (parameter values) and resp (log posterior), and an element reference with the best values of the selected parameters.
#' @seealso \code{\link{createBayesianSetup}}
#' @family plots
#' @example /inst/examples/plotSensitivityHelp.R
#' @export
plotSensitivity <- function(bayesianSetup, selection = NULL, equalScale = TRUE){
  
  if (is.null(selection)) selection = 1:bayesianSetup$numPars
  n = length(selection)
  
  post = list()
  lowS = rep_len(bayesianSetup$info$plotLower, bayesianSetup$numPars)[selection]
  upS = rep_len(bayesianSetup$info$plotUpper, bayesianSetup$numPars)[selection]
  fullRefPar <- rep_len(bayesianSetup$info$plotBest, bayesianSetup$numPars)
  refPar = fullRefPar[selection]
  names = bayesianSetup$names[selection]
  
  minR = Inf
  maxR = -Inf
  
  for (j in 1:n){
    post[[j]] <- data.frame(par = seq(lowS[j], upS[j], len = 20), resp = rep(NA, 20))
    
    for (i in 1:20){
      parS <- refPar
      parS[j] = post[[j]]$par[i]
      parS2 = fullRefPar
      parS2[selection] = parS
      post[[j]]$resp[i] = bayesianSetup$posterior$density(parS2)
    }
    minR = min(minR, post[[j]]$resp[is.finite(post[[j]]$resp)]) # -Inf outside the range where the density is positive
    maxR = max(maxR, post[[j]]$resp[is.finite(post[[j]]$resp)])
  }
  
  oldPar = par(mfrow = getPanels(n))
  on.exit(par(oldPar))
  
  
  for (i in 1:n){
    if(equalScale == TRUE) plot(resp~par, xlab = names[i], type = "l", col = "red", data = post[[i]], ylim = c(minR, maxR), ylab = "Response")
    else plot(resp~par, xlab = names[i], type = "l", col = "red", data = post[[i]], ylab = "Response")
    
    abline(v = refPar[i])
  }
  
  names(post) = names
  post$reference = refPar
  
  return(post)
}




