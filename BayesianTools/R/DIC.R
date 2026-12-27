
# Modified from https://gist.github.com/gaberoo/4619102

##############################################################################
# Estimate Deviance Information Criterion (DIC)
#
# References:
#   Bayesian Data Analysis.
#   Gelman, A., Carlin, J., Stern, H., and Rubin D.
#   Second Edition, 2003
#
#   Bayesian predictive information criterion for the evaluation of 
#     hierarchical Bayesian and empirical Bayes models. 
#   Ando, T.
#   Biometrika, 2007 
#
# Input:
#   x       : matrix of posterior samples
#   lik     : vector of the likelihood of the posterior samples
#   lik.fun : function that calculates the likelihood
#   ...     : other parameters that are passed to 'lik.fun'
#
# Output:
#   list()
#     DIC   : Deviance Information Criterion
#     IC    : Bayesian Predictive Information Criterion
#     pD    : Effective number of parameters (pD = Dbar - Dhat)
#     pV    : Effective number of parameters (pV = var(D)/2)
#     Dbar  : Expected value of the deviance over the posterior
#     Dhat  : Deviance at the mean posterior estimate
##############################################################################


#' Calculate the deviance information criterion (DIC)
#' @description Calculates the deviance information criterion (DIC; Spiegelhalter et al., 2002) and the effective number of parameters from MCMC or SMC output, to compare models by their expected predictive accuracy.
#' @author Florian Hartig
#' @param sampler An object of class bayesianOutput (mcmcSampler, smcSampler, mcmcSamplerList or smcSamplerList) 
#' @param ... further arguments passed to \code{\link{getSample}}; whichParameters is ignored, because the likelihood needs all parameters. By default, the burn-in of runMCMC output without burnin setting is discarded (start = "autoburnin"), see section "Burn-in and iteration labels" in \code{\link{getSample}}.
#' @details The DIC compares the mean deviance with the deviance at the posterior mean. If the posterior mean is not a typical value of the posterior, e.g. because only a combination of parameters is identified or the posterior has several modes, pD can be negative and the DIC far too low; a warning is given if pD is negative. Use \code{\link{WAIC}} or \code{\link{marginalLikelihood}} in this case.
#' @references Spiegelhalter, D. J., Best, N. G., Carlin, B. P. & van der Linde, A. (2002). Bayesian measures of model complexity and fit. Journal of the Royal Statistical Society: Series B, 64, 583-639. \doi{10.1111/1467-9868.00353}
#'
#' Ando, T. (2007). Bayesian predictive information criterion for the evaluation of hierarchical Bayesian and empirical Bayes models. Biometrika, 94, 443-458. \doi{10.1093/biomet/asm017}
#'
#' Gelman, A., Hwang, J. & Vehtari, A. (2014). Understanding predictive information criteria for Bayesian models. Statistics and Computing, 24, 997-1016. \doi{10.1007/s11222-013-9416-2}
#' @return A list with DIC (deviance information criterion), IC (Bayesian predictive information criterion; Ando, 2007), pD (effective number of parameters, Dbar - Dhat), pV (effective number of parameters, var(D)/2), Dbar (posterior mean of the deviance) and Dhat (deviance at the posterior mean).
#' @inheritSection marginalLikelihood Model comparison methods
#' @seealso \code{\link{MAP}}
#' @family model comparison
#' @examples
#' ll <- generateTestDensityMultiNormal(sigma = "no correlation")
#' bayesianSetup <- createBayesianSetup(ll, lower = rep(-10, 3), upper = rep(10, 3))
#' out <- runMCMC(bayesianSetup, settings = list(iterations = 3000, message = FALSE))
#' DIC(out)$DIC
#' @export
DIC <- function(sampler, ...){
  
  # whichParameters would pass a subset of the parameters to the likelihood and give a wrong DIC
  gS <- function(..., whichParameters) getSample(sampler, parametersOnly = F, whichParameters = NULL, ...)
  draw = gS(...)
  
  setup <- getSetup(sampler)
  
  x = draw[,1:setup$numPars]
  lik = draw[,setup$numPars+2]
  lik.fun = setup$likelihood$density
  
  D.bar <- -2*mean(lik)
  if(is.vector(x)) theta.bar = mean(x) else theta.bar <- apply(x,2,mean)
  D.hat <- if(is.null(lik.fun)) NA else -2*lik.fun(theta.bar) # convertCoda() without likelihood
  pD <- D.bar - D.hat
  if(isTRUE(pD < 0)) warning("DIC: the effective number of parameters pD is negative (", signif(pD, 3), "), so the DIC is not reliable: the posterior mean lies outside the bulk of the posterior, or the sample is too small; see ?DIC", call. = FALSE)
  pV <- var(-2*lik)/2
  list(DIC=pD+D.bar,IC=2*pD+D.bar,pD=pD,pV=pV,Dbar=D.bar,Dhat=D.hat)
}
