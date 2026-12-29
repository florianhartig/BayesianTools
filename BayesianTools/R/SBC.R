#' Simulation-based calibration test for samplers and likelihoods
#' 
#' @description Checks a sampler and likelihood by simulation-based calibration: the ranks of true parameters, drawn from the prior, within the posteriors fitted to data simulated with them should be uniform if the posteriors are correct.
#' @param posteriorList a list of posterior samples. List items must be of a class that is supported by \code{\link{getSample}}. This includes BayesianTools objects, but also matrix and data.frame objects.
#' @param priorDraws a matrix of parameter values, drawn from the prior, that were used to simulate the data underlying the posteriorList. If colnames are provided, they are used in the plots
#' @param ... arguments to be passed to \code{\link{getSample}}. Consider in particular the thinning option. By default, the burn-in of runMCMC output without burnin setting is discarded (start = "autoburnin"), see section "Burn-in and iteration labels" in \code{\link{getSample}}. 
#' @details The purpose of this function is to evaluate the results of a simulation-based calibration of an MCMC analysis. 
#' 
#' Briefly, the idea is to repeatedly
#' 
#' 1. sample parameters from the prior, 
#' 2. simulate new data based on these parameters, 
#' 3. calculate the posterior for these data
#' 
#' If the sampler and the likelihood are implemented correctly, the average over all posterior distributions should then again yield the prior (e.g. Cook et al., 2006). 
#' 
#' To test if this is the case, we implement the method suggested by Talts et al. (2018): for each simulated data set, the rank of the true (prior-drawn) parameter within its own posterior sample is calculated. If the posteriors are correct, these ranks are uniformly distributed. To make the ranks continuous, they are additionally randomised (this step is not part of Talts et al.) as u = (r + U * (1 + t)) / (L + 1), where r is the number of posterior draws smaller than the true value, t the number of draws equal to it, L the number of posterior draws and U a standard uniform random number. Under correct calibration, u is exactly uniform on (0,1) for any L. The function plots, for each parameter, the pooled posterior against the prior (a descriptive check, as the posteriors averaged over the prior should again yield the prior), a histogram of u and a QQ uniform plot of u, and tests u for uniformity with a Kolmogorov-Smirnov test (\code{\link[stats]{ks.test}}). 
#' 
#' The ranks are only uniform if the posterior draws are (approximately) independent. Autocorrelated MCMC samples lead to too many significant tests, so thin each posterior to roughly its effective sample size, e.g. via the \code{thin} or \code{numSamples} arguments of \code{\link{getSample}} passed through \code{...}. With few data sets (say < 50), the test has little power. The p-values are not corrected for multiple testing across parameters. Because of the randomisation, results depend on the random seed.
#' 
#'
#' @return An object of class \code{calibrationTest} (inheriting from \code{htest}) with the KS statistic and p-value for each parameter, and the element \code{ranks}, a matrix with the randomised normalised ranks u (one row per data set, one column per parameter).
#'
#' @note This function was implemented for the tests in Maliet et al. (2019). The code linked with this paper provides a further example of its use.
#'
#' @references Cook, S. R., Gelman, A. & Rubin, D. B. (2006). Validation of software for Bayesian models using posterior quantiles. Journal of Computational and Graphical Statistics, 15, 675-692. \doi{10.1198/106186006X136976}
#'
#' Talts, S., Betancourt, M., Simpson, D., Vehtari, A. & Gelman, A. (2018). Validating Bayesian inference algorithms with simulation-based calibration. arXiv preprint 1804.06788. \doi{10.48550/arXiv.1804.06788}
#'
#' Maliet, O., Hartig, F. & Morlon, H. (2019). A model with many small shifts for estimating species-specific diversification rates. Nature Ecology & Evolution, 3, 1086-1092. \doi{10.1038/s41559-019-0908-0} 
#' 
#' @author Florian Hartig
#' 
#' @examples
#' # Normal model with unknown mean mu, known sd = 1 and prior mu ~ N(0, 1).
#' # With 10 observations, the posterior of mu is N(sum(y) / 11, 1 / 11), so
#' # independent posterior draws can be generated directly instead of with MCMC.
#' priorDraws <- matrix(rnorm(100), ncol = 1, dimnames = list(NULL, "mu"))
#' posteriorList <- lapply(priorDraws[, 1], function(mu) {
#'   y <- rnorm(10, mean = mu)
#'   matrix(rnorm(200, mean = sum(y) / 11, sd = sqrt(1 / 11)), ncol = 1)
#' })
#' calibrationTest(posteriorList, priorDraws)
#' @family diagnostics
#' @seealso \code{\link{getSample}} for thinning the posterior samples
#' @export
#' 
calibrationTest <- function(posteriorList, priorDraws, ...){
  
  priorDraws = as.matrix(priorDraws)
  if(is.null(colnames(priorDraws))) colnames(priorDraws) = paste("par", 1:ncol(priorDraws))
  nPar <- ncol(priorDraws)
  if(length(posteriorList) != nrow(priorDraws)) stop("posteriorList must contain one posterior for each row of priorDraws")
  
  posteriors = lapply(posteriorList, function(x) as.matrix(getSample(x, ...)))
  if(any(sapply(posteriors, ncol) != nPar)) stop("all posteriors must have the same number of parameters as priorDraws")
  
  # rank of each prior draw within its own posterior (Talts et al.), randomised to be continuous; fixes #296
  ranks = t(sapply(seq_along(posteriors), function(k){
    sapply(1:nPar, function(i){
      lower = sum(posteriors[[k]][,i] < priorDraws[k,i])
      ties = sum(posteriors[[k]][,i] == priorDraws[k,i])
      (lower + runif(1) * (1 + ties)) / (nrow(posteriors[[k]]) + 1)
    })
  }))
  ranks = matrix(ranks, ncol = nPar, dimnames = list(NULL, colnames(priorDraws)))
  
  x = do.call(rbind, posteriors)
  
  oldPar <- par(mfrow = getPanels(nPar*3))
  
  res = statistic = numeric(nPar)
  names(res) = names(statistic) = colnames(priorDraws)

  for(i in 1:nPar){
    
    h = list(hist(x[,i], breaks = 50, plot = F), hist(priorDraws[,i], breaks = 50, plot = F))
    plot(h[[1]], freq = F, col = "#99000020", main = colnames(priorDraws)[i], xlab = "Prior (green), posteriors (red)",
         xlim = range(h[[1]]$breaks, h[[2]]$breaks), ylim = c(0, max(h[[1]]$density, h[[2]]$density)))
    plot(h[[2]], freq = F, col = "#00990020", add = T)
    
    hist(ranks[,i], breaks = seq(0, 1, len = 21), freq = F, main = paste(colnames(priorDraws)[i], "ranks"), xlab = "Normalized rank")
    abline(h = 1, col = "red")
    
    gap::qqunif(ranks[,i],pch=2,bty="n", logscale = F, col = "black", cex = 0.6, main = colnames(priorDraws)[i], cex.main = 1)
    
    test = ks.test(ranks[,i], "punif")
    res[i] = test$p.value
    statistic[i] = test$statistic
    legend("topleft", c(paste("KS test: p=", round(res[i], digits = 5)), paste("Deviation ", ifelse(res[i] < 0.05, "significant", "n.s."))), text.col = ifelse(res[i] < 0.05, "red", "black" ), bty="n")     
  }

  par(oldPar)  
  
  out = list()
  out$statistic = statistic
  out$method = "ks.test of the ranks of the prior draws within their posteriors against a uniform distribution"
  out$alternative = "two.sided"
  out$p.value = res
  out$data.name = "posteriorList and priorDraws"
  out$ranks = ranks
  class(out) = c("calibrationTest", "htest")
  
  return(out)
  
}

# print.htest fails for more than one p-value
#' @rdname print.mcmcSampler
#' @order 8
#' @export
print.calibrationTest <- function(x, ...){
  cat("\n", x$method, "\n\n")
  print(cbind(D = x$statistic, p.value = x$p.value), ...)
  invisible(x)
}
