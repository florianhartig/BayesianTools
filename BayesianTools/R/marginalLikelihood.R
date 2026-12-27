# Motivation for this functions from 
# https://radfordneal.wordpress.com/2008/08/17/the-harmonic-mean-of-the-likelihood-worst-monte-carlo-method-ever/
# https://gist.github.com/gaberoo/4619102


#' Estimate the log marginal likelihood of a model
#' @description Estimates the log marginal likelihood of a model from MCMC or SMC output, with one of several methods (see section "Model comparison methods").
#' @author Florian Hartig
#' @param sampler an MCMC or SMC sampler or list, or for method "Prior" also a BayesianSetup
#' @param numSamples number of samples: for "Chib", posterior draws and proposals; for "Prior", prior draws; for "Bridge", posterior samples passed to bridge sampling; not used by "HM"
#' @param method method to choose. Currently available are "Chib" (default), the harmonic mean "HM", sampling from the prior "Prior", and bridge sampling "Bridge". See section "Model comparison methods"
#' @param ... further arguments passed to \code{\link{getSample}}, except whichParameters, because the posterior density needs all parameters. By default, the burn-in of runMCMC output without burnin setting is discarded (start = "autoburnin"), see section "Burn-in and iteration labels" in \code{\link{getSample}}.
#' @details The marginal likelihood is defined as \deqn{ML = \int L(\Theta) p(\Theta) d\Theta}
#' 
#' Given that MLs are calculated for each model, you can get posterior weights (for model selection and/or model averaging) on the model by 
#' 
#' \deqn{P(M_i|D) = ML_i * p(M_i) / (\sum_i ML_i * p(M_i) )}
#' 
#' marginalLikelihood() returns the log ML (element ln.ML); exponentiate it for this formula.
#' 
#' \figure{marginalLikelihoodPrior.png}{A likelihood with two uniform priors that both cover it. The marginal likelihood, the average likelihood over the prior, is 0.17 for the narrow prior and 0.05 for the wide prior, although the posterior is nearly the same.}
#'
#' Because of this dependence on the prior (see section "Model comparison methods"), it has been suggested not to use the ML for model averaging or selection with uninformative priors. If you have no informative priors, an option is to split the data into two parts, use one part to generate informative priors for the model, and the second part for the model selection (partial Bayes factor, see the examples). The fractional Bayes factor, which uses a fraction of the likelihood of all data instead, is shown in \code{vignette("BayesianTools", package = "BayesianTools")}.
#' 
#' Marginal likelihood calculations are prone to numerical problems; especially in high-dimensional parameter spaces, there is no guarantee that any of the methods (see section "Model comparison methods") converges reasonably fast. "Bridge" uses the R package bridgesampling; the iteration output of its bridge_sampler() is not printed.
#'
#' \strong{Normalised priors.} "Chib" and "Bridge" use the prior density as given, so they need a normalised prior density; otherwise they return the log ML plus the log of the integral of the prior density. "Prior" and "HM" use only prior draws or likelihood values; "Prior" needs a prior sampler that draws from the (truncated) prior density. Normalised are the priors of \code{\link{createUniformPrior}}, \code{\link{createBetaPrior}}, \code{\link{createTruncatedNormalPrior}} and \code{\link{createPriorDensity}}, and the uniform default on finite lower and upper (except for fixed parameters, lower equal to upper). Not normalised are a user density truncated with lower and upper in \code{\link{createPrior}}, and a density given only up to a constant.
#'
#' @section Model comparison methods:
#' The marginal likelihood (ML) is the probability of the data under a model, averaged over the prior. It gives Bayes factors and posterior model weights, but depends strongly on the prior, in particular on the width of uninformative priors, and "Chib" and "Bridge" need a normalised prior density (see the details of [marginalLikelihood()]). DIC and WAIC instead estimate how well the model predicts new data (lower is better; Gelman, Hwang & Vehtari, 2014) and depend much less on the prior. The options, with the number of posterior or likelihood evaluations they need in addition to the MCMC or SMC output:
#'
#' | Option | Estimates | Extra evaluations | Main caveat |
#' |:--|:--|:--|:--|
#' | [marginalLikelihood()] "Chib" | log ML | numSamples | can fail in high dimensions |
#' | method = "Bridge" | log ML | numSamples | needs bridgesampling |
#' | method = "Prior" | log ML | numSamples | needs very many prior draws |
#' | method = "HM" | log ML | none | numerically unreliable |
#' | info$logZ of [smcSampler()] | log ML | none | biased low for few particles |
#' | [DIC()] | prediction | one | best for normal posteriors |
#' | [WAIC()] | prediction | numSamples | needs independent data points |
#'
#' "Chib" (Chib & Jeliazkov, 2001) is the default. "Bridge" can be more exact; it uses at most as many posterior samples as there are. "Prior" needs only a BayesianSetup whose prior has a sampler; it is unbiased for the ML, but not for its log. "HM", the harmonic mean, is implemented for comparison only. The SMC estimate of the ML is calculated during the run and has a Monte Carlo error; its log, info$logZ, is biased downwards for few particles. DIC estimates the effective number of parameters from the deviance at the posterior mean. WAIC approximates leave-one-out cross-validation; it needs a likelihood that returns point-wise values (sum = FALSE) and data that split into conditionally independent points, which is difficult e.g. for time series, spatial or network data; Gelman, Hwang & Vehtari (2014) recommend WAIC2.
#'
#' @return A list with ln.ML (log marginal likelihood) and method; for "Chib" also ln.lik.star, ln.pi.star and ln.pi.hat
#'    
#' @example /inst/examples/marginalLikelihoodHelp.R
#' @references 
#' 
#' Chib, S. & Jeliazkov, I. (2001). Marginal likelihood from the Metropolis-Hastings output. Journal of the American Statistical Association, 96, 270-281. \doi{10.1198/016214501750332848}
#'
#' Dormann, C. F., Calabrese, J. M., Guillera-Arroita, G., et al. (2018). Model averaging in ecology: a review of Bayesian, information-theoretic, and tactical approaches for predictive inference. Ecological Monographs, 88, 485-504. \doi{10.1002/ecm.1309}
#'
#' Gelman, A., Hwang, J. & Vehtari, A. (2014). Understanding predictive information criteria for Bayesian models. Statistics and Computing, 24, 997-1016. \doi{10.1007/s11222-013-9416-2}
#' 
#' @seealso \code{\link{MAP}}; \code{\link{smcSampler}} estimates the marginal likelihood during the run (\code{info$logZ})
#' @family model comparison
#' @export
marginalLikelihood <- function(sampler, numSamples = 1000, method = "Chib", ...){
  
  if (!is.null(getWhichParameters(...))) stop("marginalLikelihood() needs all parameters, because it evaluates the posterior density; whichParameters cannot be used")

  if ((class(sampler)[1] %in% c("mcmcSamplerList", "smcSamplerList"))) {
    setup <- sampler[[1]]$setup
    posterior = sampler[[1]]$setup$posterior$density 
  } else if ((class(sampler)[1] %in% c("mcmcSampler", "smcSampler"))) {
    setup <- sampler$setup
    posterior = sampler$setup$posterior$density 
  } else if ((class(sampler)[1] %in% c("BayesianSetup"))) {
    setup <- sampler
    posterior = sampler$posterior$density 
  } else stop("sampler must be a sampler or a BayesianSetup")
  
  
  if (method == "Chib"){
    
    chain <- getSample(sampler = sampler, parametersOnly = F, ...)
    
    if(class(sampler)[1] %in% c("mcmcSamplerList", "smcSamplerList")) sampler <- sampler[[1]]
    
    x <- chain[,1:sampler$setup$numPars,drop=F]
    
    post <- chain[,sampler$setup$numPars + 1]
    lik <- chain[,sampler$setup$numPars + 2]
    MAPindex <- which.max(post)
    
    #propGen = createProposalGenerator(covariance = cov(x))
    
    V <- cov(x)
    free <- !isFixed(sampler$setup) # parameters with lower == upper have no variance
    
    # calculate reference parameter 
    
    theta.star <- x[MAPindex,,drop=F]
    lik.star <- lik[MAPindex]
    post.star <- post[MAPindex]
    
    # get samples from posterior
    
    g <- sample.int(nrow(x), numSamples, replace=TRUE) # should replace really be true?
    q.g <- mvtnorm::dmvnorm(x[g,free,drop=F], mean = theta.star[free], sigma = V[free,free,drop=F], log = FALSE)
    # fixes #104 (acceptance uses the posterior ratio, not the likelihood ratio; Chib & Jeliazkov 2001)
    alpha.g <- pmin(1, exp(post.star - post[g]))
    
    # get samples from proposal; outside the prior the posterior is -Inf, so alpha.j = 0
    theta.j <- theta.star[rep(1, numSamples),,drop=F]
    theta.j[,free] <- mvtnorm::rmvnorm(numSamples, mean = theta.star[free], sigma = V[free,free,drop=F])
    alpha.j <- pmin(1, exp(apply(theta.j, 1, sampler$setup$posterior$density) - post.star))
    
    # Prior 
    pi.hat <- mean(alpha.g * q.g) / mean(alpha.j)
    pi.star <- 0
    
    if (!is.null(sampler$setup$prior$density)) pi.star <- sampler$setup$prior$density(theta.star)
    ln.m <- lik.star + pi.star - log(pi.hat)
    
    out <- list(ln.ML = ln.m, ln.lik.star = lik.star, ln.pi.star = pi.star, ln.pi.hat = log(pi.hat), method = "Chib")
    
  } else if (method == "HM"){
    
    warning("The Harmonic Mean estimator is notoriously unstable. It's only implemented for comparison. We strongly advise against using it for research!")
    
    chain <- getSample(sampler = sampler, parametersOnly = F, ...)
    lik <- chain[, setup$numPars + 2]
    ml <- if (anyNA(lik)) NA else if (any(lik == -Inf)) -Inf else -logSumExp(-lik, mean = TRUE) # harmonic mean is 0 if one likelihood is 0
    out <- list(ln.ML=ml, method ="HM")
    
  } else if (method == "Prior"){
    
    samples <- setup$prior$sampler(numSamples)
    likelihoods <- setup$likelihood$density(samples)
    
    ml <- logSumExp(likelihoods, mean = T)
    out <- list(ln.ML=ml, method ="Prior")
    
  } else if (method == "Bridge") {
    
    chain <- getSample(sampler = sampler, parametersOnly = F, numSamples = numSamples, ...)
    
    nParams <- setup$numPars
    lower <- setup$prior$lower
    upper <- setup$prior$upper
    
    
    out <- list(ln.ML = bridgesample(chain ,nParams, lower, upper, posterior, silent = TRUE)$logml, method ="Bridge")
    
  } else if (method == "NN") {
    
    # TODO: implement nearest neighbour method:
    # https://arxiv.org/abs/1704.03472
    stop("Not yet implemented")
    
  } else {
    stop(paste(c("\"", method, "\" is not a valid method parameter!"), sep = " ", collapse = ""))
  }
  
  return(out)
}  


#' Estimate the log marginal likelihood from a posterior sample by bridge sampling
#' @description Estimates the log marginal likelihood from a matrix of posterior samples by bridge sampling (Gronau et al., 2017), with \code{\link[bridgesampling]{bridge_sampler}} of the package bridgesampling (Gronau et al., 2020). \code{\link{marginalLikelihood}} with method = "Bridge" calls this function for sampler output.
#' @export
#' @author Tankred Ott
#' @param chain matrix of posterior samples with samples as rows and the parameters in the first nParams columns; further columns (e.g. the log posterior) are ignored
#' @param nParams number of parameters
#' @param lower optional - lower bounds of the prior
#' @param upper optional - upper bounds of the prior; parameters with lower == upper are left out
#' @param posterior posterior density function
#' @param ... arguments passed to \code{\link[bridgesampling]{bridge_sampler}}
#' @return the output of bridgesampling::bridge_sampler (class bridge); the log marginal likelihood is in $logml
#' @references Gronau, Q. F., Sarafoglou, A., Matzke, D., Ly, A., Boehm, U., Marsman, M., Leslie, D. S., Forster, J. J., Wagenmakers, E.-J. & Steingroever, H. (2017). A tutorial on bridge sampling. Journal of Mathematical Psychology, 81, 80-97. \doi{10.1016/j.jmp.2017.09.005}
#'
#' Gronau, Q. F., Singmann, H. & Wagenmakers, E.-J. (2020). bridgesampling: An R package for estimating normalizing constants. Journal of Statistical Software, 92(10). \doi{10.18637/jss.v092.i10}
#' @example /inst/examples/bridgesampleHelp.R
#' @family model comparison
#' @keywords internal
bridgesample <- function (chain, nParams, lower = NULL, upper = NULL, posterior, ...) {
  # TODO: implement this without bridgesampling package
  # https://github.com/quentingronau/bridgesampling
  if (is.null(lower)) lower <- rep(-Inf, nParams)
  if (is.null(upper)) upper <- rep(Inf, nParams)
  
  names(lower) <- names(upper) <- colnames(chain)[1:nParams]
  
  free <- lower != upper # fixed parameters are left out
  log_posterior = function(x, data){
    if (!all(free)) x <- replace(lower, free, x)
    return(posterior(x))
  }
  
  out <- bridgesampling::bridge_sampler(
    samples = chain[, which(free), drop = FALSE],
    log_posterior = log_posterior,
    data = chain,
    lb = lower[free],
    ub = upper[free],
    ...
  )
  
  return(out)
}





