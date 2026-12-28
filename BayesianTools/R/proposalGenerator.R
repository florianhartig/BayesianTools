
#' Define the proposal distribution of the Metropolis samplers
#' @description Creates a proposal generator for the Metropolis samplers (\code{\link{Metropolis}}, also "AM", "DR" and "DRAM" in \code{\link{runMCMC}}) and for \code{\link{smcSampler}} with mutate.method = "Metropolis". It proposes a new parameter vector by adding a draw from a multivariate normal distribution with the given covariance to the current one, multiplied by scalingFactor / sqrt(n), where n is the number of parameters changed. Optionally, only a random subset of the parameters is changed (Metropolis-within-Gibbs), and some parameters are changed by a user-defined distribution, e.g. in whole-number steps for discrete parameters.
#' @author Florian Hartig
#' @param covariance covariance matrix of the normal proposal, or a vector of standard deviations (for a diagonal covariance matrix). With otherDistribution, only for the parameters not modified by otherDistribution.
#' @param gibbsProbabilities optional, probabilities for the number of parameters to vary in a Metropolis within Gibbs style - for 4 parameters, c(1,1,0.5,0) means that at most 3 parameters will be varied, and it is twice as likely to vary one or two than to vary 3 
#' @param gibbsWeights optional, probabilities for parameters to be varied in a Metropolis within Gibbs style - default is equal weight for all parameters - for 4 parameters, c(1,1,1,100) would mean that if 2 parameters were selected, parameter 4 would be 100 times more likely to be picked than the others. If 4 is selected, the remaining parameters have equal probability.
#' @param otherDistribution optional, distribution for the parameters selected by otherDistributionLocation, which are not changed by the multivariate normal. The function gets the current values of these parameters and returns their change, not the new absolute values. The proposal must be symmetric (the probability of moving from x to x + d must equal that of moving from x + d back to x), because no Hastings correction is applied.
#' @param otherDistributionLocation a vector with 0 and 1, denoting which parameters are modified by the otherDistribution
#' @param otherDistributionScaled logical, should the changes from otherDistribution also be multiplied with the scaling factor and the scale of the proposal (e.g. proposalScale in \code{\link{smcSampler}})? Default FALSE, which is needed for discrete steps.
#' @param message logical, print the proposal generator after creating it
#' @param method method for the decomposition of the covariance matrix used to draw the normal proposals: "chol" (default), "eigen" or "svd"; NULL draws with rmvnorm() of the package mvtnorm
#' @param scalingFactor scaling factor for the proposals: the normal draw is multiplied by scalingFactor / sqrt(n), n = number of parameters changed (with otherDistribution and otherDistributionScaled = FALSE: the number of other parameters).
#' @details \strong{Discrete parameters:} parameters that can only take discrete values (e.g. 1, 2, 3, 4) can be sampled with otherDistribution, e.g. with steps of -1 or +1 (see examples). This is supported by the samplers "Metropolis" and "AM" in \code{\link{runMCMC}} (AM adapts only the covariance of the other parameters) and by \code{\link{smcSampler}} with mutate.method = "Metropolis". "DR" and "DRAM" stop with an error for such proposals. "DE", "DEzs", "DREAM", "DREAMzs", "Twalk" and smcSampler with mutate.method = "DE" do not use a proposal generator; all but Twalk sample discrete parameters with the setting discrete (see \code{\link{DEzs}}), Twalk does not support them. The start values (for SMC: the initial particles) must be valid discrete values; if they are drawn from the prior, its sampler must return such values (see \code{\link{createPrior}}). The prior must be -Inf outside the allowed values (e.g. via lower and upper), so that steps outside are rejected; steps must not be reflected at the bounds. With optimize = TRUE, the optimization of start values and covariance is skipped.
#' @return An object of class proposalGenerator, a list with the arguments (covariance, gibbsProbabilities, gibbsWeights, otherDistribution, otherDistributionLocation, otherDistributionScaled, method, scalingFactor), the decomposed covariance matrix (covarianceDecomp), and the functions
#' * returnProposal(x, scale = 1): a proposal for the parameter vector x; scale multiplies the step,
#' * returnProposalMatrix(x, scale = 1): one proposal for each row of the matrix x,
#' * returnDensity(x, y, scale = 1): log density of proposing x from y (not available with gibbsProbabilities or otherDistribution),
#' * samplingFunction(): a draw from the unscaled normal distribution.
#' * updateProposalGenerator: see \code{\link{updateProposalGenerator}}.
#' @seealso \code{\link{updateProposalGenerator}} to change the covariance or other elements
#' @family samplers
#' @export
#' @example /inst/examples/proposalGeneratorHelp.R
#'
 
#@param covarianceDecomp composed covariance matrix. If provided, faster TODO?

createProposalGenerator <- function(
  covariance, # covariance matrix for the multivariate proposal
  gibbsProbabilities = NULL, #  changes
  gibbsWeights = NULL,
  otherDistribution = NULL,
  otherDistributionLocation = NULL, 
  otherDistributionScaled = F,
  message = F,
  method = "chol",
  scalingFactor = 2.38
  ) {
  
  # To provide the option of defining via sd of individual normal
  if (is.vector(covariance)) {
    covariance = diag(covariance^2, nrow = length(covariance)) # nrow: one parameter (#288 point 3)
  }
  
  if(ncol(covariance) == 0 && nrow(covariance) == 0) covariance = 1
  
  if(is.null(otherDistribution)) numberOfParameters = max(1,nrow(covariance)) 
  else numberOfParameters = length(otherDistributionLocation)
  if(!is.null(gibbsProbabilities) && length(gibbsProbabilities) != numberOfParameters) stop("gibbsProbabilities must have one entry per parameter (", numberOfParameters, "), but has ", length(gibbsProbabilities)) # fixes #329
  
  if(is.null(method) | NROW(covariance) < 2){
    covarianceDecomp = NULL
    if(NROW(covariance) > 1) samplingFunction = function() as.vector(mvtnorm::rmvnorm(n = 1, sigma = covariance))
    else samplingFunction = function() rnorm(n = 1, sd = sqrt(covariance)) 
  } else {
    covarianceDecomp = factorMatrice(covariance, method = method)
    samplingFunction = function() as.vector(getRmvnorm(n = 1, R = covarianceDecomp))
  }
  
  ## Assertions

  if(!is.null(otherDistribution)){
    stopifnot(class(otherDistribution) == "function")
    stopifnot(!is.null(otherDistributionLocation))
    if(is.numeric(otherDistributionLocation)) otherDistributionLocation = as.logical(otherDistributionLocation) 
    stopifnot(is.logical(otherDistributionLocation))      
    stopifnot(is.logical(otherDistributionScaled))  
  } 
  
  #scalingFactor = 2.38/sqrt(numberOfParameters) # CHECK ???
  #scalingFactorN = (2.38^2)/numberOfParameters 
  # note - scaling is 2.38 * sqrt because it is applied on the change, not directly on the sigma

  ##########################
  # Definition of proposal function
  
  returnProposal <- function(x, scale = 1){     
    
    # Possibility to mix with other distribution
    if(!is.null(otherDistribution)){
      move = rep(NA, numberOfParameters)
      move[otherDistributionLocation] = otherDistribution(x[otherDistributionLocation])
      move[!otherDistributionLocation] = samplingFunction()
    }else{
      move = samplingFunction()
    }
    
    ## Gibbs updates
    if (!is.null(gibbsProbabilities)) {

      nGibbs <- sample.int(length(x), size = 1, replace = F, prob = gibbsProbabilities)
      whichParametersLoc <- sample.int(length(x), nGibbs, replace = F, prob = gibbsWeights)
      move[! (1:numberOfParameters %in% whichParametersLoc)] = 0
    } else {
      nGibbs = numberOfParameters
    }
    
    ### 
    
    if(!is.null(otherDistribution) & otherDistributionScaled == F){
      nGibbs = NROW(covariance)
      move[!otherDistributionLocation] = move[!otherDistributionLocation] * scalingFactor / sqrt(nGibbs) * scale # otherDistribution steps unscaled (#206)
    }else{
      move = move * scalingFactor / sqrt(nGibbs) * scale
    }
      
    newParam = x + move
    
    return(newParam)
  }
  
  returnProposalMatrix <- function(x, scale = 1){
    
    numPar <- ncol(x)
    
    if (numPar == 1){
      out = matrix(apply(x, 1, returnProposal, scale = scale), ncol = 1) 
    } else {
      out = t(apply(x, 1, returnProposal, scale = scale)) 
    }
    return(out)
  }
  
  
  returnDensity <- function(x, y, scale = 1){
    if (!is.null(gibbsProbabilities) || !is.null(otherDistribution)) stop("proposal density not implemented for proposals with Gibbs updates or otherDistribution, so delayed rejection (DRlevels > 1) cannot be used with them")

    sigmaDensity = scalingFactor^2 / numberOfParameters * covariance * scale^2 # as in returnProposal (#288 point 2)
    if(length(sigmaDensity) > 1) dens = mvtnorm::dmvnorm(x, mean = y, sigma = sigmaDensity, log = T)
    else dens = dnorm(x, mean = y, sd = sqrt(sigmaDensity), log = T) 
    return(dens)
    
  }
  
 
  ##########################
  # Wrap up class fields
  
  classFields = list(
    covariance = covariance, 
    covarianceDecomp = covarianceDecomp,
    gibbsProbabilities = gibbsProbabilities, 
    gibbsWeights = gibbsWeights,
    otherDistribution = otherDistribution, 
    otherDistributionLocation = otherDistributionLocation, 
    otherDistributionScaled = otherDistributionScaled,
    returnProposal = returnProposal, 
    returnProposalMatrix = returnProposalMatrix, 
    returnDensity = returnDensity,
    updateProposalGenerator = updateProposalGenerator ,
    samplingFunction = samplingFunction,
    method = method,
    scalingFactor = scalingFactor
  )
  class(classFields) <- c("proposalGenerator")
  
  if(message == T){
    cat("Proposalgenerator created")
    print(classFields)
  }
  
  return(classFields)
}

#' @rdname print.mcmcSampler
#' @order 7
#' @method print proposalGenerator
#' @export
print.proposalGenerator <- function(x, ...){
  
  names = names(x)
  
  for(i in 1:6){
    cat(names[i], "set to:\n ")
    print(x[[i]])
  } 
 
}


#' Update a proposal generator, e.g. with the covariance of a chain
#' @description Creates a new proposal generator from an existing one. Either its covariance is set to the covariance of an MCMC chain, as in the adaptation of the AM sampler, or elements that were changed directly in the object (e.g. proposal$covariance or proposal$gibbsProbabilities) take effect.
#' @param proposal an object of class proposalGenerator
#' @param chain a chain to create the covariance matrix from (optional). With otherDistribution, the columns of the parameters modified by otherDistribution are not used.
#' @param message whether to print an updating message
#' @param eps value added to the diagonal of the covariance of the chain (more than one parameter), which is then made positive definite with Matrix::nearPD; for one parameter, variance used if all values of the chain are equal
#' @param manualScaleAdjustment multiplicative factor for the covariance of the chain
#' @return A new object of class proposalGenerator (see \code{\link{createProposalGenerator}}). The covariance is not changed if the chain gives NA values.
#' @seealso \code{\link{createProposalGenerator}} (with further examples)
#' @example inst/examples/updateProposalGeneratorHelp.R
#' @family samplers
#' @export
updateProposalGenerator <- function(proposal,chain = NULL,  message = F, eps = 1e-10, manualScaleAdjustment = 1){
  
  # with otherDistribution, the covariance is only for the other (continuous) parameters (#206)
  if(!is.null(chain) && !is.null(proposal$otherDistribution)) chain = as.matrix(chain)[, !as.logical(proposal$otherDistributionLocation), drop = FALSE]
  if(!is.null(chain) && NCOL(chain) > 0){
    npar = ncol(chain)
    if(is.null(npar)) npar = 1
    
    if (npar > 1){
      covar = cov(chain) * manualScaleAdjustment
      covar = as.matrix(Matrix::nearPD(covar + diag(eps, npar))$mat)    
    }else{
      covar = as.matrix(var(as.vector(chain)) * manualScaleAdjustment) # a variance, not an sd (#288 point 3)
      if(length(chain) > 1 && length(unique(as.vector(chain))) == 1) covar[] = eps # a chain that has not moved could never move again
    }
    if(!any(is.na(covar))) proposal$covariance = covar
  }
  
  out <- createProposalGenerator(
    covariance = proposal$covariance, 
    gibbsProbabilities = proposal$gibbsProbabilities, 
    gibbsWeights = proposal$gibbsWeights,
    otherDistribution = proposal$otherDistribution, 
    otherDistributionLocation = proposal$otherDistributionLocation, 
    otherDistributionScaled = proposal$otherDistributionScaled,
    method = if(is.null(proposal$scalingFactor)) "chol" else proposal$method, # objects created before 0.2.1 have neither
    scalingFactor = if(is.null(proposal$scalingFactor)) 2.38 else proposal$scalingFactor
  )
  
  if(message == T){
    cat("Proposalgenerator settings changed\n")
    print(out)
  }
  return(out)
}



#' Draw from a multivariate normal distribution with a decomposed covariance
#' @description Draws from a multivariate normal distribution with mean 0 and covariance `t(R) %*% R`, as `Z %*% R` with standard normal Z.
#' @param n number of draws
#' @param R square matrix, e.g. from \code{\link{factorMatrice}}
#' @return A matrix with n rows and ncol(R) columns.
#' @keywords internal
getRmvnorm <- function(n=1, R){
  X <- matrix(rnorm(n * ncol(R)), nrow=n )%*%  R
  return(X)
}

#' Decompose a covariance matrix for drawing normal proposals
#' @description Decomposes a covariance matrix sigma into a matrix R with `t(R) %*% R = sigma`, used by \code{\link{getRmvnorm}} to draw normal proposals.
#' @param sigma covariance matrix
#' @param method either "eigen", "svd" or "chol" (pivoted Cholesky decomposition)
#' @return The matrix R. "eigen" and "svd" warn if sigma is numerically not positive definite.
#' @keywords internal
factorMatrice <- function(sigma, method){
  if(method == "eigen") {
    ev <- eigen(sigma, symmetric = TRUE)
    if (!all(ev$values >= -sqrt(.Machine$double.eps) * abs(ev$values[1]))){
      warning("sigma is numerically not positive definite")
    }
    ## ev$vectors %*% diag(sqrt(ev$values), length(ev$values)) %*% t(ev$vectors)
    ## faster for large  nrow(sigma):
    t(ev$vectors %*% (t(ev$vectors) * sqrt(ev$values)))
  }
  else if(method == "svd"){
    s. <- svd(sigma)
    if (!all(s.$d >= -sqrt(.Machine$double.eps) * abs(s.$d[1]))){
      warning("sigma is numerically not positive definite")
    }
    t(s.$v %*% (t(s.$u) * sqrt(s.$d)))
  }
  else if(method == "chol"){
    R <- chol(sigma, pivot = TRUE)
    R[, order(attr(R, "pivot"))]
  }
}

# adapt
#proposalGenerator$covariance = factorMatrice(proposalGenerator$covariance, method)







