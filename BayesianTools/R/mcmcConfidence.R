#' Calculate quantiles of each column of a sample matrix
#' @description Calculates quantiles of each column of a sample matrix, e.g. posterior samples of parameters or of model predictions. With the default quantiles 0.025 and 0.975, these are the bounds of equal-tailed 95% credible intervals for each column.
#' @author Florian Hartig
#' @param sampleMatrix matrix with samples as rows, e.g. of parameters or predictions
#' @param quantiles quantiles to be calculated
#' @return a matrix with one row per quantile (row names are the quantiles) and one column per column of sampleMatrix
#' @examples
#' x <- matrix(rnorm(3000), ncol = 3)
#' getCredibleIntervals(x)
#' getCredibleIntervals(x, quantiles = c(0.05, 0.5, 0.95))
#' @export
#' @family predictions
getCredibleIntervals <- function(sampleMatrix, quantiles = c(0.025, 0.975)){

  if(is.null(dim(sampleMatrix))) stop("sampleMatrix must be a matrix, e.g. from getSample(out)")
  x = matrix (ncol = ncol(sampleMatrix), nrow = length(quantiles))
  rownames(x) = quantiles
    
  for (i in 1:length(quantiles)){
    x[i,] = apply(sampleMatrix,2,function(x)quantile(x,probs=quantiles[i]))  
  } 
  return(x)
}


#' Calculate model predictions for each vector of a parameter sample
#' @description Runs a model for each parameter vector of a (thinned) parameter sample, e.g. from the posterior, and returns the predictions as a matrix with one row per parameter vector. The result is the distribution of model predictions implied by parameter uncertainty, without observation error.
#' @author Florian Hartig
#' @param parMatrix matrix of parameter values
#' @param model model / function to calculate predictions. Outcome should be a vector
#' @param numSamples maximum number of parameter vectors used, see Details
#' @return a matrix of predictions with one row per parameter vector used and one column per model output
#' @details If parMatrix has more than 2 * numSamples rows, numSamples evenly spaced rows are used. Otherwise, or if numSamples is NULL, FALSE or less than 1, all rows of parMatrix are used.
#' @examples
#' # linear model y = a * x + b, with a sample of the parameters (a, b)
#' x <- 1:10
#' model <- function(par) par[1] * x + par[2]
#' parMatrix <- cbind(rnorm(500, 2, 0.1), rnorm(500, 1, 0.5))
#' pred <- getPredictiveDistribution(parMatrix, model, numSamples = 100)
#' dim(pred)
#' getCredibleIntervals(pred)
#' @export
#' @family predictions
getPredictiveDistribution<-function(parMatrix, model, numSamples = 1000){
  
  parMatrixSel = thinParMatrix(parMatrix, numSamples)
  
  # calculate predictions
  
  run1 = model(parMatrixSel[1,])
  
  out = matrix(NA, ncol = length(run1), 
               nrow = nrow(parMatrixSel))
  
  out[1,] = run1
  
  for (i in seq_len(nrow(parMatrixSel))[-1]){
    out[i,] = model(parMatrixSel[i,])
  }
  return(out)
}

# Thins parMatrix to numSamples rows if it has more than 2 * numSamples rows
# (see details of getPredictiveDistribution)
thinParMatrix <- function(parMatrix, numSamples){
  if (is.null(dim(parMatrix))) stop("parMatrix must be a matrix with one parameter vector per row, e.g. from getSample(out)")
  if (!is.null(numSamples) && !isFALSE(numSamples) && numSamples > 0 && nrow(parMatrix) > 2*numSamples){
    sel = round(seq(1,nrow(parMatrix), len = numSamples ))
    parMatrix = parMatrix[sel, , drop = FALSE]
  }
  return(parMatrix)
}


#' Calculate credible and prediction intervals of model predictions from a parameter sample
#' @description Calculates, from a parameter sample and a model, credible intervals of the model predictions (uncertainty of the mean prediction) and, if an error function is given, prediction intervals that also include observation error, simulated with that function.
#' @author Florian Hartig
#' @param parMatrix matrix of parameter values
#' @param model model / function to calculate predictions. Outcome should be a vector
#' @param numSamples maximum number of parameter vectors used, see Details
#' @param quantiles quantiles to calculate
#' @param error a function f(mean, par) that generates observations with error (stochasticity as assumed in the likelihood) from mean model predictions. Par is a vector from the matrix with the parameter samples (full length). f needs to know which of these parameters are parameters of the error function. If supplied, will calculate also predictive intervals additional to credible intervals
#' @details The credible interval shows the uncertainty of the model predictions that comes from the uncertainty of the parameters. The predictive interval (calculated only if error is given) adds the observation error simulated by error and should contain about the given fraction of new observations.
#'
#' \figure{predictiveIntervals.png}{A linear regression with observations, the posterior mean prediction, a narrow credible interval from the parameter uncertainty and a wider predictive interval that adds the observation error.}
#'
#' If parMatrix has more than 2 * numSamples rows, numSamples evenly spaced rows are used. Otherwise, or if numSamples is NULL, FALSE or less than 1, all rows of parMatrix are used.
#' @return a list with posteriorPredictiveCredibleInterval (matrix, one row per quantile) and, if error is given, posteriorPredictivePredictionInterval and posteriorPredictiveSimulations (one row per parameter vector used)
#' @examples
#' # Linear model y = a * x + b with normal error of known sd = 0.5
#' x <- 1:20
#' y <- 2 * x + 1 + rnorm(20, sd = 0.5)
#' model <- function(par) par[1] * x + par[2]
#' likelihood <- function(par) likelihoodIidNormal(model(par), y, sd = 0.5)
#' bayesianSetup <- createBayesianSetup(likelihood, lower = c(0, -5), upper = c(4, 5))
#' out <- runMCMC(bayesianSetup, settings = list(iterations = 3000, message = FALSE))
#'
#' parMatrix <- getSample(out)
#' # credible interval of the model predictions (posteriorPredictiveCredibleInterval)
#' # and, with the observation error of the likelihood, the prediction interval
#' error <- function(mean, par) rnorm(length(mean), mean = mean, sd = 0.5)
#' predObs <- getPredictiveIntervals(parMatrix, model, numSamples = 200, error = error)
#' str(predObs)
#' @export
#' @seealso \code{\link{plotTimeSeriesResults}} plots these intervals for a time series
#' @family predictions
getPredictiveIntervals<-function(parMatrix, model, numSamples = 1000, quantiles = c(0.025, 0.975), error = NULL){
  out = list()
  
  # thin here, so that predictions and error parameters below come from the same rows (#298)
  parMatrix = thinParMatrix(parMatrix, numSamples)
    
  # Posterior predictive credible interval
  pred = getPredictiveDistribution(parMatrix, model = model, numSamples = numSamples)
  out$posteriorPredictiveCredibleInterval = getCredibleIntervals(sampleMatrix = pred, quantiles = quantiles)
  
  # Posterior predictive prediction interval
  # Posterior predictive simulations
  if(!is.null(error)){
    
    predDistr = pred
    for (i in 1:nrow(predDistr)){
      predDistr[i,] = error(mean = pred[i,], par = parMatrix[i,]) 
    }
    predInt = getCredibleIntervals(sampleMatrix = predDistr, quantiles = quantiles)   
    out$posteriorPredictivePredictionInterval = predInt
    out$posteriorPredictiveSimulations = predDistr
  }
  return(out)
}




