#' Plot observed and predicted values of a time series with credible and prediction bands
#' @description Plots observed values (points) and predicted values (line) of a time series, optionally with bands for the credible interval of the predictions and for the prediction interval, as calculated by getPredictiveIntervals().
#' @author Florian Hartig
#' @param x optional values for x axis (time)
#' @param observed observed values
#' @param predicted predicted values
#' @param confidenceBand matrix with two rows (lower, upper) and one column per time step, e.g. the credible interval from \code{\link{getPredictiveIntervals}}
#' @param predictionBand matrix with two rows (lower, upper) and one column per time step, e.g. the prediction interval from \code{\link{getPredictiveIntervals}}
#' @param xlab a title for the x axis
#' @param ylab a title for the y axis
#' @param ... further arguments passed to \code{\link[graphics]{plot}}
#' @details Values for confidence and prediction bands can be generated with \code{\link{getPredictiveIntervals}}. For a more elaborate version of this plot, see \code{\link{plotTimeSeriesResults}}
#' @return No return value, called for side effects.
#' @family predictions
#' @example /inst/examples/plotTimeSeriesHelp.R
#' @export
plotTimeSeries <- function(observed = NULL, predicted = NULL, x = NULL, confidenceBand = NULL, predictionBand = NULL, xlab = "Time", ylab = "Observed / predicted values", ...){
  
  ylim = range(observed, predicted, confidenceBand, predictionBand,na.rm=TRUE)
  
  if (is.null(x)){
    if(!is.null(observed)) x = 1:length(observed)
    else if(!is.null(predicted)) x = 1:length(predicted)
    else stop("either observed or predicted must be supplied")
  }
  
  len = length(x)
  
  do.call(plot, utils::modifyList(list(x = x, y = rep(0, len), ylim = ylim, type = "n", xlab = xlab, ylab = ylab), list(...))) # ylim can be given in ...
  
  if(!is.null(predictionBand)) polygon(c(x,rev(x)),c(predictionBand[1,],predictionBand[2,len:1]),col="moccasin",border=NA)
  if(!is.null(confidenceBand)) polygon(c(x,rev(x)),c(confidenceBand[1,],confidenceBand[2,len:1]),col="#99333380",border=NA)    
    
  if(!is.null(predicted)) lines(x, predicted, col = "red")
  if(!is.null(observed)) points(x, observed, col = "black", pch = 3, cex = 0.6)
}



#' Bar plot of the residuals of a time series
#' @description Plots the residuals of a time series as a bar plot, one bar per time step.
#' @author Florian Hartig
#' @param residuals vector of residuals
#' @param x optional values for x axis (time); default: names(residuals)
#' @param main title of the plot
#' @return Invisibly, the midpoints of the bars, as returned by \code{\link[graphics]{barplot}}.
#' @family predictions
#' @examples plotTimeSeriesResiduals(rnorm(20))
#' @export
plotTimeSeriesResiduals <- function(residuals, x = NULL, main = "residuals"){
  
  if (is.null(x)) x <- names(residuals)
  barplot(residuals, names.arg = x, main = main)
}


#' Plot predictions of a fitted time series model against the observations
#' @description Plots the observed time series against the model predictions of a posterior (or prior) sample, with the credible band of the predictions and, if an error function is given, the prediction band. With an error function, it also plots residual checks based on simulated residuals (QQ plot, residuals against predictions and against time, using DHARMa).
#' @author Florian Hartig
#' @param sampler either a) a matrix of parameter samples, b) MCMC output (mcmcSampler or mcmcSamplerList, or coda mcmc / mcmc.list), or c) SMC output
#' @param model function that calculates model predictions for a given parameter vector
#' @param observed observed values as vector; NA values have no residuals
#' @param error function with signature f(mean, par) that generates observations with error (error = stochasticity according to what is assumed in the likelihood) from mean model predictions. Par is a vector from the matrix with the parameter samples (full length). f needs to know which of these parameters are parameters of the error function. See example in \code{\link{VSEM}}
#' @param start first row of each chain used for the plot, see \code{\link{getSample}}. The default "autoburnin" discards the first half of runMCMC output that was run without burn-in, see section "Burn-in and iteration labels" there.
#' @param plotResiduals logical determining whether residuals should be plotted; this needs error. Without error, the residual panels are left out, with a warning only if plotResiduals = TRUE is given explicitly
#' @param prior if a prior sampler is implemented, setting this parameter to TRUE will draw model parameters from the prior instead of the posterior distribution
#' @param ... further arguments passed to \code{\link[graphics]{plot}}
#' @details The predictions use all rows of the parameter sample if it has at most 2000 rows, otherwise 1000 evenly spaced rows (see \code{\link{getPredictiveIntervals}}). The bands show the 2.5% and 97.5% quantiles; the line shows the median of the predictions or, if error is given, of the simulated observations. The residual checks use the package DHARMa; see vignette("DHARMa", package = "DHARMa") for their interpretation.
#' @return No return value, called for side effects.
#' @family predictions
#' @example /inst/examples/plotTimeSeriesResultsHelp.R
#' @export
plotTimeSeriesResults <- function(sampler, model, observed, error = NULL, plotResiduals = TRUE, start = "autoburnin", prior = FALSE, ...){
  oldPar = par(no.readonly = TRUE)
  on.exit(par(oldPar))
  
  if (plotResiduals == TRUE && is.null(error) && !missing(plotResiduals)) { # the default warned on every call without error
    warning("Can not plot residuals without an error function.")
  }
  
  if(!is.vector(observed)) stop("wrong type given to observed. Must be a vector")
  
  if (plotResiduals == TRUE && !is.null(error)) {
    layout(matrix(c(1, 1, 1, 2, 3, 4), 2, 3, byrow = TRUE))
    par(mar = c(4.5, 4.5, 4.5, 1)) # room for axis titles and two-line panel titles (fixes #330)
  }
  
  # ... can we pass on to both getSample and plot? 
  
  if(prior == FALSE){
    if(inherits(sampler,"bayesianOutput")) parMatrix = getSample(sampler, start = start)
    else if (inherits(sampler, "matrix")) parMatrix = sampler
    else if ("mcmc.list" %in% class(sampler) || "mcmc" %in% class(sampler)) parMatrix = getSample(sampler, start = start)
    else stop("wrong type given to variable sampler")    
  }else if (prior == TRUE){
    if(inherits(sampler,"bayesianOutput")) {
      parMatrix <- getSetup(sampler)$prior$sampler(1000)
    } else {
      stop("prior==TRUE is only available for sampler of type bayesianOutput") 
    }
  }else stop("BayesianTools::plotTimeSeriesResults - wrong argument to prior")

  numSamples = min(1000, nrow(parMatrix))
  
  pred <- getPredictiveIntervals(parMatrix = parMatrix,
                                 model = model,
                                 numSamples = numSamples,
                                 quantiles = c(0.025, 0.5, 0.975),
                                 error = error)
  
  if(!is.null(error)) plotTimeSeries(observed = observed,
                                     predicted = pred$posteriorPredictivePredictionInterval[2,],
                                     confidenceBand = pred$posteriorPredictiveCredibleInterval[c(1,3),],
                                     predictionBand = pred$posteriorPredictivePredictionInterval[c(1,3),],
                                     ...)
  else plotTimeSeries(observed = observed, predicted = pred$posteriorPredictiveCredibleInterval[2,],
                      confidenceBand = pred$posteriorPredictiveCredibleInterval[c(1,3),],
                      ...)
  
  if (plotResiduals && !is.null(error)) {
    dh = getDharmaResiduals(model = model,
                            parMatrix = parMatrix,
                            numSamples = numSamples,
                            observed = observed,
                            error = error,
                            plot = FALSE)
    
    
    # qq-plot
    gap::qqunif(dh$scaledResiduals, pch=2, bty="n", logscale = F, col = "black", cex = 0.6, main = "QQ plot residuals", cex.main = 1)
    
    # residuals vs fitted and vs time; fixes old plotResiduals(x, y) calls, DHARMa now expects the DHARMa object
    DHARMa::plotResiduals(dh, main = "Residual vs. predicted\n quantile lines should be\n horizontal lines at 0.25, 0.5, 0.75", cex.main = 1, xlab = "Predicted value", ylab = "Standardized residual")
    DHARMa::plotResiduals(dh, form = which(!is.na(observed)), rank = FALSE, xlab = "Time", ylab = "Standardized residual", main = "Residual vs. time\n quantile lines should be\n horizontal lines at 0.25, 0.5, 0.75", cex.main = 1)
    
    message("plotTimeSeriesResults() called with posterior predictive (residual) diagnostics. Type vignette(\"DHARMa\", package=\"DHARMa\") for a guide on how to interpret these plots")

  }
  
}

#' Creates a DHARMa object
#' @author Tankred Ott
#' @param model function that calculates model predictions for a given parameter vector
#' @param parMatrix a parameter matrix from which the simulations will be generated
#' @param numSamples maximum number of parameter vectors used (see getPredictiveDistribution)
#' @param observed a vector of observed values
#' @param error function with signature f(mean, par) that generates observations with error (stochasticity as assumed in the likelihood) from mean model predictions. Par is a vector from the matrix with the parameter samples (full length). f needs to know which of these parameters are parameters of the error function
#' @param plot logical, determining whether the simulated residuals should be plotted
#' @return a DHARMa object (see DHARMa::createDHARMa)
#' @keywords internal
# #' @export
getDharmaResiduals <- function(model, parMatrix, numSamples, observed, error, plot = TRUE){

  # thin here, so that predictions and error parameters come from the same rows (#298)
  parMatrix = thinParMatrix(parMatrix, numSamples)
  predDistr <- getPredictiveDistribution(parMatrix = parMatrix,
                                         model = model,
                                         numSamples = numSamples)
  # apply error to predictions
  for (i in 1:nrow(predDistr)){
    predDistr[i,] = error(mean = predDistr[i,], par = parMatrix[i,]) 
  }
  
  fittedPars = apply(parMatrix, 2, median)
  fittedPredictedResponse = model(fittedPars)
  
  obs = which(!is.na(observed)) # no residuals for missing observations
  dh = DHARMa::createDHARMa(simulatedResponse = t(predDistr)[obs, , drop = FALSE],
                            observedResponse = observed[obs],
                            fittedPredictedResponse = fittedPredictedResponse[obs])
  if (plot == TRUE) {
    DHARMa::plotResiduals(dh)
  }

  return(dh)
}













