
#' Plot pairwise correlations and densities of parameter samples
#' @description Plots a matrix of pairwise plots of a posterior sample: the marginal histogram of each parameter on the diagonal, the pairwise sample densities below it and the correlation coefficients above it, to show correlations between parameters.
#' @author Florian Hartig
#' @param mat sampler output (bayesianOutput), or a matrix or data frame with samples as rows and parameters as columns
#' @param density type of plot: "smooth" (default, smoothed pairwise densities), "corellipseCor" (below the diagonal, ellipses that would contain 95% of a normal distribution with the means, standard deviations and correlation of the sample), "ellipse" (an ellipse plot of the correlation matrix only), or FALSE (correlation coefficients on both sides)
#' @param thin thinning of the matrix to make things faster. Default "auto" keeps about 5000 samples, see \code{\link{getSample}}
#' @param method method for calculating correlations. Possible choices are "pearson" (default), "kendall" and "spearman"
#' @param whichParameters indices of parameters that should be plotted
#' @param scaleCorText should the text to display correlation be scaled to the strength of the correlation?
#' @param scaleToPrior if TRUE and mat is a bayesianOutput with finite prior bounds (lower and upper), the axes span the prior range of each parameter instead of the range of the samples; this shows how much the posterior is narrowed compared with the prior. Columns that are not parameters (parametersOnly = F) keep the range of their samples. Ignored for density = "ellipse".
#' @param ... additional parameters to pass on to the \code{\link{getSample}}, for example parametersOnly = F, or start = 1000. By default, the burn-in of runMCMC output without burnin setting is discarded (start = "autoburnin"), see section "Burn-in and iteration labels" in \code{\link{getSample}}.
#' @references The code for the correlation density plot originates from Hartig, F.; Dislich, C.; Wiegand, T. & Huth, A. (2014) Technical Note: Approximate Bayesian parameterization of a process-based tropical forest model. Biogeosciences, 11, 1261-1272. \doi{10.5194/bg-11-1261-2014}
#' @return No return value, called for side effects.
#' @export
#' @seealso \code{\link{marginalPlot}} \cr
#'          \code{\link{tracePlot}} \cr
#' @family plots
#' @example /inst/examples/correlationPlotHelp.R

correlationPlot<- function(mat, density = "smooth", thin = "auto", method = "pearson", whichParameters = NULL, scaleCorText = T, scaleToPrior = FALSE, ...){
  
  # prior bounds of the selected parameters, for the axes (#214)
  bounds <- NULL
  if (scaleToPrior) {
    prior <- if (inherits(mat, "bayesianOutput")) getSetup(mat)$prior
    if (!is.null(prior$lower) && !is.null(prior$upper)) {
      bounds <- rbind(prior$lower, prior$upper)
      colnames(bounds) <- getSetup(mat)$names
      if (!is.null(whichParameters)) bounds <- bounds[, whichParameters, drop = FALSE]
    }
    if (is.null(bounds) || !all(is.finite(bounds))) {
      message("correlationPlot: scaleToPrior needs a bayesianOutput with finite prior bounds (lower and upper); the axes show the range of the samples.")
      bounds <- NULL
    }
  }
  
  mat = getSample(mat, thin = thin, whichParameters = whichParameters, ...)
  
  # the prior bounds are added as two rows that set the axis ranges of pairs(); the panels leave them out
  k <- 0
  if (!is.null(bounds)) {
    extra <- seq_len(ncol(mat))[-seq_len(ncol(bounds))] # e.g. Lposterior with parametersOnly = F
    mat <- rbind(cbind(bounds, apply(mat[, extra, drop = FALSE], 2, range)), mat)
    k <- 2
  }
  if (density == "corellipseCor" && k == 0) { # axis ranges in the same way, with room for the whole ellipses
    mat <- rbind(apply(mat, 2, function(x) range(x, mean(x) + c(-1, 1) * sqrt(stats::qchisq(0.95, 2)) * sd(x))), mat)
    k <- 2
  }
  keep <- function(x) if (k) x[-seq_len(k)] else x
  
  numPars = ncol(mat)
  
  if(numPars < 2) stop("BayesianTools::correlationPlot - using this function only makes sense if you have more than 1 parameter")
  
  names = colnames(mat)
  
  panel.hist.dens <- function(x, ...)
  {
    x <- keep(x)
    usr <- par("usr"); on.exit(par(usr = usr))
    par(usr = c(usr[1:2], 0, 1.5) )
    h <- hist(x, plot = FALSE)
    breaks <- h$breaks; nB <- length(breaks)
    y <- h$counts; y <- y/max(y)
    rect(breaks[-nB], 0, breaks[-1], y, col="blue4", ...)
  }
  
  # replaced by spearman 
  panel.cor <- function(x, y, digits = 2, prefix = "", cex.cor, ...)
  {
    x <- keep(x); y <- keep(y)
    usr <- par("usr"); on.exit(par(usr = usr))
    par(usr = c(0, 1, 0, 1))
    r <- cor(x, y, use = "complete.obs", method = method)
    txt <- format(c(r, 0.123456789), digits = digits)[1]
    txt <- paste0(prefix, txt)
    if(missing(cex.cor)) cex.cor <- 0.8/strwidth(txt)
    if(scaleCorText == T) text(0.5, 0.5, txt, cex = cex.cor * abs(r))
    else text(0.5, 0.5, txt, cex = cex.cor)
  }
  
  plotEllipse <- function(x,y){ 
    x <- keep(x); y <- keep(y)
    polygon(ellipse::ellipse(cor(x, y), scale = c(sd(x), sd(y)), centre = c(mean(x), mean(y))), col = "red")
  }
  
  
  correlationEllipse <- function(x){
    cor = cor(x)
    ToRGB <- function(x){grDevices::rgb(x[1]/255, x[2]/255, x[3]/255)}
    C1 <- ToRGB(c(178, 24, 43))
    C2 <- ToRGB(c(214, 96, 77))
    C3 <- ToRGB(c(244, 165, 130))
    C4 <- ToRGB(c(253, 219, 199))
    C5 <- ToRGB(c(247, 247, 247))
    C6 <- ToRGB(c(209, 229, 240))
    C7 <- ToRGB(c(146, 197, 222))
    C8 <- ToRGB(c(67, 147, 195))
    C9 <- ToRGB(c(33, 102, 172))
    CustomPalette <- grDevices::colorRampPalette(rev(c(C1, C2, C3, C4, C5, C6, C7, C8, C9)))
    ord <- order(cor[1, ])
    xc <- cor[ord, ord]
    colors <- unlist(CustomPalette(100))
    ellipse::plotcorr(xc, col=colors[pmax(1, xc * 50 + 50)])
  }
  
  if (density == "smooth"){ 
    return(pairs(mat, lower.panel=function(x, y, ...) {par(new=TRUE);IDPmisc::ipanel.smooth(keep(x), keep(y), ...)}, diag.panel=panel.hist.dens, upper.panel=panel.cor))
  }else if (density == "corellipseCor"){
    return(pairs(mat, lower.panel=plotEllipse, diag.panel=panel.hist.dens, upper.panel=panel.cor))  
  }else if (density == "ellipse"){
    correlationEllipse(mat[seq_len(nrow(mat)) > k, , drop = FALSE])
  }else if (density == F){
    return(pairs(mat, lower.panel=panel.cor, diag.panel=panel.hist.dens, upper.panel=panel.cor))      
  }else stop('density must be "smooth", "corellipseCor", "ellipse" or FALSE')
  
}

