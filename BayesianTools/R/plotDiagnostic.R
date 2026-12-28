#' @author Maximilian Pichler
#' @title Plot DIC, WAIC, PSRF and cumulative quantiles against the number of iterations
#' @description Plots DIC, WAIC (WAIC1), mPSRF and PSRF (with upper C.I.) against the number of iterations used, and cumulative quantiles of the parameters. DIC and WAIC are plotted separately for each sampler of an mcmcSamplerList, the cumulative quantiles for each chain, including internal chains.
#' @param out object of class "bayesianOutput" from an MCMC sampler (SMC output is refused)
#' @param start first row of each chain used for calculating DIC, WAIC, mPSRF, PSRF and the cumulative quantiles, default = 50; the values are calculated for the rows from start to an increasing end row
#' @param numSamples for calculating WAIC, default = 100 because of high computational costs
#' @param window part of the x-axis to show, as fractions of the calculated values: c(from, to), or only from (to the end); the default 0.2 hides the first 20 percent
#' @param plotWAIC logical, whether to calculate WAIC or not, default = F. WAIC needs a likelihood that can return point-wise values (see \code{\link{WAIC}}); otherwise set to FALSE with a message.
#' @param plotPSRF logical, whether to calculate and plot mPSRF/PSRF or not, default = T. Set to FALSE with a message if the sample has only one chain. Parameters fixed by lower == upper are left out.
#' @param plotDIC logical, whether to calculate and plot DIC or not, default = T. Set to FALSE with a message if the DIC is not available (output of \code{\link{convertCoda}} without likelihood or info).
#' @param plotTrace logical, whether to plot cumulative quantiles (\code{\link[coda]{cumuplot}}) of each parameter and chain, default = T
#' @param graphicParameters list of graphic parameters passed to \code{\link[graphics]{matplot}}
#' @param ... parameters to give to getSample; whichParameters selects the parameters of the PSRF and quantile plots, DIC and WAIC always use all parameters
#' @details All values are calculated for every end row, so the run time grows faster than the number of samples: long runs can take minutes. A larger start, plotDIC = FALSE or plotPSRF = FALSE reduce it.
#'
#' The x-axes show the iteration of the end row, as given by the coda time attributes of \code{\link{getSample}} (generations for the DE family, see section "Burn-in and iteration labels" there). The cumulative quantile plots (\code{\link[coda]{cumuplot}}) are shown for each chain, including the internal chains of population samplers such as DEzs.
#' @return No return value, called for side effects.
#' @family diagnostics
#' @example /inst/examples/plotDiagnosticHelp.R
#' @export
plotDiagnostic <- function(out, start = 50, numSamples = 100, window = 0.2, plotWAIC = F, plotPSRF = T, plotDIC = T, plotTrace = T, graphicParameters = NULL, ...){
  
  oldpar = NULL
  on.exit(par(oldpar))
  
  if(!"bayesianOutput" %in% class(out)) stop("Wrong input, object of class bayesianOutput required. see runMCMC()")
  if(inherits(out, c("smcSampler", "smcSamplerList"))) stop("plotDiagnostic() diagnoses MCMC chains and cannot be applied to SMC output.")
  
  # WAIC needs a point-wise likelihood
  calcWAIC <- plotWAIC && isTRUE(getSetup(out)$pwLikelihood)
  if (plotWAIC && !calcWAIC) message("plotDiagnostic: WAIC needs a likelihood that can return point-wise values, plotWAIC is set to FALSE.")
  
  # rows of each chain and their iteration labels, for the x-axes (fixes #330)
  chains <- getSampleChains(out)
  len <- min(vapply(chains$chains, nrow, 1L))
  if (start >= len) stop("plotDiagnostic: start must be smaller than the number of rows per chain (", len, ").")
  label <- function(rows) rowLabel(chains, rows)
  rows <- (start + 1):len
  Wseq <- seq(start + 1, by = 10, to = len)
  numPars <- coda::nvar(getSample(out, start = start, end = start + 1, coda = TRUE, parametersOnly = TRUE, ...)) # of whichParameters
  
  waicArgs <- list(...)
  waicArgs <- waicArgs[!startsWith("whichParameters", as.character(names(waicArgs)))] # also abbreviated; WAIC needs all parameters
  # DIC and WAIC for each sampler of an mcmcSamplerList (rows = end rows, columns = samplers, #297)
  samplers <- if (inherits(out, "mcmcSamplerList")) out else list(out)
  if (plotDIC && is.na(suppressWarnings(DIC(out, start = start, ...))$DIC)) {
    message("plotDiagnostic: the DIC is not available for this object, plotDIC is set to FALSE.")
    plotDIC <- FALSE
  }
  if(plotDIC) DICResult <- matrix(sapply(samplers, function(s) sapply(rows, function(e) suppressWarnings(DIC(s, start = start, end = e, ...))$DIC)), ncol = length(samplers))
  if(calcWAIC) WAICResult <- matrix(sapply(samplers, function(s) sapply(Wseq, function(e) do.call(WAIC, c(list(s, start = start, end = e, numSamples = numSamples), waicArgs))$WAIC1)), ncol = length(samplers))
  
  # fixes #297 (PSRF needs at least two chains)
  if (plotPSRF && length(chains$chains) < 2) {
    message("plotDiagnostic: PSRF needs at least two chains, plotPSRF is set to FALSE.")
    plotPSRF <- FALSE
  }
  
  # PSRF (point estimates of all parameters, then their upper confidence limits) and mPSRF, for the end rows where they can be calculated
  if(plotPSRF){
    seq <- integer(0)
    PSRF <- NULL
    free <- stats::setNames(!isFixed(getSetup(out)), getSetup(out)$names) # parameters fixed by lower == upper have no PSRF
    if (!is.null(getWhichParameters(...))) free <- free[getWhichParameters(...)]
    nFree <- sum(free)
    for(i in rows){
      res <- try(coda::gelman.diag(asRows(getSample(out, start = start, parametersOnly = T, coda = T, end = i, ...), out)[, which(free), drop = FALSE]), silent = T)
      if(!inherits(res, "try-error")){
        seq <- c(seq, i)
        PSRF <- rbind(PSRF, c(as.vector(res$psrf), if(nFree > 1) res$mpsrf))
      }
    }
    if (!length(seq)) {
      message("plotDiagnostic: PSRF could not be calculated, plotPSRF is set to FALSE.")
      plotPSRF <- FALSE
    }
  }
  
  # Get number of plots
  nrPlots <- 2
  if(calcWAIC) nrPlots <- nrPlots + 1
  if(plotDIC)  nrPlots <- nrPlots + 1
  if(plotPSRF) nrPlots <- nrPlots + 2
  if(plotTrace) nrPlots<- numPars*2 + nrPlots
  oldpar <- par(mfrow = getPanels(nrPlots))
  
  # set graphicParameters
  graphicParameters <- modifyList(list(lty = 1, lwd = 1, type = "l", xlab = paste0(toupper(substring(chains$unit, 1, 1)), substring(chains$unit, 2)), ylab = "", col = 1:6), as.list(graphicParameters))
  
  # one panel; window selects the part of the x-axis to show, as fractions of the calculated values
  panel <- function(y, rows, main, ...){
    y <- as.matrix(y)
    n <- nrow(y)
    show <- max(1, floor(window[1] * n)):(if(is.na(window[2])) n else max(1, floor(window[2] * n)))
    gp <- modifyList(graphicParameters, list(x = label(rows), y = y, main = main, xlim = range(label(rows[show])),
                                             ylim = grDevices::extendrange(range(y[show, ], na.rm = TRUE), f = 0.05), ...))
    do.call(matplot, gp)
  }
  
  if(plotDIC) panel(DICResult, rows, "DIC")
  if(calcWAIC) panel(WAICResult, Wseq, "WAIC")
  if(plotPSRF){
    if(nFree > 1) panel(PSRF[, ncol(PSRF)], seq, "mPSRF")
    panel(PSRF[, 1:(2 * nFree), drop = FALSE], seq, "PSRF", lty = rep(1:2, each = nFree), col = rep(seq_len(nFree), 2))
  }
  
  # cumulative quantiles of each chain; the panel titles name the chain (fixes #330)
  if(plotTrace){
    x <- getSample(out, start = start, coda = T, parametersOnly = T, ...)
    if (coda::is.mcmc.list(x)) names(x) <- paste0(" chain ", seq_along(x))
    coda::cumuplot(x, ask = F, auto.layout = F, xlab = graphicParameters$xlab)
  }
}
