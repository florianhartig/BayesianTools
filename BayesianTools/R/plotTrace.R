#' Trace plots of the chains of an MCMC run
#' @description Plots, for each parameter, the trace of the sampled values over the iterations of each chain, next to the density of the samples, to check mixing and burn-in of an MCMC run.
#' @param sampler an object of class mcmcSampler or mcmcSamplerList, or another object supported by \code{\link{getSample}} (e.g. coda mcmc / mcmc.list)
#' @param thin thinning interval of the plotted chain; "auto" (default) keeps about 5000 samples, see \code{\link{getSample}}
#' @param start first row of each chain to plot, see \code{\link{getSample}}. The default 1 shows the whole chain; a dashed vertical line marks where the default start = "autoburnin" of the other output functions begins.
#' @param end last row of each chain to plot, see \code{\link{getSample}}
#' @param ... additional parameters passed on to \code{\link{getSample}}, for example parametersOnly = FALSE or whichParameters
#' @details The trace plots show the iterations as given by the coda time attributes, see section "Burn-in and iteration labels" in \code{\link{getSample}}. The density plots show the samples to the right of the dashed line (or all plotted samples if there is no line), i.e. the samples that \code{\link{summary.mcmcSampler}}, \code{\link{marginalPlot}} and the other output functions use by default.
#' @return No return value, called for side effects.
#' @family diagnostics
#' @seealso \code{\link{marginalPlot}} \cr
#'          \code{\link{plotTimeSeries}} \cr
#'          \code{\link{correlationPlot}}
#' @export
#' @example /inst/examples/tracePlotHelp.R
tracePlot <- function(sampler, thin = "auto", start = 1, end = NULL, ...){
  codaChain <- getSample(sampler, coda = TRUE, thin = thin, start = start, end = end, ...)
  # iteration where start = "autoburnin" begins, if it discards more than the plotted start (#328)
  x <- getSampleChains(sampler)
  auto <- autoStart(x, end)
  line <- if (auto > start) rowLabel(x, auto)
  nv <- coda::nvar(codaChain)
  oldpar <- par(mfrow = c(min(nv, 4), 2), ask = nv > 4 && grDevices::dev.interactive())
  on.exit(par(oldpar))
  for (i in seq_len(nv)) {
    y <- codaChain[, i, drop = FALSE]
    coda::traceplot(y, main = paste("Trace of", coda::varnames(codaChain)[i]), xlab = if (is.null(x$unit)) "Iterations" else paste0(toupper(substring(x$unit, 1, 1)), substring(x$unit, 2)))
    if (!is.null(line)) abline(v = line, lty = 2)
    coda::densplot(if (is.null(line)) y else stats::window(y, start = line), main = paste("Density of", coda::varnames(codaChain)[i]))
  }
}
