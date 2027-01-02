# NOTE: The functions in this class are just templates that are to be implemented for all subclasses of BayesianOutput. They are not functional. 


#' Extract the posterior sample from sampler output
#' 
#' @description Extracts the posterior sample from the output of an MCMC or SMC sampler, or from a matrix, data frame, vector or coda object, as a matrix (samples as rows, parameters as columns) or as a coda object. Burn-in, thinning and the selection of parameters can be set; the summary, plot and diagnostic functions of the package use it to get their samples.
#' 
#' @param sampler an object, typically of class mcmcSampler, mcmcSamplerList (created by \code{\link{runMCMC}}), smcSampler, smcSamplerList, mcmc, mcmc.list, matrix, data.frame, double, integer, numeric or list
#' @param parametersOnly for output of BayesianTools; if FALSE, the columns with the log posterior, log likelihood and log prior are added
#' @param coda if TRUE, the output is a coda object: a coda::mcmc.list with one element per chain if the sampler has several chains (e.g. DE samplers or an mcmcSamplerList), otherwise a coda::mcmc object. For SMC samplers, the particles are returned in this format, but time-series diagnostics are not meaningful for them.
#' @param start first row of each chain to use (for SMC samplers: first particle), or "autoburnin" (default). Counted in rows of each chain (also for coda input), must be at least 1; non-integer values are rounded down. "autoburnin" discards the first half of each chain as burn-in if the object was created by \code{\link{runMCMC}} without burn-in (setting burnin = 0, the default), and uses start = 1 otherwise; see section "Burn-in and iteration labels". start = 1 uses all rows, as the default up to version 0.2.0 did
#' @param end for MCMC samplers, last row of each chain. For SMC samplers, end particle. Counted in rows; must not be smaller than start; non-integer values are rounded down
#' @param thin thinning parameter. Either an integer determining the thinning interval (non-integer values are rounded down; values < 1 mean no thinning) or "auto" for automatic thinning, which keeps about 5000 samples (per chain if coda = TRUE). "auto" is ignored if numSamples is given. Default: 1 for outputs of BayesianTools (mcmcSampler, mcmcSamplerList, smcSampler, smcSamplerList), "auto" for matrix, data.frame, list, numeric vectors, coda mcmc and mcmc.list objects and nimble MCMC objects.
#' @param numSamples number of samples, drawn equally spaced from the (thinned) sample. With coda = FALSE, several MCMC chains are used in turn, so that their numbers of samples differ by at most one; if their lengths differ, the numbers are proportional to the lengths. If coda = TRUE, each chain gets about numSamples divided by the number of chains, drawn with an integer spacing that covers the whole chain, so that the coda time attributes are exact; a message gives the actual number if it differs.
#' @param whichParameters possibility to select parameters by index or name. With parametersOnly = F, the likelihood, posterior and prior columns are kept.
#' @param reportDiagnostics logical; if TRUE, a list with the sample (element chain) and the start, end and thin values used is returned
#' @param ... further arguments
#' 
#' @details start, end and thin refer to the rows of each chain; for objects with several chains, they are applied to each chain. If end is greater than the number of samples, it is set to the last sample. If thin is greater than the number of samples, only the first sample of each chain is selected. If numSamples is greater than the number of samples, all samples are selected. In these cases a warning is displayed.
#' 
#' If both thin and numSamples are given, the sample is first thinned and numSamples are then drawn from the thinned sample.
#' 
#' The output always keeps its dimensions: a single parameter is returned as a one-column matrix (or a vector if the input is a vector).
#' 
#' @section Burn-in and iteration labels:
#' At the start of an MCMC run, the chains are usually far from the posterior (burn-in). These samples distort posterior estimates such as DIC, WAIC, summaries and plots, and should be discarded. With \code{\link{runMCMC}}, this can be done while sampling (setting burnin) or afterwards with the argument start.
#' 
#' \figure{getSampleBurnin.png}{Trace plots of two runs. Left: a run with burnin = 0 starts far from the posterior; start = 'autoburnin' discards the first half of the recorded rows, and thin = 10 uses every tenth of the remaining rows. Right: a run with burnin = 200 did not record the burn-in, so start = 'autoburnin' uses all rows.}
#'
#' The default start = "autoburnin" handles this for all functions that extract samples with getSample, including \code{\link{summary.mcmcSampler}}, \code{\link{DIC}}, \code{\link{WAIC}}, \code{\link{marginalPlot}}, \code{\link{correlationPlot}}, \code{\link{gelmanDiagnostics}}, \code{\link{marginalLikelihood}} and \code{\link{plotTimeSeriesResults}}: if the first run of \code{\link{runMCMC}} had burnin = 0, the first half of each chain is discarded (for population samplers such as DEzs: of each internal chain; of the rows up to end if end is given; for an mcmcSamplerList: of all chains if one of its runs had burnin = 0, with the number of rows taken from the shortest chain). This is the same rule as the autoburnin option of \code{\link[coda]{gelman.diag}} and the default warm-up of Stan. If the run had a burn-in (burnin > 0), and for SMC output, objects created by \code{\link{convertCoda}}, and matrix or coda input, "autoburnin" uses start = 1. A continued run (\code{\link{runMCMC}} with an mcmcSampler) keeps the burn-in setting of its first run; objects created before version 0.2.1 only store the burn-in of their last run. A message shows the first time in an R session that "autoburnin" discards rows. Set start = 1 to use all rows, or a number to discard a different burn-in, e.g. after checking the chains with \code{\link{tracePlot}}, which shows the whole chain and marks where "autoburnin" starts. Exceptions: \code{\link{plotDiagnostic}} uses start = 50 by default; \code{\link{MAP}} (also in \code{\link{summary.mcmcSampler}}) uses start = 1, because burn-in does not distort a maximum; \code{\link{gelmanDiagnostics}} applies the autoburnin of \code{\link[coda]{gelman.diag}} in addition, which discards the first half of the rows of the sample unless it already starts in the second half of the rows, so that it discards nothing more after start = "autoburnin".
#' 
#' With coda = TRUE, the time attributes of the coda objects (see \code{\link[coda]{time.mcmc}}) give the iterations of the recorded samples for output of \code{\link{runMCMC}}, accounting for burn-in and thinning during sampling: iterations for the Metropolis samplers (iteration 0 is the start value), generations for the DE and DREAM samplers (generation 1 is the start population), and iterations per walker for Twalk. If the recorded iterations are not equally spaced (e.g. DE samplers with thin > 1 and burnin = 0, whose start population is recorded, or a continued run with a new burn-in or thin), and for objects created before version 0.2.1, the time attributes count rows instead, with a message once per session. For coda input, they refer to the time attributes of the input. start, end and thin always count rows.
#' 
#' @return a matrix (samples as rows, parameters as columns), a vector for vector input, or with coda = TRUE an mcmc / mcmc.list object. With reportDiagnostics = TRUE, a list with this sample (element chain) and the start, end and thin values used.
#' 
#' @example /inst/examples/getSampleHelp.R
#' 
#' @family sampler output
#' @seealso \code{\link{mergeChains}} to combine the samples of several sampler outputs into one matrix
#' 
#' @author Florian Hartig
#' @export
getSample <- function(sampler, parametersOnly = T, coda = F, start = "autoburnin", end = NULL, thin = 1, numSamples = NULL, whichParameters = NULL, reportDiagnostics = FALSE, ...) UseMethod("getSample")



#' @rdname getSample
#' @author Florian Hartig
#' @export
getSample.matrix <- function(sampler, parametersOnly = T, coda = F, start = "autoburnin", end = NULL, thin = "auto", numSamples = NULL, whichParameters = NULL, reportDiagnostics = F, ...){
  selectSample(getSampleChains(sampler, parametersOnly), coda = coda, start = start, end = end, thin = thin, numSamples = numSamples, whichParameters = whichParameters, reportDiagnostics = reportDiagnostics)
}


#' @rdname getSample
#' @author Tankred Ott
#' @export
getSample.double <- getSample.matrix


#' @rdname getSample
#' @author Tankred Ott
#' @export
getSample.integer <- getSample.matrix

#' @rdname getSample
#' @author Tankred Ott
#' @export
getSample.data.frame <- getSample.matrix

#' @rdname getSample
#' @author Tankred Ott
#' @export
getSample.list <- getSample.matrix

# The following two S3 implementations make getSample compatible with coda::mcmc and coda::mcmc.list

#' @rdname getSample
#' @author Tankred Ott
#' @export
getSample.mcmc <- getSample.matrix


#' @author Tankred Ott
#' @rdname getSample
#' @export
getSample.mcmc.list <- getSample.matrix


# getSample implementation for nimble objects of class MCMC

#' @rdname getSample
#' @author Tankred Ott
#' @export
getSample.MCMC <- function(sampler, parametersOnly = T, coda = F, start = "autoburnin", end = NULL, thin = "auto", numSamples = NULL, whichParameters = NULL, reportDiagnostics = F, ...){
  return(getSample(as.matrix(sampler$mvSamples), parametersOnly = parametersOnly, coda = coda, start = start, end = end, thin = thin, numSamples = numSamples, whichParameters = whichParameters, reportDiagnostics = reportDiagnostics))
}


# getSample implementation for objects created by Bridge Sampling???

#' @rdname getSample
#' @author Tankred Ott
#' @export
getSample.MCMC_refClass <- function(sampler, parametersOnly = T, coda = F, start = "autoburnin", end = NULL, thin = "auto", numSamples = NULL, whichParameters = NULL, reportDiagnostics = F, ...){
  return(getSample(as.matrix(sampler$mvSamples), parametersOnly = parametersOnly, coda = coda, start = start, end = end, thin = thin, numSamples = numSamples, whichParameters = whichParameters, reportDiagnostics = reportDiagnostics))
}


# Internal helpers shared by all getSample() methods: getSampleChains() collects
# the chains of any supported object as a list of matrices, selectSample() applies
# start / end, whichParameters, thin and numSamples to them in one place.

#' Collects the chains of an object supported by getSample as a list of matrices
#' @param sampler see \code{\link{getSample}}
#' @param parametersOnly see \code{\link{getSample}}
#' @return a list with the chains (matrices), the number of parameter columns (NULL if all columns are parameters), start and thin of the input in coda time units (mcpar), and flags for how chains are combined and whether the result is a vector or a list
#' @keywords internal
getSampleChains <- function(sampler, parametersOnly = TRUE){
  if (inherits(sampler, c("mcmcSampler", "smcSampler"))) {
    setup <- sampler$setup
    smc <- inherits(sampler, "smcSampler")
    if (smc) chains <- list(cbind(sampler$particles, sampler$posteriorValues))
    else if (coda::is.mcmc.list(sampler$chain)) chains <- lapply(sampler$chain, as.matrix)
    else if (is.matrix(sampler$chain)) chains <- list(sampler$chain)
    else stop("sampler appears not to be of class mcmcSampler")
    chains <- lapply(chains, function(ch) {
      if (!is.null(setup$names)) colnames(ch) <- c(setup$names, "Lposterior", "Llikelihood", "Lprior")
      if (parametersOnly) ch[, 1:setup$numPars, drop = FALSE] else ch
    })
    # iteration labels of the recorded rows (#194): c(start, end, thin) stored by runMCMC or convertCoda, NA if irregular
    rec <- if (smc) NULL else sampler$info$recording
    if (length(rec) == 3 && !anyNA(rec) && (rec[2] - rec[1]) / rec[3] + 1 != nrow(chains[[1]])) rec <- NA
    # start = "autoburnin" discards the first half only if the first run of runMCMC had no burn-in (#328)
    burnin <- if (is.null(sampler$info$burnin)) sampler$settings$burnin else sampler$info$burnin
    labelled <- length(rec) == 3 && !anyNA(rec)
    irregular <- !smc && !labelled && !is.null(sampler$settings$sampler) # not equally spaced, or runMCMC output of an older version
    unit <- if (!labelled) "rows" else if (isTRUE(sampler$settings$sampler %in% c("DE", "DEzs", "DREAM", "DREAMzs"))) "generations" else if (identical(sampler$settings$sampler, "Twalk")) "iterations per walker" else "iterations"
    return(list(chains = chains, numPars = setup$numPars, mcpar = if (labelled) unname(rec[c(1, 3)]) else c(1, 1), unit = unit,
                irregular = irregular, auto = !smc && isTRUE(burnin == 0),
                merge = !smc, vector = FALSE, isList = !smc && !is.matrix(sampler$chain)))
  }
  if (inherits(sampler, "mcmc") || coda::is.mcmc.list(sampler)) {
    isList <- coda::is.mcmc.list(sampler)
    if (!isList) sampler <- list(sampler)
    return(list(chains = lapply(sampler, as.matrix), numPars = NULL, mcpar = coda::mcpar(sampler[[1]])[c(1, 3)], merge = TRUE, vector = is.null(dim(sampler[[1]])), isList = isList))
  }
  if (is.list(sampler) && !is.data.frame(sampler)) {
    parts <- lapply(sampler, getSampleChains, parametersOnly = parametersOnly)
    out <- parts[[1]]
    out$chains <- unlist(lapply(parts, function(p) p$chains), recursive = FALSE)
    # chains of an mcmc.list share their time attributes
    if (any(vapply(parts, function(p) !identical(p$mcpar, out$mcpar) || !identical(p$unit, out$unit) || isTRUE(p$irregular), TRUE))) {
      out$mcpar <- c(1, 1)
      out$irregular <- TRUE
      out$unit <- "rows"
    }
    out$auto <- any(vapply(parts, function(p) isTRUE(p$auto), TRUE))
    out$isList <- TRUE
    return(out)
  }
  list(chains = list(as.matrix(sampler)), numPars = NULL, mcpar = c(1, 1), merge = TRUE, vector = is.null(dim(sampler)), isList = FALSE)
}


# value of whichParameters in the arguments for getSample(), where abbreviations such as which also match it
getWhichParameters <- function(...){
  args <- list(...)
  wp <- as.character(names(args))
  wp <- wp[nzchar(wp) & startsWith("whichParameters", wp)]
  if (length(wp)) args[[wp[1]]]
}

# iteration label of a row, from the coda time attributes of the input (#194)
rowLabel <- function(x, rows) x$mcpar[1] + (rows - 1) * x$mcpar[2]

# coda objects with time attributes counting the rows of a runMCMC output, so that the autoburnin of
# coda::gelman.diag() and gelman.plot() discards the same samples as before iterations were labelled (#328, #194)
asRows <- function(sample, sampler){
  if (!inherits(sampler, "bayesianOutput")) return(sample)
  mcpar <- getSampleChains(sampler)$mcpar
  f <- function(ch) coda::mcmc(as.matrix(ch), start = (stats::start(ch) - mcpar[1]) / mcpar[2] + 1, thin = coda::thin(ch) / mcpar[2])
  if (coda::is.mcmc.list(sample)) coda::mcmc.list(lapply(sample, f)) else f(sample)
}

# first row used by start = "autoburnin" (#328): the first half of each chain is burn-in if runMCMC ran without burn-in
autoStart <- function(x, end = NULL) if (isTRUE(x$auto)) floor(min(vapply(x$chains, nrow, 1L), end) / 2) + 1 else 1


#' Applies start, end, whichParameters, thin and numSamples to the chains collected by getSampleChains
#' @param x output of \code{\link{getSampleChains}}
#' @param coda,start,end,thin,numSamples,whichParameters,reportDiagnostics see \code{\link{getSample}}
#' @return see \code{\link{getSample}}
#' @keywords internal
selectSample <- function(x, coda = FALSE, start = "autoburnin", end = NULL, thin = 1, numSamples = NULL, whichParameters = NULL, reportDiagnostics = FALSE){

  n <- vapply(x$chains, nrow, 1L)
  if (coda && any(n != n[1]) && !isTRUE(end <= min(n))) stop("coda objects, convergence diagnostics and trace plots need chains of equal length, but the chains have ", paste(unique(n), collapse = ", "), " rows; use end = ", min(n), " for the same rows of all chains (e.g. in getSample() or summary()), or coda = FALSE in getSample().")
  if (identical(start, "autoburnin")) {
    start <- autoStart(x, end)
    if (start > 1) messageOnce("auto", "start = \"autoburnin\": the first half of each chain (rows 1 to ", start - 1, ") is discarded as burn-in, because runMCMC() ran with burnin = 0. Use start = 1 to keep all rows; see ?getSample. This message is shown once per session.")
  }
  if (!is.numeric(start) || length(start) != 1) stop("start must be \"autoburnin\" or a number.")
  start <- floor(start)
  if (!is.null(end)) end <- floor(end)
  if (start < 1 || (!is.null(end) && end < start)) stop("start must be at least 1 and not greater than end.")
  if (min(n) == 0) stop("The chain has no samples (for runMCMC output: burnin and thin left no iteration to record).")
  if (start > min(n)) stop("start is greater than the number of samples (of the shortest chain).")
  if (!is.null(end) && end > min(n)) {
    warning("end is greater than the number of samples; chains end at their last sample.")
    end <- min(end, max(n))
  }
  chains <- lapply(x$chains, function(ch) ch[start:(if (is.null(end)) nrow(ch) else min(end, nrow(ch))), , drop = FALSE])
  if (is.null(end)) end <- start + nrow(chains[[1]]) - 1

  # whichParameters selects among the parameters; Lposterior, Llikelihood and Lprior are kept (#219)
  if (!is.null(whichParameters)) {
    nCol <- ncol(chains[[1]])
    nPar <- if (is.null(x$numPars)) nCol else x$numPars
    cols <- stats::setNames(seq_len(nPar), colnames(chains[[1]])[seq_len(nPar)])[whichParameters]
    if (anyNA(cols)) stop("whichParameters selects parameters that do not exist.")
    cols <- c(cols, seq_len(nCol)[-seq_len(nPar)])
    chains <- lapply(chains, function(ch) ch[, cols, drop = FALSE])
  }

  # thin first, then numSamples; automatic thinning is not used if numSamples is given (#154, #176)
  if (identical(thin, "auto") && !is.null(numSamples)) thin <- 1
  n <- vapply(chains, nrow, 1L)
  thin <- correctThin(min(n), thin, nAuto = if (coda) max(n) else sum(n))
  chains <- lapply(chains, function(ch) ch[seq(1, nrow(ch), by = thin), , drop = FALSE])
  n <- vapply(chains, nrow, 1L)

  if (coda) {
    step <- 1
    if (!is.null(numSamples)) {
      perChain <- ceiling(numSamples / length(chains))
      if (numSamples < 1) {
        warning("numSamples is less than 1! Only the first sample was selected.")
        perChain <- 1
      } else if (perChain > n[1]) {
        warning("numSamples is greater than the total number of samples! All samples were selected.")
        perChain <- n[1]
      } else {
        # integer spacing that covers the whole chain, so that the coda time attributes are exact
        if (perChain > 1) {
          step <- floor((n[1] - 1) / (perChain - 1))
          if (n[1] - 1 - (perChain - 1) * step > step) { # the end of the chain would be left out
            step <- ceiling((n[1] - 1) / (perChain - 1))
            perChain <- floor((n[1] - 1) / step) + 1
          }
        }
        if (perChain * length(chains) != numSamples) message("numSamples was changed to ", perChain * length(chains), " to draw the same number of equally spaced samples from each chain.")
      }
      chains <- lapply(chains, function(ch) ch[seq(1, by = step, length.out = perChain), , drop = FALSE])
    }
    if (isTRUE(x$irregular)) messageOnce("irregular", "The recorded iterations of this run are not equally spaced (e.g. start values with thinning, or a continued run with a new burn-in or thin) or not known (objects of versions before 0.2.1), so the coda time attributes count rows instead of iterations. This message is shown once per session.")
    # the coda time attributes (mcpar) refer to the rows of the input (#294), or to iterations for runMCMC output (#194)
    th <- x$mcpar[2] * thin * step
    t0 <- rowLabel(x, start)
    out <- lapply(chains, function(ch) makeObjectClassCodaMCMC(if (x$vector) as.vector(ch) else ch, start = t0, end = t0 + (nrow(ch) - 1) * th, thin = th))
    out <- if (x$isList) structure(out, class = "mcmc.list") else out[[1]]
  } else {
    merge <- x$merge && all(n == n[1])
    out <- if (length(chains) == 1) chains[[1]] else combineChains(chains, merge = merge)
    if (!is.null(numSamples)) out <- sampleEquallySpaced(out, numSamples, nChains = if (merge) length(chains) else 1)
    if (x$vector) out <- as.vector(out)
  }

  if (reportDiagnostics == T) list(chain = out, start = start, end = end, thin = thin) else out
}


#' Merge the samples of several sampler outputs into one matrix
#'
#' @description Extracts the samples from a list of sampler outputs (or other objects that getSample() accepts) and stacks them into one matrix with samples as rows and parameters as columns.
#'
#' @param l a list with objects that can be accessed with \code{\link{getSample}}
#' @param ... arguments to be passed on to \code{\link{getSample}}. By default, the burn-in of runMCMC output without burnin setting is discarded (start = "autoburnin"), see section "Burn-in and iteration labels" in \code{\link{getSample}}.
#'
#' @return a matrix with the samples of all objects as rows (in the order of l) and the parameters as columns
#'
#' @author Florian Hartig
#'
#' @examples
#' ll <- generateTestDensityMultiNormal(sigma = "no correlation")
#' bayesianSetup <- createBayesianSetup(ll, lower = rep(-10, 3), upper = rep(10, 3))
#' settings <- list(iterations = 1000, message = FALSE)
#' out1 <- runMCMC(bayesianSetup, sampler = "Metropolis", settings = settings)
#' out2 <- runMCMC(bayesianSetup, sampler = "Metropolis", settings = settings)
#' sample <- mergeChains(list(out1, out2))
#' dim(sample)
#'
#' @family sampler output
#' @seealso \code{\link{createMcmcSamplerList}} to keep the runs as separate chains, e.g. for convergence checks
#' @export
mergeChains <- function(l, ...){

  if(inherits(l, c("mcmcSampler", "smcSampler"))) stop("mergeChains needs a list of sampler outputs, e.g. list(out1, out2); for a single output, use getSample()")

  # lapply also handles a list with a single element (2:length(l) failed, #203)
  do.call(rbind, lapply(l, getSample, ...))
}

# Computes the values reported by the summary() methods of all bayesianOutput classes,
# so that MCMC and SMC output share the same code (#168, #127)
summaryValues <- function(object, ...){
  smc <- inherits(object, c("smcSampler", "smcSamplerList"))
  samplers <- if(inherits(object, c("mcmcSamplerList", "smcSamplerList"))) object else list(object)
  first <- samplers[[1]]
  out <- list(sampler = first$settings$sampler)

  asList <- function(x) if(inherits(x, "mcmc.list")) as.list(x) else list(x)
  sel <- getSample(object, parametersOnly = TRUE, coda = TRUE, reportDiagnostics = TRUE, ...)
  chain <- sel$chain
  chainList <- asList(chain)
  out$chains <- length(chainList)
  nrIter <- nrow(chainList[[1]])
  enough <- nrIter > 1 # fewer than 2 samples per chain allow no rejection rate, ESS or psrf

  notes <- list()
  if(!smc){
    out$iterations <- nrIter
    # rows used and, if known, their iteration labels (#328, #194)
    out$rows <- c(sel$start, sel$end)
    unit <- getSampleChains(object)$unit
    if(unit != "rows") out$recorded <- list(first = start(chainList[[1]]), last = end(chainList[[1]]), unit = unit)
    # rejection rate from the recorded chain, ignoring thinning in getSample; thinning
    # during sampling (or of a chain given to convertCoda) hides rejected steps, so the rate would be far too low
    samplerThin <- max(1, unlist(lapply(samplers, function(x) c(x$settings$thin, x$info$maxThin))))
    if(samplerThin > 1){
      out$rejectionRate <- NA
      notes$rejectionRate <- paste0("not available for chains thinned during sampling (thin = ", samplerThin, ")")
    } else {
      rgS <- function(..., thin, numSamples) getSample(object, parametersOnly = TRUE, coda = TRUE, ...)
      rChain <- asList(rgS(...))
      out$rejectionRate <- if(nrow(rChain[[1]]) > 1) mean(sapply(rChain, function(x) mean(coda::rejectionRate(x)))) else NA
    }
    out$effectiveSize <- if(enough) mean(coda::effectiveSize(chain)) else NA
  } else {
    if(length(first$info$exponents)) out$iterations <- length(first$info$exponents) # tempering steps, as before for SMC
    out$particles <- sapply(samplers, function(x) nrow(x$particles))
    out$logZ <- unlist(lapply(samplers, function(x) x$info$logZ))
  }

  runtime <- unlist(lapply(samplers, function(x) getRuntime(x)[3]))
  out$runtime <- if(length(runtime)) sum(runtime) else NULL # objects not created by runMCMC have no runtime (#152)

  x <- do.call(rbind, chainList) # all chains; the same rows as for the effective sample size
  q <- t(apply(x, 2, stats::quantile, probs = c(0.025, 0.5, 0.975)))
  parameters <- cbind(MAP(object, ...)$parametersMAP, q)
  colnames(parameters) <- c("MAP", "2.5%", "median", "97.5%")

  # Gelman-Rubin only for independent runs: mcmcSamplerList or chains from convertCoda() (no
  # sampler settings); the internal chains of one population sampler run are not independent (#295)
  if(!smc){
    convergence <- NA
    if(out$chains == 1) notes$convergence <- "Only one chain; convergence cannot be determined!"
    else if(!(inherits(object, "mcmcSamplerList") || is.null(out$sampler))) notes$convergence <- "not computed for the internal chains of one population sampler; run several independent samplers, see ?gelmanDiagnostics"
    else if(!enough) notes$convergence <- "not computed for fewer than 2 samples per chain"
    else {
      gelDiag <- gelmanDiagnostics(object, ...)
      parameters <- cbind(psrf = gelDiag$psrf[,1], parameters)
      convergence <- gelDiag$mpsrf
    }
  }
  out$parameters <- parameters

  DInf <- tryCatch(DIC(object, ...), error = function(e) NULL)
  out$DIC <- if(is.null(DInf)) NA else DInf$DIC
  if(!smc) out$convergence <- convergence
  # a parameter that never moved has no correlation; the NA shows this, so cor()'s warning is not needed
  out$correlations <- if(nrow(x) > 1) suppressWarnings(stats::cor(x)) else NULL
  attr(out, "notes") <- notes
  out
}

# parameter table of printSummary(): 3 decimals, but 3 significant digits for values below 0.1 (parameters of
# small scale were shown as 0); only extreme values in scientific notation
formatParameters <- function(x){
  out <- formatC(x, digits = 3, format = "f")
  small <- which(x != 0 & abs(x) < 0.1)
  large <- which(is.finite(x) & abs(x) >= 1e15)
  out[small] <- formatC(x[small], digits = 3, format = "g", flag = "#")
  out[large] <- formatC(x[large], digits = 7, format = "g")
  out
}

# Prints the values from summaryValues(), returns them invisibly without the print notes
printSummary <- function(out, printCorrelation = FALSE){
  notes <- attr(out, "notes")
  attr(out, "notes") <- NULL
  smc <- !is.null(out$particles)
  r <- function(x, digits = 3) if(is.null(x)) x else round(x, digits)
  cat(rep("#", 25), "\n")
  cat(if(smc) "## SMC sampler summary ##" else "## MCMC chain summary ##","\n")
  cat(rep("#", 25), "\n", "\n")
  if(smc){
    cat("# SMC sampler: ", out$sampler, "\n")
    cat("# Nr. runs: ", out$chains, "\n")
    cat("# Particles: ", unique(out$particles), "\n")
    if(!is.null(out$iterations)) cat("# Iterations: ", out$iterations, "\n")
    if(length(out$logZ)) cat("# Log marginal likelihood (info$logZ): ", r(out$logZ), "\n")
  } else {
    cat("# MCMC sampler: ", out$sampler, "\n")
    cat("# Nr. Chains: ", out$chains, "\n")
    cat("# Samples per chain: ", out$iterations, " (rows ", out$rows[1], " to ", out$rows[2], if(!is.null(out$recorded)) paste0(", ", out$recorded$unit, " ", out$recorded$first, " to ", out$recorded$last), ")\n", sep = "")
    cat("# Rejection rate: ", if(is.null(notes$rejectionRate)) r(out$rejectionRate) else notes$rejectionRate, "\n")
    cat("# Effective sample size: ", r(out$effectiveSize, 0), "\n")
  }
  if(!is.null(out$runtime)) cat("# Runtime: ", out$runtime, " sec.","\n", "\n")
  cat("# Parameters\n")
  print(formatParameters(out$parameters), quote = FALSE, right = TRUE)
  cat("\n")
  if(!is.na(out$DIC)) cat("## DIC: ", r(out$DIC), "\n")
  if(!smc) cat("## Convergence" ,"\n", "Gelman Rubin multivariate psrf: ", if(is.null(notes$convergence)) r(out$convergence) else notes$convergence, "\n","\n")
  if(printCorrelation && !is.null(out$correlations)){
    cat("## Correlations", "\n")
    print(r(out$correlations))
  }
  invisible(out)
}
