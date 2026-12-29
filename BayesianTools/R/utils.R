#' Function to get the setup from a bayesianOutput
#' @param x object of class mcmcSampler or smcSampler, or a list of them
#' @return the BayesianSetup (for a list of samplers, the one of the first)
#' @author Tankred Ott
#' @keywords internal
getSetup <- function(x) {
  classes <- class(x)
  if (any(c('mcmcSampler', 'smcSampler') %in% classes)) x$setup
  else if (any(c('mcmcSamplerList', 'smcSamplerList') %in% classes)) x[[1]]$setup
  else stop('Can not get setup from x')
}


#' Iterations recorded by an MCMC sampler
#' @param iterations number of iterations of this call
#' @param burnin number of iterations of this call that are not recorded
#' @param thin thinning interval
#' @param done number of iterations of previous calls (when a run is continued)
#' @return logical vector of length iterations; element k says whether iteration done + k is recorded. A continued run thus keeps the thinning of one long run.
#' @keywords internal
recordSchedule <- function(iterations, burnin = 0, thin = 1, done = 0){
  if(!isTRUE(thin > 0)) stop("thin must be a positive number", call. = FALSE)
  k <- seq_len(iterations)
  k > burnin & (done + k) %% thin == 0
}


#' Iteration labels of the recorded rows of an MCMC run
#' @param mcmcSampler the sampler after the run
#' @param settings settings of the run
#' @param restart whether the run continued a previous run
#' @param prev iteration labels of the previous run, c(start, end, thin) or NA; NULL for objects of older versions
#' @return c(start, end, thin) of the recorded rows, used as coda time attributes by \code{\link{getSample}} (#194), or NA if the recorded iterations are not equally spaced or not known (objects of older versions). Iterations count generations for the DE family (generation 1 is the start population) and iterations per walker for Twalk; the start value of a Metropolis run is iteration 0.
#' @keywords internal
recordingLabels <- function(mcmcSampler, settings, restart = FALSE, prev = NULL){
  if(settings$sampler %in% c("DE", "DEzs", "DREAM", "DREAMzs")){
    nPop <- length(mcmcSampler$chain)
    n <- ceiling(settings$iterations / nPop)
    done <- mcmcSampler$generationsDone - n
    k <- which(recordSchedule(n, settings$burnin / nPop, settings$thin, done))
    new <- if(restart) done + k else c(if(settings$burnin == 0) 1, k[k > 1])
  } else if(settings$sampler == "Twalk"){
    n <- floor(settings$iterations / 2)
    new <- mcmcSampler$iterationsDone - n + which(recordSchedule(n, settings$burnin, settings$thin))
  } else {
    n <- settings$iterations
    done <- mcmcSampler$iterationsDone - n
    new <- c(if(!restart && settings$burnin == 0) 0, done + which(recordSchedule(n, settings$burnin, settings$thin, done)))
  }
  if(restart && (length(prev) != 3 || anyNA(prev))) return(NA)
  thin <- if(restart) prev[[3]] else settings$thin
  labels <- c(if(restart) prev[[2]], new)
  if(!length(labels) || anyNA(labels) || any(diff(labels) != thin)) return(NA)
  c(start = if(restart) prev[[1]] else labels[1], end = labels[length(labels)], thin = thin)
}


#' Function to calculate the metropolis ratio
#' @author Florian Hartig
#' @param LP2 log posterior of the proposal
#' @param LP1 log posterior of the current position
#' @param tempering value for tempering
#' @return acceptance probability min(1, exp((LP2 - LP1) / tempering)); -Inf if LP2 - LP1 is NA
#' @keywords internal
metropolisRatio <- function(LP2, LP1, tempering = 1){
  # this catches two -Inf cases / I wonder if we should throw a warning in this case
  if( is.na(LP2 - LP1)) out = -Inf
  else out =   min(exp( (LP2 - LP1) / tempering), 1)
  return(out)
} 


#' Calculate a grid layout for a number of plot panels
#' 
#' @description Calculates the number of rows and columns of a nearly square grid of plot panels that holds a given number of panels, for use in par(mfrow = ...).
#' 
#' @author Florian Hartig
#' @param x the desired number of panels
#' @return a vector c(rows, columns), e.g. c(2, 3) for 5 panels
#' @seealso \code{\link[graphics]{par}}
#' @family plots
#' @examples
#' getPanels(5)
#' 
#' oldPar <- par(mfrow = getPanels(5))
#' for (i in 1:5) plot(rnorm(10), main = i)
#' par(oldPar)
#' @export
getPanels <- function(x){
  if (x <= 0) stop("number can't be < 1")
  
  lower = floor(sqrt(x))
  upper = ceiling(sqrt(x))
  
  if (lower == upper) return(c(lower, lower))
  else{
    if (lower * upper >= x) return(c(lower, upper))
    else return(c(upper, upper))    
  }
}  

#' Gets n equally spaced samples (rows) from a matrix or vector
#' @author Tankred Ott
#' @param x matrix or vector
#' @param numSamples number of samples (rows) to be drawn
#' @param nChains number of chains of equal length whose rows alternate in x. With several chains, the samples are taken from the chains in turn, so that the numbers per chain differ by at most one
#' @return matrix (or vector) with numSamples equally spaced rows (elements) of x
#' @keywords internal
sampleEquallySpaced <- function(x, numSamples, nChains = 1) {
  # wrong input: x is neither vector nor matrix
  if (!is.matrix(x) && !is.vector(x)) {
    stop("Expected matrix or vector for x!")
  }
  # wrong input: numSamples is not single numeric value
  if (!is.vector(numSamples) || !is.numeric(numSamples) || length(numSamples) > 1) {
    stop("Expected a single numeric value for numSamples!")
  }
  
  len = 0
  if (is.matrix(x)) {
    len = nrow(x)
  } else {
    len = length(x)
  }
  
  if (len == 1) {
    return(x)
  }
  
  # wrong input: numSamples > total number of samples
  if (numSamples > len) {
    numSamples = len
    warning("numSamples is greater than the total number of samples! All samples were selected.")
  # wrong input: numsaples 0 or negative
  } else if (numSamples < 1) { 
    numSamples = 1;
    warning("numSamples is less than 1! Only the first sample was selected.")
  }
  
  sel <- seq(1, len, len = numSamples) 
  if (nChains > 1) { # equal spacing over all rows could leave out chains
    s <- seq_along(sel) - 1
    sel <- (s * (len / nChains)) %/% length(sel) * nChains + s %% nChains + 1
  }
  if (is.matrix(x)) {
    out <- x[sel, , drop=F]
  } else {
    out <- x[sel]
  }
  
  return(out)
}

#' Checks if thin is consistent with nTotalSamples samples and if not corrects it
#' @author Tankred Ott
#' @param nTotalSamples total number of rows/samples 
#' @param thin thinning parameter
#' @param nAuto number of samples used for thin = "auto", which keeps about 5000 of them
#' @return the corrected thinning interval
# #' @export
#' @keywords internal
correctThin <- function(nTotalSamples, thin, nAuto = nTotalSamples) {
  if (identical(thin, "auto")){
    thin = max(floor(nAuto / 5000), 1)
  } else if (is.character(thin)) {
    stop("thin must be \"auto\" or a number")
  } else if (is.null(thin) || thin == F || thin < 1 || is.nan(thin)) {
    thin = 1
  } else {
    thin = floor(thin) # integer interval, so that coda time attributes are integers
    if (thin > nTotalSamples) {
      warning("thin is greater than the total number of samples! Only the first sample/row was selected.")
      thin = nTotalSamples
    }
  }
  
  return(thin)
}

# fixes #329: a run in which no recorded sample has a finite posterior (e.g. a likelihood that returns NaN everywhere)
# returned a chain of -Inf without a warning. No error, because it can happen by chance in short runs; chain: matrix (Metropolis) or list of matrices with column "LP"
checkFinitePosterior <- function(chain){
  lp <- if (is.matrix(chain)) chain[, "LP"] else unlist(lapply(chain, function(x) x[, "LP"]))
  if(length(lp) > 0 && !any(is.finite(lp))) warning(if (!is.null(progressChain$chain)) paste0("Chain ", progressChain$chain[1], " of ", progressChain$chain[2], ": "), "The posterior density was not finite for any recorded sample, so the sample is not from the posterior. Run more iterations, check that the likelihood returns finite values for parameters inside the prior, or choose other start values.", call. = FALSE)
  else if (is.list(chain)) {
    stuck <- sum(vapply(chain, function(x) isTRUE(x[nrow(x), "LP"] == -Inf), TRUE))
    if (stuck > 0) warning(stuck, " of ", length(chain), " internal chains ended at a point with zero posterior density (log posterior -Inf), usually their start value, so the sample is not from the posterior. Give start values with a finite posterior (setting startValue) or, except for Twalk, more internal chains; DEzs and DREAMzs are less sensitive to this than DE and DREAM.", call. = FALSE)
  }
}


# Start values that a sampler has drawn from the prior itself: rows with log posterior -Inf or NA, which a chain may never leave,
# are drawn again, at most 100 times. X: matrix with one row per start value; eval: their densities (returnAll = TRUE)
redrawStart <- function(X, eval, setup){
  for(i in 1:100){
    bad <- which(is.na(eval[, 1]) | eval[, 1] == -Inf)
    if(!length(bad)) break
    X[bad, ] <- setup$prior$sampler(length(bad))
    eval[bad, ] <- setup$posterior$density(X[bad, , drop = length(bad) == 1], returnAll = TRUE) # a single row as a vector, as in Metropolis
  }
  list(X = X, eval = eval)
}


# messages shown only once per R session, e.g. about the default start = "autoburnin" of getSample() (#328)
messagesShown <- new.env()
messageOnce <- function(id, ...){
  if (is.null(messagesShown[[id]])) {
    messagesShown[[id]] <- TRUE
    message(...)
  }
}


# Tables of runMCMC settings for the help pages (#341, defaults are read from applySettingsDefault() so that they cannot drift).
# samplers: sampler names, one column each (column header: the name, or the element name if given);
# rows: named character vector, setting -> description; "blockUpdate$groupStart" or "blockUpdate$1" selects an element of a list setting
# (shown as groupStart and blockUpdate).
# Returns a markdown table; "-" marks a setting that the sampler does not have.
docSettingsTable <- function(samplers, rows){
  header <- if (is.null(names(samplers))) samplers else names(samplers)
  cell <- function(sampler, setting){
    x <- applySettingsDefault(sampler = sampler)
    for (s in strsplit(setting, "$", fixed = TRUE)[[1]]) {
      if (grepl("^[0-9]+$", s)) s <- as.integer(s) else if (!s %in% names(x)) return("-")
      x <- x[[s]]
    }
    if (is.null(x)) "NULL" else paste(deparse(x), collapse = "")
  }
  lines <- sapply(names(rows), function(setting) paste("|", paste0("`", sub("^.*\\$", "", sub("\\$[0-9]+$", "", setting)), "`"), "|",
                                                       paste(sapply(samplers, cell, setting = setting), collapse = " | "), "|", rows[[setting]], "|"))
  paste(c("", paste("| Setting |", paste(header, collapse = " | "), "| Meaning |"),
          paste0("|", paste(rep(":--", length(samplers) + 2), collapse = "|"), "|"), lines, ""), collapse = "\n")
}
