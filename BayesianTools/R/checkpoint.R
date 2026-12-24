# Checkpoint file of runMCMC() (#284): a log of all likelihood evaluations. The first record is the random number
# state at the start; each further record is one call of the likelihood (parameters, value, and the random number
# state if the likelihood changed it). A rerun of the same call starts from the stored state and takes the values
# from the file until they are used up. It thus repeats the interrupted run exactly, without changes in the samplers.

runCheckpointed <- function(x, sampler, settings, file){
  if(!is.character(file) || length(file) != 1 || is.na(file) || file == "" || dir.exists(file)) stop("checkpoint must be a file name")
  if(!dir.exists(dirname(file))) stop("checkpoint: the folder ", dirname(file), " does not exist")
  file <- file.path(normalizePath(dirname(file)), basename(file)) # the likelihood may call setwd()
  if(inherits(x, "bayesianOutput")) x <- renewCluster(x) # needs the original likelihood

  log <- if(file.exists(file)) readCheckpoint(file)
  if(length(log)){
    checkCheckpoint(log, (if(inherits(x, "BayesianSetup")) x else getSetup(x))$likelihood$density, file)
    previous <- if(inherits(x, "mcmcSamplerList")) x[[1]]$settings else x$settings # NULL for a BayesianSetup
    if(!isFALSE(c(settings$message, previous$message)[1])) message("BayesianTools: ", sum(lengths(lapply(log, `[[`, "value"))), " likelihood evaluations are read from the checkpoint file ", file)
  }
  if(!is.null(log)) assign(".Random.seed", attr(log, "seed"), envir = globalenv())
  else if(!exists(".Random.seed", envir = globalenv())) stats::runif(1) # creates the random number state
  con <- openCheckpoint(file, get(".Random.seed", envir = globalenv()), log)
  on.exit({
    if(!is.null(con)) close(con)
    log <- NULL # SMC with an earlier run as initialParticles keeps this environment in the output
  })
  size <- file.size(file)
  n <- 0 # calls of the likelihood in this run

  logged <- function(density) function(x, ...){
    if(n < length(log)){
      record <- log[[n + 1]]
      # n is not raised before the error, so that the next call stops as well if the error is caught (try() around optimize)
      if(!identical(record$x, x) && !isTRUE(all.equal(record$x, x))) stop("the run differs from the one in the checkpoint file ", file, ". Rerun the same script with the same settings and package versions, or use a new file.", call. = FALSE)
      n <<- n + 1
      if(!is.null(record$seed)) assign(".Random.seed", record$seed, envir = globalenv())
      return(record$value)
    }
    before <- get(".Random.seed", envir = globalenv())
    value <- density(x, ...)
    after <- get(".Random.seed", envir = globalenv())
    if(!is.null(con)) tryCatch(size <<- writeRecord(list(x = x, value = value, seed = if(!identical(before, after)) after), con, file, size), error = function(e){
      warning("runMCMC continues without checkpoint, because writing to ", file, " failed: ", conditionMessage(e), call. = FALSE)
      try(close(con), silent = TRUE)
      con <<- NULL
    })
    value
  }

  x <- changeLikelihood(x, function(likelihood){
    original <- likelihood
    likelihood$density <- logged(original$density)
    likelihood$original <- original
    likelihood
  })
  changeLikelihood(runMCMC(x, sampler = sampler, settings = settings), function(likelihood) likelihood$original)
}


# applies f to the likelihood of a BayesianSetup, or of the setup(s) in the output of runMCMC()
changeLikelihood <- function(x, f){
  if(inherits(x, "BayesianSetup")){
    x$likelihood <- f(x$likelihood)
    x$posterior <- createPosterior(x$prior, x$likelihood)
  } else if(inherits(x, c("mcmcSamplerList", "smcSamplerList"))) x[] <- lapply(x, changeLikelihood, f)
  else x$setup <- changeLikelihood(x$setup, f)
  x
}


# R does not report all write errors (e.g. disk full), so the size of the file is checked; returns the new size
writeRecord <- function(record, con, file, size){
  bytes <- serialize(record, NULL)
  writeBin(bytes, con)
  flush(con)
  size <- size + length(bytes)
  if(!isTRUE(file.size(file) == size)) stop("the record is not complete")
  size
}


# writes the complete records again (a crash can leave an incomplete last one) and opens the file for appending;
# the old file is only replaced when the new one is complete
openCheckpoint <- function(file, seed, log){
  tmp <- paste0(file, ".tmp")
  con <- file(tmp, "wb")
  size <- 0
  for(record in c(list(list(BayesianToolsCheckpoint = 1, seed = seed)), log)){
    bytes <- serialize(record, NULL)
    writeBin(bytes, con)
    size <- size + length(bytes)
  }
  close(con)
  if(!isTRUE(file.size(tmp) == size) || !file.rename(tmp, file)){
    unlink(tmp)
    stop("the checkpoint file ", file, " can not be written")
  }
  file(file, "ab")
}


# list of the complete records, with the random number state at the start as attribute
readCheckpoint <- function(file){
  con <- file(file, "rb")
  on.exit(close(con))
  read <- function() tryCatch(unserialize(con), error = function(e) NULL)
  header <- read()
  if(!is.list(header) || is.null(header$BayesianToolsCheckpoint)) stop("the file ", file, " exists, but is not a checkpoint file of runMCMC; give a new file name")
  log <- list()
  while(!is.null(record <- read())) log[[length(log) + 1]] <- record
  attr(log, "seed") <- header$seed
  log
}


# the parameters of the run do not show that the model or the data were changed, so one or two logged values are
# calculated again; skipped for likelihoods that draw random numbers
checkCheckpoint <- function(log, density, file){
  for(record in rev(log)) if(any(is.finite(record$value))) break
  ok <- utils::head(which(is.finite(record$value)), 2)
  if(!length(ok) || !is.null(record$seed)) return()
  x <- if(is.matrix(record$x)) record$x[ok, , drop = FALSE] else record$x # two rows, so that a cluster is used as in the run
  same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = 1e-10))
  value <- density(x)
  if(!same(value, record$value[ok]) && same(value, density(x))) stop("the likelihood gives other values than in the checkpoint file ", file, ". Was the model or the data changed? Use a new file for a new run.", call. = FALSE)
}
