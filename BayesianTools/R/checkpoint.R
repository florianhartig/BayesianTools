# Checkpoint file of runMCMC() (#284): while a run with a checkpoint file is active, checkpointRun holds the call and the
# finished chains, and the samplers save their local variables at the start of an iteration (saveState). To resume, runMCMC()
# is called again with the stored arguments, and resumeState() puts the variables back just before the loop of the sampler.
checkpointRun <- new.env()


runCheckpointed <- function(x, sampler, settings, checkpoint){
  if(!is.list(checkpoint)) checkpoint <- list(file = checkpoint)
  if(is.null(checkpoint$interval)) checkpoint$interval <- 5
  file <- checkpoint$file
  if(length(setdiff(names(checkpoint), c("file", "interval"))) || !is.character(file) || length(file) != 1 || is.na(file) || file == "" || dir.exists(file)) stop("checkpoint must be a file name or a list with the elements file and interval")
  if(!is.numeric(checkpoint$interval) || length(checkpoint$interval) != 1 || !isTRUE(checkpoint$interval >= 0)) stop("checkpoint: interval must be a number of minutes")
  if(!dir.exists(dirname(file))) stop("checkpoint: the folder ", dirname(file), " does not exist")
  if(file.exists(file)) stop("the checkpoint file ", file, " exists already. To continue its run, use runMCMC(", encodeString(file, quote = "\""), "); for a new run, give another file name or delete the file")
  if(!exists(".Random.seed", envir = globalenv())) stats::runif(1) # creates the random number state
  if(inherits(x, "bayesianOutput")) x <- renewCluster(x) # so that the file contains the cluster that the finished chains use
  runSaved(list(x = x, sampler = sampler, settings = settings, interval = checkpoint$interval), file)
}


resumeCheckpointed <- function(file){
  if(length(file) != 1 || is.na(file) || !file.exists(file)) stop("the checkpoint file ", paste(file, collapse = ", "), " does not exist")
  run <- tryCatch(readRDS(file), error = function(e) NULL, warning = function(w) NULL)
  if(!is.list(run) || is.null(run$BayesianToolsCheckpoint)) stop(file, " is not a checkpoint file of runMCMC")
  if(!is.null(run$out)){
    message("BayesianTools: the run in ", file, " is finished; its output is returned")
    return(run$out)
  }
  version <- as.character(utils::packageVersion("BayesianTools"))
  if(!identical(run$version, version)) stop("the run in ", file, " was started with BayesianTools ", run$version, " and cannot be continued with version ", version, "; install that version to continue it")
  message("BayesianTools: continuing the run in ", file, ", saved at ", format(run$time, "%Y-%m-%d %H:%M:%S"))

  # the cluster of a parallel likelihood does not exist in a new R session (#199)
  getLikelihood <- function(x) (if(inherits(x, "BayesianSetup")) x else getSetup(x))$likelihood
  old <- getLikelihood(run$x)$cl
  run$x <- if(inherits(run$x, "BayesianSetup")) renewParallelSetup(run$x) else renewCluster(run$x)
  likelihood <- getLikelihood(run$x)
  if(!identical(likelihood$cl, old)) run$chains <- lapply(run$chains, function(chain){
    if(!identical(chain$setup$likelihood$cl, old)) return(chain)
    chain$setup$likelihood <- likelihood
    chain$setup$posterior <- createPosterior(chain$setup$prior, likelihood)
    chain
  })
  if(inherits(run$settings$initialParticles, "bayesianOutput")) run$settings$initialParticles <- renewCluster(run$settings$initialParticles)
  runSaved(run, file)
}


runSaved <- function(run, file){
  outer <- as.list(checkpointRun) # not empty if the likelihood of another run with a checkpoint file calls runMCMC()
  clear <- function() rm(list = ls(checkpointRun), envir = checkpointRun)
  on.exit({ clear(); list2env(outer, checkpointRun) })
  clear()
  list2env(run, checkpointRun)
  checkpointRun$frame <- environment()
  checkpointRun$likelihood <- (if(inherits(run$x, "BayesianSetup")) run$x else getSetup(run$x))$likelihood$density
  checkpointRun$file <- file.path(normalizePath(dirname(file)), basename(file)) # the likelihood may call setwd()
  checkpointRun$resuming <- checkpointRun$saved <- !is.null(run$state)
  out <- runMCMC(run$x, sampler = run$sampler, settings = run$settings)
  writeCheckpoint(list(out = out))
  out
}


# writes to a temporary file first, so that a crash while saving does not destroy the last state
writeCheckpoint <- function(content){
  tmp <- paste0(checkpointRun$file, ".tmp")
  tryCatch({
    saveRDS(c(list(BayesianToolsCheckpoint = 1, version = as.character(utils::packageVersion("BayesianTools")), time = Sys.time()), content), tmp, compress = FALSE)
    if(is.null(readRDS(tmp)$BayesianToolsCheckpoint) || !file.rename(tmp, checkpointRun$file)) stop("the file cannot be replaced") # R does not report all write errors
    checkpointRun$saved <- TRUE
  }, error = function(e){
    unlink(tmp)
    if(!checkpointRun$saved) stop("the checkpoint file ", checkpointRun$file, " cannot be written: ", conditionMessage(e), call. = FALSE)
    warning("runMCMC: saving to the checkpoint file ", checkpointRun$file, " failed, the run goes on: ", conditionMessage(e), call. = FALSE, immediate. = TRUE)
  })
  checkpointRun$lastSave <- proc.time()[[3]]
}


# called by the samplers at the start of iteration iter; saves the variables of the sampler if the interval is over.
# Functions and the setup are not saved, because resuming creates them again (with a new cluster if needed)
saveState <- function(iter = NULL, env = parent.frame()){
  if(is.null(checkpointRun$file)) return(invisible())
  if(!is.null(checkpointRun$lastSave) && proc.time()[[3]] - checkpointRun$lastSave < 60 * checkpointRun$interval) return(invisible())
  if(!isCheckpointed(env)) return(invisible())
  vars <- as.list(env, all.names = TRUE)
  vars <- vars[!vapply(vars, is.function, NA) & !names(vars) %in% c("setup", "bayesianSetup")]
  if(!is.null(vars$mcmcSampler)) vars$mcmcSampler$setup <- NULL
  elapsed <- if(is.function(env$progress)) proc.time()[[3]] - environment(env$progress)$start
  checkpointRun$state <- list(vars = vars, iter = iter, seed = get(".Random.seed", envir = globalenv()), elapsed = elapsed)
  writeCheckpoint(mget(c("x", "sampler", "settings", "interval", "chains", "state"), envir = checkpointRun, ifnotfound = list(NULL)))
}


# called by the samplers just before the loop; returns the iteration at which the loop starts
resumeState <- function(iter = NULL, env = parent.frame()){
  if(!isTRUE(checkpointRun$resuming) || !isCheckpointed(env)) return(iter)
  checkpointRun$resuming <- FALSE
  state <- checkpointRun$state
  setup <- if(is.null(env$mcmcSampler)) env$setup else env$mcmcSampler$setup
  list2env(state$vars, env)
  if(!is.null(env$mcmcSampler)) env$mcmcSampler$setup <- setup
  if(is.function(env$progress) && !is.null(state$elapsed)) environment(env$progress)$start <- proc.time()[[3]] - state$elapsed
  checkSavedValues(setup, env)
  assign(".Random.seed", state$seed, envir = globalenv())
  state$iter
}


# The prior and likelihood functions are saved, but not the packages and global variables they use. Without this check, their
# errors would be set to -Inf, and the run would go on with wrong results
checkSavedValues <- function(setup, env){
  if(!is.null(env$mcmcSampler)) saved <- list(rbind(env$mcmcSampler$current), rbind(env$mcmcSampler$currentEval))
  else if(!is.null(env$particles)) saved <- list(env$particles, env$post)
  else if(!is.null(env$X)) saved <- list(env$X, env$logfitness_X)
  else saved <- list(rbind(env$x, env$x2), rbind(env$Eval, env$Eval2)) # Twalk
  rows <- utils::head(which(is.finite(saved[[2]][, 2])), 2)
  if(!length(rows)){
    message("BayesianTools: the prior and the likelihood cannot be compared with the checkpoint file, because all saved likelihood values are -Inf")
    return(invisible())
  }
  x <- if(length(rows) == 1) saved[[1]][rows, ] else saved[[1]][rows, , drop = FALSE]
  same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = 1e-10))
  check <- function(density, column){
    value <- density(x)
    if(same(value, saved[[2]][rows, column])) return(invisible())
    if(all(is.finite(value)) && !same(value, density(x))) return(invisible()) # draws random numbers
    stop("the ", c("likelihood", "prior")[column - 1], " gives other values than in the checkpoint file. Load the packages and create the data and functions that it uses, as in the original script, before calling runMCMC(", encodeString(checkpointRun$file, quote = "\""), ").", call. = FALSE)
  }
  check(setup$prior$density, 3)
  check(setup$likelihood$density, 2)
}


# start values or Z matrix that the interrupted run has drawn with a function; the samplers store them in their settings
savedSetting <- function(name){
  vars <- checkpointRun$state$vars
  (if(is.null(vars$mcmcSampler)) vars$settings else vars$mcmcSampler$settings)[[name]]
}


# TRUE if env is the frame of runMCMC() or of the sampler of the run with the checkpoint file, and not of another run that is
# started inside it (by the likelihood, or by a prior without sampler, which uses smcSampler())
isCheckpointed <- function(env){
  if(is.null(checkpointRun$file)) return(FALSE)
  frames <- sys.frames()
  position <- function(e) which(vapply(frames, identical, NA, e))[1]
  between <- seq_len(position(env) - 1)
  all(vapply(between[between > position(checkpointRun$frame)], function(i) identical(sys.function(i), runMCMC) || identical(sys.function(i), do.call), NA))
}


# a finished chain of a run with nrChains > 1; the next chain saves its first iteration
saveChains <- function(out, env = parent.frame()){
  if(!isCheckpointed(env)) return(invisible())
  checkpointRun$chains <- out
  checkpointRun$lastSave <- NULL
}
