context("checkpoint file of runMCMC (#284)")

set.seed(1)
# likelihood that "crashes" at call checkpointStop, soon after a save (30 calls before). The file contains a copy of the
# likelihood, so the counters are options; the condition is not caught by the likelihood object
ll <- function(x){
  n <- getOption("checkpointCalls") + 1
  options(checkpointCalls = n)
  if(n == getOption("checkpointStop") - 30) assign("lastSave", NULL, envir = utils::getFromNamespace("checkpointRun", "BayesianTools")) # save at the next iteration
  if(n >= getOption("checkpointStop")) signalCondition(structure(list(message = "crash"), class = c("crash", "condition")))
  sum(stats::dnorm(x, c(0, 1), log = TRUE))
}
environment(ll) <- globalenv() # small files
calls <- function() getOption("checkpointCalls")
run <- function(..., crash = Inf){
  options(checkpointCalls = 0, checkpointStop = crash)
  tryCatch(suppressMessages(runMCMC(...)), crash = function(e) "crashed")
}
bs <- createBayesianSetup(ll, lower = rep(-10, 2), upper = rep(10, 2))
samples <- function(x) getSample(x, start = 1)
quiet <- list(iterations = 300, message = FALSE)

for(sampler in getPossibleSamplerTypes()$BTname){
  test_that(paste(sampler, ": an interrupted run is resumed exactly"), {
    if(!sampler %in% c("DEzs", "SMC")) skip_on_cran() # time
    settings <- if(sampler == "SMC") list(initialParticles = 40, resamplingSteps = 1, lastMutateSteps = 1, nrChains = 2) else
      list(iterations = 300, burnin = 60, thin = 3, nrChains = 2)
    if(sampler %in% c("AM", "DR", "DRAM", "Metropolis")) settings <- c(settings, adaptationNotBefore = 100, adaptationInterval = 50)
    if(sampler %in% c("DREAM", "DREAMzs")) settings$pCRupdate <- TRUE
    if(sampler %in% c("DE", "DEzs")) settings$blockUpdate <- list("correlation", h = 0.5, groupStart = 40, groupIntervall = 20)
    settings$message <- FALSE
    set.seed(2)
    full <- run(bs, sampler, settings)
    n <- calls()
    nextNumber <- runif(1)

    file <- tempfile()
    set.seed(2)
    expect_identical(run(bs, sampler, settings, checkpoint = list(file = file, interval = if(sampler == "SMC") 0 else 5), crash = round(0.4 * n)), "crashed")
    set.seed(3) # the random number state comes from the file
    expect_identical(run(file, crash = round(0.3 * n)), "crashed") # in the second chain
    expect_length(readRDS(file)$chains, 1)
    out <- run(file)
    expect_identical(samples(out), samples(full))
    expect_identical(runif(1), nextNumber)
    expect_lt(calls(), 0.5 * n)

    # the file of the finished run returns the output
    expect_message(out <- runMCMC(file), "is finished")
    expect_identical(samples(out), samples(full))
    expect_length(ls(checkpointRun), 0)
    unlink(file)
  })
}

test_that("a continued run can be resumed, also for a list of chains", {
  for(nrChains in 1:2) for(sampler in c("DEzs", "Metropolis")){
    first <- run(bs, sampler, c(quiet, nrChains = nrChains))
    set.seed(2)
    full <- run(first)
    file <- tempfile()
    set.seed(2)
    expect_identical(run(first, checkpoint = file, crash = 250 * nrChains), "crashed")
    out <- run(file)
    expect_identical(samples(out), samples(full))
    expect_identical(out[[1]]$info$burnin, full[[1]]$info$burnin)
    unlink(file)
  }
})

test_that("a resumed run uses the start values and Z that the interrupted run has drawn with a function", {
  for(sampler in c("Metropolis", "DEzs", "Twalk")){
    settings <- c(quiet, nrChains = 2, startValue = function() bs$prior$sampler(if(sampler == "Metropolis") NULL else 3))
    if(sampler == "DEzs") settings$Z <- function() bs$prior$sampler(20)
    set.seed(2)
    full <- run(bs, sampler, settings)
    n <- calls()
    file <- tempfile()
    set.seed(2)
    expect_identical(run(bs, sampler, settings, checkpoint = file, crash = round(0.8 * n)), "crashed")
    set.seed(3)
    out <- run(file)
    expect_identical(samples(out), samples(full), info = sampler)
    for(i in 1:2) expect_identical(out[[i]]$settings[c("startValue", "Z")], full[[i]]$settings[c("startValue", "Z")], info = sampler)
    unlink(file)
  }
})

test_that("a continued run with a function as startValue, which is not used, can be resumed", {
  first <- run(bs, "Metropolis", quiet)
  settings <- c(quiet, startValue = function() bs$prior$sampler())
  set.seed(2)
  full <- run(first, settings = settings)
  file <- tempfile()
  set.seed(2)
  expect_identical(run(first, settings = settings, checkpoint = file, crash = 250), "crashed")
  expect_identical(samples(run(file)), samples(full))
  unlink(file)
})

test_that("a parallel run is resumed with a new cluster", {
  skip_on_cran()
  likelihood <- function(x) sum(stats::dnorm(x, log = TRUE))
  environment(likelihood) <- globalenv()
  bsP <- createBayesianSetup(likelihood, lower = rep(-10, 2), upper = rep(10, 2), parallel = 2,
                             parallelOptions = list(variables = NULL, packages = NULL, dlls = NULL))
  settings <- c(quiet, nrChains = 2)
  set.seed(2)
  full <- runMCMC(bsP, "DEzs", settings)
  file <- tempfile()
  iterations <- 0
  original <- saveState
  set.seed(2)
  with_mocked_bindings(expect_error(runMCMC(bsP, "DEzs", settings, checkpoint = list(file = file, interval = 100)), "crash"),
    saveState = function(iter, env = parent.frame()){ iterations <<- iterations + 1; if(iterations == 140) checkpointRun$lastSave <- NULL; original(iter, env); if(iterations == 150) stop("crash") }, .package = "BayesianTools")
  stopParallel(bsP)
  expect_message(out <- runMCMC(file), "creating a new one")
  expect_identical(samples(out), samples(full))
  expect_identical(out[[1]]$setup$likelihood$cl, out[[2]]$setup$likelihood$cl)
  stopParallel(out[[1]]$setup)
  unlink(file)

  # a continued run whose cluster was already stopped: the file contains the new cluster
  with_mocked_bindings(expect_error(suppressMessages(runMCMC(full, checkpoint = file)), "crash"),
    saveState = function(iter, env = parent.frame()){ original(iter, env); stop("crash") }, .package = "BayesianTools")
  cl <- readRDS(file)$x[[1]]$setup$likelihood$cl
  expect_false(identical(cl, bsP$likelihood$cl))
  stopParallel(list(likelihood = list(cl = cl)))
  unlink(file)
})

test_that("a missing object, changed data or another file stop the resumed run", {
  assign("checkpointData", 1, envir = globalenv())
  on.exit(suppressWarnings(rm("checkpointData", envir = globalenv())))
  likelihood <- function(x){ ll(x); sum(dnorm(x, checkpointData, log = TRUE)) }
  setup <- createBayesianSetup(likelihood, lower = rep(-10, 2), upper = rep(10, 2))
  for(sampler in c("DEzs", "Metropolis", "Twalk", "SMC")){
    settings <- if(sampler == "SMC") list(initialParticles = 40, message = FALSE) else quiet
    file <- tempfile()
    expect_identical(run(setup, sampler, settings, checkpoint = list(file = file, interval = if(sampler == "SMC") 0 else 5), crash = 100), "crashed")
    content <- tools::md5sum(file)
    assign("checkpointData", 2, envir = globalenv())
    expect_error(run(file), "gives other values")
    rm("checkpointData", envir = globalenv())
    capture.output(expect_error(run(file), "gives other values"))
    expect_identical(tools::md5sum(file), content)
    assign("checkpointData", 1, envir = globalenv())
    expect_s3_class(run(file), "bayesianOutput")
    unlink(file)
  }
  writeLines("some text", file)
  expect_error(runMCMC(file), "not a checkpoint file")
  unlink(file)
  expect_error(runMCMC(file), "does not exist")
})

test_that("a likelihood that draws random numbers is resumed exactly", {
  noisy <- createBayesianSetup(function(x) ll(x) + rnorm(1, sd = 0.1), lower = rep(-10, 2), upper = rep(10, 2))
  set.seed(2)
  full <- run(noisy, "DEzs", quiet)
  file <- tempfile()
  set.seed(2)
  expect_identical(run(noisy, "DEzs", quiet, checkpoint = file, crash = 100), "crashed")
  expect_identical(samples(run(file)), samples(full))
  unlink(file)
})

test_that("a missing object in the prior stops the resumed run", {
  assign("checkpointSd", 5, envir = globalenv())
  on.exit(suppressWarnings(rm("checkpointSd", envir = globalenv())))
  prior <- createPrior(function(x) sum(dnorm(x, 0, checkpointSd, log = TRUE)), lower = rep(-20, 2), upper = rep(20, 2), sampler = function() rnorm(2))
  file <- tempfile()
  expect_identical(run(createBayesianSetup(ll, prior), "DEzs", quiet, checkpoint = file, crash = 100), "crashed")
  rm("checkpointSd", envir = globalenv())
  suppressWarnings(expect_error(run(file), "the prior gives other values"))
  unlink(file)
})

test_that("runs that are started inside the run do not use its file", {
  skip_on_cran() # time
  # by the likelihood
  inner <- createBayesianSetup(function(y) dnorm(y, log = TRUE), lower = -5, upper = 5)
  nested <- function(x){
    if(abs(x[1]) > 0.5) return(ll(x)) # time
    innerFile <- tempfile() # an own file
    out <- runMCMC(inner, "Metropolis", list(iterations = 20, nrChains = 2, optimize = FALSE, message = FALSE), checkpoint = if(x[2] > 1) innerFile)
    unlink(innerFile)
    ll(x) + 0.1 * mean(getSample(out, start = 1))
  }
  # by a prior without sampler
  prior <- createPrior(function(x) sum(dnorm(x, 0, 3, log = TRUE)), lower = rep(-10, 2), upper = rep(10, 2))
  for(setup in list(createBayesianSetup(nested, lower = rep(-10, 2), upper = rep(10, 2)), createBayesianSetup(ll, prior))){
    settings <- list(iterations = 45, nrChains = 2, message = FALSE)
    fresh <- unserialize(serialize(setup, NULL)) # the sample of the prior is created again
    set.seed(2)
    full <- run(setup, "DEzs", settings)
    file <- tempfile()
    set.seed(2)
    expect_identical(run(fresh, "DEzs", settings, checkpoint = file, crash = 40), "crashed")
    expect_false(is.null(readRDS(file)$state$vars$logfitness_X)) # state of DEzs
    expect_identical(samples(run(file)), samples(full))
    unlink(file)
  }
})

test_that("checkpoint and interval are checked, and an existing file is not overwritten", {
  file <- tempfile()
  expect_error(runMCMC(bs, "DEzs", quiet, checkpoint = TRUE), "file name")
  expect_error(runMCMC(bs, "DEzs", quiet, checkpoint = tempdir()), "file name")
  expect_error(runMCMC(bs, "DEzs", quiet, checkpoint = list(interval = 5)), "file name")
  expect_error(runMCMC(bs, "DEzs", quiet, checkpoint = list(file = file, intervall = 5)), "file name")
  expect_error(runMCMC(bs, "DEzs", quiet, checkpoint = list(file = file, interval = -1)), "interval")
  expect_error(runMCMC(bs, "DEzs", quiet, checkpoint = file.path(tempdir(), "missing", "file")), "folder")

  # default interval: 5 minutes
  expect_identical(run(bs, "DEzs", quiet, checkpoint = file, crash = 200), "crashed")
  expect_equal(readRDS(file)$interval, 5)
  expect_gt(readRDS(file)$state$iter, 50)
  expect_error(run(bs, "DEzs", quiet, checkpoint = file), "exists already")
  expect_error(runMCMC(file, settings = quiet), "no other arguments")
  expect_error(runMCMC(file, sampler = "DEzs"), "no other arguments")
  content <- readRDS(file)
  content$version <- "0"
  saveRDS(content, file)
  expect_error(runMCMC(file), "started with BayesianTools 0")
  unlink(file)
})

test_that("a write error gives a warning, and the run goes on", {
  dir <- tempfile()
  dir.create(dir)
  file <- file.path(dir, "run.ckpt")
  set.seed(2)
  full <- run(bs, "DEzs", quiet)
  removeFolder <- createBayesianSetup(function(x){ if(calls() == 100){ unlink(dir, recursive = TRUE); checkpointRun$lastSave <- NULL }; ll(x) }, lower = rep(-10, 2), upper = rep(10, 2))
  set.seed(2)
  warnings <- capture_warnings(out <- run(removeFolder, "DEzs", quiet, checkpoint = file))
  expect_true(any(grepl("saving to the checkpoint file .* failed, the run goes on", warnings)))
  expect_identical(samples(out), samples(full))
})
