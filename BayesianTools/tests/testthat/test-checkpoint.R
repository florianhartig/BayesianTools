context("checkpoint file of runMCMC (#284)")

set.seed(1)
calls <- 0
stopAt <- Inf
# calls runMCMC() with a likelihood that "crashes" at call stopAt; an interrupt is not caught by the likelihood object
ll <- function(x){
  calls <<- calls + 1
  if(calls >= stopAt) signalCondition(structure(list(message = "crash"), class = c("crash", "condition")))
  sum(dnorm(x, c(0, 1), log = TRUE))
}
bs <- createBayesianSetup(ll, lower = rep(-10, 2), upper = rep(10, 2))
run <- function(..., crash = Inf){
  calls <<- 0
  stopAt <<- crash
  tryCatch(runMCMC(...), crash = function(e) "crashed")
}
samples <- function(x) getSample(x, start = 1)

for(sampler in getPossibleSamplerTypes()$BTname){
  test_that(paste(sampler, ": an interrupted run is resumed exactly"), {
    if(!sampler %in% c("DEzs", "SMC")) skip_on_cran() # time
    settings <- if(sampler == "SMC") list(initialParticles = 40, resamplingSteps = 1, message = FALSE) else
      list(iterations = 300, burnin = 60, thin = 3, nrChains = 2, optimize = TRUE, adaptationNotBefore = 100, adaptationInterval = 50)[
        c("iterations", "burnin", "thin", "nrChains", if(sampler %in% c("AM", "DR", "DRAM", "Metropolis")) c("optimize", "adaptationNotBefore", "adaptationInterval"))]
    settings$message <- FALSE
    set.seed(2)
    full <- run(bs, sampler, settings)
    n <- calls
    nextNumber <- runif(1)

    file <- tempfile()
    set.seed(2)
    expect_identical(run(bs, sampler, settings, checkpoint = file, crash = 130), "crashed")
    writeBin(readBin(file, "raw", 1e7)[seq_len(file.size(file) - 20)], file) # incomplete last record
    set.seed(3) # the random number state comes from the file
    expect_identical(run(bs, sampler, settings, checkpoint = file, crash = 100), "crashed")
    out <- run(bs, sampler, settings, checkpoint = file)
    expect_identical(samples(out), samples(full))
    expect_identical(runif(1), nextNumber)
    expect_lt(calls, n - 150)

    # the finished run is read from the file (one or two evaluations to check the likelihood);
    # the output has the original likelihood
    out <- run(bs, sampler, settings, checkpoint = file)
    expect_identical(samples(out), samples(full))
    expect_lte(calls, 2)
    setup <- if(inherits(out, "mcmcSamplerList")) out[[2]]$setup else out$setup
    expect_identical(setup$likelihood, bs$likelihood)
    unlink(file)
  })
}

test_that("a continued run can be resumed, also for a list of chains", {
  for(nrChains in 1:2){
    first <- run(bs, "DEzs", list(iterations = 300, nrChains = nrChains, message = FALSE))
    set.seed(2)
    full <- run(first)
    file <- tempfile()
    set.seed(2)
    expect_identical(run(first, checkpoint = file, crash = 100), "crashed")
    expect_identical(samples(run(first, checkpoint = file)), samples(full))
    unlink(file)
  }
})

test_that("a likelihood that draws random numbers is resumed exactly", {
  noisy <- createBayesianSetup(function(x) ll(x) + rnorm(1, sd = 0.1), lower = rep(-10, 2), upper = rep(10, 2))
  settings <- list(iterations = 300, message = FALSE)
  set.seed(2)
  full <- run(noisy, "DEzs", settings)
  file <- tempfile()
  set.seed(2)
  expect_identical(run(noisy, "DEzs", settings, checkpoint = file, crash = 100), "crashed")
  expect_identical(samples(run(noisy, "DEzs", settings, checkpoint = file)), samples(full))
  unlink(file)
})

test_that("a parallel run is resumed exactly", {
  skip_on_cran()
  bsP <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 2), upper = rep(10, 2), parallel = 2,
                             parallelOptions = list(variables = NULL, packages = NULL, dlls = NULL))
  on.exit(stopParallel(bsP))
  settings <- list(iterations = 300, message = FALSE)
  file <- tempfile()
  set.seed(2)
  full <- runMCMC(bsP, "DEzs", settings, checkpoint = file)
  writeBin(readBin(file, "raw", 1e7)[seq_len(file.size(file) / 2)], file)
  expect_identical(samples(runMCMC(bsP, "DEzs", settings, checkpoint = file)), samples(full))
  # continuing with a stopped cluster creates a new one (#199)
  stopParallel(bsP)
  unlink(file)
  expect_message(out <- runMCMC(full, checkpoint = file), "creating a new one")
  bsP <- out$setup
  expect_equal(nrow(samples(out)), 2 * nrow(samples(full)))
  unlink(file)
})

test_that("changed settings, likelihood or a foreign file stop, and the file is kept", {
  settings <- list(iterations = 300, message = FALSE)
  file <- tempfile()
  set.seed(2)
  run(bs, "DEzs", settings, checkpoint = file)
  content <- tools::md5sum(file)
  expect_error(run(bs, "DEzs", c(settings, pSnooker = 0.9), checkpoint = file), "the run differs")
  other <- createBayesianSetup(function(x) sum(dnorm(x, 3, log = TRUE)), lower = rep(-10, 2), upper = rep(10, 2))
  expect_error(run(other, "DEzs", settings, checkpoint = file), "was the model or the data changed", ignore.case = TRUE)
  expect_identical(tools::md5sum(file), content)
  writeLines("some text", file)
  expect_error(run(bs, "DEzs", settings, checkpoint = file), "not a checkpoint file")
  expect_identical(readLines(file), "some text")
  expect_error(run(bs, "DEzs", settings, checkpoint = TRUE), "file name")
  expect_error(run(bs, "DEzs", settings, checkpoint = tempdir()), "file name")
  expect_error(run(bs, "DEzs", settings, checkpoint = file.path(tempdir(), "missing", "file")), "does not exist")
  unlink(file)
})

test_that("changed start values stop also during the optimization of the Metropolis samplers", {
  settings <- list(iterations = 300, message = FALSE)
  file <- tempfile()
  expect_identical(run(bs, "Metropolis", settings, checkpoint = file, crash = 2), "crashed") # one record, so that the first comparison has to stop the run
  capture.output(expect_error(run(bs, "Metropolis", c(settings, list(startValue = c(3, 3))), checkpoint = file), "the run differs"), type = "message")
  unlink(file)
})

test_that("likelihoods that return a 1x1 matrix or change the working directory can be resumed", {
  oldwd <- getwd()
  dir <- tempfile()
  dir.create(dir)
  on.exit(setwd(oldwd))
  setwd(tempdir())
  setup <- createBayesianSetup(function(x){ ll(x); setwd(dir); -0.5 * t(x) %*% x }, lower = rep(-10, 2), upper = rep(10, 2))
  settings <- list(iterations = 300, message = FALSE)
  expect_identical(run(setup, "DEzs", settings, checkpoint = "relative.ckpt", crash = 100), "crashed")
  setwd(tempdir())
  suppressMessages(expect_message(run(setup, "DEzs", list(iterations = 300), checkpoint = "relative.ckpt"), "likelihood evaluations are read"))
  expect_false(file.exists(file.path(dir, "relative.ckpt")))
  unlink(file.path(tempdir(), "relative.ckpt"))
})

test_that("a write error gives a warning and the run goes on", {
  settings <- list(iterations = 300, message = FALSE)
  file <- tempfile()
  set.seed(2)
  full <- run(bs, "DEzs", settings)
  set.seed(2)
  original <- writeRecord
  failAt <- 100
  local_mocked_bindings(writeRecord = function(...) if(calls == failAt) stop("disk full") else original(...), .package = "BayesianTools")
  expect_warning(out <- run(bs, "DEzs", settings, checkpoint = file), "continues without checkpoint")
  expect_identical(samples(out), samples(full))
  failAt <- Inf
  expect_length(unlist(lapply(readCheckpoint(file), `[[`, "value")), 99)
  con <- file(file, "ab") # the file has another size than expected
  expect_error(original(list(1), con, file, 0), "not complete")
  close(con)
  unlink(file)
})

test_that("createPosterior() evaluates its arguments at once, so that the output does not keep the log", {
  likelihood <- createLikelihood(function(x) 1)
  posterior <- createPosterior(createUniformPrior(0, 1), likelihood)
  likelihood <- createLikelihood(function(x) 2)
  expect_equal(posterior$density(0.5), 1)
})
