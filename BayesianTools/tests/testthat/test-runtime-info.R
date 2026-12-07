context("runtime and sessionInfo are stored in info (#152)")

set.seed(1)
bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 2), upper = rep(10, 2))

samplers <- c("Metropolis", "DE", "DEzs", "DREAM", "DREAMzs", "Twalk")

for(sampler in samplers){
  test_that(paste(sampler, ": runtime of a new run starts at 0, a continued run adds to it"), {
    out <- runMCMC(bs, sampler = sampler, settings = list(iterations = 300, message = FALSE))
    expect_false(any(c("runtime", "sessionInfo") %in% names(out$settings)))
    expect_true(out$info$runtime[3] >= 0)
    expect_s3_class(out$info$sessionInfo, "sessionInfo")

    out$info$runtime[3] <- 1000
    fresh <- runMCMC(bs, sampler = sampler, settings = c(out$settings, runtime = 1000)) # runtime as in objects of older versions
    expect_lt(fresh$info$runtime[3], 1000)
    expect_false("runtime" %in% names(fresh$settings))

    cont <- runMCMC(out)
    expect_gte(cont$info$runtime[3], 1000)
    expect_output(summary(cont), "Runtime")
  })
}

test_that("objects of older versions with runtime in settings: summary and continuing a run", {
  old <- runMCMC(bs, sampler = "DEzs", settings = list(iterations = 300, message = FALSE))
  old$settings$runtime <- old$info$runtime
  old$settings$runtime[3] <- 1000
  old$settings$sessionInfo <- old$info$sessionInfo
  old$info <- NULL
  expect_output(summary(old), "Runtime:  1000")
  cont <- runMCMC(old)
  expect_gte(cont$info$runtime[3], 1000)
  expect_false(any(c("runtime", "sessionInfo") %in% names(cont$settings)))
})

test_that("mcmcSamplerList: summary sums the runtimes of the chains", {
  out <- runMCMC(bs, sampler = "DEzs", settings = list(iterations = 300, nrChains = 2, message = FALSE))
  out[[1]]$info$runtime[3] <- 1000
  out[[2]]$info$runtime[3] <- 2000
  expect_output(summary(out), "Runtime:  3000")
  cont <- runMCMC(out)
  expect_gte(cont[[2]]$info$runtime[3], 2000)
})

test_that("samplers not created by runMCMC: summary skips the runtime", {
  m <- sampleMetropolis(Metropolis(bs), iterations = 300)
  class(m) <- c("mcmcSampler", "bayesianOutput")
  expect_false(any(grepl("Runtime", capture.output(summary(m)))))
  expect_false(any(grepl("Runtime", capture.output(summary(createMcmcSamplerList(list(m, m)))))))
})

test_that("SMC: runtime is added to the existing info", {
  out <- runMCMC(bs, sampler = "SMC", settings = list(initialParticles = 100, resamplingSteps = 2, message = FALSE))
  expect_true(out$info$runtime[3] >= 0)
  expect_false(is.null(out$info$survivingParticles))
  expect_output(summary(out))
  outS <- smcSampler(bs, initialParticles = 100, resamplingSteps = 2)
  expect_output(summary(outS))
})
