context("Test runMCMC interface")

set.seed(1)
library(BayesianTools)
library(testthat)


ll <- function(x) sum(dnorm(x, log = T))
bayesianSetup <- createBayesianSetup(likelihood = ll, lower = rep(-10, 4), upper = rep(10, 4))

settings = list(iterations = 5)
out <- runMCMC(bayesianSetup = bayesianSetup, settings = settings)

x = gelmanDiagnostics(out)
summary(out)


settings = list(iterations = 10, nrChains = 3)
out <- runMCMC(bayesianSetup = bayesianSetup, settings = settings)
gelmanDiagnostics(out)
summary(out)


expect_error(runMCMC(bayesianSetup = ll, settings = settings))


test_that("runMCMC with nrChains > 1 does not report currentChain as unused setting", {
  bs <- createBayesianSetup(testDensityNormal, lower = rep(-5, 2), upper = rep(5, 2))
  for (s in c("Metropolis", "Twalk")) {
    msgs <- character(0)
    withCallingHandlers(runMCMC(bs, s, settings = list(iterations = 50, nrChains = 2, message = FALSE)),
                        message = function(m) {msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")})
    expect_false(any(grepl("not used", msgs)), info = s)
  }
})

test_that("runMCMC: one 'terminated' message for several chains, no always-NULL elements, flat posterior without error print", {
  set.seed(1)
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 2), upper = rep(10, 2))
  msgs <- character()
  collect <- function(expr) withCallingHandlers(expr, message = function(m) {msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")})
  invisible(capture.output(collect(runMCMC(bs, settings = list(iterations = 300, nrChains = 3)))))
  expect_equal(sum(grepl("runMCMC terminated", msgs)), 1)
  expect_false(any(c("lCR", "delta") %in% names(runMCMC(bs, "DREAM", settings = list(iterations = 300, message = FALSE)))))
  expect_false("JumpRates" %in% names(runMCMC(bs, "DREAMzs", settings = list(iterations = 300, message = FALSE))))
  # flat posterior: nearPD of the Hessian fails; the start covariance is kept without printing an error
  flat <- createBayesianSetup(function(x) 0, lower = c(0, 0), upper = c(1, 1))
  printed <- capture.output(out <- runMCMC(flat, "Metropolis", settings = list(iterations = 300, message = FALSE)), type = "message")
  expect_false(any(grepl("Error", printed)))
  expect_true(all(is.finite(getSample(out, start = 1))))
})

test_that("the default settings of the sampler functions equal applySettingsDefault()", {
  for (s in c("DE", "DEzs", "DREAM", "DREAMzs")) {
    f <- eval(formals(get(s))$settings)
    d <- applySettingsDefault(sampler = s)
    expect_equal(f[intersect(names(f), names(d))], d[intersect(names(f), names(d))], info = s)
  }
})

test_that("DE-family samplers: too few iterations give an error naming the number of internal chains", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 2), upper = rep(10, 2))
  X <- bs$prior$sampler(5)
  for (s in c("DE", "DEzs", "DREAM", "DREAMzs"))
    expect_error(get(s)(bs, settings = list(iterations = 5, startValue = X, message = FALSE)), "number of internal chains \\(5\\)", info = s)
})
