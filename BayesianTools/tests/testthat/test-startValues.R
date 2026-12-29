context("Test start values/Z matrix inside prior range")

skip_on_cran()

test_that("test z matrix check", {
  ll = testDensityNormal
  bayesianSetup = createBayesianSetup(likelihood = ll, lower = 2, upper = 5)
  expect_warning(runMCMC(bayesianSetup, sampler = "DEzs",settings = list(iterations = 100, Z = matrix(6, nrow = 3, ncol =1), message = F)))
  expect_warning(runMCMC(bayesianSetup, sampler = "DREAMzs",settings = list(iterations = 100, Z = matrix(6, nrow = 3, ncol =1), message = F)))
  
})

test_that("test start value check", {
  ll = testDensityNormal
  bayesianSetup = createBayesianSetup(likelihood = ll, lower = 2, upper = 5)
  expect_error(runMCMC(bayesianSetup, sampler = "DREAMzs",settings = list(iterations = 100, startValue = matrix(6, nrow = 3, ncol =1), message = F)), "outside the prior range")
  expect_error(runMCMC(bayesianSetup, sampler = "DREAM",settings = list(iterations = 100, startValue = matrix(1:4, nrow = 4, ncol =1), message = F, DEpairs = 2)), "outside the prior range")
  expect_error(runMCMC(bayesianSetup, sampler = "DEzs",settings = list(iterations = 100, startValue = matrix(6, nrow = 3, ncol =1), message = F)), "outside the prior range")
  expect_error(runMCMC(bayesianSetup, sampler = "DE",settings = list(iterations = 100, startValue = matrix(6:8, nrow = 3, ncol =1), message = F)), "outside the prior range")
  expect_error(runMCMC(bayesianSetup, sampler = "Metropolis",settings = list(iterations = 100, startValue = matrix(6, nrow = 1, ncol =1), message = F)), "outside the prior range")
  
  density = function(par) return(dunif(par[1],0,5, log = T))
  sampler = function(n=1) return(runif(n,-1,4))
  prior = createPrior(sampler = sampler, density = density) # with bounds, draws outside are redrawn
  bayesianSetup = createBayesianSetup(likelihood = ll, prior = prior)
  expect_warning(runMCMC(bayesianSetup, sampler = "DE",settings = list(iterations = 100, message = F)))
})

test_that("DE stops with a clear error for fewer than 3 internal chains", {
  bayesianSetup = createBayesianSetup(likelihood = testDensityNormal, lower = rep(-5, 3), upper = rep(5, 3))
  for (sv in 1:2) expect_error(runMCMC(bayesianSetup, sampler = "DE", settings = list(iterations = 100, startValue = sv, message = F)),
                               "at least 3 internal chains")
})

test_that("start values in a wrong format give clear errors", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))
  run <- function(sampler, ...) runMCMC(bs, sampler, list(iterations = 60, message = FALSE, ...))
  X <- bs$prior$sampler(6)
  expect_error(run("DEzs", startValue = as.data.frame(X)), "must not be a data.frame")
  expect_error(run("DEzs", Z = as.data.frame(X)), "Z must not be a data.frame")
  expect_error(run("Metropolis", startValue = as.data.frame(X[1:2, ]), nrChains = 2), "must not be a data.frame")
  expect_s3_class(run("Metropolis", startValue = as.data.frame(X)[1, ]), "mcmcSampler")
  expect_error(run("DE", startValue = c(1, 2)), "vector of length 2")
  expect_error(run("Twalk", startValue = 2), "two rows")
  expect_error(run("DREAM", startValue = replace(X, 1, NA)), "must not contain NA")
  expect_error(run("Metropolis", startValue = list(c(0, 0)), nrChains = 2), "one element per chain")
  expect_error(run("DEZs"), "possible samplers are")
  expect_error(run("DE", blockUpdate = list("corelation", groupStart = 1)), "blockUpdate must be")
  for (s in c("DE", "DREAM", "Twalk")) expect_warning(run(s, startValue = X[rep(1, if (s == "Twalk") 2 else 6), ]), "cannot move")
})

test_that("one parameter: the start value is kept if the optimum is worse", {
  # narrow peak on a constant background, which Brent's method does not find
  ll <- function(x) if (abs(x - 3) < 0.5) dnorm(x, 3, 0.1, log = TRUE) else -1e4
  bs <- createBayesianSetup(ll, lower = -100, upper = 100)
  set.seed(1)
  out <- runMCMC(bs, "Metropolis", list(iterations = 500, startValue = 3.2, message = FALSE))
  expect_equal(out$chain[[1, 1]], 3.2)
  expect_equal(mean(getSample(out)), 3, tolerance = 0.05)
  # a likelihood that draws random numbers: the comparison leaves the random numbers of the run unchanged
  seed <- NULL
  noisy <- createBayesianSetup(function(x) { seed <<- c(seed, runif(1)); dnorm(x, 3, log = TRUE) }, lower = -10, upper = 10)
  set.seed(1); invisible(runMCMC(noisy, "Metropolis", list(iterations = 10, startValue = 5, message = FALSE)))
  expect_equal(sum(duplicated(seed)), 1)
  # otherwise the optimum is used
  out <- runMCMC(createBayesianSetup(function(x) dnorm(x, 3, log = TRUE), lower = -10, upper = 10), "Metropolis", list(iterations = 100, startValue = 5, message = FALSE))
  expect_equal(out$chain[[1, 1]], 3, tolerance = 1e-3)
})
