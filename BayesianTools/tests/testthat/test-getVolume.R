testthat::context("Test getVolume")

testthat::test_that("getVolume(prior = TRUE) works for an mcmcSamplerList", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-5, -5), upper = c(5, 5))
  out <- runMCMC(bs, "Metropolis", list(iterations = 1000, message = FALSE))
  vol <- getVolume(createMcmcSamplerList(list(out, out)), prior = TRUE)
  testthat::expect_named(vol, c("priorVol", "postVol"))
})

test_that("getVolume(prior = TRUE) uses the parameters in whichParameters", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 3), upper = rep(10, 3))
  set.seed(1)
  out <- runMCMC(bs, settings = list(iterations = 3000, message = FALSE))
  expect_equal(getVolume(out, prior = TRUE, whichParameters = 1)$priorVol, 20^2 / 12, tolerance = 0.1)
  expect_equal(getVolume(out, prior = TRUE, whichParameters = c("par 1", "par 3"))$priorVol, (20^2 / 12)^2, tolerance = 0.1)
})
