testthat::context("Test getVolume")

testthat::test_that("getVolume(prior = TRUE) works for an mcmcSamplerList", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-5, -5), upper = c(5, 5))
  out <- runMCMC(bs, "Metropolis", list(iterations = 1000, message = FALSE))
  vol <- getVolume(createMcmcSamplerList(list(out, out)), prior = TRUE)
  testthat::expect_named(vol, c("priorVol", "postVol"))
})
