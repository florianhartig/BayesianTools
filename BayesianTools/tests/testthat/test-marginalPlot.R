testthat::context("Test marginalPlot")

testthat::skip_on_cran()
testthat::skip_on_ci()

testMarginalPlot <- function (x, priorSample) {

  marginalPlot(x, type = 'v', singlePanel = F)
  marginalPlot(x, type = 'v', singlePanel = T)
  marginalPlot(x, type = 'd', singlePanel = F)
  marginalPlot(x, type = 'd', singlePanel = T)
    
  marginalPlot(x, type = 'v', singlePanel = F, prior = F)
  marginalPlot(x, type = 'v', singlePanel = F, prior = T)
  marginalPlot(x, type = 'v', singlePanel = F, prior = priorSample)

  expect_error(marginalPlot(x, type = 'v', singlePanel = F, prior = c(1,2)))
}

setup <- createBayesianSetup(likelihood = testDensityNormal, 
                             lower = c(-10,-10,-10), upper = c(10,10,10))
settings <- list(iterations=10000)

out <- runMCMC(setup)

marginalPlot(out)
marginalPlot(out, which = 1:2)




out_mat <- suppressWarnings(getSample(out, numSamples = 10000))
out_coda <- suppressWarnings(getSample(out, numSamples = 10000, coda = T))

priorSample = setup$prior$sampler(10000)

testthat::test_that("marginalPlot runs without throwing an error (bayesianOutput)", testMarginalPlot(out, priorSample))
testthat::test_that("marginalPlot runs without throwing an error (matrix)", testMarginalPlot(out_mat, priorSample))
testthat::test_that("marginalPlot runs without throwing an error (data.frame)", testMarginalPlot(data.frame(out_mat), priorSample))
testthat::test_that("marginalPlot runs without throwing an error (coda)", testMarginalPlot(out_coda, priorSample))

marginalPlot(out,  type = "d", xrange = c(0,1))
marginalPlot(out,  type = "d", prior = F)




testthat::test_that("marginalPlot draws the prior of the parameters selected by whichParameters (#297)", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, c(0.5, 150), c(0.1, 10), log = TRUE)),
                            lower = c(0, 100), upper = c(1, 200), names = c("a", "b"))
  out <- runMCMC(bs, "DEzs", list(iterations = 600, message = FALSE))
  priorMat <- NULL
  testthat::local_mocked_bindings(marginalPlotDensity = function(posteriorMat, priorMat, ...) priorMat <<- priorMat)
  marginalPlot(out, whichParameters = 2)
  testthat::expect_true(all(priorMat >= 100 & priorMat <= 200))
  marginalPlot(out, whichParameters = "b")
  testthat::expect_true(all(priorMat >= 100 & priorMat <= 200))
  marginalPlot(out, prior = bs$prior$sampler(100)[, 2, drop = FALSE], whichParameters = 2)
  testthat::expect_true(all(priorMat >= 100 & priorMat <= 200))
  marginalPlot(out, prior = bs$prior$sampler(100), whichParameters = c(2, 1))
  testthat::expect_true(all(priorMat[, 1] >= 100 & priorMat[, 2] <= 1))
  marginalPlot(out, whichPar = 2)
  testthat::expect_true(all(priorMat >= 100 & priorMat <= 200))
})

testthat::test_that("marginalPlot accepts an integer vector as xrange", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 2), upper = rep(10, 2))
  out <- runMCMC(bs, settings = list(iterations = 300, message = FALSE))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  testthat::expect_error(marginalPlot(out, xrange = c(-5L, 5L)), NA)
})

testthat::test_that("marginalPlot passes panels to the panel layout", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 3), upper = rep(10, 3))
  out <- runMCMC(bs, settings = list(iterations = 300, message = FALSE))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  testthat::local_mocked_bindings(getPanels = function(x) stop("getPanels should not be called"))
  for (type in c("d", "v")) {
    testthat::expect_error(marginalPlot(out, type = type, panels = c(1, 3)), NA)
  }
  testthat::expect_error(marginalPlot(out, panels = 3), "panels must be")
  testthat::expect_error(marginalPlot(out, panels = c(1, 2.5)), "panels must be")
  testthat::expect_error(marginalPlot(out, panels = c(1, Inf)), "panels must be")
  testthat::expect_error(marginalPlot(out, singlePanel = TRUE, panels = 3), NA) # ignored for singlePanel
  testthat::expect_error(marginalPlot(out, p = FALSE, panels = c(1, 3)), NA) # p still matches prior
})

test_that("marginalPlot(singlePanel = TRUE) works with 12 parameters", {
  pdf(NULL); on.exit(dev.off())
  x <- matrix(rnorm(600), ncol = 12, dimnames = list(NULL, paste0("p", 1:12)))
  for (type in c("d", "v")) expect_error(marginalPlot(x, type = type, singlePanel = TRUE), NA)
})
