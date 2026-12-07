testthat::context("Test getPredictiveIntervals and getDharmaResiduals")

# #298: after thinning, model predictions and error parameters must come from the same rows
model <- function(p) p[1] * (1:10) / 10
errorFun <- function(mean, par) rnorm(length(mean), mean, par[2])
parMat <- cbind(rnorm(5000, 1, 0.1), c(rep(0.001, 1000), rep(1, 4000)))  # first 1000 rows: tiny error sd

testthat::test_that("getPredictiveIntervals pairs predictions and error parameters after thinning", {
  set.seed(1)
  pI <- getPredictiveIntervals(parMat, model, numSamples = 1000, quantiles = c(0.025, 0.975), error = errorFun)
  width <- diff(pI$posteriorPredictivePredictionInterval[, 10])
  testthat::expect_gt(width, 3) # about 3.9 when correctly paired, about 0.4 when not
})

testthat::test_that("getDharmaResiduals pairs predictions and error parameters after thinning", {
  set.seed(1)
  dh <- BayesianTools:::getDharmaResiduals(model, parMat, numSamples = 1000, observed = model(c(1, 1)),
                                           error = errorFun, plot = FALSE)
  testthat::expect_gt(sd(dh$simulatedResponse[10, ]), 0.7) # about 0.9 when correctly paired
})

testthat::test_that("getPredictiveDistribution handles one-row and one-column matrices (#294)", {
  testthat::expect_equal(dim(getPredictiveDistribution(parMat[1, , drop = FALSE], model)), c(1, 10))
  testthat::expect_equal(dim(getPredictiveDistribution(parMat[, 1, drop = FALSE], model, numSamples = 100)), c(100, 10))
})

testthat::test_that("plotTimeSeriesResults draws prediction and credible band without an error function (#297)", {
  plotted <- NULL
  testthat::local_mocked_bindings(plotTimeSeries = function(...) plotted <<- list(...))
  suppressWarnings(plotTimeSeriesResults(parMat, model, observed = model(c(1, 1)), error = NULL))
  testthat::expect_length(plotted$predicted, 10)
  testthat::expect_equal(dim(plotted$confidenceBand), c(2, 10))
})
