testthat::context("Test plotDiagnostic")
bayesianSetup <- createBayesianSetup(likelihood = testDensityNormal, prior = createUniformPrior(lower = rep(-10,2), upper = rep(10,2)))

# settings = list(nrChains = 1, iterations = 100)
# outOneChain = runMCMC(bayesianSetup = bayesianSetup, settings = list(nrChains = 1, iterations = 100))
# outTwoChain = runMCMC(bayesianSetup = bayesianSetup, settings = list(nrChains = 2, iterations = 100))
# 
# outTwoChainDiffSamp = runMCMC(bayesianSetup = bayesianSetup, settings = list(nrChains = 2, iterations = 100), sampler = "DREAM")


testthat::test_that("plotDiagnostic works for bayesianOutput", {
  testthat::expect_error(plotDiagnostic(matrix(0, ncol = 4, nrow = 2)))
})

testthat::test_that("plotDiagnostic runs for several Metropolis chains and a single one (#297)", {
  pdf(NULL); on.exit(dev.off())
  out2 <- runMCMC(bayesianSetup, "Metropolis", list(iterations = 300, nrChains = 2, message = FALSE))
  testthat::expect_no_error(plotDiagnostic(out2))
  out1 <- runMCMC(bayesianSetup, "Metropolis", list(iterations = 300, message = FALSE))
  testthat::expect_message(plotDiagnostic(out1), "PSRF needs at least two chains")
})


testthat::test_that("plotDiagnostic(plotWAIC = TRUE) computes WAIC for a point-wise likelihood", {
  pdf(NULL); on.exit(dev.off())
  pwSetup <- createBayesianSetup(function(x, sum = TRUE) {d <- dnorm(x, log = TRUE); if (sum) sum(d) else d},
                                 lower = c(-10, -10), upper = c(10, 10))
  out <- runMCMC(pwSetup, "Metropolis", list(iterations = 300, nrChains = 2, message = FALSE))
  nWAIC <- 0
  testthat::local_mocked_bindings(WAIC = function(...) {nWAIC <<- nWAIC + 1; list(WAIC1 = 1)})
  plotDiagnostic(out, plotWAIC = TRUE, plotPSRF = FALSE)
  testthat::expect_gt(nWAIC, 0)
  nWAIC <- 0
  sumSetup <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))
  out <- runMCMC(sumSetup, "Metropolis", list(iterations = 300, message = FALSE))
  testthat::expect_message(plotDiagnostic(out, plotWAIC = TRUE, plotPSRF = FALSE), "point-wise")
  testthat::expect_equal(nWAIC, 0)
})


testthat::test_that("plotDiagnostic() and gelmanDiagnostics() refuse SMC output", {
  out <- runMCMC(bayesianSetup, "SMC", list(initialParticles = 100, message = FALSE))
  testthat::expect_error(plotDiagnostic(out), "SMC output")
  testthat::expect_error(gelmanDiagnostics(out), "SMC output")
})

testthat::test_that("plotDiagnostic() shows the PSRF of the free parameters if others are fixed", {
  pdf(NULL); on.exit(dev.off())
  bs <- createBayesianSetup(function(x) sum(dnorm(x[c(1, 3)], log = TRUE)), prior = createPrior(lower = c(-10, 1, -10), upper = c(10, 1, 10)))
  out <- runMCMC(bs, "DEzs", list(iterations = 450, nrChains = 2, message = FALSE))
  panels <- list()
  testthat::local_mocked_bindings(matplot = function(y, main, ...) panels[[main]] <<- ncol(as.matrix(y)))
  testthat::expect_no_message(plotDiagnostic(out, plotDIC = FALSE)) # before: "PSRF could not be calculated"
  testthat::expect_equal(panels, list(mPSRF = 1, PSRF = 4)) # estimate and upper limit of two parameters
  plotDiagnostic(out, plotDIC = FALSE, whichParameters = c("par 2", "par 3"))
  testthat::expect_equal(panels$PSRF, 2)
})
