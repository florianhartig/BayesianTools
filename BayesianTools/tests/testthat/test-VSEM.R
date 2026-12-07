testthat::context("Test VSEM")

# fixes VSEMcreateLikelihood (inner likelihood had no sum argument)
testthat::test_that("VSEMcreateLikelihood returns a working likelihood", {
  set.seed(1)
  bs <- VSEMcreateLikelihood()
  best <- bs$prior$best
  ll <- bs$likelihood$density(best)
  testthat::expect_true(is.finite(ll))
  testthat::expect_equal(sum(bs$likelihood$density(best, sum = FALSE)), ll)
  lik <- VSEMcreateLikelihood(likelihoodOnly = TRUE)
  testthat::expect_true(is.finite(lik(best)))
})

testthat::test_that("VSEMcreateLikelihood does not plot with plot = FALSE", {
  n <- 0
  trace("plotTimeSeries", quote(n <<- n + 1), print = FALSE, where = asNamespace("BayesianTools"))
  on.exit(untrace("plotTimeSeries", where = asNamespace("BayesianTools")))
  pdf(NULL); on.exit(dev.off(), add = TRUE)
  invisible(VSEMcreateLikelihood())
  testthat::expect_equal(n, 0)
})
