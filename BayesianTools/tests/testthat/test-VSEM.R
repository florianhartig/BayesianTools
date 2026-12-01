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
