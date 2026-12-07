context("Test marginalLikelihood")

skip_on_cran()

ll <- function(x, sum = TRUE){
  if(sum) sum(dnorm(x, log = T))
  else dnorm(x, log = T)
} 

setup <- createBayesianSetup(ll, lower = c(-10,-10,-10), upper = c(10,10,10))
settings <- list(iterations=1000)

out <- runMCMC(setup)

testthat::test_that("marginalLikelihood with method 'Chib' runs without error", {
  expect_lt(marginalLikelihood(sampler = out, method = "Chib")$ln.ML, 100)
})

testthat::test_that("marginalLikelihood with method 'HM' runs without error", {
  expect_lt(suppressWarnings(marginalLikelihood(sampler = out, method = "HM")$ln.ML), 100)
})

testthat::test_that("marginalLikelihood with method 'Bridge' runs without error", {
  expect_lt(suppressWarnings(marginalLikelihood(sampler = out, method = "Bridge")$ln.ML), 100)
})

testthat::test_that("marginalLikelihood with method 'Prior' runs without error", {
  expect_lt(marginalLikelihood(sampler = out, method = "Prior")$ln.ML, 100)
  expect_lt(marginalLikelihood(sampler = setup, method = "Prior")$ln.ML, 100)
})


testthat::test_that("marginalLikelihood 'HM' is finite for very low log-likelihoods", {
  ll2 <- function(x) sum(dnorm(x, log = TRUE)) - 1000
  setup2 <- createBayesianSetup(ll2, lower = c(-10, -10), upper = c(10, 10))
  out2 <- runMCMC(setup2, "Metropolis", list(iterations = 500, message = FALSE))
  expect_true(is.finite(suppressWarnings(marginalLikelihood(out2, method = "HM"))$ln.ML))
})

testthat::test_that("marginalLikelihood gives informative errors for 'NN' and invalid methods", {
  expect_error(marginalLikelihood(out, method = "foo"), "not a valid method")
  expect_error(marginalLikelihood(out, method = "NN"), "Not yet implemented")
})
