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

testthat::test_that("marginalLikelihood 'Chib' matches the exact evidence with an informative prior (#104)", {
  # conjugate normal model, prior N(0, 0.3^2); the chain is replaced by exact posterior draws
  set.seed(3)
  n <- 20; s0 <- 0.3
  y <- cbind(rnorm(n, 1), rnorm(n, -1))
  ll <- function(x) sum(dnorm(y[, 1], x[1], log = TRUE)) + sum(dnorm(y[, 2], x[2], log = TRUE))
  prior <- createPrior(density = function(x) sum(dnorm(x, 0, s0, log = TRUE)),
                       sampler = function(n = 1) matrix(rnorm(2 * n, 0, s0), ncol = 2))
  bs <- createBayesianSetup(ll, prior = prior)
  exact <- sum(sapply(1:2, function(k) mvtnorm::dmvnorm(y[, k], rep(0, n), diag(n) + s0^2, log = TRUE)))
  sn2 <- 1 / (1 / s0^2 + n); mn <- sn2 * colSums(y)
  out <- runMCMC(bs, "Metropolis", settings = list(iterations = 200, message = FALSE))
  th <- cbind(rnorm(20000, mn[1], sqrt(sn2)), rnorm(20000, mn[2], sqrt(sn2)))
  out$chain <- cbind(th, bs$posterior$density(th, returnAll = TRUE))
  est <- marginalLikelihood(out, method = "Chib", numSamples = 5000)$ln.ML
  expect_equal(est, exact, tolerance = 0.1, scale = 1) # the likelihood-ratio version was biased by about +0.44
})
