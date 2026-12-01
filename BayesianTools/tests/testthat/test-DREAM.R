context("DREAM / DREAMzs: crossover adaptation, outlier chains, settings")

library(BayesianTools)

ll <- function(p) sum(dnorm(p, log = TRUE))
setup <- createBayesianSetup(ll, lower = rep(-10, 3), upper = rep(10, 3))

test_that("updateInterval smaller than nCR works (#205)", {
  for (sampler in c("DREAM", "DREAMzs")) {
    set.seed(1)
    expect_error(runMCMC(setup, sampler, list(iterations = 1500, updateInterval = 2, nCR = 3,
                                              pCRupdate = TRUE, message = FALSE)), NA)
  }
})

test_that("crossover values with probability 0 are not used (#205)", {
  set.seed(1)
  s <- list(nCR = 3, updateInterval = 10)
  for (i in 1:20) expect_false(any(BayesianTools:::generateCRvalues(c(0.5, 0, 0.5), s, 3) == 2/3))
})

test_that("pCR adaptation does not fail when no chain has moved (#235)", {
  s <- applySettingsDefault(list(), "DREAMzs")
  pCR <- c(0.2, 0.3, 0.5)
  expect_equal(BayesianTools:::AdaptpCR(matrix(1/3, 3, 10), rep(0, 3), rep(0, 3), s, 3, pCR)$pCR, pCR)
  # a crossover value without a jump yet must not get probability 0 for the rest of the run
  expect_equal(BayesianTools:::AdaptpCR(matrix(rep((1:3)/3, 10), 3, 10), c(1, 0, 2), rep(0, 3), s, 3, pCR)$pCR, pCR)
  # all chains start at the same point and never move: sd of the states is 0
  stuck <- createBayesianSetup(function(x) if (all(abs(x) < 1e-3)) 0 else -Inf, lower = rep(-1, 2), upper = rep(1, 2))
  for (sampler in c("DREAM", "DREAMzs")) {
    set.seed(1)
    expect_error(runMCMC(stuck, sampler, list(iterations = 600, pCRupdate = TRUE, message = FALSE,
                                              startValue = matrix(0, if (sampler == "DREAM") 4 else 3, 2))), NA)
  }
})

test_that("burn-in does not change the trajectory of the chains (#193)", {
  for (sampler in c("DREAM", "DREAMzs")) {
    set.seed(1234); o1 <- runMCMC(setup, sampler, list(iterations = 3000, burnin = 0, message = FALSE))
    set.seed(1234); o2 <- runMCMC(setup, sampler, list(iterations = 3000, burnin = 300, message = FALSE))
    expect_equal(tail(as.matrix(o1$chain[[1]]), 100), tail(as.matrix(o2$chain[[1]]), 100), check.attributes = FALSE)
  }
})

test_that("DREAM settings: unused gamma warns, f scales the jump rate (#192)", {
  expect_warning(runMCMC(setup, "DREAMzs", list(iterations = 300, gamma = 1, message = FALSE)), "gamma")
  set.seed(1)
  small <- runMCMC(setup, "DREAMzs", list(iterations = 3000, f = 0.5, message = FALSE))
  set.seed(1)
  large <- runMCMC(setup, "DREAMzs", list(iterations = 3000, f = 5, message = FALSE))
  acc <- function(o) mean(sapply(o$chain, function(ch) mean(diff(ch[, 1]) != 0)))
  expect_gt(acc(small), acc(large))
})

test_that("DREAM and DREAMzs sample the exact posterior", {
  skip_on_cran()
  # target: 3-D normal, sd = 1, cor(1,3) = 0.8
  S <- diag(3); S[1, 3] <- S[3, 1] <- 0.8
  Si <- solve(S)
  ll2 <- function(p) -0.5 * sum(p * (Si %*% p))
  setup2 <- createBayesianSetup(ll2, lower = rep(-10, 3), upper = rep(10, 3))
  for (sampler in c("DREAM", "DREAMzs")) {
    set.seed(1)
    out <- runMCMC(setup2, sampler, settings = list(iterations = 60000, burnin = 15000, message = FALSE))
    x <- getSample(out)
    expect_equal(unname(apply(x, 2, sd)), rep(1, 3), tolerance = 0.07)
    expect_equal(unname(colMeans(x)), rep(0, 3), tolerance = 0.1)
    expect_equal(cor(x[, 1], x[, 3]), 0.8, tolerance = 0.05)
  }
})

test_that("DEzs with zUpdateFrequency > 1 runs (#299) and has no unused eps setting (#223)", {
  set.seed(1)
  setup2 <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))
  # 300 iterations = 100 generations, a multiple of zUpdateFrequency
  out <- runMCMC(setup2, "DEzs", list(iterations = 300, zUpdateFrequency = 10, message = FALSE))
  expect_equal(nrow(out$Z), 20 + 10 * 3) # initial Z (10 x 2 parameters) + 10 updates of 3 chains
  expect_false(anyNA(out$Z))
  expect_null(applySettingsDefault(list(), "DEzs")$eps)
})
