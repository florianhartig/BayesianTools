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
    expect_error(suppressWarnings(runMCMC(stuck, sampler, list(iterations = 600, pCRupdate = TRUE, message = FALSE,
                                              startValue = matrix(0, if (sampler == "DREAM") 4 else 3, 2)))), NA)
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

test_that("DEzs with zUpdateFrequency > 1 runs (#299) and has no unused eps setting (#223)", {
  set.seed(1)
  setup2 <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))
  # 300 iterations = 100 generations, a multiple of zUpdateFrequency
  out <- runMCMC(setup2, "DEzs", list(iterations = 300, zUpdateFrequency = 10, message = FALSE))
  expect_equal(nrow(out$Z), 20 + 10 * 3) # initial Z (10 x 2 parameters) + 10 updates of 3 chains
  expect_false(anyNA(out$Z))
  expect_null(applySettingsDefault(list(), "DEzs")$eps)
})

# every proposal is accepted; no bounds, as the population of a flat density grows quickly
flat <- function(d) createBayesianSetup(function(p) 0, prior = createPrior(density = function(p) 0, sampler = function(n = 1) matrix(rnorm(n * d), n, d)))

test_that("DREAM uses every chain in only one difference pair (#352)", {
  for(chains in 4:5){
    set.seed(1)
    out <- runMCMC(flat(1), "DREAM", list(iterations = 400, adaptation = 0, startValue = matrix(rnorm(chains)), message = FALSE))
    expect_equal(sum(sapply(out$chain, function(ch) sum(diff(ch[, 1]) == 0))), 0) # overlapping pairs could cancel to a zero jump
  }
})

test_that("DREAM and DREAMzs with DEpairs = 1 take the difference of each parameter (#352)", {
  start <- cbind(rnorm(20), 3) # no difference in the second parameter
  for(sampler in c("DREAM", "DREAMzs")){
    s <- list(iterations = 400, DEpairs = 1, nCR = 1, adaptation = 0, startValue = start[1:4, ], message = FALSE)
    if(sampler == "DREAMzs") s <- c(s, list(Z = start, pSnooker = 0))
    out <- runMCMC(flat(2), sampler, s)
    expect_true(all(getSample(out, start = 1)[, 2] == 3))
    expect_gt(length(unique(getSample(out, start = 1)[, 1])), 300)
  }
})

test_that("settings that must be positive are checked", {
  bad <- list(DEpairs = 0, DEpairs = 1.5, nCR = 0, updateInterval = 0, updateInterval = NA)
  for(sampler in c("DREAM", "DREAMzs")) for(i in seq_along(bad)){
    expect_error(runMCMC(setup, sampler, c(list(iterations = 60, message = FALSE), bad[i])), paste(names(bad)[i], "must be a positive whole number"))
  }
  expect_error(runMCMC(setup, "DREAMzs", list(iterations = 60, ZupdateFrequency = 0, message = FALSE)), "ZupdateFrequency must be a positive number")
  expect_error(runMCMC(setup, "DEzs", list(iterations = 60, zUpdateFrequency = 0, message = FALSE)), "zUpdateFrequency must be a positive number")
  for(sampler in c("DEzs", "Metropolis", "Twalk")) expect_error(runMCMC(setup, sampler, list(iterations = 60, thin = 0, message = FALSE)), "thin must be a positive number")
})

test_that("replacing outlier chains does not give all chains the same value of a parameter", {
  half <- createBayesianSetup(function(x) if(x[1] < 0) -Inf else sum(dnorm(x, log = TRUE)), lower = rep(-10, 2), upper = rep(10, 2))
  for(seed in c(5, 34, 78)){ # without the check, all chains stayed at one value until the end
    set.seed(seed)
    out <- suppressWarnings(runMCMC(half, "DREAM", list(iterations = 800, adaptation = 0.4, updateInterval = 1, message = FALSE)))
    end <- do.call(rbind, lapply(out$chain, function(ch) tail(as.matrix(ch)[, 1:2], 20)))
    expect_true(all(apply(end, 2, function(x) length(unique(x))) > 1))
  }
})

test_that("outlier chains are replaced", {
  X <- cbind(1:4, 5:8)
  out <- BayesianTools:::replaceOutlierChains(X, cbind(4:1, 0, 0), cbind(rep(-1, 20), -1.1, -1.2, -30), 20)
  expect_equal(out$X, X[c(1:3, 1), ])
  expect_equal(out$lpHist[, 4], rep(-1, 20))
  # not if a parameter in check would keep fewer than 3 different values; a parameter that is constant anyway does not matter
  replaced <- function(x, check) BayesianTools:::replaceOutlierChains(cbind(x, 5:8), cbind(4:1, 0, 0), cbind(rep(-1, 20), -1.1, -1.2, -30), 20, check)$X[4, 2] == 5
  expect_false(replaced(c(1, 2, 2, 3), c(TRUE, TRUE)))
  expect_true(replaced(c(1, 2, 2, 3), c(FALSE, TRUE)))
  expect_true(replaced(rep(7, 4), c(TRUE, TRUE)))
})
