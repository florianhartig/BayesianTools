context("Recording of samples: burn-in, thinning and continued runs")

library(BayesianTools)

bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))
run <- function(...) runMCMC(bs, "Metropolis", list(optimize = FALSE, startValue = c(8, 8), message = FALSE, ...))

test_that("recordSchedule() counts iterations over continued calls", {
  expect_equal(which(BayesianTools:::recordSchedule(10, burnin = 3, thin = 2)), c(4, 6, 8, 10))
  expect_equal(which(BayesianTools:::recordSchedule(5, thin = 2, done = 5)), c(1, 3, 5))
})

test_that("Metropolis records the current state; start value only without burn-in (#288, #289)", {
  set.seed(1); full <- run(iterations = 1000)
  set.seed(1); thinned <- run(iterations = 1000, thin = 10)
  set.seed(1); burned <- run(iterations = 1000, thin = 10, burnin = 500)
  expect_equal(nrow(full$chain), 1001) # start value + 1000 iterations
  expect_equal(full$chain[1, 1:2], c(8, 8), check.attributes = FALSE)
  expect_equal(thinned$chain, full$chain[c(1, 1 + seq(10, 1000, 10)), ])
  expect_equal(burned$chain, full$chain[1 + seq(510, 1000, 10), ])
})

test_that("a continued Metropolis run equals one long run (#306)", {
  set.seed(1); long <- run(iterations = 1000, thin = 10, burnin = 200)
  set.seed(1); first <- run(iterations = 605, thin = 10, burnin = 200)
  cont <- runMCMC(first, settings = list(iterations = 395))
  expect_equal(cont$chain, long$chain)
  # a burn-in given for the continued run applies to its iterations
  expect_equal(nrow(runMCMC(first, settings = list(iterations = 395, burnin = 100))$chain), nrow(first$chain) + 30)
})

test_that("DE family: start population only without burn-in; continued runs repeat no row and no burn-in (#289, #306)", {
  flat <- createBayesianSetup(function(x) 0, lower = rep(-1, 2), upper = rep(1, 2)) # most proposals are accepted
  for (sampler in c("DE", "DEzs", "DREAM", "DREAMzs")) {
    set.seed(1)
    nPop <- c(DE = 6, DEzs = 3, DREAM = 4, DREAMzs = 3)[[sampler]] # default population sizes
    X0 <- matrix(seq(-0.9, 0.9, length.out = 2 * nPop), ncol = 2)
    a <- runMCMC(flat, sampler, list(iterations = 60 * nPop, burnin = 30 * nPop, startValue = X0, message = FALSE))
    expect_equal(nrow(a$chain[[1]]), 30, info = sampler)
    expect_true(all(sapply(seq_len(nPop), function(i) any(a$chain[[i]][1, 1:2] != X0[i, ]))), info = sampler)
    b <- runMCMC(a)
    expect_equal(nrow(b$chain[[1]]), 30 + 60, info = sampler)
    expect_equal(colnames(b$chain[[1]])[3], "LP", info = sampler)
    one <- runMCMC(flat, sampler, list(iterations = 60 * nPop, burnin = 59 * nPop, startValue = X0, message = FALSE))
    expect_equal(dim(one$chain[[1]]), c(1, 5), info = sampler) # a single recorded row stays a matrix
    # the first row of a continued run is a new generation, not a copy of the last row;
    # all chains can reject at the same generation by chance, hence several continued runs
    repeated <- sapply(1:5, function(seed) {
      set.seed(seed)
      b <- runMCMC(a, settings = list(iterations = 2 * nPop))
      all(sapply(seq_len(nPop), function(i) identical(b$chain[[i]][30, ], b$chain[[i]][31, ])))
    })
    expect_false(all(repeated), info = sampler)
    z <- runMCMC(flat, sampler, list(iterations = 60 * nPop, startValue = X0, message = FALSE))
    expect_equal(z$chain[[1]][1, 1:2], X0[1, ], check.attributes = FALSE, info = sampler)
    # thinning continues in a continued run, so the rows are those of one long run
    t1 <- runMCMC(flat, sampler, list(iterations = 50 * nPop, thin = 3, startValue = X0, message = FALSE))
    tl <- runMCMC(flat, sampler, list(iterations = 100 * nPop, thin = 3, startValue = X0, message = FALSE))
    expect_equal(nrow(runMCMC(t1)$chain[[1]]), nrow(tl$chain[[1]]), info = sampler)
  }
})

test_that("runMCMC() keeps the user's warn option", {
  op <- options(warn = 1); on.exit(options(op))
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 2), upper = rep(10, 2))
  runMCMC(bs, "Metropolis", list(iterations = 10, message = FALSE))
  expect_equal(getOption("warn"), 1)
})

test_that("clear errors when no samples are recorded; burn-in and adaptationNotBefore", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 2), upper = rep(10, 2))
  q <- function(...) runMCMC(bs, settings = list(..., optimize = FALSE, message = FALSE), sampler = "Metropolis")
  expect_error(q(iterations = 100, burnin = 100), "smaller than setting iterations")
  expect_error(getSample(q(iterations = 105, burnin = 104, thin = 10)), "no samples")
  # the burn-in may exceed adaptationNotBefore if the sampler does not adapt, or in a continued run
  expect_equal(nrow(q(iterations = 4000, burnin = 3500)$chain), 500)
  expect_error(runMCMC(bs, "AM", list(iterations = 4000, burnin = 3500, message = FALSE)), "adaptationNotBefore")
  set.seed(1)
  am <- runMCMC(bs, "AM", list(iterations = 600, adaptationNotBefore = 200, adaptationInterval = 100, optimize = FALSE, message = FALSE))
  expect_equal(nrow(runMCMC(am, settings = list(iterations = 600, burnin = 300))$chain), nrow(am$chain) + 300)
})
