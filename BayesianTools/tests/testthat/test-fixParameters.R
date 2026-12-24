context("fixParameters")

ll3 <- function(x, sum = TRUE){
  v <- dnorm(c(1, 2, 3), mean = c(x[1] + x[2], x[2], x[3]), log = TRUE)
  if (sum) sum(v) else v
}
full3 <- function(...) createBayesianSetup(ll3, lower = c(-5, -5, -5), upper = c(5, 5, 5), best = c(0, 1, 0), names = c("a", "b", "c"), ...)

test_that("likelihood, prior, names and bounds of the reduced setup", {
  full <- full3()
  red <- fixParameters(full, "b")
  expect_equal(red$numPars, 2)
  expect_equal(red$names, c("a", "c"))
  expect_equal(red$prior$lower, c(-5, -5))
  expect_equal(red$info$plotBest, c(0, 0))
  expect_equal(red$fixed$values, 1) # default: best
  expect_equal(red$likelihood$density(c(0.5, 2)), ll3(c(0.5, 1, 2)))
  m <- rbind(c(0.5, 2), c(-1, 3))
  expect_equal(red$likelihood$density(m), c(ll3(c(0.5, 1, 2)), ll3(c(-1, 1, 3))))
  expect_equal(red$prior$density(c(0.5, 2)), -2 * log(10)) # exact uniform prior of two parameters
  expect_length(red$likelihood$density(c(0.5, 2), sum = FALSE), 3) # point-wise likelihood for WAIC
  expect_equal(red$fixed$expand(m), cbind(m[, 1], 1, m[, 2]))
  # indices, names and a named values vector give the same setup
  r2 <- fixParameters(full, 2, 3)
  r3 <- fixParameters(full, values = c(b = 3))
  expect_equal(r2$posterior$density(c(0.5, 2)), r3$posterior$density(c(0.5, 2)))
  expect_equal(r2$posterior$density(c(0.5, 2)), full$posterior$density(c(0.5, 3, 2)) + log(10))
})

test_that("unnamed parameters keep their original names", {
  full <- createBayesianSetup(ll3, lower = rep(-5, 3), upper = rep(5, 3))
  expect_equal(fixParameters(full, 2)$names, c("par 1", "par 3"))
})

test_that("MCMC on the reduced setup equals a hand-written wrapper", {
  full <- full3()
  red <- fixParameters(full, "b", 1)
  hand <- createBayesianSetup(function(x) ll3(c(x[1], 1, x[2])), lower = c(-5, -5), upper = c(5, 5), best = c(0, 0), names = c("a", "c"))
  s <- list(iterations = 600, message = FALSE)
  set.seed(1); o1 <- runMCMC(red, "Metropolis", s)
  set.seed(1); o2 <- runMCMC(hand, "Metropolis", s)
  expect_equal(getSample(o1, start = 1), getSample(o2, start = 1))
  expect_equal(colnames(getSample(o1)), c("a", "c"))
  o3 <- runMCMC(o1) # continuation
  expect_equal(o3$setup$names, c("a", "c"))
})

test_that("built-in priors are reduced exactly; prior draws have the free parameters only", {
  tn <- createTruncatedNormalPrior(mean = c(0, 1, 2), sd = 1, lower = -5, upper = 5)
  be <- createBetaPrior(a = c(2, 3, 4), b = 2)
  for (p in list(tn, be)) {
    red <- fixParameters(createBayesianSetup(ll3, prior = p), 2, p$best[2])
    sub <- p$subset(c(1, 3))
    x <- sub$sampler()
    expect_equal(red$prior$density(x), sub$density(x))
    expect_length(red$prior$sampler(), 2)
    expect_equal(dim(red$prior$sampler(5)), c(5, 2))
  }
})

test_that("general prior: density conditional on the fixed values; sampler drops fixed parameters with a message", {
  dens <- function(x) mvtnorm::dmvnorm(x, sigma = matrix(c(1, 0.8, 0.8, 1), 2), log = TRUE)
  pr <- createPrior(density = function(x) dens(x[1:2]) + dnorm(x[3], log = TRUE), sampler = function() rnorm(3))
  full <- createBayesianSetup(ll3, prior = pr)
  expect_message(red <- fixParameters(full, 2, 1), "exact only if")
  expect_equal(red$prior$density(c(0.3, 0.1)), pr$density(c(0.3, 1, 0.1)))
  expect_length(red$prior$sampler(), 2)
})

test_that("prior from createPriorDensity(): draws equal those of the full prior and are drawn together, not one by one", {
  set.seed(1)
  pr <- createPriorDensity(matrix(rnorm(300), ncol = 3))
  red <- suppressMessages(fixParameters(createBayesianSetup(ll3, prior = pr), 2, 1))
  set.seed(2); full <- pr$sampler(50)
  set.seed(2); expect_identical(red$prior$sampler(50), full[, c(1, 3)])
  skip_on_cran()
  expect_lt(system.time(red$prior$sampler(5e4))[["elapsed"]], 5) # one sampler call per draw takes much longer
})

test_that("fixing in phases equals fixing at once", {
  full <- full3()
  r1 <- fixParameters(fixParameters(full, "b", 2), 2, 0.5) # index 2 of the free parameters a, c is c
  r2 <- fixParameters(full, c("b", "c"), c(2, 0.5))
  expect_equal(r1$names, "a")
  expect_equal(r1$fixed$which, r2$fixed$which)
  expect_equal(r1$posterior$density(0.3), r2$posterior$density(0.3))
  expect_identical(r1$fixed$fullSetup, full)
})

test_that("input errors", {
  full <- full3()
  expect_error(fixParameters(full, "x"), "unknown parameter name")
  expect_error(fixParameters(full, c(1, 1)), "distinct")
  expect_error(fixParameters(full, 4), "between 1 and 3")
  expect_error(fixParameters(full, 1:3), "at least one must remain free")
  expect_error(fixParameters(full, 1, c(1, 2)), "one number per parameter")
  expect_error(fixParameters(full, 1, 7), "outside lower / upper")
  expect_error(fixParameters(full), "which must be given")
  expect_error(fixParameters(full, "a", c(b = 1)), "names of values differ")
  expect_error(fixParameters(full, 1, c(b = 1)), "names of values differ")
})

test_that("parallel likelihood: same cluster, renewed after stopParallel() (#199)", {
  skip_on_cran()
  full <- full3(parallel = 1)
  on.exit(stopParallel(full))
  red <- fixParameters(full, "b")
  expect_identical(red$likelihood$cl, full$likelihood$cl)
  expect_equal(red$parallel, full$parallel)
  out <- runMCMC(red, settings = list(iterations = 300, message = FALSE))
  stopParallel(full)
  expect_message(out2 <- runMCMC(out), "creating a new one")
  stopParallel(out2$setup$fixed$fullSetup)
  expect_equal(out2$setup$names, c("a", "c"))
})

test_that("a likelihood taken from a reduced setup gives a clear error when its cluster is lost", {
  skip_on_cran()
  full <- full3(parallel = 1)
  red <- fixParameters(full, "b")
  s2 <- createBayesianSetup(red$likelihood, red$prior)
  stopParallel(full)
  expect_error(BayesianTools:::renewParallelSetup(s2), "can not be recreated")
})

test_that("createBayesianSetup() takes the parallel setting of a likelihood object", {
  lik <- createLikelihood(function(x) apply(rbind(x), 1, ll3), parallel = "external")
  expect_equal(createBayesianSetup(lik, lower = rep(-5, 3), upper = rep(5, 3))$parallel, "external")
  expect_false(createBayesianSetup(createLikelihood(ll3), lower = rep(-5, 3), upper = rep(5, 3))$parallel)
})
