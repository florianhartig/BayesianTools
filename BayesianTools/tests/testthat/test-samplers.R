context("Test basic functionality of all samplers")

set.seed(1)
library(BayesianTools)

test_that("Samplers work in principle", {
  
  ll = function(x) sum(dnorm(x, log = T))
  setup = createBayesianSetup(ll, lower = c(-10,-10), upper = c(10,10))
  
  iter = 200
  
  samp = getPossibleSamplerTypes()
  
  for(i in 1:(length(samp$BTname))){
    
     if(samp$BTname[i] == "SMC") settings = list(resamplingSteps = 2, initialParticles = 100, consoleUpdates = 1e+8) else settings = list(iterations = iter, consoleUpdates = 1e+8)
     invisible(capture.output(suppressMessages(suppressWarnings(out <- runMCMC(bayesianSetup = setup, sampler = samp$BTname[i], settings = settings)))))

      expect_true("bayesianOutput" %in% class(out))
      print(paste("checking" , samp$BTname[i]))
      
    }
    
})



test_that("Metropolis family works with one parameter (#288 point 3)", {
  expect_equal(createProposalGenerator(2)$covariance, matrix(4)) # a scalar is an sd
  # prior range 200: start proposal sd 4, which crashed before; target variance 4
  setup <- createBayesianSetup(function(x) dnorm(x, sd = 2, log = TRUE), lower = -100, upper = 100)
  for (sampler in c("Metropolis", "AM", "DR", "DRAM")) {
    set.seed(1)
    out <- runMCMC(setup, sampler, list(iterations = 4000, adaptationNotBefore = 1000, optimize = FALSE, message = FALSE))
    expect_equal(dim(out$proposalGenerator$covariance), c(1, 1), info = sampler)
    if (sampler %in% c("AM", "DRAM")) expect_true(abs(out$proposalGenerator$covariance - 4) < 2, info = sampler) # adapted variance, not sd^2
  }
})

test_that("Metropolis family works with infinite or missing prior bounds (#349)", {
  ll <- function(x) dnorm(x, 1, 0.5, log = TRUE)
  d <- function(x) dnorm(x, 0, 2, log = TRUE)
  priors <- list(infinite = createPrior(d, function(n = 1) rnorm(1, 0, 2), lower = -Inf, upper = Inf),
                 oneSided = createPrior(d, function(n = 1) abs(rnorm(1, 0, 2)), lower = 0, upper = Inf),
                 none = createPrior(d, function(n = 1) rnorm(1, 0, 2)))
  for (p in names(priors)) for (optimize in c(TRUE, FALSE)) {
    set.seed(1)
    msg <- capture.output(out <- runMCMC(createBayesianSetup(ll, prior = priors[[p]]), "Metropolis",
                                         list(iterations = 2000, optimize = optimize, message = FALSE)), type = "message")
    info <- paste(p, optimize)
    expect_false(any(grepl("Error", msg)), info = info) # optim(method = "Brent") failed without finite bounds
    expect_true(sd(getSample(out, start = 1)) > 0.2, info = info)
  }
  # posterior mode on a prior bound, optimize = TRUE: the Hessian stepped outside the prior and the chain did not move
  for (lower in c(-Inf, -5)) {
    set.seed(1)
    out <- runMCMC(createBayesianSetup(ll, prior = createPrior(d, function(n = 1) -runif(1, 0, 5), lower = lower, upper = 0)),
                   "Metropolis", list(iterations = 2000, message = FALSE))
    expect_true(sd(getSample(out, start = 1)) > 0.1, info = lower)
  }
  # two parameters, posterior as prior (bounds -Inf / Inf): the chain did not move
  set.seed(1)
  ll2 <- function(x) sum(dnorm(x, log = TRUE))
  prior2 <- createPriorDensity(runMCMC(createBayesianSetup(ll2, lower = c(-5, -5), upper = c(5, 5)), "DEzs",
                                       list(iterations = 3000, message = FALSE)))
  for (sampler in c("Metropolis", "DR")) {
    out <- runMCMC(createBayesianSetup(ll2, prior = prior2), sampler, list(iterations = 2000, optimize = FALSE, message = FALSE))
    expect_true(all(apply(getSample(out, start = 1), 2, sd) > 0.2), info = sampler)
  }
})

test_that("delayed rejection with Gibbs updates stops with an error (#288 point 2)", {
  setup <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))
  expect_error(runMCMC(setup, "DR", list(iterations = 200, gibbsProbabilities = c(1, 1), optimize = FALSE, message = FALSE)), "cannot be combined")
})

test_that("parameters fixed by lower == upper do not change the posterior of the others", {
  skip_on_cran()
  ll <- function(x) dnorm(x[1], log = TRUE)
  bs <- createBayesianSetup(ll, prior = createPrior(lower = c(-10, rep(1, 5)), upper = c(10, rep(1, 5))))
  # before: DEzs and DREAMzs 1.4 (snooker correction counted the fixed parameters), AM and DRAM stuck after the first adaptation
  for (s in c("DEzs", "DREAMzs", "Twalk", "AM", "DRAM")) {
    set.seed(1)
    x <- getSample(suppressWarnings(runMCMC(bs, s, list(iterations = 15000, message = FALSE))), start = 1000) # AM, DRAM: the start covariance has zeros
    expect_equal(sd(x[, 1]), 1, tolerance = 0.12, info = s)
    expect_true(all(x[, -1] == 1), info = s)
  }
})

test_that("bounds of length 1 in createPrior() hold for all parameters", {
  set.seed(1)
  p <- createPrior(function(x) sum(dnorm(x, log = TRUE)), sampler = function() rnorm(3), lower = -10, upper = 10)
  bs <- createBayesianSetup(function(x) 0, p)
  expect_equal(bs$prior[c("lower", "upper", "best")], list(lower = rep(-10, 3), upper = rep(10, 3), best = rep(0, 3)))
  expect_equal(fixParameters(bs, 1, 0)$numPars, 2) # stopped with bounds of length 1
  expect_equal(createPrior(sampler = function() runif(3, -10, 10), lower = -10, upper = 10)$density(rep(0, 3)), -3 * log(20))
  bs$prior$lower <- -10; bs$prior$upper <- 10 # as in setups saved with 0.2.0
  x <- getSample(runMCMC(bs, "Twalk", list(iterations = 6000, message = FALSE)))
  expect_lt(max(abs(cor(x)[upper.tri(diag(3))])), 0.9) # moved as one parameter, the correlations are 1
})

test_that("fixed parameters are not moved by the noise of the DE and DREAM samplers", {
  skip_on_cran()
  bs <- createBayesianSetup(function(x) sum(dnorm(x[c(1, 3)], log = TRUE)), prior = createPrior(lower = c(-10, 1, -10), upper = c(10, 1, 10)))
  for (s in c("DE", "DEzs", "DREAM", "DREAMzs")) for (parallel in if (s %in% c("DEzs", "DREAMzs")) c(FALSE, TRUE) else FALSE) {
    set.seed(1)
    noise <- if (s == "DEzs") list(eps.add = 0.01) else list(eps = 0.01)
    bsRun <- if (!parallel) bs else createBayesianSetup(function(m) rowSums(dnorm(m[, c(1, 3), drop = FALSE], log = TRUE)), prior = bs$prior, parallel = "external")
    x <- getSample(runMCMC(bsRun, s, c(list(iterations = 10000, message = FALSE), noise)))
    expect_equal(sd(x[, 1]), 1, tolerance = 0.12, info = paste(s, parallel))
    expect_gt(length(unique(x[, 1])), 1000, label = paste(s, parallel, "distinct values")) # before: about 500 or fewer
  }
})

test_that("DR: proposal covariance that correlates a fixed with a free parameter", {
  skip_on_cran()
  bs <- createBayesianSetup(function(x) dnorm(x[1], log = TRUE), prior = createPrior(lower = c(-10, 1), upper = c(10, 1)))
  set.seed(1)
  S <- createProposalGenerator(matrix(c(4, 3.8, 3.8, 4), 2))
  out <- runMCMC(bs, "DR", list(iterations = 20000, optimize = FALSE, proposalGenerator = S, message = FALSE))
  expect_equal(sd(getSample(out)[, 1]), 1, tolerance = 0.1) # 1.5 with the full covariance in the acceptance ratio
})

test_that("AM and DRAM with one parameter recover if the chain has not moved before the adaptation", {
  skip_on_cran()
  expect_equal(updateProposalGenerator(createProposalGenerator(1), c(NA_real_, NA))$covariance[1], 1) # NA: not changed
  bs <- createBayesianSetup(function(x) dnorm(x, log = TRUE), lower = -10, upper = 10)
  for (s in c("AM", "DRAM")) {
    set.seed(1)
    out <- runMCMC(bs, s, list(iterations = 25000, startValue = 3, optimize = FALSE, proposalGenerator = createProposalGenerator(1e6), message = FALSE))
    expect_equal(length(unique(out$chain[1:3000, 1])), 1, info = s)
    x <- getSample(out)[, 1] # before: one value
    expect_equal(c(mean(x), sd(x)), c(0, 1), tolerance = 0.15, info = s)
  }
})
