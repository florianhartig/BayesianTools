# Discrete parameters with createProposalGenerator(otherDistribution) (#206)

step <- function(x) sample(c(-1, 1), length(x), replace = TRUE)
w <- c(0.1, 0.2, 0.3, 0.4) # posterior probabilities of the discrete values 1:4

discreteSetup <- function(){
  ll <- function(p) dnorm(p[1], 1, 1, log = TRUE) + log(w[p[2]])
  prior <- createPrior(density = function(p) dunif(p[1], -10, 10, log = TRUE) + log(p[2] %in% 1:4),
                       sampler = function(n = 1) cbind(runif(n, -10, 10), sample.int(4, n, replace = TRUE)),
                       lower = c(-10, 1), upper = c(10, 4))
  createBayesianSetup(ll, prior = prior)
}

test_that("proposal generator with otherDistribution and one continuous parameter", {
  set.seed(1)
  pg <- createProposalGenerator(covariance = 1, otherDistribution = step, otherDistributionLocation = c(0, 1))
  prop <- pg$returnProposal(c(0, 2), scale = 0.5)
  expect_true(prop[2] %in% c(1, 3)) # discrete steps are not scaled
  pg2 <- createProposalGenerator(covariance = 1, scalingFactor = 1, otherDistribution = step, otherDistributionLocation = c(0, 1))
  pg2 <- updateProposalGenerator(pg2, chain = cbind(rnorm(100), sample(1:4, 100, TRUE)))
  expect_equal(dim(pg2$covariance), c(1, 1)) # adapted from the continuous parameter only
  expect_equal(pg2$scalingFactor, 1)
})

test_that("Metropolis, AM and SMC sample the posterior of a discrete parameter", {
  skip_on_cran()
  bs <- discreteSetup()
  pg <- createProposalGenerator(covariance = 1, otherDistribution = step, otherDistributionLocation = c(0, 1))
  set.seed(123)
  runs <- list(
    Metropolis = runMCMC(bs, "Metropolis", settings = list(proposalGenerator = pg, iterations = 20000, message = FALSE)),
    AM = runMCMC(bs, "AM", settings = list(proposalGenerator = pg, iterations = 20000, message = FALSE)),
    SMC = runMCMC(bs, "SMC", settings = list(mutate.method = "Metropolis", proposal = pg, initialParticles = 1500, message = FALSE))
  )
  for(s in names(runs)){
    x <- getSample(runs[[s]])
    expect_true(all(x[, 2] %in% 1:4), info = s)
    expect_equal(as.vector(prop.table(table(factor(x[, 2], levels = 1:4)))), w, tolerance = 0.03, scale = 1, info = s)
    expect_equal(mean(x[, 1]), 1, tolerance = 0.1, scale = 1, info = s)
  }
})

test_that("optimize = TRUE is skipped for proposals with otherDistribution", {
  bs <- discreteSetup()
  pg <- createProposalGenerator(covariance = 1, otherDistribution = step, otherDistributionLocation = c(0, 1))
  expect_message(out <- runMCMC(bs, "Metropolis", settings = list(proposalGenerator = pg, startValue = c(0, 2), iterations = 200, optimize = TRUE)), "optimize = TRUE is ignored")
  expect_equal(unname(out$chain[1, 2]), 2)
})

test_that("DR and DRAM stop before sampling for proposals with otherDistribution", {
  bs <- discreteSetup()
  pg <- createProposalGenerator(covariance = 1, otherDistribution = step, otherDistributionLocation = c(0, 1))
  for(s in c("DR", "DRAM")) expect_error(runMCMC(bs, s, settings = list(proposalGenerator = pg, startValue = c(0, 2), iterations = 200, message = FALSE)), "cannot be combined with a proposalGenerator")
})

# DE family with the setting discrete (#339)

test_that("DE, DEzs, DREAM and DREAMzs sample the posterior of a discrete parameter", {
  skip_on_cran()
  bs <- discreteSetup()
  for(s in c("DE", "DEzs", "DREAM", "DREAMzs")){
    set.seed(2) # all four fail without the setting discrete (master fee221b)
    x <- getSample(runMCMC(bs, s, settings = list(iterations = 30000, burnin = 3000, discrete = 2, message = FALSE)), start = 1)
    expect_true(all(x[, 2] %in% 1:4), info = s)
    expect_equal(as.vector(prop.table(table(factor(x[, 2], levels = 1:4)))), w, tolerance = 0.03, scale = 1, info = s)
    expect_equal(mean(x[, 1]), 1, tolerance = 0.1, scale = 1, info = s)
  }
})

test_that("smcSampler(mutate.method = \"DE\") samples the posterior of a discrete parameter", {
  skip_on_cran()
  # k ~ Poisson(5) on 0:30 and y | k ~ N(k, 0.3): without the setting discrete, k changes only through resampling (mean 4.0 with this seed)
  bs <- createBayesianSetup(function(p) dnorm(p[1], p[2], 0.3, log = TRUE) + dpois(p[2], 5, log = TRUE),
    prior = createPrior(density = function(p) dunif(p[1], -5, 40, log = TRUE) + log(p[2] %in% 0:30),
      sampler = function(n = 1) cbind(runif(n, -5, 40), sample(0:30, n, replace = TRUE)), lower = c(-5, 0), upper = c(40, 30)))
  set.seed(1)
  x <- getSample(runMCMC(bs, "SMC", settings = list(initialParticles = 500, discrete = 2, message = FALSE)))
  expect_true(all(x[, 2] %% 1 == 0))
  expect_equal(mean(x[, 2]), 5, tolerance = 0.4, scale = 1)
  expect_equal(var(x[, 2]), 5, tolerance = 1, scale = 1)
  expect_warning(runMCMC(bs, "SMC", settings = list(initialParticles = 50, resamplingSteps = 1, message = FALSE)), "setting discrete")
  expect_error(suppressWarnings(runMCMC(bs, "SMC", settings = list(initialParticles = 50, mutate.method = "Metropolis", discrete = 2, message = FALSE))), "otherDistribution")
})

test_that("SMC snooker update leaves discrete parameters out of its Hastings correction", {
  set.seed(1)
  x <- cbind(matrix(rnorm(20), 10), 0)
  y <- cbind(matrix(rnorm(6), 3), 100) # z differs from x by 100 in the discrete parameter
  de <- smcDEProposals(x, y, gamma = 1, b = 0, pSnooker = 1, disc = c(FALSE, FALSE, TRUE))
  expect_equal(de$proposals[, 3], x[, 3])
  for(i in 1:10){ # the correction for one of the three possible z
    lh <- sapply(1:3, function(k) 0.5 * (log(sum((de$proposals[i, 1:2] - y[k, 1:2])^2)) - log(sum((x[i, 1:2] - y[k, 1:2])^2))))
    expect_true(any(abs(lh - de$logHastings[i]) < 1e-8))
  }
})

test_that("setting discrete is checked and parameters that look discrete give a warning", {
  bs <- discreteSetup()
  set.seed(1)
  expect_warning(runMCMC(bs, "DEzs", settings = list(iterations = 300, message = FALSE)), "setting discrete")
  expect_warning(runMCMC(bs, "Twalk", settings = list(iterations = 300, message = FALSE)), "Twalk does not support discrete parameters")
  nWarn <- function(expr){ n <- 0; withCallingHandlers(expr, warning = function(w) if(grepl("setting discrete", conditionMessage(w))){ n <<- n + 1; invokeRestart("muffleWarning") }); n }
  expect_equal(nWarn(out <- runMCMC(bs, "DE", settings = list(iterations = 300, nrChains = 2, message = FALSE))), 1) # once, not per chain or restart
  expect_equal(nWarn(runMCMC(out, settings = list(iterations = 300, message = FALSE))), 0)
  expect_warning(runMCMC(bs, "DE", settings = list(iterations = 300, discrete = c(FALSE, TRUE), message = FALSE)), NA)
  expect_warning(runMCMC(bs, "DREAM", settings = list(iterations = 300, discrete = "par 2", message = FALSE)), NA)
  expect_error(runMCMC(bs, "DEzs", settings = list(iterations = 300, discrete = 3, message = FALSE)), "setting discrete must give")
  expect_error(runMCMC(bs, "DEzs", settings = list(iterations = 300, discrete = 1, message = FALSE)), "whole numbers in the start values")
  for(d in list(integer(0), c(NA, TRUE))) expect_error(runMCMC(bs, "DE", settings = list(iterations = 300, discrete = d, message = FALSE)), "setting discrete must give")
  expect_warning(suppressMessages(runMCMC(bs, "Twalk", settings = list(iterations = 300, discrete = 2, message = FALSE))), "Twalk does not support")
  bu <- createBayesianSetup(function(p) sum(dnorm(p, log = TRUE)), lower = c(-5, -5), upper = c(5, 5))
  expect_warning(runMCMC(bu, "DEzs", settings = list(iterations = 300, message = FALSE)), NA) # continuous prior: no warning
})

test_that("Metropolis samplers warn about discrete parameters without a suitable proposal", {
  prior <- createPrior(function(x) if (x[1] %% 1 != 0) -Inf else 0, sampler = function() c(sample(0:10, 1), runif(1, -5, 5)), lower = c(0, -5), upper = c(10, 5))
  bs <- createBayesianSetup(function(x) sum(dnorm(x, 3, log = TRUE)), prior)
  st <- list(iterations = 50, optimize = FALSE, message = FALSE)
  for (s in c("Metropolis", "AM")) expect_warning(runMCMC(bs, s, st), "par 1 are all whole numbers.*otherDistribution", info = s)
  for (s in c("DR", "DRAM")) expect_warning(runMCMC(bs, s, st), "does not support discrete parameters", info = s)
  st$proposalGenerator <- createProposalGenerator(matrix(1), otherDistribution = function(x) sample(c(-1, 1), 1), otherDistributionLocation = c(1, 0))
  expect_warning(runMCMC(bs, "Metropolis", st), NA)
})
