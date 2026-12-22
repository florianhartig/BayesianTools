context("SMC sampler")

# conjugate normal model with two independent means and an informative prior:
# posterior mean 1.079, sd 0.312, log marginal likelihood -25.54
y <- c(1.37, 0.44, 1.86, 1.13, 0.96, 0.24, 1.55, 0.87, 2.01, 0.63)
ll1 <- function(p) sum(dnorm(y, p[1], 1, log = TRUE)) + sum(dnorm(y, p[2], 1, log = TRUE))
prior <- createPrior(density = function(x) sum(dnorm(x, 0, 2, log = TRUE)),
                     sampler = function(n = 1) matrix(rnorm(2 * n, 0, 2), ncol = 2),
                     lower = c(-20, -20), upper = c(20, 20))
setupConj <- createBayesianSetup(function(x) if (is.matrix(x)) apply(x, 1, ll1) else ll1(x), prior = prior)
truth <- c(mean = sum(y) / 10.25, sd = sqrt(1 / 10.25),
           logZ = 2 * mvtnorm::dmvnorm(y, rep(0, 10), diag(10) + 4, log = TRUE))

test_that("smcSampler returns consistent output", {
  set.seed(1)
  out <- smcSampler(setupConj, initialParticles = 200, resamplingSteps = 2)
  expect_s3_class(out, "smcSampler")
  expect_equal(dim(out$particles), c(200, 2))
  expect_equal(tail(out$info$exponents, 1), 1)
  expect_true(all(diff(out$info$exponents) > 0))
  expect_s3_class(out$info$runtime, "proc_time") # runtime also for direct calls (#152)
  # log posterior, likelihood and prior belong to the returned particles
  S <- getSample(out, parametersOnly = FALSE)
  expect_equal(unname(S[, 3:5]), unname(setupConj$posterior$density(S[, 1:2], returnAll = TRUE)))
})

test_that("smcSampler recovers a known posterior and marginal likelihood", {
  skip_on_cran()
  for (m in c("DE", "Metropolis")) {
    set.seed(2)
    out <- smcSampler(setupConj, initialParticles = 2000, mutate.method = m)
    expect_equal(mean(out$particles), unname(truth["mean"]), tolerance = 0.03, scale = 1)
    expect_equal(mean(apply(out$particles, 2, sd)), unname(truth["sd"]), tolerance = 0.03, scale = 1)
    expect_equal(out$info$logZ, unname(truth["logZ"]), tolerance = 0.2, scale = 1)
  }
})

test_that("mutation steps work with a bounded prior", {
  # proposals outside the prior range must be rejected without errors (also at beta = 1)
  bs <- createBayesianSetup(function(x) if (is.matrix(x)) rowSums(dnorm(x, log = TRUE)) else sum(dnorm(x, log = TRUE)),
                            lower = c(-1.5, -1.5), upper = c(1.5, 1.5))
  for (m in c("DE", "Metropolis")) {
    set.seed(3)
    out <- smcSampler(bs, initialParticles = 300, resamplingSteps = 3, mutate.method = m)
    expect_true(all(abs(out$particles) <= 1.5))
  }
})

test_that("SMC works for one parameter", {
  bs <- createBayesianSetup(function(x) dnorm(x, log = TRUE), lower = -10, upper = 10)
  set.seed(7)
  out <- runMCMC(bs, "SMC", list(initialParticles = 300, resamplingSteps = 2, message = FALSE))
  expect_equal(dim(getSample(out)), c(300, 1))
  expect_equal(ncol(getSample(out, parametersOnly = FALSE)), 4)
})

test_that("resampling algorithms select particles proportional to the weights", {
  set.seed(4)
  w <- c(0.5, 0.3, 0.2, rep(0, 7))
  for (method in c("systematic", "residual", "multinomial")) {
    sel <- BayesianTools:::smcResample(log(w), method)
    expect_length(sel, 10)
    expect_true(all(sel %in% 1:3))
  }
  expect_equal(as.vector(table(BayesianTools:::smcResample(log(w), "systematic"))), c(5, 3, 2))
  expect_equal(as.vector(table(BayesianTools:::smcResample(log(w), "residual"))), c(5, 3, 2))
})

test_that("SIR, runMCMC interface, deprecated arguments and lists", {
  set.seed(5)
  out <- smcSampler(setupConj, initialParticles = 300, ess.limit = 1e-10, resamplingSteps = 0, lastMutateSteps = 0)
  expect_length(out$info$exponents, 1)

  expect_warning(smcSampler(setupConj, initialParticles = 100, resamplingSteps = 1, iterations = 10), "deprecated")

  out1 <- runMCMC(setupConj, "SMC", list(initialParticles = 100, resamplingSteps = 1, mutate.method = "Metropolis", message = FALSE))
  expect_equal(out1$settings$mutate.method, "Metropolis")
  out2 <- runMCMC(setupConj, "SMC", list(initialParticles = 100, resamplingSteps = 1, nrChains = 2, message = FALSE))
  expect_s3_class(out2, "smcSamplerList")
  expect_s3_class(createSmcSamplerList(out, out1), "smcSamplerList")
  expect_equal(dim(getSample(out2)), c(200, 2))
})

test_that("initial density, user proposal and diagnostics", {
  # start from N(1, 0.5^2) instead of the prior: same posterior and logZ
  set.seed(8)
  P <- matrix(rnorm(4000, 1, 0.5), ncol = 2)
  dens <- function(x) rowSums(dnorm(x, 1, 0.5, log = TRUE))
  out <- smcSampler(setupConj, initialParticles = list(particles = P, density = dens), resamplingSteps = 5,
                    diagnostics = function(particles) mean(particles))
  expect_equal(mean(out$particles), unname(truth["mean"]), tolerance = 0.05, scale = 1)
  expect_equal(out$info$logZ, unname(truth["logZ"]), tolerance = 0.3, scale = 1)
  expect_length(out$info$diagnostics, length(out$info$exponents))
  out <- smcSampler(setupConj, initialParticles = 200, resamplingSteps = 2, mutate.method = "Metropolis",
                    adaptive = FALSE, proposal = createProposalGenerator(c(0.1, 0.1)))
  expect_equal(dim(out$particles), c(200, 2))
})

test_that("getSampleDistance", {
  set.seed(6)
  x <- matrix(rnorm(4000), ncol = 2)
  expect_equal(getSampleDistance(x, x, type = "D"), 0)
  expect_equal(getSampleDistance(x, x, type = "BH"), 0)
  expect_gt(getSampleDistance(x, x + 1, type = "D"), 0.5)
  expect_length(getSampleDistance(x, x + 1, type = "BHs"), 2)
  z <- matrix(rnorm(500 * 50, sd = 1e-4), ncol = 50) # det() underflows here
  expect_true(is.finite(getSampleDistance(z, z[sample(500), ], type = "BH")))
  skip_if_not_installed("FNN")
  expect_gt(getSampleDistance(x, x + 1, type = "KL"), getSampleDistance(x, matrix(rnorm(4000), ncol = 2), type = "KL"))
})

test_that("smcSampler adds new data to an earlier run (#88)", {
  skip_on_cran()
  set.seed(3)
  ys <- split(rnorm(30, 1, 1), rep(1:3, each = 10))
  llY <- function(y) function(p) sum(dnorm(y, p[1], 1, log = TRUE)) + sum(dnorm(y, p[2], 1, log = TRUE))
  out <- smcSampler(createBayesianSetup(llY(ys[[1]]), prior = prior), initialParticles = 1000, message = FALSE)
  for (k in 2:3) out <- smcSampler(createBayesianSetup(llY(ys[[k]]), lower = c(-20, -20), upper = c(20, 20)), initialParticles = out, message = FALSE) # two updates in a row
  y <- unlist(ys) # conjugate posterior of all data, prior N(0, 2^2)
  expect_equal(colMeans(out$particles), rep(sum(y) / 30.25, 2), tolerance = 0.05, ignore_attr = TRUE)
  expect_equal(apply(out$particles, 2, sd), rep(sqrt(1 / 30.25), 2), tolerance = 0.15, ignore_attr = TRUE)
  # logZ is the marginal likelihood of the last data given the earlier ones
  logZ <- function(y) 2 * mvtnorm::dmvnorm(y, rep(0, length(y)), diag(length(y)) + 4, log = TRUE)
  expect_equal(out$info$logZ, logZ(y) - logZ(unlist(ys[1:2])), tolerance = 0.02)
  rerun <- smcSampler(out$setup, initialParticles = 1000, message = FALSE) # start values from the old posterior
  expect_equal(rerun$info$logZ, out$info$logZ, tolerance = 0.02)
  # start from an MCMC run
  mcmc <- runMCMC(createBayesianSetup(llY(unlist(ys[1:2])), prior = prior), settings = list(iterations = 9000, message = FALSE))
  out2 <- smcSampler(createBayesianSetup(llY(ys[[3]]), lower = c(-20, -20), upper = c(20, 20)), initialParticles = mcmc, message = FALSE)
  expect_equal(unname(colMeans(out2$particles)), rep(sum(y) / 30.25, 2), tolerance = 0.05)
  expect_error(smcSampler(setupConj, initialParticles = out), "must be uniform") # informative new prior
  # runMCMC with several chains, then fixParameters() on the result keeps the old posterior
  mcmc3 <- runMCMC(createBayesianSetup(llY(unlist(ys[1:2])), prior = prior), settings = list(iterations = 3000, nrChains = 2, message = FALSE))
  out3 <- runMCMC(createBayesianSetup(llY(ys[[3]]), lower = c(-20, -20), upper = c(20, 20)), sampler = "SMC", settings = list(initialParticles = mcmc3, message = FALSE))
  expect_equal(unname(colMeans(getSample(out3))), rep(sum(y) / 30.25, 2), tolerance = 0.05)
  fixed <- suppressMessages(fixParameters(out3$setup, 2, 1))
  expect_equal(fixed$posterior$density(1), out3$setup$posterior$density(c(1, 1)))
})

test_that("smcSampler leaves parameters with lower == upper fixed", {
  skip_on_cran()
  ll <- function(p) sum(dnorm(y, p[1], 1, log = TRUE)) # y from the top of this file; p[2] is fixed
  setupFixed <- createBayesianSetup(ll, prior = createPrior(lower = c(-20, 1), upper = c(20, 1)))
  for (m in c("DE", "Metropolis")) {
    set.seed(4)
    out <- smcSampler(setupFixed, initialParticles = 1000, mutate.method = m, message = FALSE)
    expect_true(all(out$particles[, 2] == 1))
    expect_equal(sd(out$particles[, 1]), sqrt(1 / 10), tolerance = 0.04) # flat prior: posterior sd 1 / sqrt(10); edition 2: absolute tolerance
    expect_gt(mean(out$info$acceptance), 0.1)
  }
})
