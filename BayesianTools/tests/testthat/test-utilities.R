context("Test utility functions")

skip_on_cran()

# sampleEquallySpaced
test_that("sampleEquallySpaced returns right number of samples", {
  # number of tests
  n_tests = 250
  
  # maximumum number of samples
  max_n_samples = 1000
  
  # the target length should sometimes be lower or higher than the max_n_samples to simulate errors
  # the higher the margin the more of these errors will occur
  margin <- round(max_n_samples * 0.05)
  
  # vectors
  for (i in 1:n_tests) {
    # create vector of random length
    vec <- rep(1, sample(1:max_n_samples, 1))
    # create random target length for sampling
    test_len <- sample((1 - margin):(max_n_samples + margin), 1)
    
    # try to sample vector to target length test_len
    result <- suppressWarnings(sampleEquallySpaced(vec, test_len))
    
    if (test_len <= 1) {
      expect_true(length(result) == 1)
    } else if (test_len >= length(vec)) {
      expect_true(length(result) == length(vec))
    } else {
      expect_true(length(result) == test_len)
    }
  }
  
  # matrices
  
  # max number of columns in test matrix
  max_n_col = 10;
  
  for (i in 1:n_tests) {
    # random number of columns
    n_col = sample(2:max_n_col, 1)
    # create matrix of random length
    vec <- rep(1, sample(1:max_n_samples, 1) * n_col)
    mat <- matrix(vec, ncol = n_col)
    
    # create random target length for sampling
    test_len <- sample((1 - margin):(max_n_samples + margin), 1)
    
    #try to sample matrix to target length test_len
    result <- suppressWarnings(sampleEquallySpaced(mat, test_len))
    
    if (test_len <= 1) {
      expect_true(length(result) == n_col)
    } else if (test_len >= nrow(mat)) {
      expect_true(nrow(result) == nrow(mat))  
    } else {
      expect_true(nrow(result) == test_len)
    }
  }
})


# test various prior/bayesianSetup print outputs
test_that("test bayesianSetup and prior print functions",{
  
  prior = createPrior(sampler =  function(n=1) return(cbind(rnorm(n),rnorm(n), rnorm(n))))
  ll = testDensityMultiNormal
  
  expect_output(print(createBayesianSetup(likelihood = ll,  lower = c(-10,3), upper =c(10,5))))
  expect_output(print(createBayesianSetup(likelihood = ll, prior = prior )))
  expect_output(print(createBayesianSetup(likelihood = ll, prior = prior, names = c("A","B","C"))))
  expect_error(print(createBayesianSetup(likelihood = ll)))
  expect_output(print(createPrior(sampler =  function(n=1) return(cbind(rnorm(n),rnorm(n), rnorm(n))))))
  expect_output(print(createUniformPrior(lower = c(0,0), upper = c(1,5))))
  expect_error(createUniformPrior(lower = c(0,0), upper = c(0,5)), "lower must be smaller than upper") # #329: density was NaN everywhere
  expect_output(print(createTruncatedNormalPrior(c(0,0),c(0.4,5), lower = c(-2,-2), upper = c(1,1))))
  
})



test_that("test densities accept a covariance matrix as sigma (#341)", {
  S <- diag(c(1, 2, 3)); x <- c(1, 0, -1)
  ref <- mvtnorm::dmvnorm(x, sigma = S, log = TRUE)
  expect_equal(testDensityMultiNormal(x, sigma = S), ref)
  expect_equal(generateTestDensityMultiNormal(sigma = S)(x), ref)
  expect_equal(dim(generateTestDensityMultiNormal(sigma = S, sample = TRUE)(5)), c(5L, 3L))
})

test_that("testDensityBanana() needs a vector of length 2", {
  expect_error(testDensityBanana(matrix(0, 2, 2)), "vector of 2 parameters")
  expect_true(is.finite(testDensityBanana(c(0, 1))))
})

test_that("convertCoda() output without likelihood works in plots and DIC, also for one parameter as a vector", {
  set.seed(1)
  chains <- function(d) coda::mcmc.list(lapply(1:2, function(i) coda::mcmc(if (d == 1) rnorm(100) else matrix(rnorm(100 * d), 100))))
  pdf(NULL); on.exit(dev.off())
  for (d in 1:2) {
    out <- convertCoda(chains(d))
    expect_equal(dim(getSample(out)), c(200, d))
    expect_message(marginalPlot(out), "no sampler")
    expect_message(plotDiagnostic(out, start = 50), "DIC is not available")
    expect_true(is.na(DIC(out)$DIC))
  }
  expect_equal(dim(getSample(convertCoda(chains(1)[[1]]))), c(100, 1))
})

test_that("getSampleDistance(type = 'KL') warns about repeated rows", {
  skip_if_not_installed("FNN")
  set.seed(1)
  x <- matrix(rnorm(200), 100); y <- matrix(rnorm(200), 100)
  expect_warning(getSampleDistance(x, y[rep(1:5, each = 20), ], "KL"), "repeated rows")
  expect_warning(getSampleDistance(x, y, "KL"), NA)
})

test_that("plotSensitivity() works if the posterior is -Inf at some values", {
  bs <- createBayesianSetup(function(p) sum(dnorm(1:5, p[1], p[2], log = TRUE)), lower = c(-5, 0), upper = c(5, 10))
  pdf(NULL); on.exit(dev.off())
  expect_true(any(plotSensitivity(bs)[[2]]$resp == -Inf))
})

test_that("output functions work with a parameter fixed by lower == upper", {
  bs <- createBayesianSetup(function(x) dnorm(x[1], log = TRUE) + dnorm(x[2], x[1], log = TRUE), prior = createPrior(lower = c(-10, -10, 1), upper = c(10, 10, 1)))
  set.seed(1)
  out <- runMCMC(bs, "DEzs", list(iterations = 6000, nrChains = 2, message = FALSE))
  for (m in c("Chib", "Bridge")) expect_equal(marginalLikelihood(out, method = m)$ln.ML, log(1 / 400), tolerance = 0.2, scale = 1) # Chib: Inf, Bridge: error before
  psrf <- gelmanDiagnostics(out)$psrf[, 1]
  expect_true(all(psrf[1:2] < 1.2)) # all NA before
  expect_false(is.finite(psrf[3]))
})

test_that("DIC() of a single row uses the parameter vector", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 3), upper = rep(10, 3))
  out <- runMCMC(bs, "Metropolis", list(iterations = 100, message = FALSE))
  expect_equal(DIC(out, start = 101)$Dhat, -2 * bs$likelihood$density(getSample(out, start = 101)[1, ]))
})

test_that("plotSensitivity() uses the plotting range and best values of the setup", {
  ll <- function(x) sum(dnorm(x, log = TRUE))
  pdf(NULL); on.exit(dev.off())
  s <- plotSensitivity(createBayesianSetup(ll, lower = c(-50, -50), upper = c(50, 50), plotLower = c(-2, -1), plotUpper = c(2, 1), plotBest = c(0.5, 0)), selection = 2:1)
  expect_equal(range(s[[1]]$par), c(-1, 1))
  expect_equal(range(s[[2]]$par), c(-2, 2))
  expect_equal(s$reference, c(0, 0.5))
  s <- plotSensitivity(createBayesianSetup(ll, lower = c(-50, -50), upper = c(50, 50), best = c(1, 2)))
  expect_equal(range(s[[1]]$par), c(-50, 50))
  expect_equal(s$reference, c(1, 2))
  # one value for all parameters, also after fixParameters(); names of the parameters are kept
  bs <- createBayesianSetup(function(x) ll(x[c("a", "b", "c")]), lower = c(a = -5, b = -5, c = -5), upper = rep(5, 3), best = c(a = 1, b = 2, c = 0), plotLower = -1, plotUpper = 2)
  expect_equal(range(plotSensitivity(bs)[[3]]$par), c(-1, 2))
  bs <- createBayesianSetup(ll, lower = rep(-5, 3), upper = rep(5, 3), plotLower = -1, plotUpper = 2, plotBest = 0)
  expect_equal(range(plotSensitivity(fixParameters(bs, 1, 1))[[2]]$par), c(-1, 2))
})

test_that("likelihoodAR1() is the density of a stationary process, also for one observation", {
  sd <- 0.7; a <- 0.6
  exact <- function(r) { # multivariate normal with the stationary covariance
    S <- sd^2 / (1 - a^2) * a^abs(outer(seq_along(r), seq_along(r), "-"))
    -0.5 * (length(r) * log(2 * pi) + c(determinant(S)$modulus) + c(r %*% solve(S, r)))
  }
  r <- c(0.4, -0.3, 1.1, 0.2)
  for (n in 1:4) expect_equal(likelihoodAR1(r[1:n], rep(0, n), sd, a), exact(r[1:n]))
  expect_equal(likelihoodAR1(1, 1.2, sd, 0), dnorm(0.2, 0, sd, log = TRUE))
})
