context("Prior class and prior constructors")

test_that("createBetaPrior is normalised on [lower, upper] (#293)", {
  p <- createBetaPrior(2, 3, lower = 0, upper = 10)
  f <- function(x) sapply(x, function(z) exp(p$density(z)))
  expect_equal(integrate(f, 0, 10)$value, 1, tolerance = 1e-6)
})

test_that("createBetaPrior checks all bounds (#293)", {
  expect_error(createBetaPrior(2, 3, lower = c(0, 1), upper = c(1, 0)), "lower must be smaller than upper")
})

test_that("checkStart checks a start vector (#293)", {
  pr <- createUniformPrior(c(0, 0, 0), c(1, 1, 1))
  expect_error(pr$checkStart(c(5, 5, 5)), "Start values outside the prior range") # #329: error instead of warning
  expect_silent(pr$checkStart(c(0.5, 0.5, 0.5)))
  # a single number that is not a parameter vector (e.g. number of DE chains) is not checked as a start value
  expect_silent(pr$checkStart(3))
})

test_that("runMCMC does not check a number of DE chains as start value (#293)", {
  skip_on_cran()
  bs1 <- createBayesianSetup(function(x) dnorm(x, 0.5, log = TRUE), lower = 0, upper = 1)
  expect_silent(runMCMC(bs1, "DE", settings = list(startValue = 3, iterations = 30, message = FALSE)))
  expect_error(runMCMC(bs1, "Metropolis", settings = list(startValue = 3, iterations = 30, message = FALSE)), "Start values outside the prior range")
})

test_that("DE family accepts an integer number of chains and Z rows", {
  skip_on_cran()
  bs1 <- createBayesianSetup(function(x) dnorm(x, 0.5, log = TRUE), lower = 0, upper = 1)
  for(s in c("DE", "DEzs", "DREAM", "DREAMzs")){
    expect_silent(runMCMC(bs1, s, settings = list(startValue = 4L, iterations = 60, message = FALSE)))
  }
  for(s in c("DEzs", "DREAMzs")){
    expect_silent(runMCMC(bs1, s, settings = list(Z = 50L, iterations = 60, message = FALSE)))
    expect_silent(runMCMC(bs1, s, settings = list(Z = 50, iterations = 60, message = FALSE)))
  }
})

test_that("createPrior sampler has one value per parameter", {
  pc <- createPrior(lower = rep(-5, 3), upper = rep(5, 3))
  expect_length(pc$sampler(), 3)
  expect_equal(dim(pc$sampler(4)), c(4, 3))
})

test_that("createPrior without sampler samples from the density within the bounds (#63)", {
  skip_on_cran()
  set.seed(1)
  p <- createPrior(density = function(x) sum(dnorm(x, rep(c(0, 3), 2), log = TRUE)), lower = rep(-10, 4), upper = rep(10, 4))
  expect_length(p$sampler(), 4)
  x <- p$sampler(1000)
  expect_equal(dim(x), c(1000, 4))
  expect_lt(max(abs(colMeans(x) - c(0, 3))), 0.2)
  expect_lt(max(abs(apply(x, 2, sd) - 1)), 0.15)
})

test_that("createPrior without sampler: zero density on most of the box, fixed parameter, no sampling at setup (#63)", {
  skip_on_cran()
  set.seed(1)
  # a density with zero support on most of the box (simplex); the SMC run used to not terminate
  ps <-createPrior(density = function(x) if (sum(x) < 1) 0 else -Inf, lower = rep(0, 3), upper = rep(1, 3))
  expect_lt(abs(mean(ps$sampler(1000)[, 1]) - 0.25), 0.03)
  # fixed parameter
  pf <- createPrior(density = function(x) sum(dnorm(x, log = TRUE)), lower = c(-5, 2, -5), upper = c(5, 2, 5))
  xf <- pf$sampler(20)
  expect_true(all(xf[, 2] == 2))
  expect_length(pf$sampler(), 3)
  # no density evaluations to sample at setup creation or start value check (cost)
  n <- 0
  dens <- function(x) { n <<- n + 1; sum(dnorm(x, log = TRUE)) }
  bs <- createBayesianSetup(function(x) -sum(x^2), prior = dens, lower = rep(-5, 2), upper = rep(5, 2))
  expect_equal(bs$numPars, 2)
  bs$prior$checkStart(NULL)
  expect_lt(n, 50)
  # support too small to be found by uniform draws: no error at creation, clear error when sampling
  pn <- createPrior(density = function(x) ifelse(x > 9.999999, 0, -Inf), lower = 0, upper = 10)
  expect_error(pn$sampler(), "provide a sampler")
})

test_that("createPrior without sampler: reproducible with set.seed, many draws are cheap, failing density gives its own error (#63)", {
  skip_on_cran()
  n <- 0
  p <- createPrior(density = function(x) { n <<- n + 1; sum(dnorm(x, log = TRUE)) }, lower = rep(-5, 2), upper = rep(5, 2))
  set.seed(2); a <- p$sampler(3)
  set.seed(2); b <- p$sampler(3)
  expect_identical(a, b) # also for the first draw: the SMC does not use the random numbers of the session
  n1 <- n
  expect_equal(dim(p$sampler(5000)), c(5000, 2))
  expect_equal(n, n1) # no new SMC run
  expect_error(createPrior(density = function(x) sum(x)[c(1, 1)], lower = 0, upper = 1)$sampler(), "single number")
  expect_error(createPrior(density = function(x) stop("broken"), lower = 0, upper = 1)$sampler(), "broken")
  # a density that fails or is NA only in a part of the box is treated as zero there
  pe <- createPrior(density = function(x) if (x < 0) stop("outside") else dnorm(x, log = TRUE), lower = -1, upper = 1)
  x <- pe$sampler(50)
  expect_equal(dim(x), c(50, 1))
  expect_true(all(x >= 0))
})

test_that("marginalPlot does not run the SMC prior sampler by default (#63)", {
  skip_on_cran()
  n <- 0
  dens <- function(x) { n <<- n + 1; sum(dnorm(x, log = TRUE)) }
  bs <- createBayesianSetup(function(x) sum(dnorm(x, 0.5, 1, log = TRUE)), prior = dens, lower = rep(-5, 2), upper = rep(5, 2))
  out <- runMCMC(bs, "Metropolis", settings = list(iterations = 500, startValue = c(0, 0), message = FALSE))
  n0 <- n
  expect_message(marginalPlot(out), "not drawn")
  expect_equal(n, n0) # no SMC run
  expect_message(marginalPlot(out, prior = TRUE), "no sampler provided")
  expect_gt(n, n0)
  n1 <- n
  expect_no_message(marginalPlot(out)) # the pool exists now: the prior is drawn at no cost
  expect_equal(n, n1)
  expect_error(createPrior(density = function(x) "a", lower = 0, upper = 1)$sampler(), "single number")
})

test_that("createPrior without density is a normalised uniform density", {
  expect_equal(createPrior(lower = c(0, 0), upper = c(10, 2))$density(c(3, 1)), -log(20))
  expect_equal(createPrior(lower = 0, upper = Inf)$density(3), 0)
  expect_equal(createPrior(lower = c(0, 1), upper = c(10, 1))$density(c(5, 1)), -log(10)) # fixed parameter
})

test_that("no uniform sampler is built for infinite bounds", {
  ll <- function(x) sum(dnorm(x, log = TRUE))
  expect_error(createPrior(lower = c(-Inf, 0), upper = c(Inf, 1))$sampler(), "sampling function")
  expect_error(createUniformPrior(c(-Inf, 0), c(Inf, 1)), "finite lower and upper")
  expect_error(createBayesianSetup(ll, lower = c(-Inf, 0), upper = c(Inf, 1)), "finite lower and upper")
})

test_that("prior constructors recycle arguments of length 1", {
  expect_length(createBetaPrior(c(2, 2, 2), 3)$sampler(), 3)
  pu <- createUniformPrior(0, c(1, 2, 3))
  expect_length(pu$sampler(), 3)
  expect_true(all(pu$sampler(50) <= rep(c(1, 2, 3), each = 50))) # uniform sampler, no SMC (#63)
  expect_equal(pu$lower, c(0, 0, 0))
  pt <- createTruncatedNormalPrior(c(0, 0), 1, -5, 5)
  expect_equal(pt$lower, c(-5, -5))
  expect_equal(createPrior(lower = 0, upper = c(1, 2))$upper, c(1, 2))
  expect_equal(createPrior(lower = 0, upper = c(1, 2))$lower, c(0, 0))
  expect_error(createUniformPrior(c(0, 0), c(1, 1, 1)), "length 1 or the number of parameters")
  pd <- createPriorDensity(matrix(runif(300), ncol = 3), lower = 0, upper = 1)
  expect_length(pd$sampler(), 3)
  expect_error(createPriorDensity(matrix(runif(300), ncol = 3), lower = c(0, 0), upper = 1), "length 1 or the number of parameters")
})

test_that("print.prior works for a prior without bounds", {
  expect_output(print(createPrior(sampler = function() rnorm(3))), "par 3")
})

test_that("prior density returning NA gives -Inf with a warning", {
  p <- createPrior(density = function(x) NA, lower = c(0, 0), upper = c(1, 1))
  expect_warning(d <- p$density(c(0.5, 0.5)), "NA or NaN")
  expect_equal(d, -Inf)
})

test_that("createPriorDensity works for identical parameters in the sample (eps on the diagonal)", {
  set.seed(1)
  a <- rnorm(500)
  pd <- createPriorDensity(cbind(a = a, b = a), lower = c(-10, -10), upper = c(10, 10))
  expect_true(is.finite(pd$density(c(0, 0))))
  expect_equal(dim(pd$sampler(3)), c(3, 2))
  pdLarge <- createPriorDensity(cbind(a = 1e4 * a, b = 1e4 * a), lower = c(-1e5, -1e5), upper = c(1e5, 1e5))
  expect_true(is.finite(pdLarge$density(c(0, 0))))
})

test_that("createPriorDensity(): best is finite without bounds; other methods give an error", {
  set.seed(1)
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 2), upper = rep(10, 2))
  out <- runMCMC(bs, settings = list(iterations = 900, message = FALSE))
  p <- createPriorDensity(out)
  expect_equal(unname(p$best), unname(colMeans(getSample(out))))
  expect_equal(createPriorDensity(out, lower = c(1, 1), upper = c(2, 2))$best, c(1.5, 1.5)) # finite bounds: midpoint
  expect_equal(unname(createPriorDensity(out, lower = c(1, 1))$best), c(1, 1)) # mean below the lower bound
  expect_error(createPriorDensity(out, method = "other"), "multivariate")
})

# #88 / #340: createPriorDensity() without tmvtnorm, shrinkage, transform and mixture
test_that("createPriorDensity() gives the densities and draws of tmvtnorm 1.7 (d = 2)", {
  set.seed(1)
  x <- cbind(rnorm(400, 1, 2), rnorm(400) + 0.5 * seq(-1, 1, length.out = 400))
  p <- createPriorDensity(x, lower = c(-1, -2), upper = c(4, Inf))
  # reference values from BayesianTools 0.2.0 (tmvtnorm::dtmvnorm / rtmvnorm)
  expect_equal(p$density(rbind(c(0, 0), c(1, 1), c(3.5, -1.5))), c(-2.4913338335015331, -2.7960713880396559, -3.9745464762938196), tolerance = 1e-10) # not identical: rounding differs on macOS arm64
  set.seed(2)
  expect_equal(p$sampler(2), matrix(c(-0.6597726246959148, 1.991284733896155, 0.12021233777178911, -0.72859907454357586), 2), tolerance = 1e-10)
})

test_that("createPriorDensity(): density is deterministic and uses no random numbers", {
  set.seed(1)
  x <- matrix(rnorm(4000), ncol = 4) %*% chol(diag(4) + 0.5)
  p <- createPriorDensity(x, lower = rep(-1, 4), upper = rep(2, 4))
  seed <- .Random.seed
  d1 <- p$density(c(0, 0, 0, 0))
  expect_identical(.Random.seed, seed)
  expect_identical(p$density(c(0, 0, 0, 0)), d1)
})

test_that("createPriorDensity(): densities are normalised on the bounds and match the sampler", {
  set.seed(1)
  x2 <- cbind(rgamma(2000, 1.2), rnorm(2000))
  x2[, 2] <- x2[, 2] + 0.5 * x2[, 1]
  xb <- cbind(c(rnorm(1000, -2, 0.5), rnorm(1000, 2, 0.5)), rnorm(2000))
  integral <- function(p, lo, up) integrate(function(a) sapply(a, function(ai) integrate(function(b) exp(p$density(cbind(ai, b))), lo[2], up[2])$value), lo[1], up[1])$value
  lo <- c(0, -5); up <- c(15, 10)
  expect_equal(integral(createPriorDensity(x2, lower = lo, upper = up), lo, up), 1, tolerance = 1e-3)
  expect_equal(integral(createPriorDensity(x2, lower = lo, upper = up, transform = TRUE), lo, up), 1, tolerance = 1e-3)
  pm <- createPriorDensity(xb, method = "mixture", lower = c(-3, -2), upper = c(4, 3))
  expect_equal(integral(pm, c(-3, -2), c(4, 3)), 1, tolerance = 1e-3)
  # sampler: inside the bounds, and its marginal distribution equals that of the density
  for(p in list(createPriorDensity(x2, lower = lo, upper = up, transform = TRUE), pm)){
    s <- p$sampler(4000)
    expect_true(all(s >= rep(p$lower, each = 4000) & s <= rep(p$upper, each = 4000)))
    a <- seq(p$lower[1], p$upper[1], length.out = 400) # marginal CDF of the density on a grid
    m <- sapply(a, function(ai) integrate(function(b) exp(p$density(cbind(ai, b))), p$lower[2], p$upper[2])$value)
    cdf <- approxfun(a, c(0, cumsum((m[-1] + m[-400]) / 2 * diff(a))), rule = 2)
    expect_gt(suppressWarnings(ks.test(s[1:500, 1], cdf)$p.value), 0.001)
  }
  # 4 parameters: uniform Monte Carlo integral over the box
  x4 <- matrix(rnorm(8000), ncol = 4) %*% chol(diag(4) + 0.5)
  p4 <- createPriorDensity(x4, lower = rep(-1, 4), upper = rep(2, 4))
  u <- matrix(runif(4e4, -1, 2), ncol = 4)
  f <- exp(p4$density(u)) * 3^4
  expect_lt(abs(mean(f) - 1), 3 * sd(f) / sqrt(length(f)))
})

test_that("createPriorDensity(method = \"mixture\") selects the number of components", {
  set.seed(1)
  xg <- matrix(rnorm(3000), ncol = 3)
  expect_equal(createPriorDensity(xg, method = "mixture")$density(c(0, 0, 0)), createPriorDensity(xg)$density(c(0, 0, 0)))
  expect_equal(createPriorDensity(xg, method = "mixture", components = 1)$density(c(1, 0, 0)), createPriorDensity(xg)$density(c(1, 0, 0)))
  xb <- cbind(c(rnorm(1000, -2, 0.5), rnorm(1000, 2, 0.5)), rnorm(2000))
  test <- cbind(c(rnorm(500, -2, 0.5), rnorm(500, 2, 0.5)), rnorm(1000))
  expect_gt(mean(createPriorDensity(xb, method = "mixture")$density(test)) - mean(createPriorDensity(xb)$density(test)), 0.3)
})

test_that("createPriorDensity(method = \"flexible\") is normalised, matches its sampler and describes non-normal margins", {
  set.seed(1)
  r <- function(n){ z <- rnorm(n); cbind(exp(0.8 * z), ifelse(runif(n) < 0.5, -2, 2) + 0.5 * z + 0.3 * rnorm(n)) } # skewed and bimodal, dependent
  x <- r(2000); test <- r(1000)
  p <- createPriorDensity(x, method = "flexible", lower = c(0, -Inf), upper = c(Inf, Inf))
  s <- p$sampler(5000)
  expect_true(all(s[, 1] > 0))
  for(j in 1:2) expect_gt(suppressWarnings(ks.test(s[, j], r(5000)[, j])$p.value), 1e-4)
  expect_lt(abs(cor(s, method = "spearman")[1, 2] - cor(test, method = "spearman")[1, 2]), 0.1)
  z <- log(test[, 1]) / 0.8 # true density: log normal, then normal around -2 or 2
  truth <- dnorm(z, log = TRUE) - log(0.8 * test[, 1]) + log(0.5 * dnorm(test[, 2], 0.5 * z - 2, 0.3) + 0.5 * dnorm(test[, 2], 0.5 * z + 2, 0.3))
  expect_lt(mean(truth - p$density(test)), 0.2) # Kullback-Leibler divergence; above 1 for the multivariate normal
  g <- expand.grid(logx = seq(-5, 5, 0.2), y = seq(-5, 5, 0.2)) # integral of the density on a grid
  expect_equal(sum(exp(p$density(cbind(exp(g$logx), g$y)) + g$logx)) * 0.2^2, 1, tolerance = 0.01)
  expect_equal(p$density(c(0, 1)), -Inf)
  expect_equal(p$density(c(1, Inf)), -Inf)
  expect_length(p$sampler(), 2)
  set.seed(5)
  expect_identical(createPriorDensity(x, method = "flexible", lower = c(0, -Inf), upper = c(Inf, Inf))$density(c(1, 1)), p$density(c(1, 1))) # deterministic
})

test_that("createPriorDensity(method = \"flexible\"): normal, constant, discrete and single parameters", {
  set.seed(1)
  xg <- matrix(rnorm(3000), ncol = 3)
  expect_equal(createPriorDensity(xg, method = "flexible", components = 1)$density(c(1, 0, 0)), createPriorDensity(xg)$density(c(1, 0, 0)), tolerance = 0.05)
  expect_equal(apply(createPriorDensity(xg, method = "flexible", components = 1, scaling = 2)$sampler(5000), 2, sd), rep(2, 3), tolerance = 0.1)
  pc <- createPriorDensity(cbind(xg[, 1], 3), method = "flexible")
  expect_equal(pc$density(c(0, 3)), createPriorDensity(cbind(xg[, 1], 3))$density(c(0, 3)), tolerance = 0.05)
  expect_equal(pc$sampler(10)[, 2], rep(3, 10), tolerance = 1e-3)
  expect_true(is.finite(createPriorDensity(matrix(sample(c(0, 1), 2000, TRUE)), method = "flexible")$density(0.5)))
  expect_error(createPriorDensity(xg, method = "flexible", lower = rep(0, 3)), "strictly inside")
  set.seed(103)
  expect_silent(createPriorDensity(matrix(rlnorm(100), 50), method = "flexible")) # separated components: scores flat up to rounding error
})

test_that("createPriorDensity(): shrinkage keeps the density finite for samples not larger than the number of parameters", {
  set.seed(1)
  x <- matrix(rnorm(40 * 50), ncol = 50)
  expect_true(is.finite(createPriorDensity(x, shrink = TRUE)$density(rep(0, 50))))
  expect_gt(createPriorDensity(x, shrink = TRUE)$density(rep(0, 50)), createPriorDensity(x)$density(rep(0, 50)))
  pc <- createPriorDensity(cbind(rnorm(100), 1, rnorm(100)), shrink = TRUE) # constant parameter
  expect_true(is.finite(pc$density(c(0, 1, 0))))
})

test_that("createPriorDensity(transform = TRUE) needs sample values strictly inside the bounds", {
  x <- cbind(runif(100), runif(100))
  expect_error(createPriorDensity(x, lower = c(0.5, 0), upper = c(1, 1), transform = TRUE), "strictly inside")
  p <- createPriorDensity(x, lower = c(0, 0), upper = c(1, 1), transform = TRUE)
  expect_equal(p$density(c(0, 0.5)), -Inf)
  expect_equal(p$density(c(1.2, 0.5)), -Inf)
})

test_that("createPriorDensity(): fixed parameters, bounds without mass and discrete parameters give clear results", {
  set.seed(1)
  expect_error(createPriorDensity(cbind(rnorm(100), 1), lower = c(-3, 1), upper = c(3, 1)), "smaller than upper")
  expect_error(createPriorDensity(matrix(rnorm(200), ncol = 2), lower = c(50, 50), upper = c(60, 60)), "less than 1e-6")
  xd <- cbind(sample(1:3, 2000, TRUE), rnorm(2000))
  pd <- createPriorDensity(xd, method = "mixture")
  set.seed(5)
  expect_identical(createPriorDensity(xd, method = "mixture")$density(c(2, 0)), pd$density(c(2, 0))) # k-means starts use a fixed seed
  expect_gt(pd$density(c(2.5, 0)), -10) # no components collapsed onto the discrete values
  expect_gt(createPriorDensity(cbind(0.01 * xd[, 1], xd[, 2]), method = "mixture")$density(c(0.025, 0)), -10) # also for values closer than eps allows
  expect_error(createPriorDensity(matrix(rnorm(2000), ncol = 2), lower = c(9, 9), upper = c(10, 10)), "less than 1e-6")
  expect_true(is.finite(createPriorDensity(matrix(sample(c(0, 1), 2000, TRUE)), method = "mixture")$density(0.5)))
})

test_that("createPriorDensity(): many draws are fast and equal single draws with the same seed (#88)", {
  set.seed(1)
  x <- matrix(rnorm(600), ncol = 3)
  p <- createPriorDensity(x, lower = c(0, 0, -1), upper = c(2, Inf, 2))
  set.seed(2)
  many <- p$sampler(200)
  set.seed(2)
  expect_equal(many, t(replicate(200, p$sampler())), tolerance = 1e-10)
  expect_equal(dim(p$sampler(1)), c(1, 3))
  expect_equal(dim(p$sampler(2.5)), c(2, 3)) # rounded down, as before
  expect_equal(dim(createPriorDensity(x[, 1, drop = FALSE], transform = TRUE, lower = -10)$sampler(5)), c(5, 1))
  # user samplers that ignore n are still called once per draw
  expect_equal(dim(createPrior(sampler = function(n = 1) c(1, 2))$sampler(4)), c(4, 2))
  skip_on_cran()
  expect_lt(system.time(p$sampler(1e5))[["elapsed"]], 15) # took 30 to 50 s with one sampler call per draw
})

test_that("createPriorDensity(): the warning about a slow rejection sampler is given once, at creation (#88)", {
  set.seed(1)
  x <- matrix(rnorm(400), ncol = 2)
  expect_warning(p <- createPriorDensity(x, lower = c(2, 1), upper = c(4, 4)), "rejection sampler is slow")
  expect_silent(p$sampler(5))
})

test_that("createTruncatedNormalPrior(): best is finite with infinite bounds (#88)", {
  expect_equal(createTruncatedNormalPrior(c(0, 1, 0), 1, c(-Inf, 2, -1), c(Inf, Inf, 3))$best, c(0, 2, 1))
  expect_equal(createTruncatedNormalPrior(1, 1, c(-Inf, -Inf), c(Inf, 0))$best, c(1, 0))
})

test_that("createPrior(): draws of a user sampler outside the bounds are drawn again", {
  dens <- function(x) sum(dnorm(x, log = TRUE))
  set.seed(1)
  p <- createPrior(dens, sampler = function() rnorm(2), lower = c(0.5, -1), upper = c(10, 1))
  x <- p$sampler(2000)
  expect_true(all(x[, 1] >= 0.5 & abs(x[, 2]) <= 1))
  expect_equal(mean(x[, 1]), dnorm(0.5) / pnorm(-0.5), tolerance = 0.03) # mean of the truncated normal
  expect_true(all(replicate(50, p$sampler())[1, ] >= 0.5))
  # draws inside the bounds stay unchanged
  p <- createPrior(dens, sampler = function() rnorm(2), lower = c(-50, -50), upper = c(50, 50))
  set.seed(1); x <- p$sampler(10)
  set.seed(1); expect_identical(x, t(replicate(10, rnorm(2))))
  # a bound on one side, one parameter
  p <- createPrior(function(x) dnorm(x, log = TRUE), sampler = function() rnorm(1), lower = 0)
  expect_true(all(p$sampler(200) >= 0))
  p <- createPrior(dens, sampler = function() rnorm(1), lower = 50, upper = 60)
  expect_error(p$sampler(3), "hardly any draw")
  expect_error(p$sampler(), "hardly any draw")
})

test_that("createPriorDensity(): eps is relative to the variance (#88)", {
  set.seed(1)
  x <- cbind(rnorm(500, sd = 1e-8), 5, rnorm(500, sd = 1e3))
  for (args in list(list(), list(shrink = TRUE), list(method = "mixture", components = 1:2))) {
    y <- do.call(createPriorDensity, c(list(x), args))$sampler(5000)
    expect_equal(apply(y, 2, sd)[-2] / apply(x, 2, sd)[-2], c(1, 1), tolerance = 0.05)
    expect_equal(range(y[, 2]), c(5, 5), tolerance = 1e-4) # constant in the sample
  }
  p <- createPriorDensity(cbind(x[, 1], 2 * x[, 1])) # perfectly correlated
  expect_true(is.finite(p$density(c(0, 0))))
})

test_that("createPriorDensity(): clear error if the mass between the bounds is numerically zero", {
  set.seed(3)
  x <- mvtnorm::rmvnorm(500, c(1, 3), matrix(c(1, .8, .8, 2), 2))
  expect_error(createPriorDensity(x, lower = c(9, 0), upper = c(10, 1)), "less than 1e-6 of the fitted density")
})
