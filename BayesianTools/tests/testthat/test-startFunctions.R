context("start values given as a function, priors without sampler, draws at the bounds")

ll <- function(x) sum(dnorm(x, log = TRUE))
bs <- createBayesianSetup(ll, lower = rep(-5, 2), upper = rep(5, 2))
quiet <- function(..., iterations = 60) list(iterations = iterations, message = FALSE, ...)

test_that("a function given as startValue or Z is called once per chain, and its values are used", {
  for(s in c("Metropolis", "DE", "DEzs", "DREAM", "DREAMzs", "Twalk")){
    n <- 0
    start <- list()
    f <- function(){ n <<- n + 1; start[[n]] <<- bs$prior$sampler(if(s == "Metropolis") NULL else if(s == "Twalk") 2 else 5) }
    settings <- quiet(startValue = f, nrChains = 2)
    if(s == "Metropolis") settings$optimize <- FALSE
    out <- runMCMC(bs, s, settings)
    expect_equal(n, 2, info = s)
    expect_false(identical(start[[1]], start[[2]]))
    for(i in 1:2) expect_equal(out[[i]]$settings$startValue, start[[i]], info = s)
    if(s == "Metropolis") expect_equal(unname(out[[2]]$chain[1, 1:2]), start[[2]])
    if(s %in% c("DE", "DEzs", "DREAM", "DREAMzs")) expect_equal(unname(sapply(out[[2]]$chain, function(x) x[1, 1:2])), t(start[[2]]), info = s)
  }
  for(s in c("DEzs", "DREAMzs")){
    n <- 0
    out <- runMCMC(bs, s, quiet(Z = function(){ n <<- n + 1; z <<- bs$prior$sampler(20) }))
    expect_equal(n, 1, info = s)
    expect_equal(unname(out$Z[1:20, ]), z, info = s)
  }
  expect_s3_class(runMCMC(bs, "Twalk", quiet(startValue = bs$prior$sampler)), "mcmcSampler") # called with 2
  expect_s3_class(runMCMC(bs, "SMC", list(startValue = function() c(0, 0), initialParticles = 50, message = FALSE)), "smcSampler") # not used
  expect_error(runMCMC(bs, "DEzs", quiet(startValue = function() c(1, 1))), "startValue must return a numeric matrix")
  expect_error(runMCMC(bs, "Metropolis", quiet(startValue = function() NULL)), "startValue must return a numeric vector")
})

test_that("a prior without sampler works with start values", {
  d <- function(x) sum(dnorm(x, log = TRUE))
  start <- matrix(rnorm(20), 10)
  for(setup in list(createBayesianSetup(ll, createPrior(d, lower = c(-Inf, -Inf), upper = c(Inf, Inf))),
                    createBayesianSetup(ll, createPrior(d), names = c("a", "b")))){
    expect_equal(setup$numPars, 2)
    for(s in c("Metropolis", "DE", "DEzs", "DREAM", "DREAMzs", "Twalk")){
      settings <- quiet(startValue = if(s == "Metropolis") start[1, ] else start[1:5, ])
      if(s %in% c("DEzs", "DREAMzs")) settings$Z <- start
      out <- runMCMC(runMCMC(setup, s, settings), settings = quiet())
      expect_s3_class(out, "mcmcSampler")
    }
    expect_error(runMCMC(setup, "DEzs", quiet()), "sampling function of the prior")
  }
  expect_s3_class(runMCMC(setup, "SMC", list(initialParticles = matrix(rnorm(100), 50), message = FALSE)), "smcSampler")
  pdf(NULL)
  on.exit(dev.off())
  expect_message(marginalPlot(out), "no sampler")
  expect_output(print(createPrior(d)), "no bounds")
  expect_error(createBayesianSetup(ll, createPrior(d)), "number of parameters is not known")
})

test_that("prior draws lie inside the bounds, where the density is finite", {
  set.seed(1)
  for(b in list(c(-3, 0.1), c(0.1, 0.7), c(-1, 0), c(-1e6, 1), c(0, 1))) for(ab in list(c(5, 0.05), c(0.05, 5))){
    p <- createBetaPrior(ab[1], ab[2], b[1], b[2])
    x <- p$sampler(1000)
    expect_true(all(x > b[1] & x < b[2] & is.finite(p$density(x))))
    expect_warning(p$checkStart(), NA)
  }
  expect_named(createBetaPrior(2, 2, c(a = 0, b = 0), 1)$sampler(), c("a", "b")) # names from lower
  x <- cbind(1 - rbeta(500, 0.05, 5), 1 + rexp(500)^8 * 1e-9)
  x <- x[x[, 1] > 0 & x[, 1] < 1 & x[, 2] > 1, ]
  p <- createPriorDensity(x, lower = c(0, 1), upper = c(1, Inf), transform = TRUE)
  expect_true(all(is.finite(p$density(p$sampler(2000)))))
})

test_that("createTruncatedNormalPrior(): density for bounds far in a tail", {
  p <- createTruncatedNormalPrior(0, 1, c(-1, 20, -41), c(2, 21, -40))
  expect_true(all(is.finite(p$density(p$sampler(20)))))
  x <- c(0.1, 1, 3) # the same values as before between the tails
  p <- createTruncatedNormalPrior(c(0.3, -1, 2), c(1.7, 0.8, 2.5), c(-2.1, -3, -1), c(1.9, 2.2, 5))
  expect_identical(p$density(x), sum(msm::dtnorm(x, c(0.3, -1, 2), c(1.7, 0.8, 2.5), c(-2.1, -3, -1), c(1.9, 2.2, 5), log = TRUE)))
  for(b in list(c(-1, 2), c(8, 9), c(20, 21), c(-41, -40), c(3, Inf), c(-Inf, 1), c(-Inf, Inf))){
    p <- createTruncatedNormalPrior(0, 1, b[1], b[2])
    if(all(is.finite(b))) expect_equal(integrate(function(x) exp(sapply(x, p$density)), b[1], b[2])$value, 1, tolerance = 1e-6)
    expect_equal(p$density(1), if(b[1] <= 1 && b[2] >= 1) dnorm(1, log = TRUE) - log(pnorm(b[2]) - pnorm(b[1])) else -Inf)
  }
})

test_that("start values with a wrong number of parameters give a clear error", {
  expect_error(runMCMC(bs, "Metropolis", quiet(startValue = 0.1)), "one value per parameter (2), but has 1", fixed = TRUE) # was recycled
  one <- createBayesianSetup(ll, lower = -5, upper = 5)
  expect_error(runMCMC(one, "DEzs", quiet(startValue = function() matrix(100))), "outside the prior range")
  expect_error(runMCMC(bs, "DEzs", quiet(startValue = function() matrix(0, 4, 3))), "one value per parameter (2), but has 3", fixed = TRUE)
})

test_that("consoleUpdates = 0 and too few rows in Z give clear errors", {
  for(s in setdiff(getPossibleSamplerTypes()$BTname, "SMC")) expect_error(suppressMessages(runMCMC(bs, s, list(iterations = 60, consoleUpdates = 0))), "consoleUpdates must be a positive number", info = s)
  expect_s3_class(runMCMC(bs, "DEzs", quiet(consoleUpdates = 0)), "mcmcSampler") # not used without message
  expect_error(runMCMC(bs, "DREAMzs", quiet(DEpairs = 4, Z = 4)), "at least 5 rows, but Z has 4")
  expect_error(runMCMC(bs, "DREAMzs", quiet(DEpairs = 1, Z = 2)), "at least 3 rows, but Z has 2")
  expect_error(runMCMC(bs, "DEzs", quiet(Z = 2)), "at least 3 rows, but Z has 2")
  expect_s3_class(runMCMC(bs, "DREAMzs", quiet(DEpairs = 4, Z = 5, iterations = 300)), "mcmcSampler")
})

test_that("start values drawn from the prior with zero posterior density are drawn again, others are kept", {
  set.seed(1)
  evaluated <- NULL
  half <- function(x) { x <- rbind(x); evaluated <<- rbind(evaluated, x); ifelse(x[, 1] < 0, -Inf, rowSums(dnorm(x, log = TRUE))) }
  bs <- createBayesianSetup(half, lower = rep(-5, 2), upper = rep(5, 2), parallel = "external")
  firstLP <- function(out) if (is.matrix(out$chain)) out$chain[1, "LP"] else sapply(out$chain, function(x) x[1, "LP"])
  for (s in c("Metropolis", "DRAM")) for (o in runMCMC(bs, s, quiet(optimize = FALSE, nrChains = 6))) expect_true(is.finite(firstLP(o)), info = s)
  for (i in 1:5) { # Twalk evaluates its two start values one by one, then the redrawn ones
    evaluated <- NULL
    out <- runMCMC(bs, "Twalk", quiet())
    expect_true(all(is.finite(out$settings$startValue)) && all(out$settings$startValue[, 1] > 0))
    ok <- evaluated[1:2, 1] >= 0
    expect_equal(out$settings$startValue[ok, ], evaluated[1:2, ][ok, ])
    expect_false(any(duplicated(evaluated[1:3, ])))
  }
  start <- rbind(c(-1, 1), c(1, 2))
  expect_equal(suppressWarnings(runMCMC(bs, "Twalk", quiet(startValue = start)))$settings$startValue, start)
  for (s in c("DE", "DREAM")) {
    evaluated <- NULL
    out <- runMCMC(bs, s, quiet(startValue = 12))
    expect_true(all(is.finite(firstLP(out))), info = s)
    first <- evaluated[1:12, ]
    expect_equal(unname(t(sapply(out$chain, function(x) x[1, 1:2])))[first[, 1] >= 0, ], first[first[, 1] >= 0, ], info = s) # valid rows stay
    expect_false(any(duplicated(evaluated[1:15, ])), info = s) # and are not evaluated again
    start <- cbind(c(-1, -2, 1, 2, 3, 4), 1:6 / 6) # given start values are not changed
    out <- suppressWarnings(runMCMC(bs, s, quiet(startValue = start)))
    expect_equal(unname(t(sapply(out$chain, function(x) x[1, 1:2]))), start, info = s)
  }
})
