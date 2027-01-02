context("Input checks and console output (#329, #331, #199)")

ll2 <- function(x) sum(dnorm(x, log = TRUE))

test_that("prior constructors reject invalid parameters (#329)", {
  expect_error(createBetaPrior(a = -1, b = 2), "a and b must be positive")
  expect_error(createBetaPrior(a = 1, b = 2, lower = 1, upper = 1), "lower must be smaller than upper")
  expect_error(createUniformPrior(lower = 1, upper = 1), "lower must be smaller than upper")
  expect_error(createTruncatedNormalPrior(mean = 0, sd = 0, lower = -1, upper = 1), "sd must be positive")
  expect_error(createTruncatedNormalPrior(mean = 0, sd = 1, lower = 1, upper = -1), "lower must be smaller than upper")
  expect_silent(createTruncatedNormalPrior(mean = 0, sd = c(1, 2), lower = -1, upper = 1))
})

test_that("runMCMC rejects invalid nrChains (#329)", {
  bs <- createBayesianSetup(ll2, lower = c(-5, -5), upper = c(5, 5))
  for (n in list(0, -1, 1.5, "2")) expect_error(runMCMC(bs, settings = list(nrChains = n, iterations = 30, message = FALSE)), "nrChains must be a positive whole number")
})

test_that("start values outside the prior give an error (#329)", {
  bs <- createBayesianSetup(ll2, lower = c(-5, -5), upper = c(5, 5))
  expect_error(runMCMC(bs, "Metropolis", settings = list(startValue = c(20, 0), iterations = 30, message = FALSE)), "Start values outside the prior range")
  expect_error(runMCMC(bs, "DEzs", settings = list(startValue = rbind(c(0, 0), c(20, 0), c(1, 1)), iterations = 30, message = FALSE)), "row\\(s\\) 2 of startValue")
})

test_that("gibbsProbabilities of wrong length give an error (#329)", {
  bs <- createBayesianSetup(ll2, lower = c(-5, -5), upper = c(5, 5))
  expect_error(runMCMC(bs, "Metropolis", settings = list(gibbsProbabilities = c(1, 1, 1), iterations = 30, message = FALSE)), "gibbsProbabilities must have one entry per parameter \\(2\\), but has 3")
})

test_that("a warning if no recorded sample has a finite posterior (#329)", {
  bs <- createBayesianSetup(function(x) NaN, lower = c(-5, -5), upper = c(5, 5))
  for (s in c("Metropolis", "DE", "DEzs", "DREAM", "DREAMzs", "Twalk")){
    warned <- capture_warnings(suppressMessages(out <- runMCMC(bs, s, settings = c(list(iterations = 60, nrChains = 2, message = FALSE), if (s == "Metropolis") list(optimize = FALSE)))))
    expect_length(warned, 2) # one per chain
    expect_match(warned, "^Chain [12] of 2: .*not finite for any recorded sample", info = s)
    expect_equal(ncol(getSample(out)), 2)
    expect_error(capture.output(suppressWarnings(suppressMessages({ print(out); summary(out); MAP(out); gelmanDiagnostics(out) }))), NA, info = s)
    expect_warning(suppressMessages(runMCMC(out[[1]])), "not finite for any recorded sample", info = s)
  }
  # start values with posterior -Inf are allowed: the chain can move to finite values
  bs2 <- createBayesianSetup(function(x) if (all(abs(x) < 0.05)) -Inf else ll2(x), lower = c(-5, -5), upper = c(5, 5))
  set.seed(1)
  out <- runMCMC(bs2, "Metropolis", settings = list(startValue = c(0, 0), iterations = 300, optimize = FALSE, message = FALSE))
  expect_true(all(is.finite(out$chain[-1, "LP"])))
})

test_that("a likelihood returning several values gives an error with matrix evaluation (#329)", {
  ll <- function(x) if (is.matrix(x)) cbind(x[, 1], x[, 2]) else x
  bs <- createBayesianSetup(ll, lower = c(-5, -5), upper = c(5, 5), parallel = "external")
  expect_error(runMCMC(bs, settings = list(iterations = 60, message = FALSE)), "returned 6 values for 3 parameter vectors")
  l <- createLikelihood(function(x) x[, 1][1], parallel = "external", catchDuplicates = FALSE)
  expect_error(l$density(rbind(c(0, 0), c(1, 1))), "returned 1 value for 2 parameter vectors")
})

test_that("a likelihood returning several values gives an error with a cluster (#329)", {
  skip_on_cran()
  bs <- createBayesianSetup(function(x) dnorm(x, log = TRUE), lower = c(-5, -5), upper = c(5, 5), parallel = 1)
  on.exit(stopParallel(bs))
  expect_error(withCallingHandlers(runMCMC(bs, settings = list(iterations = 60, message = FALSE)),
                                 warning = function(w) stop("unexpected warning: ", conditionMessage(w))),
               "returned 6 values for 3 parameter vectors")
})

test_that("names of wrong length: error message in correct grammar", {
  expect_error(createBayesianSetup(ll2, lower = c(-5, -5), upper = c(5, 5), names = "a"), "names has 1 entry, but the model has 2 parameters")
  expect_error(createBayesianSetup(ll2, lower = -5, upper = 5, names = c("a", "b")), "names has 2 entries, but the model has 1 parameter\\.")
})

test_that("parallel = 'auto' is converted when createBayesianSetup gets a likelihood object", {
  l <- createLikelihood(ll2)
  expect_warning(bs <- createBayesianSetup(l, lower = c(-5, -5), upper = c(5, 5), parallel = "auto"), "does not change how it evaluates")
  expect_true(isTRUE(bs$parallel))
})

test_that("print of sampler output has no [1] and no quotes (#331)", {
  bs <- createBayesianSetup(ll2, lower = c(-5, -5), upper = c(5, 5))
  out <- runMCMC(bs, settings = list(iterations = 60, message = FALSE))
  expect_match(capture.output(print(out))[1], "^mcmcSampler - you can use")
  outL <- runMCMC(bs, settings = list(iterations = 60, nrChains = 2, message = FALSE))
  expect_match(capture.output(print(outL))[1], "^mcmcSamplerList - you can use")
})

test_that("Metropolis optimisation reports rounded values (#331)", {
  bs <- createBayesianSetup(ll2, lower = c(-5, -5), upper = c(5, 5))
  msg <- character()
  withCallingHandlers(capture.output(runMCMC(bs, "Metropolis", settings = list(iterations = 60, startValue = c(1, 1)))),
                      message = function(m) {msg <<- c(msg, conditionMessage(m)); invokeRestart("muffleMessage")})
  msg <- grep("Optimization finished", msg, value = TRUE)
  expect_length(msg, 1)
  num <- as.numeric(regmatches(msg, gregexpr("-?[0-9.]+(e-?[0-9]+)?", msg))[[1]])
  expect_equal(num, signif(num, 4)) # at most 4 significant digits
  expect_match(msg, "; ") # covariance rows separated
})

test_that("parallel message has spaces around the number of cores (#331)", {
  skip_on_cran()
  expect_message(bs <- createBayesianSetup(ll2, lower = c(-5, -5), upper = c(5, 5), parallel = 1), "created with 1 cores")
  stopParallel(bs)
})

test_that("marginalLikelihood(method = 'Bridge') prints no iteration lines (#331)", {
  skip_if_not_installed("bridgesampling")
  bs <- createBayesianSetup(ll2, lower = c(-5, -5), upper = c(5, 5))
  out <- runMCMC(bs, settings = list(iterations = 3000, message = FALSE)) # rows 501 to 1000 of 3 chains: more samples than numSamples = 1000
  expect_silent(marginalLikelihood(out, method = "Bridge", start = 501))
})

test_that("a parallel run continues after its cluster has been stopped (#199)", {
  skip_on_cran()
  bs <- suppressMessages(createBayesianSetup(ll2, lower = c(-5, -5), upper = c(5, 5), parallel = 2))
  out <- runMCMC(bs, settings = list(iterations = 60, message = FALSE))
  stopParallel(bs) # the stored cluster is now invalid, as in a new R session
  cl2 <- parallel::makeCluster(2) # may take over the connection numbers of the stopped cluster
  on.exit(parallel::stopCluster(cl2), add = TRUE)
  expect_message(out2 <- runMCMC(out, settings = list(iterations = 60, message = FALSE)), "creating a new one")
  on.exit(stopParallel(out2$setup), add = TRUE)
  expect_gt(nrow(getSample(out2)), nrow(getSample(out)))
  expect_length(out2$setup$likelihood$cl, 2)
  # a list of chains gets one new cluster
  outL <- runMCMC(out2$setup, settings = list(iterations = 60, nrChains = 2, message = FALSE))
  stopParallel(out2$setup)
  expect_message(outL2 <- runMCMC(outL, settings = list(iterations = 60, message = FALSE)), "creating a new one")
  expect_identical(outL2[[1]]$setup$likelihood$cl, outL2[[2]]$setup$likelihood$cl)
  stopParallel(outL2[[1]]$setup)
})

test_that("continuing a list of chains keeps the setup of each chain", {
  b1 <- createBayesianSetup(function(x) sum(dnorm(x, -3, log = TRUE)), lower = c(-5, -5), upper = c(5, 5))
  b2 <- createBayesianSetup(function(x) sum(dnorm(x, 3, log = TRUE)), lower = c(-5, -5), upper = c(5, 5))
  l <- createMcmcSamplerList(list(runMCMC(b1, settings = list(iterations = 300, message = FALSE)),
                                  runMCMC(b2, settings = list(iterations = 300, message = FALSE))))
  l2 <- runMCMC(l, settings = list(iterations = 300, message = FALSE))
  expect_identical(l2[[2]]$setup$likelihood, b2$likelihood)
})

test_that("DE warns if there are too few internal chains", {
  run <- function(d, N, ...) runMCMC(createBayesianSetup(ll2, lower = rep(-5, d), upper = rep(5, d)), "DE", list(startValue = N, iterations = 60, message = FALSE, ...))
  expect_warning(run(2, 3), "too few for 2 parameters.*\\(4\\)")
  expect_warning(run(5, 6), "too few for 5 parameters")
  expect_warning(run(2, 4), NA)
  expect_warning(run(1, 3), NA)
  # parameters fixed by lower == upper do not count
  bs <- createBayesianSetup(ll2, createPrior(lower = c(-5, -5, 1), upper = c(5, 5, 1)))
  expect_warning(runMCMC(bs, "DE", list(startValue = 4, iterations = 60, message = FALSE)), NA)
})

test_that("VSEM needs 11 parameters", {
  pars <- VSEMgetDefaults()$best
  expect_error(VSEM(pars[1:8], 1:3), "needs 11 parameters")
  expect_error(VSEM(pars[1:8], 1:3, C = FALSE), "needs 11 parameters")
  expect_error(vsemC(pars[1:8], 1:3), "needs 11 parameters")
  expect_equal(VSEM(c(pars, 1), 1:3), VSEM(pars, 1:3))
})

test_that("priors, setups and likelihoods: clear errors and warnings for wrong input", {
  expect_error(createBetaPrior(2, 2, 0, Inf), "finite lower and upper")
  expect_error(createPrior(function(x) dnorm(x, log = TRUE), lower = c(-1, -1), upper = c(1, 1))$density(c(0, 0)), "must return a single number")
  expect_warning(createPrior(function(x) stop("ups"), lower = -1, upper = 1)$density(0), "set to -Inf: ups")
  expect_error(createBayesianSetup(ll2, lower = 0), "both lower and upper are needed")
  for (p in list("extern", "Auto", 0)) expect_error(createBayesianSetup(ll2, lower = 0, upper = 1, parallel = p), "parallel must be")
  set.seed(1)
  out <- runMCMC(createBayesianSetup(ll2, lower = c(-5, -5), upper = c(5, 5)), settings = list(iterations = 300, message = FALSE))
  expect_warning(suppressMessages(createBayesianSetup(ll2, prior = out, lower = c(0, 0), upper = c(5, 5))), "are ignored if prior is the output")
  expect_error(likelihoodIidNormal(1:21, 1:20, 1), "same length")
  expect_equal(likelihoodIidNormal(1:3, 0, 1), sum(dnorm(1:3, log = TRUE))) # residuals
  expect_error(likelihoodAR1(1:21, 1:20, 1, 0.5), "same length")
})

test_that("functions that need all parameters or other input give a clear error", {
  ll <- function(p, sum = TRUE) { l <- dnorm(1:5, p[1], exp(p[2]), log = TRUE); if (sum) sum(l) else l }
  bs <- createBayesianSetup(ll, lower = c(-5, -2), upper = c(10, 2))
  set.seed(1)
  out <- runMCMC(bs, settings = list(iterations = 900, message = FALSE))
  expect_error(WAIC(out, whichParameters = 1), "needs all parameters")
  expect_error(WAIC(out, which = 1), "needs all parameters")
  expect_error(marginalLikelihood(out, whichParameters = 1), "needs all parameters")
  expect_equal(DIC(out, whichParameters = 1), DIC(out))
  pdf(NULL); on.exit(dev.off())
  expect_error(suppressMessages(plotDiagnostic(out, start = 250, plotWAIC = TRUE, whichParameters = 1)), NA)
  expect_error(mergeChains(out), "needs a list")
  expect_error(getSampleDistance(out, out), "needs matrices")
  expect_error(getSampleDistance(matrix(0, 3, 3), matrix(0, 3, 2)), "same number of columns")
  expect_error(createMcmcSamplerList(list()), "at least one")
  expect_error(getSample(out, thin = "x"), "thin must be")
  expect_error(getCredibleIntervals(1:3), "must be a matrix")
  expect_error(getPredictiveDistribution(out, identity), "must be a matrix")
  expect_error(marginalPlot(out, xrange = 1:3), "xrange must be a vector")
})

test_that("likelihood without a return value, no feasible row, start value outside the support", {
  q <- list(iterations = 300, message = FALSE)
  bs <- createBayesianSetup(function(x) if (x[1] > 0.5) 0, lower = c(0, 0), upper = c(1, 1))
  for (s in c("Metropolis", "DEzs")) expect_error(suppressWarnings(runMCMC(bs, s, c(q, optimize = FALSE))), "but returned nothing")
  # "external", one parameter: the likelihood was called with a matrix of 0 rows
  rows <- NULL
  bs <- createBayesianSetup(function(m) { rows <<- c(rows, nrow(m)); -m[, 1]^2 }, lower = 0, upper = 5, parallel = "external")
  expect_equal(bs$posterior$density(matrix(c(6, 7))), c(-Inf, -Inf))
  expect_null(rows)
  # one parameter: the optimizer ignored the start value and stopped in a region with zero density
  bs <- createBayesianSetup(function(x) if (x > 5) -Inf else dnorm(x, 2, log = TRUE), lower = 0, upper = 100)
  expect_lt(max(getSample(runMCMC(bs, "Metropolis", c(q, startValue = 1.5)))), 5)
  # internal chains that stay at their start value with zero density
  ll <- function(x) if (x[1] > 0) -Inf else sum(dnorm(x, log = TRUE))
  bs <- createBayesianSetup(ll, lower = c(-1, -1), upper = c(1e4, 1))
  X <- cbind(c(-0.5, -0.4, -0.3, -0.2, 5000), c(0, 0.1, 0.2, 0.3, 0.4))
  expect_warning(runMCMC(bs, "DE", c(q, startValue = list(X))), "1 of 5 internal chains ended")
})

test_that("continuing a run with settings that do not apply gives clear messages", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-5, -5), upper = c(5, 5))
  out <- runMCMC(bs, "Metropolis", list(iterations = 200, message = FALSE))
  expect_error(runMCMC(out, settings = list(nrChains = 3)), "nrChains = 1")
  expect_error(runMCMC(out, settings = list(DRlevels = 2)), "proposalScaling")
  expect_message(runMCMC(out, settings = list(iterations = 100, startValue = c(1, 1), message = TRUE)), "startValue are ignored")
  expect_silent(runMCMC(out, settings = list(iterations = 100)))
})

test_that("misspelled names in blockUpdate are reported, and a negative burnin gives an error", {
  bs <- createBayesianSetup(ll2, lower = c(-5, -5), upper = c(5, 5))
  run <- function(...) runMCMC(bs, "DEzs", list(iterations = 60, message = FALSE, ...))
  expect_message(run(blockUpdate = list("random", k = 1, groupstart = 5)), "blockUpdate$groupstart", fixed = TRUE)
  expect_silent(run(blockUpdate = list("user", groups = 1:2, pSel = 1, pGroup = c(1, 1), groupStart = 5, groupIntervall = 10)))
  expect_error(run(burnin = -100), "burnin must be 0 or a positive number")
})

test_that("runs of a list with different settings continue with their own settings", {
  bs <- createBayesianSetup(ll2, lower = c(-5, -5), upper = c(5, 5))
  run <- function(...) runMCMC(bs, settings = list(iterations = 300, message = FALSE, ...))
  l <- createMcmcSamplerList(list(run(thin = 1), run(thin = 5)))
  set.seed(1); l2 <- runMCMC(l)
  set.seed(1); single <- lapply(l, runMCMC)
  thin <- function(l) sapply(l, function(x) x$settings$thin)
  expect_equal(thin(l2), c(1, 5))
  for (i in 1:2) expect_equal(l2[[i]]$chain, single[[i]]$chain)
  expect_equal(thin(runMCMC(l, settings = list(thin = 2))), c(2, 2)) # given settings hold for all runs
})

test_that("runMCMC() shows only the first message about failed likelihood evaluations", {
  ll <- function(x) if (x[1] > 0.1) stop("boom") else if (x[1] > 0) stop("other") else if (x[2] > 0) NA else ll2(x)
  bs <- createBayesianSetup(ll, lower = c(-5, -5), upper = c(5, 5))
  set.seed(1)
  m <- capture_messages(runMCMC(bs, "Metropolis", list(iterations = 300, nrChains = 2, optimize = FALSE, startValue = c(-1, -1), message = FALSE)))
  expect_length(m, 4)
  for (text in c("boom", "other")) expect_equal(sum(grepl(text, m)), 1)
  expect_equal(sum(grepl("NA / nan", m)), 1)
  expect_match(m[4], "[0-9]+ error\\(s\\) in the likelihood and [0-9]+ value")
  expect_length(capture_messages(for (i in 1:3) bs$likelihood$density(c(1, 1))), 3) # outside runMCMC(): all
  i <- 0 # always different errors: at most four are shown, and the first NA
  many <- createBayesianSetup(function(x) { i <<- i + 1; if (i > 10 && i < 20) NA else if (i > 1 && i < 30) stop("no. ", i) else ll2(x) }, lower = c(-5, -5), upper = c(5, 5))
  m <- capture_messages(runMCMC(many, "Metropolis", list(iterations = 100, optimize = FALSE, startValue = c(-1, -1), message = FALSE)))
  expect_length(m, 6)
  expect_equal(sum(grepl("NA / nan", m)), 1)
  external <- createBayesianSetup(function(x) ifelse(x[, 1] > 0, NA, -rowSums(x^2)), lower = c(-5, -5), upper = c(5, 5), parallel = "external")
  expect_length(capture_messages(runMCMC(external, "DEzs", list(iterations = 600, message = FALSE))), 2)
  skip_on_cran()
  cluster <- suppressMessages(createBayesianSetup(function(x) if (x[1] > 0) stop("boom") else -sum(x^2), lower = c(-5, -5), upper = c(5, 5), parallel = 1))
  on.exit(stopParallel(cluster))
  m <- capture_messages(runMCMC(cluster, "DEzs", list(iterations = 600, message = FALSE)))
  expect_length(m, 2)
  expect_match(m[1], "boom")
})
