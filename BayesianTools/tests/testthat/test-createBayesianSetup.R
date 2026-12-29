context("Test createBayesianSetup")

dens <- function(par) {
  d1 <- dunif(par[1], -2, 6, log = TRUE)
  d2 <- dnorm(par[2], mean = 2, sd = 3, log = TRUE)
  return(d1 + d2)
}

samp <- function(n = 1) {
  d1 <- runif(n, -2, 6)
  d2 <- rnorm(n, mean = 2, sd = 3)
  return(cbind(d1,d2))
}

lower = c(-5, -5)
upper = c(5, 5)

prior <- createPrior(density = dens, samp = samp)

ll <- function(x) sum(dnorm(x, log = TRUE)) # multivariate normal ll

# test_that("createBayesianSetup works with prior object input", {
#   testthat::expect_warning({
#     bs1 <- createBayesianSetup(likelihood = ll, prior = prior)
#   }, NA, label = "prior only")
#   testthat::expect_warning({
#     bs2 <- createBayesianSetup(likelihood = ll, prior = prior, priorSampler = samp)
#   }, NA, label = "prior and priorSampler")
#   testthat::expect_warning({
#     bs3 <- createBayesianSetup(likelihood = ll, prior = prior, lower = lower, upper = upper)
#   }, NA, label = "prior and lower/upper")
#   testthat::expect_warning({
#     bs4 <- createBayesianSetup(likelihood = ll, prior = prior, priorSampler = samp, lower = c(-5, -5), upper = c(5, 5))
#   }, NA, label = "prior, priorSampler, and lower/upper")
#   testthat::expect_true({
#     toString(bs1) == toString(bs2) & toString(bs1) == toString(bs3) & toString(bs1) == toString(bs4)
#   }, label = "consistent results")
# })

test_that("createBayesianSetup works with prior function input", {
  testthat::expect_error({
    bs1 <- createBayesianSetup(likelihood = ll, prior = dens)
  }, label = "density only. should throw error")
  testthat::expect_error({
    bs2 <- createBayesianSetup(likelihood = ll, prior = dens, priorSampler = samp)
  }, NA, label = "density and priorSampler")
  testthat::expect_error({
    bs3 <- createBayesianSetup(likelihood = ll, prior = dens, lower = c(-5, -5), upper = c(5, 5))
  }, NA, label = "density and lower/upper")
  testthat::expect_error({
    testthat::expect_warning(bs4 <- createBayesianSetup(likelihood = ll, prior = dens, priorSampler = samp, lower = c(-5, -5), upper = c(5, 5)), "ignored")
    testthat::expect_true({is.null(bs4$prior$lower) & is.null(bs4$prior$upper) & is.null(bs4$prior$best)})
    testthat::expect_true({is.null(bs4$info$plotLower) & is.null(bs4$info$plotUpper) & is.null(bs4$info$plotBest)})
  }, NA, label = "density, priorSampler, and lower/upper")
})

test_that("createBayesianSetup works with lower/upper input", {
  testthat::expect_error({
    bs1 <- createBayesianSetup(likelihood = ll, lower = lower, upper = upper)
    testthat::expect_true({ all (bs1$prior$lower == bs1$info$plotLower & bs1$prior$upper == bs1$info$plotUpper)})
  }, NA, label = "lower/upper only")
  testthat::expect_error({
    bs2 <- createBayesianSetup(likelihood = ll, lower = lower, upper = upper, priorSampler = samp)
    testthat::expect_true({all(bs1$prior$lower == bs1$info$plotLower & bs1$prior$upper == bs1$info$plotUpper)})
  }, NA, label = "lower/upper and priorSampler")
  testthat::expect_true({
    toString(bs1) == toString(bs2)
  }, label = "consistent results")
})


test_that("likelihood properly handles exceptions", {
  
  likelihood = function(x){
    if(x == 1) return(1) 
    if(x == 2) stop()
    if(x == 3) return(Inf)
    if(x == 4) return(-Inf)
    if(x == 5) return(NaN)
    if(x == 6) return(NA)
    if(x == 7) return(F)
    if(x == 8) return("test")
    
  }
  setup <- createBayesianSetup(likelihood, lower = 0.5, upper = 1.5)
  
  expect_equal(setup$posterior$density(1), 1)
  expect_equal(setup$posterior$density(2), -Inf)
  expect_equal(setup$posterior$density(3), -Inf)
  expect_equal(setup$posterior$density(4), - Inf)
  expect_equal(setup$posterior$density(5), - Inf)
  expect_equal(setup$posterior$density(6), - Inf)
  expect_equal(setup$posterior$density(7), -Inf)
  # This doesn't work yet, but not sure if it's neccessary to fix it
  #expect_equal(setup$posterior$density(8), - Inf)
  

})



testthat::test_that("posterior with returnAll gives -Inf likelihood for infeasible matrix rows", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-5, -5), upper = c(5, 5))
  res <- bs$posterior$density(rbind(c(0, 0), c(10, 10)), returnAll = TRUE)
  testthat::expect_equal(unname(res[2, "likelihood"]), -Inf)
})

test_that("parallel = 1 starts one worker, not detectCores() - 1", {
  skip_on_cran()
  ll <- function(x) sum(dnorm(x, log = TRUE))
  b <- createBayesianSetup(ll, lower = c(-5, -5), upper = c(5, 5), parallel = 1)
  on.exit(stopParallel(b))
  expect_length(b$likelihood$cl, 1)
  expect_equal(b$likelihood$density(rbind(c(0, 0), c(1, 1))), c(ll(c(0, 0)), ll(c(1, 1))))
})

test_that("NA, NaN and +Inf from a likelihood evaluated on a matrix give -Inf (#313)", {
  ll <- function(x) apply(x, 1, function(p) if (p[1] > 1) NA else if (p[1] < -1) Inf else sum(dnorm(p, log = TRUE)))
  bs <- createBayesianSetup(ll, lower = c(-3, -3), upper = c(3, 3), parallel = "external")
  expect_message(d <- bs$posterior$density(rbind(c(0, 0), c(2, 0), c(-2, 0))), "Setting likelihood to -Inf")
  expect_equal(d[2:3], c(-Inf, -Inf))
  l <- createLikelihood(ll, parallel = "external") # catchDuplicates = TRUE
  expect_message(d <- l$density(rbind(c(0, 0), c(2, 0), c(0, 0))))
  expect_equal(d, c(ll(rbind(c(0, 0))), -Inf, ll(rbind(c(0, 0)))))
  expect_message(d <- l$density(rbind(c(2, 0), c(2, 0), c(0L, 0L))))
  expect_equal(d[1:2], c(-Inf, -Inf))
  # pointwise values with duplicate rows
  pw <- createLikelihood(function(x, sum = TRUE) { v <- dnorm(1:3, x[1], log = TRUE); if (sum) sum(v) else v })
  v0 <- dnorm(1:3, 0, log = TRUE)
  expect_equal(pw$density(rbind(c(0, 0), c(0, 0)), sum = FALSE), matrix(v0, nrow = 3, ncol = 2))
})

test_that("an error on a cluster worker gives -Inf with a message (#300)", {
  skip_on_cran()
  ll <- function(x) { if (x[1] > 0.5) stop("model failed"); sum(dnorm(x, log = TRUE)) }
  bs <- createBayesianSetup(ll, lower = c(-1, -1), upper = c(1, 1), parallel = 2)
  on.exit(stopParallel(bs))
  expect_message(d <- bs$likelihood$density(rbind(c(0.8, 0), c(0, 0))), "model failed")
  expect_equal(d, c(-Inf, ll(c(0, 0))))
})

test_that("DEzs() called directly evaluates proposals as a matrix with parallel = 2", {
  skip_on_cran()
  bs <- createBayesianSetup(ll, lower = c(-1, -1), upper = c(1, 1), parallel = 2)
  on.exit(stopParallel(bs))
  orig <- bs$posterior$density
  rows <- integer(0)
  bs$posterior$density <- function(x, ...) {rows <<- c(rows, NROW(x)); orig(x, ...)}
  DEzs(bs, settings = list(iterations = 30, message = FALSE))
  expect_true(all(rows == 3)) # 3 chains (default), 2 parameters: single proposals would give NROW 2
})

test_that("point-wise likelihood and WAIC() are the same for serial and parallel setups (#344)", {
  skip_on_cran()
  set.seed(1); y <- rnorm(20, 1)
  ll <- function(x, sum = TRUE){ v <- dnorm(y, x[1], exp(x[2]), log = TRUE); if (sum) sum(v) else v }
  bsS <- createBayesianSetup(ll, lower = c(-5, -3), upper = c(5, 3))
  bsP <- createBayesianSetup(ll, lower = c(-5, -3), upper = c(5, 3), parallel = 2, parallelOptions = list(variables = NULL, packages = NULL, dlls = NULL))
  on.exit(stopParallel(bsP))
  m <- rbind(c(1, 0), c(0, 0), c(0.5, -1))
  expect_equal(bsP$likelihood$density(m, sum = FALSE), bsS$likelihood$density(m, sum = FALSE))
  expect_equal(dim(bsP$likelihood$density(m, sum = FALSE)), c(20, 3))
  set.seed(2); out <- runMCMC(bsS, settings = list(iterations = 900, message = FALSE))
  outP <- out; outP$setup <- bsP
  set.seed(3); wS <- WAIC(out, numSamples = 200)
  set.seed(3); expect_equal(WAIC(outP, numSamples = 200), wS)
  # setups from fixParameters() pass sum = FALSE to the full likelihood
  fS <- fixParameters(bsS, 2, 0); fP <- fixParameters(bsP, 2, 0)
  set.seed(2); outF <- runMCMC(fS, settings = list(iterations = 900, message = FALSE))
  outFP <- outF; outFP$setup <- fP
  set.seed(3); wF <- WAIC(outF, numSamples = 200)
  set.seed(3); expect_equal(WAIC(outFP, numSamples = 200), wF)
  # parallel = "external": a likelihood returning one row per parameter vector gives a clear error
  llExt <- function(x, sum = TRUE) t(apply(x, 1, ll, sum = sum))
  outE <- out; outE$setup <- createBayesianSetup(llExt, lower = c(-5, -3), upper = c(5, 3), parallel = "external")
  expect_error(WAIC(outE, numSamples = 200), "one column per parameter vector")
  stopParallel(bsP)
  cl2 <- parallel::makeCluster(2) # may take over the connection numbers of the stopped cluster
  on.exit(parallel::stopCluster(cl2))
  expect_error(WAIC(outP), "Create the BayesianSetup again") # before: evaluated on the new cluster, or "invalid connection"
})

test_that("WAIC() for a single observation and for errors in a point-wise likelihood (#344)", {
  ll1 <- function(x, sum = TRUE) dnorm(1, x[1], exp(x[2]), log = TRUE)
  ll2 <- function(x, sum = TRUE){ v <- rep(ll1(x), 2); if (sum) sum(v) else v } # the same observation twice
  bs1 <- createBayesianSetup(ll1, lower = c(-5, -3), upper = c(5, 3))
  set.seed(2); out <- runMCMC(bs1, settings = list(iterations = 900, message = FALSE))
  out2 <- out; out2$setup <- createBayesianSetup(ll2, lower = c(-5, -3), upper = c(5, 3))
  set.seed(3); w1 <- WAIC(out, numSamples = 200)
  set.seed(3); w2 <- WAIC(out2, numSamples = 200)
  expect_equal(unlist(w2), 2 * unlist(w1)) # all terms are sums over observations
  # an error for one parameter vector gives a column of -Inf, also without a cluster
  llE <- function(x, sum = TRUE){ if (x[1] > 0.5) stop("model failed"); ll2(x, sum) }
  l <- createLikelihood(llE)
  expect_message(d <- l$density(rbind(c(0, 0), c(1, 0)), sum = FALSE), "model failed")
  expect_equal(d, cbind(rep(ll1(c(0, 0)), 2), -Inf))
})

test_that("createBayesianSetup warns about ignored bounds and parallel settings; checkBayesianSetup and stopParallel", {
  ll <- function(x) sum(dnorm(x, log = TRUE))
  expect_warning(createBayesianSetup(ll, prior = function(x) sum(dnorm(x, log = TRUE)), priorSampler = function(n = 1) rnorm(2),
                                     lower = c(-1, -1), upper = c(1, 1)), "lower/upper/best will be ignored")
  expect_warning(createBayesianSetup(createLikelihood(ll), lower = rep(-10, 2), upper = rep(10, 2), parallel = 2),
                 "does not change how it evaluates")
  expect_error(checkBayesianSetup(ll), "must be of class BayesianSetup")
  # stopParallel() for a setup without cluster leaves the default cluster registered
  bs <- createBayesianSetup(ll, lower = rep(-10, 2), upper = rep(10, 2))
  cl <- parallel::makeCluster(1)
  on.exit({parallel::setDefaultCluster(NULL); parallel::stopCluster(cl)})
  parallel::setDefaultCluster(cl)
  stopParallel(bs)
  expect_identical(parallel::getDefaultCluster(), cl)
})

test_that("a number of cores in the settings of DEzs() needs a parallel BayesianSetup", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-5, -5), upper = c(5, 5))
  expect_error(DEzs(bs, list(parallel = 2)), "Set parallel in createBayesianSetup")
})

test_that("parallel = \"external\": single parameter vectors work for matrix and vector likelihoods (#181)", {
  f <- function(p) sum(dnorm(p, log = TRUE))
  setup <- function(ll) createBayesianSetup(ll, lower = c(-5, -5), upper = c(5, 5), parallel = "external")
  x <- c(a = 0.2, b = -0.4)
  # only a matrix; matrix with names; both cases; both cases, but matrices fail (e.g. stopped cluster)
  for (ll in list(function(x) apply(x, 1, f), function(x) apply(x[, c("a", "b"), drop = FALSE], 1, f),
                  function(x) if (is.matrix(x)) apply(x, 1, f) else f(x),
                  function(x) if (is.matrix(x)) stop("no cluster") else f(x)))
    expect_equal(setup(ll)$likelihood$density(x), f(x))
  # an error is still caught, and the message shows the error for the matrix
  fE <- function(p) stop("model failed")
  for (llE in list(function(x) apply(x, 1, fE), function(x) apply(as.matrix(x), 1, function(p) if (length(p) == 2) fE() else f(p)))) {
    expect_message(d <- setup(llE)$likelihood$density(x), "model failed")
    expect_equal(d, -Inf)
  }
  # same chains and DIC as the serial likelihood, for one and two parameters
  for (d in 1:2) for (s in c("Metropolis", "DE")) {
    res <- lapply(list(FALSE, "external"), function(p) {
      bs <- createBayesianSetup(if (isFALSE(p)) f else function(x) apply(x, 1, f), lower = rep(-5, d), upper = rep(5, d), parallel = p)
      set.seed(1)
      out <- runMCMC(bs, s, list(iterations = 300, message = FALSE))
      list(getSample(out), DIC(out)$DIC)
    })
    expect_equal(res[[2]], res[[1]])
  }
})
