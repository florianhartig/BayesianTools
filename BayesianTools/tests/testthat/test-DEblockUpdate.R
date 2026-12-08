context("DE / DEzs: block updates, snooker updates and parallel proposals")

library(BayesianTools)

test_that("block updates computed during the burn-in do not crash (#209)", {
  ll <- function(p) sum(dnorm(p, log = TRUE))
  setup <- createBayesianSetup(ll, lower = rep(-10, 3), upper = rep(10, 3))
  blocks <- list(list("correlation"), list("random"), list("random", k = 1),
                 list("user", groups = c(1, 1, 2)), list("user", groups = c(1, 1, 2), pGroup = c(1, 2)))
  for (sampler in c("DE", "DEzs")) for (b in blocks) {
    set.seed(1)
    nChains <- if (sampler == "DE") 9 else 3 # default number of internal chains
    # burn-in of 1000 generations covers the default groupStart = 1000
    settings <- list(iterations = 1100 * nChains, burnin = 1000 * nChains, message = FALSE, blockUpdate = b)
    expect_error(out <- runMCMC(setup, sampler, settings = settings), NA)
    expect_equal(nrow(out$chain[[1]]), 100) # without the start values (#289)
  }
})

test_that("getBlock() handles group numbers with gaps", {
  set.seed(1)
  for (i in 1:50) expect_gt(length(BayesianTools:::getBlock(list(cT = c(1, 1, 3), pSel = 1))), 0)
})

test_that("block settings: groupIntervall = 0 and invalid groups", {
  ll <- function(p) sum(dnorm(p, log = TRUE))
  setup <- createBayesianSetup(ll, lower = rep(-10, 3), upper = rep(10, 3))
  for (sampler in c("DE", "DEzs")) {
    run <- function(b) runMCMC(setup, sampler, settings = list(iterations = 900, message = FALSE, blockUpdate = b))
    expect_error(run(list("random", groupStart = 10, groupIntervall = 0)), NA)
    expect_error(run(list("user", groups = c(1, 2), groupStart = 10)), "groups")
    expect_error(run(list("random", k = 4, groupStart = 10)), "k must not be larger")
  }
})

test_that("DEzs with blocks and snooker updates samples the exact posterior (#283)", {
  skip_on_cran()
  # target: 3-D normal, sd = 1, cor(1,3) = 0.8
  S <- diag(3); S[1, 3] <- S[3, 1] <- 0.8
  Si <- solve(S)
  ll <- function(p) -0.5 * sum(p * (Si %*% p))
  llMat <- function(x) if (is.matrix(x)) apply(x, 1, ll) else ll(x)
  block <- list("user", groups = c(1, 1, 2), pSel = 1, groupStart = 100, groupIntervall = 1e6)
  for (par in c(FALSE, TRUE)) {
    setup <- createBayesianSetup(if (par) llMat else ll, lower = rep(-10, 3), upper = rep(10, 3),
                                 parallel = if (par) "external" else FALSE)
    set.seed(1)
    out <- runMCMC(setup, "DEzs", settings = list(iterations = 90000, burnin = 9000, message = FALSE,
                                                  pSnooker = 1, blockUpdate = block))
    x <- getSample(out)
    # before the fix: sd about 1.5 / 1.2 / 1.6 and cor(1,3) about 0.88
    expect_equal(unname(apply(x, 2, sd)), rep(1, 3), tolerance = 0.08)
    expect_equal(cor(x[, 1], x[, 3]), 0.8, tolerance = 0.04)
  }
})

test_that("parallel DEzs samples the exact posterior in every internal chain (#274)", {
  skip_on_cran()
  # target: 10 independent N(5, 2) parameters, flat prior
  ll <- function(x) sum(dnorm(x, mean = 5, sd = 2, log = TRUE))
  prior <- createPrior(density = function(x) 0, sampler = function(n = 1) matrix(rnorm(10 * n), nrow = n))
  setup <- createBayesianSetup(function(x) if (is.matrix(x)) apply(x, 1, ll) else ll(x),
                               prior = prior, parallel = "external")
  set.seed(1)
  out <- runMCMC(setup, "DEzs", settings = list(iterations = 90000, burnin = 9000, message = FALSE))
  # before the fix: mean sd about 1.75 in all internal chains but the last
  sdChain <- sapply(getSample(out, coda = TRUE), function(ch) mean(apply(ch, 2, sd)))
  expect_equal(sdChain, rep(2, 3), tolerance = 0.04)
})

test_that("DREAMzs with snooker updates samples the exact posterior", {
  skip_on_cran()
  S <- diag(3); S[1, 3] <- S[3, 1] <- 0.8
  Si <- solve(S)
  ll <- function(p) -0.5 * sum(p * (Si %*% p))
  for (par in c(FALSE, TRUE)) { # serial and parallel proposal code
    setup <- createBayesianSetup(if (par) function(x) apply(x, 1, ll) else ll, lower = rep(-10, 3), upper = rep(10, 3),
                                 parallel = if (par) "external" else FALSE)
    set.seed(1)
    out <- runMCMC(setup, "DREAMzs", settings = list(iterations = 90000, burnin = 9000, message = FALSE, pSnooker = 1))
    x <- getSample(out)
    # before the fix: sd about 0.83 - 0.89
    expect_equal(unname(apply(x, 2, sd)), rep(1, 3), tolerance = 0.08)
    expect_equal(cor(x[, 1], x[, 3]), 0.8, tolerance = 0.04)
  }
})

test_that("posterior keeps matrix input when only one proposal is inside the prior", {
  ll <- function(x) apply(x, 1, function(p) sum(dnorm(p, log = TRUE)))
  for (cd in c(FALSE, TRUE)) {
    setup <- createBayesianSetup(ll, lower = c(-1, -1), upper = c(1, 1), parallel = "external",
                                 catchDuplicates = cd)
    expect_equal(setup$posterior$density(rbind(c(0, 0), c(2, 0))), c(-2 * log(sqrt(2 * pi)) - log(4), -Inf))
    expect_equal(setup$posterior$density(rbind(c(0, 0), c(0, 0))), rep(-2 * log(sqrt(2 * pi)) - log(4), 2))
  }
  # serial likelihood: two identical rows with catchDuplicates = TRUE
  setup <- createBayesianSetup(function(p) sum(dnorm(p, log = TRUE)), lower = c(-1, -1), upper = c(1, 1),
                               catchDuplicates = TRUE)
  expect_equal(setup$posterior$density(rbind(c(0, 0), c(0, 0))), rep(-2 * log(sqrt(2 * pi)) - log(4), 2))
})

test_that("parallel = TRUE: a likelihood error in the only row inside the prior gives -Inf", {
  skip_on_cran()
  ll <- function(x) { if (x[1] > 0.5) stop("model failed"); sum(dnorm(x, log = TRUE)) }
  setup <- createBayesianSetup(ll, lower = c(-1, -1), upper = c(1, 1), parallel = 2)
  on.exit(stopParallel(setup))
  expect_equal(suppressMessages(setup$posterior$density(rbind(c(0.8, 0), c(2, 0)))), c(-Inf, -Inf))
  expect_equal(setup$posterior$density(rbind(c(0, 0), c(2, 0))), c(-2 * log(sqrt(2 * pi)) - log(4), -Inf))
})
