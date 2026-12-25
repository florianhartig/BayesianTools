context("DEzs: chains at one point")

# all rows of Z but the last are far too distant for the posterior (sd 1), all chains start at the last one
ll <- function(p) sum(dnorm(p, log = TRUE))
llMatrix <- function(p) if(is.matrix(p)) apply(p, 1, ll) else ll(p)
set.seed(1)
Z <- rbind(matrix(rnorm(40, sd = 1e4), 20, 2), c(0.5, -0.5))
collapsed <- list(iterations = 9000, startValue = Z[c(21, 21, 21), ], Z = Z, message = FALSE)

test_that("DEzs moves again when all internal chains are at one point (#357)", {
  prior <- createPrior(density = function(p) 0, sampler = function(n = 1) matrix(rnorm(2 * n, sd = 1e4), n, 2)) # no bounds
  for(parallel in c("FALSE", "external")){
    bs <- createBayesianSetup(llMatrix, prior = prior, parallel = if(parallel == "external") parallel else FALSE)
    for(blocks in list(list("none"), list("user", groups = 1:2, groupStart = 1))){
      set.seed(2)
      x <- getSample(runMCMC(bs, "DEzs", c(collapsed, list(blockUpdate = blocks))), start = 1000)
      expect_gt(nrow(unique(x)), 500)
      expect_equal(unname(apply(x, 2, sd)), c(1, 1), tolerance = 0.2)
    }
  }
})

test_that("shrinkCollapsed() acts only if all internal chains are equal (#357)", {
  shrink <- BayesianTools:::shrinkCollapsed
  X <- rbind(c(1, 2, 3), c(1, 5, 3), c(1, 2, 3))
  set.seed(1); seed <- .Random.seed
  expect_equal(shrink(c(1, 1, 1), X, 1:3), c(1, 1, 1))
  expect_equal(shrink(1, X, integer(0)), 1) # only discrete parameters
  expect_equal(shrink(1, X[1, , drop = FALSE], 1:3), 1) # one internal chain
  expect_identical(.Random.seed, seed)
  expect_lt(shrink(1, X, c(1, 3)), 1) # all chains equal in the current block
})

test_that("a state copied with gamma = 1 is exact, without rounding error (#357)", {
  set.seed(1)
  x <- rnorm(100); z <- rnorm(100)
  expect_false(all(x + (z - x) == z))
  expect_identical(BayesianTools:::exactCopy(x + (z - x), x, z, x), z)
})

context("DEzs, DREAMzs: continuing a run")

test_that("DEzs and DREAMzs runs with a single internal chain can be continued", {
  bs <- createBayesianSetup(llMatrix, lower = rep(-10, 3), upper = rep(10, 3))
  for(sampler in c("DEzs", "DREAMzs")){
    set.seed(1)
    out <- runMCMC(bs, sampler, list(iterations = 300, startValue = 1, message = FALSE))
    n <- nrow(getSample(out, start = 1))
    expect_equal(dim(out$X), c(1, 3))
    set.seed(2); continued <- getSample(runMCMC(out), start = 1)
    expect_equal(dim(continued), c(2 * n, 3))
    out$X <- t(out$X) # as stored up to 0.2.0
    set.seed(2); expect_equal(getSample(runMCMC(out), start = 1), continued)
  }
})
