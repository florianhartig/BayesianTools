testthat::context("Test calibrationTest")

# theta ~ N(0,1), y_j ~ N(theta, 1), j = 1..5; exact posterior N(sum(y)/6, 1/6)
simulateSBC <- function(nData, sdFactor = 1, nDraws = 100){
  priorDraws <- cbind(a = rnorm(nData), b = rnorm(nData))
  posteriorList <- lapply(1:nData, function(k){
    sapply(priorDraws[k, ], function(t) rnorm(nDraws, sum(rnorm(5, t)) / 6, sdFactor * sqrt(1/6)))
  })
  list(posteriorList = posteriorList, priorDraws = priorDraws)
}

testthat::test_that("calibrationTest ranks each prior draw within its own posterior (#296)", {
  set.seed(1)
  s <- simulateSBC(10)
  pdf(NULL); on.exit(dev.off())
  res <- calibrationTest(s$posteriorList, s$priorDraws)
  testthat::expect_equal(dim(res$ranks), c(10, 2))
  lower <- sapply(1:10, function(k) sum(s$posteriorList[[k]][, 1] < s$priorDraws[k, 1]))
  testthat::expect_true(all(res$ranks[, 1] >= lower / 101 & res$ranks[, 1] <= (lower + 1) / 101))
  testthat::expect_named(res$p.value, c("a", "b"))
  testthat::expect_output(print(res), "p.value")
})

testthat::test_that("calibrationTest gives uniform ranks for a calibrated and rejects an overconfident posterior (#296)", {
  set.seed(2)
  pdf(NULL); on.exit(dev.off())
  s <- simulateSBC(200)
  res <- calibrationTest(s$posteriorList, s$priorDraws)
  testthat::expect_true(all(res$p.value > 0.01))
  s <- simulateSBC(200, sdFactor = 0.5)
  testthat::expect_true(all(calibrationTest(s$posteriorList, s$priorDraws)$p.value < 0.01))
})

testthat::test_that("calibrationTest checks its inputs", {
  s <- simulateSBC(5)
  testthat::expect_error(calibrationTest(s$posteriorList, s$priorDraws[1:4, ]), "one posterior")
  testthat::expect_error(calibrationTest(s$posteriorList, s$priorDraws[, 1, drop = FALSE]), "number of parameters")
})
