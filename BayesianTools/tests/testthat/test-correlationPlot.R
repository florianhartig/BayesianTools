testthat::context("Test correlationPlot")

skip_on_cran()

ll <- generateTestDensityMultiNormal(sigma = "no correlation")

bayesianSetup <- createBayesianSetup(likelihood = ll, lower = c(-10, -5, -7.5), upper = c(10, 7.5, 3))

settings = list(iterations = 2000, nrChains=2)

out_1 <- runMCMC(bayesianSetup = bayesianSetup, sampler = "Metropolis", settings = list(iterations=2000))
out_2 <- runMCMC(bayesianSetup = bayesianSetup, sampler = "Metropolis", settings = settings)
out_3 <- runMCMC(bayesianSetup = bayesianSetup, sampler = "DEzs", settings = settings)




testthat::test_that("correlationPlot works for bayesianOutput", {
  testthat::expect_error(correlationPlot(out_1), NA)
  testthat::expect_error(correlationPlot(out_2), NA)
  testthat::expect_error(correlationPlot(out_3), NA)
  
})

testthat::test_that("correlationPlot works for various parameter combinations", {
  testthat::expect_error(correlationPlot(out_1, method = "spearman"), NA)
  testthat::expect_error(correlationPlot(out_1, method = "kendall"), NA)
  
  testthat::expect_error(correlationPlot(out_1, method = "spearman", density = "ellipse"), NA)
  testthat::expect_error(correlationPlot(out_1, method = "kendall", density = "corellipseCor"), NA)
  
  testthat::expect_error(correlationPlot(out_1, method = "spearman", density = "smooth", scaleCorText = F), NA)
  
  testthat::expect_error(correlationPlot(out_1, method = "kendall", density = "corellipseCor", whichParameters = c(1,2)), NA)
  
  testthat::expect_error(correlationPlot(out_1, method = "spearman", start = 200), NA)
  testthat::expect_error(correlationPlot(out_1, method = "kendall", start = 200, thin = 100), NA)
})
testthat::test_that("correlationPlot(scaleToPrior = TRUE) spans the prior range (#214)", {
  pdf(NULL); on.exit(dev.off())
  r <- NULL
  testthat::local_mocked_bindings(pairs = function(x, ...) r <<- apply(x, 2, range)) # axis ranges of pairs()
  correlationPlot(out_1, start = 1000)
  testthat::expect_true(all(r[1, ] > c(-10, -5, -7.5)))
  correlationPlot(out_1, start = 1000, scaleToPrior = TRUE)
  testthat::expect_equal(unname(r), cbind(c(-10, 10), c(-5, 7.5), c(-7.5, 3)))
  correlationPlot(out_1, start = 1000, scaleToPrior = TRUE, whichParameters = 3:2, parametersOnly = FALSE)
  testthat::expect_equal(unname(r[, 1:2]), cbind(c(-7.5, 3), c(-5, 7.5)))
  testthat::expect_equal(unname(r[, 3]), range(getSample(out_1, start = 1000, parametersOnly = FALSE)[, "Lposterior"]))
  testthat::expect_message(correlationPlot(getSample(out_1), scaleToPrior = TRUE), "finite prior bounds")
})

test_that("correlationPlot(density = 'corellipseCor') draws the ellipses inside the panels", {
  set.seed(1)
  d <- cbind(a = runif(500), b = rnorm(500, 100, 5))
  inside <- NULL
  pdf(NULL); on.exit(dev.off())
  local_mocked_bindings(polygon = function(x, ...) {
    usr <- par("usr")
    inside <<- c(inside, all(x[, 1] > usr[1] & x[, 1] < usr[2] & x[, 2] > usr[3] & x[, 2] < usr[4]), all.equal(colMeans(x), c(mean(d[, 1]), mean(d[, 2])), tolerance = 0.02, check.attributes = FALSE))
  })
  correlationPlot(d, density = "corellipseCor")
  expect_identical(inside, c(TRUE, TRUE))
})
