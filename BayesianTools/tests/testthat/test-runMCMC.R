context("Test runMCMC interface")

set.seed(1)
library(BayesianTools)
library(testthat)


ll <- function(x) sum(dnorm(x, log = T))
bayesianSetup <- createBayesianSetup(likelihood = ll, lower = rep(-10, 4), upper = rep(10, 4))

settings = list(iterations = 5)
out <- runMCMC(bayesianSetup = bayesianSetup, settings = settings)

x = gelmanDiagnostics(out)
summary(out)


settings = list(iterations = 10, nrChains = 3)
out <- runMCMC(bayesianSetup = bayesianSetup, settings = settings)
gelmanDiagnostics(out)
summary(out)


expect_error(runMCMC(bayesianSetup = ll, settings = settings))




test_that("runMCMC with nrChains > 1 does not report currentChain as unused setting", {
  bs <- createBayesianSetup(testDensityNormal, lower = rep(-5, 2), upper = rep(5, 2))
  for (s in c("Metropolis", "Twalk")) {
    msgs <- character(0)
    withCallingHandlers(runMCMC(bs, s, settings = list(iterations = 50, nrChains = 2, message = FALSE)),
                        message = function(m) {msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")})
    expect_false(any(grepl("not used", msgs)), info = s)
  }
})
