context("Test basic functionality of all samplers")

set.seed(1)
library(BayesianTools)

test_that("Samplers work in principle", {
  
  ll = function(x) sum(dnorm(x, log = T))
  setup = createBayesianSetup(ll, lower = c(-10,-10), upper = c(10,10))
  
  iter = 200
  
  samp = getPossibleSamplerTypes()
  
  for(i in 1:(length(samp$BTname))){
    
     if(samp$BTname[i] == "SMC") settings = list(resamplingSteps = 2, initialParticles = 100, consoleUpdates = 1e+8) else settings = list(iterations = iter, consoleUpdates = 1e+8)
     invisible(capture.output(suppressMessages(suppressWarnings(out <- runMCMC(bayesianSetup = setup, sampler = samp$BTname[i], settings = settings)))))

      expect_true("bayesianOutput" %in% class(out))
      print(paste("checking" , samp$BTname[i]))
      
    }
    
})



test_that("Metropolis family works with one parameter (#288 point 3)", {
  expect_equal(createProposalGenerator(2)$covariance, matrix(4)) # a scalar is an sd
  # prior range 200: start proposal sd 4, which crashed before; target variance 4
  setup <- createBayesianSetup(function(x) dnorm(x, sd = 2, log = TRUE), lower = -100, upper = 100)
  for (sampler in c("Metropolis", "AM", "DR", "DRAM")) {
    set.seed(1)
    out <- runMCMC(setup, sampler, list(iterations = 4000, adaptationNotBefore = 1000, optimize = FALSE, message = FALSE))
    expect_equal(dim(out$proposalGenerator$covariance), c(1, 1), info = sampler)
    if (sampler %in% c("AM", "DRAM")) expect_true(abs(out$proposalGenerator$covariance - 4) < 2, info = sampler) # adapted variance, not sd^2
  }
})

test_that("delayed rejection with Gibbs updates stops with an error (#288 point 2)", {
  setup <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))
  expect_error(runMCMC(setup, "DR", list(iterations = 200, gibbsProbabilities = c(1, 1), optimize = FALSE, message = FALSE)), "cannot be combined")
})

