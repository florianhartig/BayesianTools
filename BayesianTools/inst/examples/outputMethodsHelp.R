ll <- generateTestDensityMultiNormal(sigma = "no correlation")
bayesianSetup <- createBayesianSetup(ll, lower = rep(-10, 3), upper = rep(10, 3))
bayesianSetup # print method of the BayesianSetup

# MCMC output
out <- runMCMC(bayesianSetup, sampler = "DEzs",
               settings = list(iterations = 1500, message = FALSE))
out # class and available methods
res <- summary(out) # prints the summary, returns the values invisibly
res$parameters
plot(out) # trace plots

# SMC output
\donttest{
outSMC <- runMCMC(bayesianSetup, sampler = "SMC",
                  settings = list(initialParticles = 200, resamplingSteps = 3,
                                  message = FALSE))
summary(outSMC)
plot(outSMC) # marginal posteriors and prior
}
