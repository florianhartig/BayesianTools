\donttest{
# DEzs run with 3 internal chains, so that PSRF can be calculated
bayesianSetup <- createBayesianSetup(likelihood = testDensityNormal, 
                                     prior = createUniformPrior(lower = rep(-10, 2),
                                                                upper = rep(10, 2)))
out <- runMCMC(bayesianSetup = bayesianSetup, sampler = "DEzs",
               settings = list(iterations = 3000, message = FALSE))

# diagnostic plots
plotDiagnostic(out)
}
