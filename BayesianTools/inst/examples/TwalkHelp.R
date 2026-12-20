ll <- generateTestDensityMultiNormal(sigma = "no correlation")
bayesianSetup <- createBayesianSetup(likelihood = ll, 
                                     lower = rep(-10, 3), 
                                     upper = rep(10, 3))

# Twalk runs two walkers; iterations are summed over both, i.e. 
# 1000 steps of each walker here
settings = list(iterations = 2000)
out <- runMCMC(bayesianSetup = bayesianSetup, sampler = "Twalk", settings = settings)
summary(out)

# Start values: a matrix with one row per walker (dim 2 * nPar)
settings = list(startValue = matrix(rnorm(6), nrow = 2, ncol = 3), 
                iterations = 2000)
out <- runMCMC(bayesianSetup = bayesianSetup, sampler = "Twalk", settings = settings)
summary(out)
