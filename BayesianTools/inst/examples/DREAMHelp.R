library(BayesianTools)

ll <- generateTestDensityMultiNormal(sigma = "no correlation")
bayesianSetup <- createBayesianSetup(likelihood = ll, 
                                     lower = rep(-10, 3), 
                                     upper = rep(10, 3))

settings = list(iterations = 200)
out <- runMCMC(bayesianSetup = bayesianSetup, sampler = "DREAM", settings = settings)
summary(out)

# DREAM is a population MCMC that runs a number of internal chains (default:
# the larger of 4 and 2 times the number of parameters). DREAM needs at least
# DEpairs + 2 internal chains; here we use 6, sampled from the prior
settings = list(startValue = 6, iterations = 200)
out <- runMCMC(bayesianSetup = bayesianSetup, sampler = "DREAM", settings = settings)
summary(out)

# Modify the start values of the internal chains (note that this is a matrix
# of dim nChain * nPar)
settings = list(startValue = matrix(rnorm(18), nrow = 6, ncol = 3), 
                iterations = 200)
out <- runMCMC(bayesianSetup = bayesianSetup, sampler = "DREAM", settings = settings)
summary(out)
