library(BayesianTools)

ll <- generateTestDensityMultiNormal(sigma = "no correlation")
bayesianSetup <- createBayesianSetup(likelihood = ll, 
                                     lower = rep(-10, 3), 
                                     upper = rep(10, 3))

settings = list(iterations = 200)
out <- runMCMC(bayesianSetup = bayesianSetup, sampler = "DE", settings = settings)
summary(out)

# DE is a population MCMC that runs a number of internal chains (default:
# 3 times the number of parameters). DE should have at least the number of
# parameters + 2 internal chains; here we use 6 internal chains, sampled from the prior
settings = list(startValue = 6, iterations = 200)
out <- runMCMC(bayesianSetup = bayesianSetup, sampler = "DE", settings = settings)
summary(out)

# Modify the start values of the internal chains (note that this is a matrix
# of dim nChain * nPar)
settings = list(startValue = matrix(rnorm(18), nrow = 6, ncol = 3), 
                iterations = 200)
out <- runMCMC(bayesianSetup = bayesianSetup, sampler = "DE", settings = settings)
summary(out)
