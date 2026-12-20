bayesianSetup <- createBayesianSetup(likelihood = testDensityNormal, 
                                     prior = createUniformPrior(lower = rep(-10,2),
                                                                upper = rep(10,2)))

# likelihood density needs to have option sum = FALSE

testDensityNormal(c(1,1), sum = FALSE)
bayesianSetup$likelihood$density(c(1,1), sum = FALSE)
# for a matrix of parameter vectors: one row per observation, one column per vector
bayesianSetup$likelihood$density(matrix(rep(1,4), ncol = 2), sum = FALSE)

# running MCMC

out = runMCMC(bayesianSetup = bayesianSetup)

WAIC(out)
