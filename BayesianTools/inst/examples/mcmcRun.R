## Generate a test likelihood function
ll <- generateTestDensityMultiNormal(sigma = "no correlation")

## Create a BayesianSetup object from the likelihood and the parameter ranges
bayesianSetup <- createBayesianSetup(likelihood = ll, lower = rep(-10, 3), upper = rep(10, 3))

## Run the sampler: DEzs, with 3 independent runs (nrChains), so that
## convergence can be checked. For the settings of a sampler, see its help
## or run applySettingsDefault(sampler = "DEzs")
settings <- list(iterations = 3000, nrChains = 3, message = FALSE)
out <- runMCMC(bayesianSetup = bayesianSetup, sampler = "DEzs", settings = settings)

## Check convergence: trace plots and Gelman-Rubin diagnostics
## (psrf values close to 1, e.g. < 1.05, see ?gelmanDiagnostics)
tracePlot(out)
gelmanDiagnostics(out, plot = TRUE)

## out is of class mcmcSamplerList (superclass bayesianOutput);
## summaries and plots of the posterior
summary(out)
marginalPlot(out)
correlationPlot(out)

## The sample as a coda object, for the functions of the coda package
codaObject <- getSample(out, coda = TRUE)
