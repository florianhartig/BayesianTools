## Example for the use of SMC
# The SMC evaluates the likelihood for all particles at once, which makes it
# useful for parallel computing. With parallel = "external", the likelihood
# receives a matrix of parameters (rows = particles) and returns one value per
# row; here we also count how often it is called

MultiNomialNoCor <- generateTestDensityMultiNormal(sigma = "no correlation")

nCalls <- 0
parallelLL <- function(parMatrix){
  nCalls <<- nCalls + 1
  apply(rbind(parMatrix), 1, MultiNomialNoCor) # rbind: DIC() also passes a single vector
}

bayesianSetup <- createBayesianSetup(likelihood = parallelLL, lower = rep(-10, 3),
                                     upper = rep(10, 3), parallel = "external")

# Sequential Monte Carlo; fewer mutation steps than the default to keep the example fast
out <- runMCMC(bayesianSetup = bayesianSetup, sampler = "SMC",
               settings = list(initialParticles = 500, resamplingSteps = 3, lastMutateSteps = 2))
summary(out)
nCalls # number of calls of the likelihood (each with a matrix of particles)

# Information on the run
plot(out$info$exponents, type = "b") # tempering exponents of the iterations
out$info$acceptance # acceptance rates of the mutation steps, should not be close to 0
out$info$survivingParticles # unique particles after resampling
out$info$logZ # estimated log marginal likelihood; the likelihood is normalized
              # and the prior uniform on [-10, 10]^3, so the true value is log(1/20^3) = -8.99

# Importance resampling from the prior (SIR): one step to the posterior,
# no mutation steps
settings <- list(initialParticles = 1000, ess.limit = 1e-10,
                 resamplingSteps = 0, lastMutateSteps = 0)
out1 <- runMCMC(bayesianSetup = bayesianSetup, sampler = "SMC", settings = settings)
summary(out1)
# distance between the SMC and the SIR sample, see ?getSampleDistance
getSampleDistance(out$particles, out1$particles, type = "D")

\dontrun{

## Example for updating a calibration with new data

# Generate example data (time series)
# x1 and x2 are predictors, yObs is the response
t <- seq(1, 365)
x1 <- (sin( 1 / 160 * 2 * pi * t) + pi) * 5
x2 <- cos( 1 / 182.5 * 1.25 * pi * t) * 12

# the model
mod <- function(par, t1 = 1, tn = 365) {
  par[1] * x1[t1:tn] + par[2] * x2[t1:tn]
}

# the true parameters
par1 <- 1.65
par2 <- 0.75
yObs <- mod(c(par1, par2)) + rnorm(length(x1), 0, 2)

# split the time series in half
plot(yObs ~ t)
abline(v = 182, col = "red", lty = 2)

# Fit the first half of the time series
ll_1 <- function(x, sum = TRUE) {
  out <- dnorm(mod(x, 1, 182) - yObs[1:182], 0, 2, log = TRUE)
  if (sum == TRUE) sum(out) else out
}
setup_1 <- createBayesianSetup(ll_1, lower = c(-10, -10), upper = c(10, 10))
out_1 <- runMCMC(setup_1, "SMC", list(initialParticles = 1000))
summary(out_1)

# Fit the second half, with the posterior of the first fit as prior
ll_2 <- function(x, sum = TRUE) {
  out <- dnorm(mod(x, 183, 365) - yObs[183:365], 0, 2, log = TRUE)
  if (sum == TRUE) sum(out) else out
}
newPrior <- createPriorDensity(out_1, lower = c(-10, -10), upper = c(10, 10))
setup_2 <- createBayesianSetup(ll_2, prior = newPrior)
out_2 <- runMCMC(setup_2, "SMC", list(initialParticles = 1000))
summary(out_2)

par_pred <- apply(out_2$particles, 2, median)
pred <- mod(par_pred)
plotTimeSeries(yObs, pred)
}
