ll = function(x) sum(dnorm(x, log = TRUE))

setup = createBayesianSetup(ll, lower = c(-10,-10), upper = c(10,10))

settings = list(nrChains = 2, iterations = 1000)
out <- runMCMC(bayesianSetup = setup, sampler = "DEzs", settings = settings)

# population MCMCs divide the iterations by the number of internal chains,
# so the 3 internal chains of DEzs end at row 1000/3 = 334
sample <- getSample(out, start = 100, end = 334, thin = 10) 

# the default start = "autoburnin" discards the first half of each chain, because
# the run had no burn-in; start = 1 keeps all rows
nrow(getSample(out))
nrow(getSample(out, start = 1))

# coda objects count the recorded iterations (here generations of DEzs)
range(time(getSample(out, coda = TRUE)))

# sampling with number of samples instead of thinning and
# returning a coda object
sample <- getSample(out, start = 100, numSamples = 60, coda = TRUE)
plot(sample)


# MCMC with a single chain:
settings_2 <- list(nrChains = 1, iterations = 1000)
out_2 <- runMCMC(setup, sampler = "Metropolis", settings = settings_2)
sample_2 <- getSample(out_2, numSamples = 100)

