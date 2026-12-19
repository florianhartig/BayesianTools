ll <- function(x) sum(dnorm(x, log = TRUE))
setup <- createBayesianSetup(ll, lower = c(-10, -10), upper = c(10, 10))

## Create the sampler (no sampling yet) and run it in two steps
sampler <- Metropolis(setup, settings = list(optimize = FALSE, message = FALSE))
sampler <- sampleMetropolis(sampler, iterations = 1000)
sampler <- sampleMetropolis(sampler, iterations = 1000)
dim(sampler$chain) # start value and 2000 samples
sampler$acceptanceRate

## The same with runMCMC, which adds the runtime and continues a run
## when given its output
out <- runMCMC(setup, sampler = "Metropolis",
               settings = list(iterations = 1000, optimize = FALSE, message = FALSE))
out <- runMCMC(out, settings = list(iterations = 1000))
