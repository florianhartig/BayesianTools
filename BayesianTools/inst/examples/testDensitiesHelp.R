# evaluating the test densities
testDensityNormal(c(0, 1))
testDensityNormal(c(0, 1), sum = FALSE)
testDensityMultiNormal(c(0, 0, 0))
testDensityBanana(c(0, 1))
testDensityInfinity(c(0, 0)) # -Inf, inside the disc around the origin

# sampling from the test function
x = generateTestDensityMultiNormal(sample  = TRUE, n = 1000)(1000)
correlationPlot(x)
marginalPlot(x)

# generating the density
density = generateTestDensityMultiNormal(sample  = FALSE)
density(x[1,])

# using a test density as likelihood
bayesianSetup = createBayesianSetup(testDensityBanana, lower = c(-10, -10), upper = c(10, 10))
out = runMCMC(bayesianSetup, settings = list(iterations = 3000, message = FALSE))
marginalPlot(out)
