ll <- function(x) sum(dnorm(x, log = TRUE))

# a uniform prior on [-10, 10] for one parameter
test <- createBayesianSetup(ll, lower = -10, upper = 10)
test
test$prior$density(0)

# the densities accept a parameter vector ...
test$likelihood$density(1)
test$posterior$density(1)
test$posterior$density(1, returnAll = TRUE) # log posterior, log likelihood, log prior

# ... or a matrix with one parameter vector per row
test$likelihood$density(matrix(1:4, nrow = 4))
test$posterior$density(matrix(1:4, nrow = 4))

# likelihood for parallel = "external": takes a matrix with one parameter vector
# per row and one column per parameter, and returns one value per row. Here, the
# rows are evaluated with apply(); replace it by your own parallel code
llExternal <- function(x) apply(x, 1, ll)
testExternal <- createBayesianSetup(llExternal, lower = -10, upper = 10, parallel = "external")
testExternal$likelihood$density(matrix(1:4, nrow = 4))
testExternal$likelihood$density(1) # passed to llExternal as a matrix with one row

\dontrun{

## Example of how to use parallelization with the VSEM model
# Note that parallelization produces overhead and does not always
# speed things up. In this example, the VSEM is so fast that
# parallelization most likely slows down the sampler.

# Creating reference data
PAR <- VSEMcreatePAR(1:1000)
refPars   <- VSEMgetDefaults()
refPars[12,] <- c(0.2, 0.001, 1)
rownames(refPars)[12] <- "error-sd"

referenceData <- VSEM(refPars$best[1:11], PAR) 
obs = apply(referenceData, 2, function(x) x + rnorm(length(x), 
                                                    sd = abs(x) * refPars$best[12]))

# Selecting parameters
parSel = c(1:6, 12)


## Building the likelihood function
likelihood <- function(par, sum = TRUE){
  x = refPars$best
  x[parSel] = par
  predicted <- VSEM(x[1:11], PAR)
  diff = c(predicted[,1:3] - obs[,1:3])
  llValues = dnorm(diff, sd = max(abs(c(predicted[,1:3])),0.0001) * x[12], log = TRUE) 
  if (sum == FALSE) return(llValues)
  else return(sum(llValues))
}

# Prior
prior <- createUniformPrior(lower = refPars$lower[parSel], upper = refPars$upper[parSel],
                            best = refPars$best[parSel])

## Definition of the packages and objects that are exported to the cluster.
# These are the objects that are used in the likelihood function.
opts <- list(packages = list("BayesianTools"), variables = list("refPars", "obs", "PAR", "parSel"), 
             dlls = NULL)

# Create Bayesian Setup with a cluster of 2 workers
BSVSEM <- createBayesianSetup(likelihood, prior, names = rownames(refPars)[parSel],
                              parallel = 2, parallelOptions = opts)

## The BayesianSetup can now be used in runMCMC. Only some samplers
# evaluate the likelihood in parallel (see Details), e.g. DEzs:
out <- runMCMC(BSVSEM, sampler = "DEzs", settings = list(iterations = 3000))

# Close the cluster
stopParallel(BSVSEM)

}
