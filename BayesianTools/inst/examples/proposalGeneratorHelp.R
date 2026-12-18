## Proposals are made from the state 0 for 4 parameters (one vector or a
## matrix with 1000 identical rows), to show their distribution
testMatrix = matrix(rep(c(0,0,0,0), 1000), ncol = 4)
testVector = c(0,0,0,0)


##Standard multivariate normal proposal generator

testGenerator <- createProposalGenerator(covariance = c(1,1,1,1), message = TRUE)

methods(class = "proposalGenerator")
print(testGenerator)

x = testGenerator$returnProposal(testVector)
x

x <- testGenerator$returnProposalMatrix(testMatrix)
boxplot(x)

##Changing the covariance
testGenerator$covariance = diag(rep(100,4))
testGenerator <- testGenerator$updateProposalGenerator(testGenerator, message = TRUE)

testGenerator$returnProposal(testVector)
x <- testGenerator$returnProposalMatrix(testMatrix)
boxplot(x)


##-Changing the gibbs probabilities / probability to modify 1-n parameters

testGenerator$gibbsProbabilities = c(1,1,0,0)
testGenerator <- testGenerator$updateProposalGenerator(testGenerator)

testGenerator$returnProposal(testVector)
x <- testGenerator$returnProposalMatrix(testMatrix)
boxplot(x)


##-Changing the gibbs weights / probability to pick each parameter

testGenerator$gibbsWeights = c(0.3,0.3,0.3,100)
testGenerator <- testGenerator$updateProposalGenerator(testGenerator)

testGenerator$returnProposal(testVector)
x <- testGenerator$returnProposalMatrix(testMatrix)
boxplot(x)


##-Adding another function: the fourth parameter is changed by a uniform
## step instead of the normal proposal. The step must be symmetric around 0
## (no Hastings correction is applied); with otherDistributionScaled = TRUE,
## it is scaled like the normal proposal

otherFunction <- function(x) runif(length(x), -1, 1)

testGenerator <- createProposalGenerator(
  covariance = c(1,1,1),
  otherDistribution = otherFunction,
  otherDistributionLocation = c(0,0,0,1),
  otherDistributionScaled = TRUE
)

testGenerator$returnProposal(testVector)
x <- testGenerator$returnProposalMatrix(testMatrix)
boxplot(x)



##-Discrete parameter: the second parameter takes the values 1, 2, 3 or 4
## and is changed by steps of -1 or +1; covariance is for the first parameter

step <- function(x) sample(c(-1, 1), length(x), replace = TRUE)
discreteGenerator <- createProposalGenerator(covariance = 1, otherDistribution = step,
                                             otherDistributionLocation = c(0, 1))

ll <- function(x) dnorm(x[1], log = TRUE) + log(c(0.1, 0.2, 0.3, 0.4)[x[2]])
setup <- createBayesianSetup(ll, lower = c(-10, 0.5), upper = c(10, 4.5))
out <- runMCMC(setup, "Metropolis", settings = list(proposalGenerator = discreteGenerator,
                                                    startValue = c(0, 1), iterations = 10000))
table(getSample(out)[, 2]) # approximately in the proportions 1:2:3:4
