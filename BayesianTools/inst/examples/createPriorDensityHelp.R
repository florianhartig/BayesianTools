set.seed(123)

# Old data: posterior of a model with two parameters, the second positive
ll1 <- function(x) sum(dnorm(c(1.2, 0.8, 1.1) - x[1], sd = x[2], log = TRUE))
setup1 <- createBayesianSetup(ll1, lower = c(-10, 0.01), upper = c(10, 10))
out1 <- runMCMC(setup1, settings = list(iterations = 6000, message = FALSE))

# The posterior as new prior: multivariate normal (default), and with the
# bounded second parameter transformed, which captures its skewness
newPrior <- createPriorDensity(out1, lower = c(-10, 0.01), upper = c(10, 10))
newPriorT <- createPriorDensity(out1, lower = c(-10, 0.01), upper = c(10, 10),
                                transform = TRUE)
newPriorT$density(c(1, 0.5))
newPriorT$sampler(3)

# Shape of each parameter described separately, for skewed or heavy-tailed
# parameters (slower)
newPriorF <- createPriorDensity(out1, lower = c(-10, 0.01), upper = c(10, 10),
                                method = "flexible")
newPriorF$density(c(1, 0.5))

# New data, analysed with the old posterior as prior
ll2 <- function(x) sum(dnorm(c(1.0, 1.3) - x[1], sd = x[2], log = TRUE))
setup2 <- createBayesianSetup(ll2, prior = newPriorT)
out2 <- runMCMC(setup2, settings = list(iterations = 6000, message = FALSE))

# Proposal recursive Bayes (Hooten et al. 2021) needs no density estimate:
# draws of the old posterior are proposed at random and accepted with the
# likelihood ratio of the new data only
old <- getSample(out1)
chain <- matrix(NA, 5000, 2)
current <- old[1, ]
llCurrent <- ll2(current)
for (i in 1:5000) {
  proposal <- old[sample.int(nrow(old), 1), ]
  llProposal <- ll2(proposal)
  if (log(runif(1)) < llProposal - llCurrent) {
    current <- proposal
    llCurrent <- llProposal
  }
  chain[i, ] <- current
}
summary(getSample(out2))
summary(chain)
