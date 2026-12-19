generator <- createProposalGenerator(covariance = c(1, 1))

## Set the covariance to that of a chain, here correlated draws
chain <- MASS::mvrnorm(1000, mu = c(0, 0), Sigma = matrix(c(1, 0.9, 0.9, 1), 2))
generator <- updateProposalGenerator(generator, chain = chain)
generator$covariance

## Change an element directly; the update makes it take effect
generator$gibbsProbabilities <- c(1, 0) # change one parameter per step
generator <- updateProposalGenerator(generator)
generator$returnProposal(c(0, 0))
