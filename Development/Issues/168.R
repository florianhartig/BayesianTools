# Reprex for the summary() fixes (#168, #279, #127, thinned rejection rate, one-row chains)
# R 4.6.2, BayesianTools master 4bf523a (before) and the summary-fixes branch (after), seed 1.
# Run from the repository root; set pkg to the package folder to test.
pkg <- "BayesianTools"
devtools::load_all(pkg, quiet = TRUE)
set.seed(1)
bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 3), upper = rep(10, 3))

# rejection rate: thin = 1 vs thin = 10 during sampling vs thin = 10 in summary()
o1 <- runMCMC(bs, "Metropolis", settings = list(iterations = 20000, message = FALSE, adapt = FALSE))
o10 <- runMCMC(bs, "Metropolis", settings = list(iterations = 20000, thin = 10, message = FALSE, adapt = FALSE))
summary(o1)              # master and branch: 0.679
summary(o10)             # master: 0.037; branch: not available (thin = 10)
summary(o1, thin = 10)   # master: 0.03; branch: 0.679

# #279: correlations of an mcmcSamplerList cannot be switched off on master
L <- createMcmcSamplerList(list(o1, o1))
summary(L, printCorrelation = FALSE)

# #127: SMC summary
summary(runMCMC(bs, "SMC", settings = list(initialParticles = 500, message = FALSE)))

# one recorded row per chain: master fails in coda::effectiveSize()
one <- runMCMC(bs, "Metropolis", settings = list(iterations = 100, burnin = 99, message = FALSE))
try(summary(one))
