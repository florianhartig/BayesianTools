# Issue: #206 (discrete parameters). Validation of Metropolis, AM and SMC with a discrete
# parameter sampled by createProposalGenerator(otherDistribution) (steps of -1 / +1).
# Run from the repository root with the branch's package loaded:
#   Rscript Development/Issues/206.R   (prints the table; ~3 min, 1 thread)
# R 4.6.2; BayesianTools: master db7d477 (0.2.0.9000) plus the #206 change, loaded with devtools::load_all("BayesianTools").
#
# Known posterior: x1 ~ N(1, 1) (flat prior on [-10, 10]), x2 in 1:4 with probabilities
# w = 0.1, 0.2, 0.3, 0.4 (flat prior), independent. 10 replicates per sampler, seeds 1:10.
# Reported: mean over replicates of the sampled frequencies of x2 and of mean / sd of x1,
# with the standard deviation over replicates (sd of one run) in brackets.

suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE))

w <- c(0.1, 0.2, 0.3, 0.4)
ll <- function(p) dnorm(p[1], 1, 1, log = TRUE) + log(w[p[2]])
prior <- createPrior(density = function(p) dunif(p[1], -10, 10, log = TRUE) + log(p[2] %in% 1:4),
                     sampler = function(n = 1) cbind(runif(n, -10, 10), sample.int(4, n, replace = TRUE)),
                     lower = c(-10, 1), upper = c(10, 4))
bs <- createBayesianSetup(ll, prior = prior)
step <- function(x) sample(c(-1, 1), length(x), replace = TRUE)
pg <- createProposalGenerator(covariance = 1, otherDistribution = step, otherDistributionLocation = c(0, 1))

runs <- list(
  Metropolis = function() runMCMC(bs, "Metropolis", settings = list(proposalGenerator = pg, iterations = 40000, message = FALSE)),
  AM = function() runMCMC(bs, "AM", settings = list(proposalGenerator = pg, iterations = 40000, message = FALSE)),
  SMC = function() runMCMC(bs, "SMC", settings = list(mutate.method = "Metropolis", proposal = pg, initialParticles = 3000, message = FALSE)),
  # proposalScale must not scale the discrete steps (otherwise steps of 0.5 leave 1:4)
  SMC_scale0.5 = function() runMCMC(bs, "SMC", settings = list(mutate.method = "Metropolis", proposal = pg, initialParticles = 3000, proposalScale = 0.5, message = FALSE))
)

res <- t(sapply(names(runs), function(s){
  r <- sapply(1:10, function(seed){
    set.seed(seed)
    x <- getSample(runs[[s]]())
    c(prop.table(table(factor(x[, 2], levels = 1:4))), mean = mean(x[, 1]), sd = sd(x[, 1]), nonInteger = mean(x[, 2] %% 1 != 0))
  })
  sprintf("%.3f (%.3f)", rowMeans(r), apply(r, 1, sd))
}))
colnames(res) <- c("p1", "p2", "p3", "p4", "mean_x1", "sd_x1", "nonInteger")
print(noquote(res))
cat("truth: p = 0.1 0.2 0.3 0.4, mean_x1 = 1, sd_x1 = 1, nonInteger = 0\n")
