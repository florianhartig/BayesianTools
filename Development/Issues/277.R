# Issue #277: SMC vs. MCMC for a static model with a multivariate normal prior
# block and a beta-binomial likelihood (setup of the issue, simulated data).
#
# Usage (from the repository root, after checking out the commit to be tested):
#   Rscript Development/Issues/277.R <scenario A|B> <label>
# Scenario A: prior and likelihood as written. Scenario B: as in the issue,
# log prior and log likelihood multiplied by 0.001, while the prior sampler
# draws from the unscaled prior (sampler and prior density do not match).
# Reference: 200 parallel random-walk Metropolis chains (vectorized, 60000
# iterations, 20000 burn-in); scenario A agrees with importance sampling
# (2e6 draws, ESS 8.7e5) to 0.008 sd in the means and 0.3 % in the sds.
# Each SMC setting is run with seeds 1:5; reported: sd(SMC) / sd(reference)
# and |mean(SMC) - mean(reference)| / sd(reference), averaged over the 22
# parameters and the seeds. Runtime of one call up to ~1.5 h (1 thread).
#
# Recorded runs (R 4.6.2; old SMC: master a28e93d; new SMC: the sampler merged in
# master 1f27462 (#315); the runs used the PR branch, whose sampler code differs
# only in the diagnostics argument and the deprecation message):
#   A  old default (1000 particles)               sd ratio 0.007  |bias| 7.8 sd
#   A  old 5000 particles, 20 iter., 10 steps      sd ratio 0.18   |bias| 5.5 sd
#   A  new default (1000 particles)               sd ratio 0.99   |bias| 0.05 sd
#   A  new 5000 particles                         sd ratio 1.00   |bias| 0.03 sd
#   B  old default                                sd ratio 0.05   |bias| 0.34 sd
#   B  old 5000 particles, 20 iter., 10 steps      sd ratio 0.30   |bias| 0.25 sd
#   B  new default / 5000 particles               sd ratio 0.22   |bias| 0.30 sd
#   B  new 5000 particles, initialParticles = list(particles, density)
#                                                 sd ratio 0.96   |bias| 0.07 sd
# Conclusion: the old SMC fails on this model (#23); the new SMC is correct if
# the initial particles come from the prior density, or if their density is
# passed in initialParticles.

args <- commandArgs(trailingOnly = TRUE)
sc <- args[1]; label <- args[2]
devtools::load_all("BayesianTools", quiet = TRUE)
library(mvtnorm)
newSMC <- "ess.limit" %in% names(formals(smcSampler))

set.seed(277)
d1 <- 18; d2 <- 4; d <- d1 + d2
mu <- rnorm(d1, 0, 0.5)
A <- matrix(rnorm(d1 * d1), d1)
Sigma <- cov2cor(crossprod(A) + diag(d1)) * 0.5^2
TT <- 80; pop <- 500
X <- matrix(rnorm(TT * d, 0, 0.5), TT)
thetaTrue <- c(rmvnorm(1, mu, Sigma), rnorm(d2, 0, 2))
Itrue <- pop * plogis(-2 + X %*% thetaTrue)
cases <- sapply(1:TT, function(t) rbinom(1, pop, rbeta(1, 1 + Itrue[t], 1 + pop - Itrue[t])))

LLmat <- function(P){ # beta-binomial log likelihood, rows of P = parameter vectors
  P <- matrix(P, ncol = d); I <- pop * plogis(-2 + P %*% t(X)); C <- matrix(cases, nrow(P), TT, byrow = TRUE)
  rowSums(lchoose(pop, C) + lbeta(C + 1 + I, pop - C + 1 + pop - I) - lbeta(1 + I, 1 + pop - I))
}
priorDensity <- function(P){P <- matrix(P, ncol = d); dmvnorm(P[, 1:d1, drop = FALSE], mu, Sigma, log = TRUE) +
  rowSums(matrix(dnorm(P[, (d1+1):d], 0, 2, log = TRUE), ncol = d2))}
priorSampler <- function(n = 1) cbind(rmvnorm(n, mu, Sigma), matrix(rnorm(n * d2, 0, 2), n))
w <- if(sc == "A") 1 else 0.001
setup <- createBayesianSetup(function(x) w * LLmat(x), names = paste0("p", 1:d),
                             prior = createPrior(density = function(x) w * priorDensity(x), sampler = priorSampler))

# reference: population random-walk Metropolis, covariance adapted during burn-in only
lpost <- function(P) w * (LLmat(P) + priorDensity(P))
set.seed(2)
K <- 200; P <- priorSampler(K); lp <- lpost(P); S <- cov(P) * 2.38^2 / d; keep <- list()
for(it in 1:60000){
  Q <- P + rmvnorm(K, sigma = S); lq <- lpost(Q)
  a <- log(runif(K)) < lq - lp; a[is.na(a)] <- FALSE
  P[a, ] <- Q[a, ]; lp[a] <- lq[a]
  if(it <= 20000 && it %% 200 == 0) S <- cov(P) * 2.38^2 / d
  if(it > 20000 && it %% 20 == 0) keep[[length(keep) + 1]] <- P
}
ref <- do.call(rbind, keep)
refMean <- colMeans(ref); refSd <- apply(ref, 2, sd)

configs <- if(!newSMC) list(default = list(), N5000_it20_rs10 = list(iterations = 20, resamplingSteps = 10)) else
  c(list(default = list(), N5000 = list()), if(sc == "B") list(N5000_initialDensity = list()))
res <- do.call(rbind, lapply(names(configs), function(cn) do.call(rbind, lapply(1:5, function(seed){
  set.seed(seed)
  N <- if(cn == "default") 1000 else 5000
  init <- if(cn == "N5000_initialDensity") list(particles = priorSampler(N), density = priorDensity) else N
  o <- suppressMessages(do.call(smcSampler, c(list(setup, initialParticles = init), configs[[cn]])))
  data.frame(config = cn, seed = seed, sdRatio = mean(apply(o$particles, 2, sd) / refSd),
             absBias = mean(abs(colMeans(o$particles) - refMean) / refSd))
}))))
print(aggregate(cbind(sdRatio, absBias) ~ config, res, mean))
dir.create("Development/Issues/output", showWarnings = FALSE)
saveRDS(res, paste0("Development/Issues/output/277-", sc, "-", label, ".rds"))
