# Issue: #339 (discrete parameters in DE, DEzs, DREAM, DREAMzs). Validation of the setting
# discrete (stochastically rounded DE jump plus a -1 / +1 step with probability 0.1 in the
# discrete dimensions; snooker restricted to the continuous dimensions).
# Run from the repository root with the branch's package loaded:
#   Rscript Development/Issues/339.R   (prints two tables; ~10 min with 4 worker processes)
# R 4.6.2; BayesianTools: master fee221b (0.2.0.9000) plus the #339 change, loaded with devtools::load_all("BayesianTools").
#
# Case A (issue example): x1 ~ N(1, 1) (flat prior on [-10, 10]), x2 in 1:4 with probabilities
# w = 0.1, 0.2, 0.3, 0.4 (flat prior), independent. 30,000 iterations, burn-in 3,000.
# Case B (small jumps): 5 continuous N(0, 1) parameters and x6 in 1:10 with probabilities
# proportional to 1:10; with 6 parameters the DEzs jump factor is 2.38 / sqrt(12) = 0.69.
# 60,000 iterations, burn-in 6,000.
# 10 replicates per sampler, seeds 1:10 (set.seed(seed) before each run). Reported: mean over replicates of the sampled
# frequencies of the discrete parameter, the mean / sd of x1 and the share of non-integer
# values, with the standard deviation over replicates in brackets.

library(parallel)
cl <- makeCluster(4)
invisible(clusterEvalQ(cl, {
  suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE))
  w <- c(0.1, 0.2, 0.3, 0.4)
  priorA <- createPrior(density = function(p) dunif(p[1], -10, 10, log = TRUE) + log(p[2] %in% 1:4),
                        sampler = function(n = 1) cbind(runif(n, -10, 10), sample.int(4, n, replace = TRUE)),
                        lower = c(-10, 1), upper = c(10, 4))
  llA <- function(p) dnorm(p[1], 1, 1, log = TRUE) + log(w[p[2]])
  bsA <- createBayesianSetup(llA, prior = priorA)
  # vectorised version for parallel = "external" (one proposal per row)
  llAvec <- function(p) if(is.matrix(p)) apply(p, 1, llA) else llA(p)
  bsApar <- createBayesianSetup(llAvec, prior = priorA, parallel = "external")
  wB <- (1:10) / sum(1:10)
  priorB <- createPrior(density = function(p) sum(dunif(p[1:5], -10, 10, log = TRUE)) + log(p[6] %in% 1:10),
                        sampler = function(n = 1) cbind(matrix(runif(5 * n, -10, 10), n), sample.int(10, n, replace = TRUE)),
                        lower = c(rep(-10, 5), 1), upper = c(rep(10, 5), 10))
  llB <- function(p) sum(dnorm(p[1:5], log = TRUE)) + log(wB[p[6]])
  bsB <- createBayesianSetup(llB, prior = priorB)
  NULL
}))

summarise <- function(runs, d, levels){
  t(sapply(names(runs), function(s){
    r <- parSapply(cl, 1:10, function(seed, f, d, levels){
      set.seed(seed)
      x <- getSample(f(), start = 1)
      c(prop.table(table(factor(x[, d], levels = levels))), mean = mean(x[, 1]), sd = sd(x[, 1]), nonInteger = mean(x[, d] %% 1 != 0))
    }, f = runs[[s]], d = d, levels = levels)
    sprintf("%.3f (%.3f)", rowMeans(r), apply(r, 1, sd))
  }))
}

sA <- list(iterations = 30000, burnin = 3000, discrete = 2, message = FALSE)
clusterExport(cl, "sA")
runsA <- list(
  DE = function() runMCMC(bsA, "DE", settings = sA),
  DEzs = function() runMCMC(bsA, "DEzs", settings = sA),
  DEzs_blockRandom = function() runMCMC(bsA, "DEzs", settings = c(sA, list(blockUpdate = list("random", groupStart = 100)))),
  DEzs_parallel = function() runMCMC(bsApar, "DEzs", settings = sA),
  DREAM = function() runMCMC(bsA, "DREAM", settings = sA),
  DREAMzs = function() runMCMC(bsA, "DREAMzs", settings = sA),
  DEzs_without_discrete = function() suppressWarnings(runMCMC(bsA, "DEzs", settings = sA[-3])) # behaviour before the change
)
resA <- summarise(runsA, d = 2, levels = 1:4)
colnames(resA) <- c("p1", "p2", "p3", "p4", "mean_x1", "sd_x1", "nonInteger")
print(noquote(resA))
cat("truth: p = 0.1 0.2 0.3 0.4, mean_x1 = 1, sd_x1 = 1, nonInteger = 0\n\n")

sB <- list(iterations = 60000, burnin = 6000, discrete = 6, message = FALSE)
clusterExport(cl, "sB")
runsB <- list(
  DE = function() runMCMC(bsB, "DE", settings = sB),
  DEzs = function() runMCMC(bsB, "DEzs", settings = sB),
  DREAM = function() runMCMC(bsB, "DREAM", settings = sB),
  DREAMzs = function() runMCMC(bsB, "DREAMzs", settings = sB)
)
resB <- summarise(runsB, d = 6, levels = 1:10)
colnames(resB) <- c(paste0("p", 1:10), "mean_x1", "sd_x1", "nonInteger")
print(noquote(resB))
cat("truth: p =", round((1:10) / 55, 3), ", mean_x1 = 0, sd_x1 = 1, nonInteger = 0\n")
stopCluster(cl)
