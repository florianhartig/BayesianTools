# Issue #311 (with #288 point 1): standard errors for the known-posterior tests in
# BayesianTools/tests/testthat/test-knownPosterior.R.
# Runs each test case 40 times with different seeds and reports, per statistic, the
# mean over replicates (should be close to the truth) and the standard deviation over
# replicates (= the standard error stored in the test file).
# Run from the repository root: Rscript Development/Issues/311.R <nWorkers> <caseRegex>
# Package: devtools::load_all("BayesianTools"); Metropolis_thin10, AM_thin10: master after the fix of
# #288 point 1 (32a06a3); DR, DRAM_1d: master after the fix of #288 points 2 and 3.
# Seeds: 1:40 per case. R 4.6.2.

args <- commandArgs(trailingOnly = TRUE)
nWorkers <- if (length(args) >= 1) as.integer(args[1]) else 4
caseFilter <- if (length(args) >= 2) args[2] else "." # regex on case names

# keep in sync with the cases in test-knownPosterior.R
cases <- list(
  # range +-50: the start proposal (sd = range / 50 * 2.38 / sqrt(2), about 3.4) has acceptance 0.14, where master is clearly biased (#288)
  Metropolis_thin10 = list("Metropolis", list(iterations = 2e5, thin = 10, burnin = 2000, optimize = FALSE), range = 50),
  AM_thin10 = list("AM", list(iterations = 2e5, thin = 10, burnin = 2000), range = 10),
  # #288 point 2 (delayed-rejection acceptance); DRAM_1d also #288 point 3 (one parameter: start proposal sd 4, adaptation)
  DR = list("DR", list(iterations = 1e5, burnin = 2000), range = 10),
  DRAM_1d = list("DRAM", list(iterations = 1e5, burnin = 2000, optimize = FALSE), range = 100, d = 1)
)
reps <- 40

runCase <- function(task) {
  set.seed(task$seed)
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = -rep(task$range, task$d), upper = rep(task$range, task$d))
  t0 <- proc.time()[3]
  x <- as.matrix(getSample(runMCMC(bs, task$sampler, c(task$settings, message = FALSE))))
  c(mean = colMeans(x), sd = apply(x, 2, sd), time = unname(proc.time()[3] - t0))
}

tasks <- unlist(lapply(grep(caseFilter, names(cases), value = TRUE), function(n) lapply(seq_len(reps), function(r)
  list(case = n, sampler = cases[[n]][[1]], settings = cases[[n]][[2]], range = cases[[n]]$range, d = if (is.null(cases[[n]]$d)) 2 else cases[[n]]$d, seed = r))), recursive = FALSE)

library(parallel)
cl <- makeCluster(nWorkers)
clusterEvalQ(cl, {
  suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE))
  try(system(sprintf("wmic process where processid=%d CALL setpriority \"below normal\"", Sys.getpid()),
             show.output.on.console = FALSE, ignore.stdout = TRUE, ignore.stderr = TRUE), silent = TRUE)
  NULL
})
res <- parLapply(cl, tasks, runCase)
stopCluster(cl)

caseOf <- sapply(tasks, `[[`, "case")
for (n in unique(caseOf)) {
  r <- do.call(rbind, res[caseOf == n]) # per case: cases differ in the number of parameters
  cat("\n", n, ": run time per replicate", round(mean(r[, "time"]), 1), "s\n")
  print(round(rbind(mean = colMeans(r), se = apply(r, 2, sd))[, colnames(r) != "time"], 4))
}
print(sessionInfo())
