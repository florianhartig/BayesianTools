# Issue #311 (with #288 point 1): standard errors for the known-posterior tests in
# BayesianTools/tests/testthat/test-knownPosterior.R.
# Runs each test case 40 times with different seeds and reports, per statistic, the
# mean over replicates (should be close to the truth) and the standard deviation over
# replicates (= the standard error stored in the test file, maximum over parameters, rounded up).
# Cases and the sampling code are read from the test file.
# Run from the repository root: Rscript Development/Issues/311.R <nWorkers> <caseRegex> [reps]
# Package: devtools::load_all("BayesianTools"); Metropolis_thin10, AM_thin10: master after the fix of
# #288 point 1 (32a06a3); DR, DRAM_1d: master after the fix of #288 points 2 and 3; DEzs, DREAM,
# DREAMzs and Twalk cases: master 0039b0d. Seeds: 1:reps per case. R 4.6.2.

args <- commandArgs(trailingOnly = TRUE)
nWorkers <- if (length(args) >= 1) as.integer(args[1]) else 4
caseFilter <- if (length(args) >= 2) args[2] else "." # regex on case names
reps <- if (length(args) >= 3) as.integer(args[3]) else 40

testFile <- "BayesianTools/tests/testthat/test-knownPosterior.R"
for (e in parse(testFile)) if (is.call(e) && identical(e[[1]], as.name("<-"))) eval(e) # cases, sampleCase

runCase <- function(task) {
  set.seed(task$seed)
  t0 <- proc.time()[3]
  x <- sampleCase(task$cs)
  c(mean = colMeans(x), sd = apply(x, 2, sd), cor13 = if (!is.null(task$cs$rho)) cor(x[, 1], x[, 3]),
    time = unname(proc.time()[3] - t0))
}

tasks <- unlist(lapply(grep(caseFilter, names(cases), value = TRUE), function(n) lapply(seq_len(reps), function(r)
  list(case = n, cs = cases[[n]], seed = r))), recursive = FALSE)

library(parallel)
cl <- makeCluster(nWorkers)
clusterExport(cl, "sampleCase")
invisible(clusterEvalQ(cl, {
  suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE))
  try(system(sprintf("wmic process where processid=%d CALL setpriority \"below normal\"", Sys.getpid()),
             show.output.on.console = FALSE, ignore.stdout = TRUE, ignore.stderr = TRUE), silent = TRUE)
  NULL
}))
res <- parLapplyLB(cl, tasks, runCase)
stopCluster(cl)

caseOf <- sapply(tasks, `[[`, "case")
for (n in unique(caseOf)) {
  r <- do.call(rbind, res[caseOf == n]) # per case: cases differ in the number of parameters
  cat("\n", n, ": run time per replicate", round(mean(r[, "time"]), 1), "s\n")
  print(round(rbind(mean = colMeans(r), se = apply(r, 2, sd))[, colnames(r) != "time"], 4))
}
print(sessionInfo())
