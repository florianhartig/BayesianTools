# Does the mutation kernel of the paper code (mutation accepted with the
# posterior ratio instead of the ratio of the intermediate distribution) change
# the results of Speich, Dormann & Hartig (2021, Ecol. Model. 455:109608)?
# Paper case "multivariate normal" (3-d, strong correlation, prior U[-5, 5]),
# called as in Publications/SpeichEtAl-SMCForModelCalibration/3_SMC_runs/multiNorm.r.
#
# Two builds of the code used for the paper (commit 84980d1):
#   old: only fix 1 of paper-fix.sed (is.matrix; the code does not run on R >= 4.2 otherwise)
#   fix: all fixes of paper-fix.sed (mutation on the intermediate distribution,
#        posterior values re-indexed after the last resampling)
# Build (from the repository root, bash):
#   for v in old fix; do mkdir -p /tmp/paper_$v; git archive 84980d1 BayesianTools | tar -x -C /tmp/paper_$v; done
#   sed -n 1,5p Publications/SpeichEtAl-SMCForModelCalibration/8_update_2026/paper-fix.sed > /tmp/fix1.sed; sed -i -f /tmp/fix1.sed /tmp/paper_old/BayesianTools/R/SMC.R
#   sed -i -f Publications/SpeichEtAl-SMCForModelCalibration/8_update_2026/paper-fix.sed /tmp/paper_fix/BayesianTools/R/SMC.R
#   R CMD INSTALL -l <libOld> /tmp/paper_old/BayesianTools; R CMD INSTALL -l <libFix> /tmp/paper_fix/BayesianTools
# Usage: Rscript Publications/SpeichEtAl-SMCForModelCalibration/8_update_2026/paperCheck.R <libOld> <libFix> <nWorkers> <reps>
# Output: Publications/SpeichEtAl-SMCForModelCalibration/8_update_2026/output/paperCheck.rds (not committed); numbers in README.md.
# Recorded run: R 4.6.2, 10 replicates, 6 workers, seed = 1000 * setting + replicate.

args <- commandArgs(trailingOnly = TRUE)
libs <- c(old = args[1], fix = args[2])
nWorkers <- as.integer(args[3]); reps <- as.integer(args[4])

# settings from Table 2 of the paper (N = 1000 for this case), incl. the setting
# of the parallelization test (a = 0.9, S = 30, gamma = 0.1)
settings <- data.frame(a = c(0.9, 0.9, 0.5, 0.75, 0.5), gamma = c(0.1, 0.333, 0.333, 0.5, 0.1),
                       S = c(30, 10, 10, 20, 2))
tasks <- expand.grid(version = names(libs), setting = seq_len(nrow(settings)), rep = seq_len(reps),
                     stringsAsFactors = FALSE)

runTask <- function(i) {
  tk <- tasks[i, ]; st <- settings[tk$setting, ]
  stopifnot(normalizePath(find.package("BayesianTools")) == normalizePath(file.path(libs[[tk$version]], "BayesianTools")))
  setup <- createBayesianSetup(likelihood = testDensityMultiNormal, lower = c(-5, -5, -5), upper = c(5, 5, 5))
  m <- c(0.2, 0.3, 0.3503); Sigma <- emulator::corr.matrix(cbind(m), scales = 1)
  set.seed(1000 * tk$setting + tk$rep); exact <- mvtnorm::rmvnorm(1e5, sigma = Sigma)
  set.seed(1000 * tk$setting + tk$rep)
  t0 <- proc.time()[3]
  invisible(capture.output(out <- smcSampler(bayesianSetup = setup, initialParticles = 1000, ess.limit = 1000 * st$a,
                                             proposalScale = st$gamma, mutate = "DE", resamplingSteps = st$S)))
  P <- out$particles
  cbind(tk, st, D = getSampleDistance(exact, P, type = "D"), sd1 = sd(P[, 1]), sdMean = mean(apply(P, 2, sd)),
        mean1 = mean(P[, 1]), time = proc.time()[3] - t0)
}

# one cluster per version: a worker can load only one version of the package
library(parallel)
res <- do.call(rbind, lapply(names(libs), function(v) {
  cl <- makeCluster(nWorkers)
  clusterExport(cl, c("tasks", "settings", "libs", "v"), envir = environment())
  invisible(clusterEvalQ(cl, {
    library(BayesianTools, lib.loc = libs[[v]])
    try(system(sprintf("wmic process where processid=%d CALL setpriority \"below normal\"", Sys.getpid()),
               show.output.on.console = FALSE, ignore.stdout = TRUE, ignore.stderr = TRUE), silent = TRUE)
  }))
  r <- do.call(rbind, parLapplyLB(cl, which(tasks$version == v), runTask))
  stopCluster(cl)
  r
}))
dir.create("Publications/SpeichEtAl-SMCForModelCalibration/8_update_2026/output", showWarnings = FALSE)
saveRDS(res, "Publications/SpeichEtAl-SMCForModelCalibration/8_update_2026/output/paperCheck.rds")

# true marginal sd = 1; t-value of the mean sd over replicates
agg <- do.call(rbind, lapply(split(res, list(res$setting, res$version)), function(d) data.frame(
  version = d$version[1], a = d$a[1], gamma = d$gamma[1], S = d$S[1], D = mean(d$D), sd.D = sd(d$D),
  sdMean = mean(d$sdMean), t.sd = (mean(d$sdMean) - 1) / (sd(d$sdMean) / sqrt(nrow(d))), time = mean(d$time))))
print(agg[order(agg$a, agg$gamma, agg$S, agg$version), ], digits = 3, row.names = FALSE)
