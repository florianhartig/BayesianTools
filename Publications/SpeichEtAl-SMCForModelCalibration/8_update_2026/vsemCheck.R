# Does fixing the paper code change the VSEM results of Speich, Dormann & Hartig
# (2021, Ecol. Model. 455:109608)? Paper case "VSEMa" (VSEM, 6 parameters + error
# sd, strongly correlated LUE and GAMMA), set up as in
# Publications/SpeichEtAl-SMCForModelCalibration/1_reference_MCMC/VSEMa_gen_ref.r
# and 3_SMC_runs/VSEMa_SMC_mult.r, with a subset of the paper's settings
# (N = 5000, the smallest number of particles of the paper).
#
# old / fix: the two builds of commit 84980d1 described in paperCheck.R, both with
# fix 4 of paper-fix.sed in addition (NA acceptances, which occurred in the fix build
# and stopped the run at a debug print, are rejections).
# The reference sample is a long DEzs run with the current package source in
# BayesianTools/ (devtools::load_all), saved before the SMC runs start.
# Usage: Rscript Publications/SpeichEtAl-SMCForModelCalibration/8_update_2026/vsemCheck.R <libOld> <libFix> <nWorkers> <reps>
# Output: Publications/SpeichEtAl-SMCForModelCalibration/8_update_2026/output/vsemCheck.rds (not committed); numbers in README.md.

args <- commandArgs(trailingOnly = TRUE)
libs <- c(old = args[1], fix = args[2])
nWorkers <- as.integer(args[3]); reps <- as.integer(args[4])
dir.create("Publications/SpeichEtAl-SMCForModelCalibration/8_update_2026/output", showWarnings = FALSE)

makeSetup <- function(){
  set.seed(123)
  PAR <- VSEMcreatePAR(1:1000)
  refPars <- VSEMgetDefaults()
  refPars[12, ] <- c(2, 0.1, 4)
  rownames(refPars)[12] <- "error-sd"
  referenceData <- VSEM(refPars$best[1:11], PAR)
  referenceData[, 1] <- 1000 * referenceData[, 1]
  obs <- referenceData + rnorm(length(referenceData), sd = refPars$best[12])
  parSel <- c(1:6, 12)
  likelihood <- function(par, sum = TRUE){
    x <- refPars$best
    x[parSel] <- par
    predicted <- VSEM(x[1:11], PAR)
    predicted[, 1] <- 1000 * predicted[, 1]
    llValues <- dnorm(c(predicted[, 1:4] - obs[, 1:4]), sd = x[12], log = TRUE)
    if (sum == FALSE) llValues else sum(llValues)
  }
  prior <- createUniformPrior(lower = refPars$lower[parSel], upper = refPars$upper[parSel], best = refPars$best[parSel])
  createBayesianSetup(likelihood, prior, names = rownames(refPars)[parSel])
}

# ---- reference sample (paper: DEzs, 3 x 2e6 iterations, thin 100) -------------
refFile <- "Publications/SpeichEtAl-SMCForModelCalibration/8_update_2026/output/vsemReference.rds"
if (!file.exists(refFile)) {
  suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE)) # current package; getSample of 84980d1 fails on R >= 4.2
  ref <- runMCMC(makeSetup(), "DEzs", list(iterations = 3e5, nrChains = 3, message = FALSE))
  print(gelmanDiagnostics(ref, start = 1000))
  saveRDS(getSample(ref, start = 1000), refFile)
}
refSample <- readRDS(refFile)

# ---- SMC runs -------------------------------------------------------------------
settings <- expand.grid(a = c(0.5, 0.9), gamma = c(0.1, 0.333), S = c(2, 10))
tasks <- expand.grid(version = names(libs), setting = seq_len(nrow(settings)), rep = seq_len(reps),
                     stringsAsFactors = FALSE)

runTask <- function(i) {
  tk <- tasks[i, ]; st <- settings[tk$setting, ]
  stopifnot(normalizePath(find.package("BayesianTools")) == normalizePath(file.path(libs[[tk$version]], "BayesianTools")))
  setup <- makeSetup()
  N <- 5000
  set.seed(1000 * tk$setting + tk$rep)
  t0 <- proc.time()[3]
  invisible(capture.output(out <- smcSampler(bayesianSetup = setup, initialParticles = N, ess.limit = N * st$a,
                                             proposalScale = st$gamma, mutate = "DE", resamplingSteps = st$S)))
  P <- out$particles
  cbind(tk, st, D = getSampleDistance(refSample, P, type = "D"),
        sdRatio = mean(apply(P, 2, sd) / apply(refSample, 2, sd)),
        meanShift = mean(abs(colMeans(P) - colMeans(refSample)) / apply(refSample, 2, sd)),
        nIter = length(out$info$exponents), time = proc.time()[3] - t0)
}

library(parallel)
res <- do.call(rbind, lapply(names(libs), function(v) {
  cl <- makeCluster(nWorkers)
  clusterExport(cl, c("tasks", "settings", "libs", "v", "makeSetup", "refSample"), envir = environment())
  invisible(clusterEvalQ(cl, {
    library(BayesianTools, lib.loc = libs[[v]])
    try(system(sprintf("wmic process where processid=%d CALL setpriority \"below normal\"", Sys.getpid()),
               show.output.on.console = FALSE, ignore.stdout = TRUE, ignore.stderr = TRUE), silent = TRUE)
  }))
  r <- do.call(rbind, parLapplyLB(cl, which(tasks$version == v), runTask))
  stopCluster(cl)
  saveRDS(r, sprintf("Publications/SpeichEtAl-SMCForModelCalibration/8_update_2026/output/vsemCheck-%s.rds", v))
  r
}))
saveRDS(res, "Publications/SpeichEtAl-SMCForModelCalibration/8_update_2026/output/vsemCheck.rds")

agg <- do.call(rbind, lapply(split(res, list(res$setting, res$version)), function(d) data.frame(
  version = d$version[1], a = d$a[1], gamma = d$gamma[1], S = d$S[1], D = mean(d$D), sd.D = sd(d$D),
  sdRatio = mean(d$sdRatio), meanShift = mean(d$meanShift), nIter = mean(d$nIter), time = mean(d$time))))
print(agg[order(agg$a, agg$gamma, agg$S, agg$version), ], digits = 3, row.names = FALSE)
