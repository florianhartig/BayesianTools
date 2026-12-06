# Summary of validateSMC.R output per setting (over all targets), used to choose
# the defaults (numbers in notes.md).
# Usage (from the repository root): Rscript Development/smc-rework/analyzeSMC.R [label]
label <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(label)) label <- "grid"
x <- readRDS(sprintf("Development/smc-rework/output/validateSMC-%s.rds", label))$results
tval <- function(v, truth) (mean(v) - truth) / (sd(v) / sqrt(length(v)))

perTarget <- do.call(rbind, lapply(split(x, list(x$case, x$target), drop = TRUE), function(d) data.frame(
  case = d$case[1], target = d$target[1], errors = sum(!is.na(d$error)),
  t.sd = tval(d$sd, d$truthSd[1]), t.mean = tval(d$mean, d$truthMean[1]), t.F50 = tval(d$F50, 0.5),
  biasSd = mean(d$sd) / d$truthSd[1] - 1, D = mean(d$D), logZerr = mean(d$logZerr), sdLogZ = sd(d$logZerr),
  nEval = mean(d$nEval), time = mean(d$time))))

perCase <- do.call(rbind, lapply(split(perTarget, perTarget$case), function(d) data.frame(
  case = d$case[1], errors = sum(d$errors), maxAbsT = max(abs(c(d$t.sd, d$t.mean, d$t.F50))),
  maxAbsBiasSd = max(abs(d$biasSd)), meanD = mean(d$D), maxAbsLogZerr = max(abs(d$logZerr)),
  meanSdLogZ = mean(d$sdLogZ), nEval = mean(d$nEval), time = mean(d$time))))
perCase <- perCase[order(perCase$meanD), ]
print(perCase, digits = 3, row.names = FALSE)
cat("\nPer target, settings with |t| > 4 (sd, mean or F50):\n")
bad <- perTarget[pmax(abs(perTarget$t.sd), abs(perTarget$t.mean), abs(perTarget$t.F50)) > 4, ]
print(bad[order(bad$case), c("case", "target", "t.sd", "t.mean", "t.F50", "biasSd", "D", "logZerr")], digits = 3, row.names = FALSE)
