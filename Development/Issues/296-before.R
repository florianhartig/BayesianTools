# Issue #296 (calibrationTest), state before the fix: p-values of calibrationTest() on master ffa631c
# compared with the rank test of Talts et al. (2018); numbers in the #296 issue text (0/200 vs 4.5 % / 82 %).
# Run from Development/Issues: BT_LIB=<lib with master ffa631c> Rscript 296-before.R (writes to output/).
# Formerly Development/correctness-review/other-functions/07_calibrationTest.R.
# Purpose: check the p-value of calibrationTest() (SBC) under a correct and under an
#          overconfident posterior, compared with the rank test of Talts et al. (2018)
#          that the help page says is implemented (rank of the true parameter within
#          its own posterior sample, tested for uniformity).
# Model: theta ~ N(0,1), y_j ~ N(theta, 1), j = 1..5; exact posterior N(sn2*sum(y), sn2), sn2 = 1/6.
#        Overconfident posterior: same mean, sd multiplied by 0.5.
#        Each calibration test: 50 data sets x 100 posterior draws; 200 replicate tests per condition.
# Seed: 41. Expected run time: ~1 min.
# Package: BayesianTools 0.1.9 (master ffa631c), lib from env var BT_LIB.
# R and package versions: see sessionInfo() at the end.

lib <- Sys.getenv("BT_LIB", unset = NA)
if (is.na(lib)) library(BayesianTools) else library(BayesianTools, lib.loc = lib)
dir.create("output", showWarnings = FALSE)
set.seed(41)
pdf(file.path("output", "296-before.pdf"))

oneTest <- function(sdFactor) {
  th <- rnorm(50)
  sn2 <- 1 / 6
  postList <- lapply(th, function(t) {
    y <- rnorm(5, t)
    matrix(rnorm(100, sn2 * sum(y), sdFactor * sqrt(sn2)), ncol = 1, dimnames = list(NULL, "theta"))
  })
  pBT <- suppressWarnings(calibrationTest(postList, matrix(th, ncol = 1, dimnames = list(NULL, "theta")))$p.value)
  ranks <- mapply(function(p, t) mean(p[, 1] < t), postList, th)   # Talts et al. rank statistic (scaled to [0,1])
  pRank <- suppressWarnings(ks.test(ranks, "punif")$p.value)
  c(BT = unname(pBT), rank = pRank)
}
for (f in c(1, 0.5)) {
  p <- replicate(200, oneTest(f))
  cat("posterior sd factor", f, ": fraction p < 0.05  calibrationTest:", mean(p["BT", ] < 0.05),
      "  rank KS test:", mean(p["rank", ] < 0.05), "\n")
}
cat("testDensityGelmanMeng (not exported) vector/matrix:", BayesianTools:::testDensityGelmanMeng(c(1, 2)),
    BayesianTools:::testDensityGelmanMeng(rbind(c(1, 2), c(0, 0))), "\n")
dev.off()
sessionInfo()
