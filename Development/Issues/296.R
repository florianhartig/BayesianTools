# Check of calibrationTest() after the fix of #296: rejection rate at 5% for a calibrated
# and an overconfident posterior. Model: theta ~ N(0,1), y_j ~ N(theta, 1), j = 1..5;
# exact posterior N(sum(y)/6, 1/6). 50 data sets x 100 posterior draws, 200 replicates.
# Seed 1. BayesianTools: master de0f809 (PR #310). R 4.6.2.
# Run from the repository root: Rscript Development/Issues/296.R. Rejection rates are recorded in 296.md.
suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE))
set.seed(1)
oneTest <- function(sdFactor, nData = 50, nDraws = 100) {
  th <- rnorm(nData)
  postList <- lapply(th, function(t) {
    y <- rnorm(5, t)
    matrix(rnorm(nDraws, sum(y) / 6, sdFactor * sqrt(1 / 6)), ncol = 1, dimnames = list(NULL, "theta"))
  })
  pdf(NULL); on.exit(dev.off())
  calibrationTest(postList, matrix(th, ncol = 1, dimnames = list(NULL, "theta")))$p.value
}
for (f in c(1, 0.5, 1.5)) cat("posterior sd factor", f, ": fraction p < 0.05:", mean(replicate(200, oneTest(f)) < 0.05), "\n")
# Size with more replicates (same randomised ranks and KS test as calibrationTest(), without plots), seed 2
set.seed(2)
p <- replicate(2000, {th <- rnorm(50); u <- sapply(th, function(t){y <- rnorm(5, t); s <- rnorm(100, sum(y)/6, sqrt(1/6)); (sum(s < t) + runif(1)) / 101}); ks.test(u, "punif")$p.value})
cat("2000 replicates, calibrated: fraction p < 0.05:", mean(p < 0.05), "\n")
sessionInfo()
