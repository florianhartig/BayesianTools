# Counts runs in which some crossover probability ends at 0 with pCRupdate = TRUE (numbers in 192.md).
# Usage (from the repository root): Rscript Development/Issues/192-pcrCollapse.R
# Recorded runs: R 4.6.2, devtools 2.5.2; seeds 1-40; 3-D independent normal, 6000 iterations; code of the
# PR #303 branch before the final pCR change (not on master; on master 22a6e4b no p_m can become 0).
suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE))
setup <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 3), upper = rep(10, 3))
for (s in c("DREAM", "DREAMzs")) {
  z <- 0; res <- NULL
  for (seed in 1:40) {
    set.seed(seed)
    o <- runMCMC(setup, s, list(iterations = 6000, pCRupdate = TRUE, message = FALSE))
    z <- z + any(o$pCR == 0); res <- rbind(res, o$pCR)
  }
  cat(s, "runs with some pCR == 0:", z, "/ 40; mean pCR", round(colMeans(res), 3), "\n")
}
