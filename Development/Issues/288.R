# Issue #288 points 2 and 3: checks behind the numbers in 288.md.
# 1. Detailed balance of the second-stage delayed-rejection acceptance as coded in
#    sampleMetropolis() (formula copied below), with the package's returnDensity().
# 2. Posterior sd of DR on a 2-d standard normal, exactly as case DR of
#    BayesianTools/tests/testthat/test-knownPosterior.R, seeds 1-6.
# Run from the repository root: BT_LIB=<lib> Rscript Development/Issues/288.R
#   BT_LIB: library with the BayesianTools version to check (master 074ec15 for the
#   old behaviour, master after the fix of #288 points 2 and 3 for the new one);
#   without BT_LIB, devtools::load_all("BayesianTools") is used. Part 1 needs the new version.
# R 4.6.2. Run time: about 5 min.

btLib <- Sys.getenv("BT_LIB", unset = NA)
if (is.na(btLib)) suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE)) else library(BayesianTools, lib.loc = btLib)

cat("## 1. Detailed balance: x -> y2 (via rejected y1) against y2 -> x (via y1)\n")
set.seed(1)
S <- matrix(c(2, 0.7, 0.7, 1), 2); pg <- createProposalGenerator(S); dens <- pg$returnDensity
lp <- function(x) if (x[1] < 0) -Inf else sum(dnorm(x, c(1, -1), c(1, 2), log = TRUE)) # truncated target
sc <- c(1.5, 0.4); Tm <- 1.7 # proposal scalings of the two stages, tempering
mr <- BayesianTools:::metropolisRatio
a2 <- function(x, y1, y2) { # as in sampleMetropolis(), j == 2
  lx <- lp(x); l1 <- lp(y1); l2 <- lp(y2); a1 <- mr(l1, lx, Tm)
  if (l2 == -Inf) return(0)
  lr <- (l2 - lx) / Tm + dens(y1, y2, scale = sc[1]) - dens(y1, x, scale = sc[1])
  p <- min(1, exp(lr) * (1 - mr(l1, l2, Tm)) / (1 - a1)); if (is.na(p)) 0 else p
}
flow <- function(a, b, c) exp(lp(a) / Tm + dens(b, a, scale = sc[1]) + dens(c, a, scale = sc[2])) * (1 - mr(lp(b), lp(a), Tm)) * a2(a, b, c)
err <- c()
for (k in 1:2000) {
  x <- c(abs(rnorm(1, 1, 2)), rnorm(1, -1, 2)); y1 <- x + rnorm(2, 0, 2); y2 <- c(abs(rnorm(1, 1, 2)), rnorm(1, -1, 2))
  l <- flow(x, y1, y2); r <- flow(y2, y1, x)
  if (max(l, r) > 0) err <- c(err, abs(l - r) / max(l, r))
}
cat("max relative difference:", signif(max(err), 2), "over", length(err), "non-zero cases\n")

cat("\n## 2. DR on a 2-d standard normal (case DR of test-knownPosterior.R)\n")
for (s in 1:6) {
  set.seed(s)
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = -rep(10, 2), upper = rep(10, 2))
  x <- as.matrix(getSample(runMCMC(bs, "DR", list(iterations = 1e5, burnin = 2000, message = FALSE))))
  cat("seed", s, "sd", round(apply(x, 2, sd), 4), "max |sd - 1|", round(max(abs(apply(x, 2, sd) - 1)), 3), "\n")
}
