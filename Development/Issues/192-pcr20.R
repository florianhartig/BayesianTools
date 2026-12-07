# Does pCRupdate = TRUE improve DREAMzs efficiency after the fix of the crossover adaptation (#192, #205)?
# Target: 20-D independent normal, sd 0.5 ... 5. Compares posterior sd / target sd, acceptance rate and mean
# effective sample size (coda::effectiveSize, summed over the internal chains) for pCRupdate FALSE / TRUE, seeds 1-3.
# Usage (from the repository root): Rscript Development/Issues/192-pcr20.R   (single-threaded, ~10 min)
# Recorded run (numbers in 192.md): R 4.6.2, devtools 2.5.2, code of master 22a6e4b (PR #303).
suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE))
cat(R.version.string, "| devtools", as.character(packageVersion("devtools")), "\n")
d <- 20
sds <- seq(0.5, 5, length.out = d)
ll <- function(p) sum(dnorm(p, sd = sds, log = TRUE))
bs <- createBayesianSetup(ll, lower = rep(-30, d), upper = rep(30, d))
for (pcr in c(FALSE, TRUE)) for (seed in 1:3) {
  set.seed(seed)
  o <- runMCMC(bs, "DREAMzs", list(iterations = 150000, burnin = 45000, pCRupdate = pcr, message = FALSE))
  x <- getSample(o)
  ess <- mean(coda::effectiveSize(getSample(o, coda = TRUE)))
  cat(sprintf("pCRupdate %-5s seed %d | sd ratio %.3f-%.3f | acc %.2f | ESS %5.0f\n", pcr, seed,
              min(apply(x, 2, sd) / sds), max(apply(x, 2, sd) / sds),
              mean(sapply(o$chain, function(ch) mean(diff(ch[, 1]) != 0))), ess))
}
