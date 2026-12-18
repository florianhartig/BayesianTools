# #324: console progress of the samplers. Run with Rscript from the repository root, output to a log file:
#   Rscript Development/Issues/324.R > 324.log 2>&1
# then inspect control characters with cat -A 324.log (^M = \r, ^H = \b).
# Before: master 0deeed1; after: branch i324-progress. R 4.6.2. Seed 1.
pkgload::load_all("BayesianTools", quiet = TRUE)
set.seed(1)
ll <- function(x) sum(dnorm(x, log = TRUE))
bs <- createBayesianSetup(ll, lower = rep(-10, 3), upper = rep(10, 3))
for (s in c("Metropolis", "DEzs", "DREAMzs", "Twalk", "SMC")) {
  cat("\n=== ", s, " ===\n")
  st <- if (s == "SMC") list(initialParticles = 500) else list(iterations = 3000, nrChains = 2)
  x <- runMCMC(bs, s, settings = st)
}
cat("\n=== Metropolis optimize ===\n")
x <- runMCMC(bs, "Metropolis", settings = list(iterations = 1000, optimize = TRUE, adapt = TRUE))

# log mode of a slow run: lines at 10 % steps once 10 s have passed
p <- progressBar("DEzs", 2, 3000, live = FALSE); for(i in seq(30, 3000, 30)) {Sys.sleep(0.25); p(i, c(-13.1, -14.9, -12.4))}
