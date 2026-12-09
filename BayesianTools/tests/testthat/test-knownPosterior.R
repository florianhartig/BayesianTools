context("Samplers against a known posterior (#311)")

library(BayesianTools)

# Long runs: skipped unless BT_KNOWN_POSTERIOR = "true", which only the CI job in
# .github/workflows/known-posterior.yaml sets. Locally: Sys.setenv(BT_KNOWN_POSTERIOR = "true").
# Target: standard normal in d dimensions (default 2); with rho, 3-d with cor(x1, x3) = rho.
# A test fails if a mean, sd or correlation deviates from the truth by more than 4 standard
# errors; se = standard deviation over 40 replicate runs, from Development/Issues/311.R
# (rounded up). False-alarm rate about 0.05 % per statistic.
cases <- list(
  # prior range +-50: start proposal sd about 3.4, acceptance about 0.14; before the fix of #288 the sd was 1.17-1.29 here
  Metropolis_thin10 = list("Metropolis", list(iterations = 2e5, thin = 10, burnin = 2000, optimize = FALSE), range = 50, se = c(mean = 0.0095, sd = 0.007)),
  AM_thin10 = list("AM", list(iterations = 2e5, thin = 10, burnin = 2000), range = 10, se = c(mean = 0.0095, sd = 0.005)),
  # delayed rejection (#288 point 2): before the fix, the sd was 1.02-1.04 here
  DR = list("DR", list(iterations = 1e5, burnin = 2000), range = 10, se = c(mean = 0.008, sd = 0.0055)),
  # one parameter (#288 point 3): start proposal sd 4 and adaptation; stopped with an error before the fix
  DRAM_1d = list("DRAM", list(iterations = 1e5, burnin = 2000, optimize = FALSE), range = 100, d = 1, se = c(mean = 0.006, sd = 0.004)),
  # blocks with snooker updates (#283): before the fix, the sd was 1.19-1.62 and cor 0.87-0.89 here
  DEzs_blockSnooker = list("DEzs", list(iterations = 3e4, burnin = 3000, pSnooker = 1, blockUpdate = list("user", groups = c(1, 1, 2), pSel = 1, groupStart = 100, groupIntervall = 1e6)), range = 10, rho = 0.8, se = c(mean = 0.055, sd = 0.028, cor = 0.0095)),
  DEzs_blockSnookerParallel = list("DEzs", list(iterations = 3e4, burnin = 3000, pSnooker = 1, blockUpdate = list("user", groups = c(1, 1, 2), pSel = 1, groupStart = 100, groupIntervall = 1e6)), range = 10, rho = 0.8, parallel = TRUE, se = c(mean = 0.058, sd = 0.022, cor = 0.008)),
  # parallel proposals (#274): before the fix, the sd was 0.89-0.95 here
  DEzs_parallel = list("DEzs", list(iterations = 9e4, burnin = 9000), range = 10, d = 10, parallel = TRUE, se = c(mean = 0.025, sd = 0.0125)),
  DREAM = list("DREAM", list(iterations = 3e4, burnin = 3000), range = 10, rho = 0.8, se = c(mean = 0.029, sd = 0.02, cor = 0.008)),
  # snooker updates (#290): before the fix, the sd was 0.86-0.93 here
  DREAMzs_snooker = list("DREAMzs", list(iterations = 3e4, burnin = 3000, pSnooker = 0.5), range = 10, rho = 0.8, se = c(mean = 0.027, sd = 0.019, cor = 0.0085)),
  DREAMzs_snookerParallel = list("DREAMzs", list(iterations = 3e4, burnin = 3000, pSnooker = 0.5), range = 10, rho = 0.8, parallel = TRUE, se = c(mean = 0.027, sd = 0.015, cor = 0.0065)),
  Twalk = list("Twalk", list(iterations = 5e4, burnin = 5000), range = 10, se = c(mean = 0.038, sd = 0.025)),
  # hop moves only (#291): before the fix, the sd was 2.6
  Twalk_hop = list("Twalk", list(iterations = 2e4, burnin = 1000, Ptrav = 0, Pwalk = 0, Pblow = 0), range = 10, d = 1, se = c(mean = 0.1, sd = 0.042))
)

# runs case cs (one element of cases) and returns the sample as a matrix; also used by Development/Issues/311.R
sampleCase <- function(cs) {
  d <- if (!is.null(cs$rho)) 3 else if (is.null(cs$d)) 2 else cs$d
  Si <- if (is.null(cs$rho)) diag(d) else solve(matrix(c(1, 0, cs$rho, 0, 1, 0, cs$rho, 0, 1), 3))
  ll <- function(x) -0.5 * sum(x * (Si %*% x))
  par <- isTRUE(cs$parallel)
  bs <- createBayesianSetup(if (par) function(x) if (is.matrix(x)) apply(x, 1, ll) else ll(x) else ll, lower = -rep(cs$range, d),
                            upper = rep(cs$range, d), parallel = if (par) "external" else FALSE)
  as.matrix(getSample(runMCMC(bs, cs[[1]], c(cs[[2]], message = FALSE))))
}

for (n in names(cases)) test_that(paste(n, "samples the known posterior"), {
  skip_if_not(Sys.getenv("BT_KNOWN_POSTERIOR") == "true", "BT_KNOWN_POSTERIOR is not \"true\"")
  cs <- cases[[n]]
  set.seed(1)
  x <- sampleCase(cs)
  expect_lt(max(abs(colMeans(x))), 4 * cs$se[["mean"]])
  expect_lt(max(abs(apply(x, 2, sd) - 1)), 4 * cs$se[["sd"]])
  if (!is.null(cs$rho)) expect_lt(abs(cor(x[, 1], x[, 3]) - cs$rho), 4 * cs$se[["cor"]])
})
