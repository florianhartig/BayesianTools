context("Samplers against a known posterior (#311)")

library(BayesianTools)

# Target: 2-d standard normal. A test fails if a mean or sd deviates from the truth by more
# than 4 standard errors; se = standard deviation over 40 replicate runs, from
# Development/Issues/311.R (rounded up). False-alarm rate about 0.05 % per statistic.
# DR and DRAM follow with the fix of the delayed-rejection acceptance (#288 point 2).
cases <- list(
  # prior range +-50: start proposal sd about 3.4, acceptance about 0.14; before the fix of #288 the sd was 1.17-1.29 here
  Metropolis_thin10 = list("Metropolis", list(iterations = 2e5, thin = 10, burnin = 2000, optimize = FALSE), range = 50, se = c(mean = 0.0095, sd = 0.007)),
  AM_thin10 = list("AM", list(iterations = 2e5, thin = 10, burnin = 2000), range = 10, se = c(mean = 0.0095, sd = 0.005))
)

for (n in names(cases)) test_that(paste(n, "samples the known posterior"), {
  skip_on_cran()
  cs <- cases[[n]]
  set.seed(1)
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = -rep(cs$range, 2), upper = rep(cs$range, 2))
  x <- getSample(runMCMC(bs, cs[[1]], c(cs[[2]], message = FALSE)))
  expect_lt(max(abs(colMeans(x))), 4 * cs$se[["mean"]])
  expect_lt(max(abs(apply(x, 2, sd) - 1)), 4 * cs$se[["sd"]])
})
