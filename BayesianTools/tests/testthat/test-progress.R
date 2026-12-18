context("Progress bar of the samplers (#324)")

test_that("progress output has no carriage returns when not live", {
  out <- capture.output({p <- progressBar("DEzs", 2, 100, live = FALSE); for(i in 1:100) p(i, c(-3, -1, -2))})
  expect_equal(out, "DEzs chain 2 [====================] 100% 100/100 | 0s | logp -2") # fast run: final line only
  expect_false(any(grepl("\r", out, fixed = TRUE)))

  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 2), upper = rep(10, 2))
  for(s in c("Metropolis", "DE", "DEzs", "DREAM", "DREAMzs", "Twalk")){
    out <- capture.output(suppressMessages(runMCMC(bs, s, list(iterations = 600))))
    expect_equal(sum(grepl("100%", out)), 1, info = s)
    expect_false(any(grepl("[\r\b]", out)), info = s)
  }
  expect_silent(runMCMC(bs, "DEzs", list(iterations = 600, message = FALSE)))
  out <- capture.output(runMCMC(bs, "SMC", list(initialParticles = 200)))
  expect_equal(sum(grepl("^SMC \\[=+\\] temperature 1, step", out)), 1)
  expect_silent(runMCMC(bs, "SMC", list(initialParticles = 200, message = FALSE)))
})

test_that("progress output is redrawn with \\r when live", {
  out <- paste(capture.output({p <- progressBar("Metropolis", NULL, 10, live = TRUE); for(i in 1:10) p(i, -1)}), collapse = "\n")
  expect_equal(lengths(regmatches(out, gregexpr("\r", out, fixed = TRUE))), 10)
  expect_match(out, "Metropolis [====================] 100% 10/10", fixed = TRUE)
})

test_that("formatTime", {
  expect_equal(formatTime(45), "45s")
  expect_equal(formatTime(725), "12m05s")
  expect_equal(formatTime(7980), "2h13m")
})
