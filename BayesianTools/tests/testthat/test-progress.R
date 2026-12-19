context("Progress bar of the samplers (#324)")

test_that("progress output has no carriage returns when not live", {
  out <- capture.output({p <- progressBar("DEzs", 100, live = FALSE); for(i in 1:100) p(i, c(-3, -1, -2))})
  expect_equal(out, "DEzs [====================] 100% 100/100 | 0s | logp -2") # fast run: final line only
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
  out <- capture.output(x <- suppressMessages(runMCMC(bs, "Twalk", list(iterations = 600, nrChains = 2))))
  expect_equal(sub(" \\[.*", "", out), c("Twalk chain 1/2", "Twalk chain 2/2")) # chain shown only for several chains
  expect_null(progressChain$chain)
  out <- capture.output(x <- suppressMessages(runMCMC(bs, "AM", list(iterations = 600))))
  expect_match(out, "^AM \\[") # AM, DR and DRAM show their own name
  out <- capture.output({p <- progressBar("Metropolis", 3e5, live = FALSE); p(3e5, -1)})
  expect_match(out, "300000/300000", fixed = TRUE) # no scientific notation
})

test_that("progress output is redrawn with \\r when live", {
  out <- paste(capture.output({p <- progressBar("Metropolis", 10, live = TRUE); for(i in 1:10) p(i, -1)}), collapse = "\n")
  expect_equal(lengths(regmatches(out, gregexpr("\r", out, fixed = TRUE))), 10)
  expect_match(out, "Metropolis [====================] 100% 10/10", fixed = TRUE)
})

test_that("a narrow console shortens the bar, not the numbers", {
  old <- options(width = 50); on.exit(options(old), add = TRUE)
  out <- capture.output({p <- progressBar("DREAMzs", 30000, live = TRUE); p(30000, -1234.5)})
  expect_match(out, "100% 30000/30000 | 0s | logp -1234", fixed = TRUE)
  expect_lte(nchar(sub("^\r", "", out)), 48)
})

test_that("formatTime", {
  expect_equal(formatTime(45), "45s")
  expect_equal(formatTime(725), "12m05s")
  expect_equal(formatTime(7980), "2h13m")
})
