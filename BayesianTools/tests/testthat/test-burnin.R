context("Default burn-in (start = \"autoburnin\") and iteration labels")

bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))
run <- function(sampler = "Metropolis", ...) runMCMC(bs, sampler, list(message = FALSE, ...))
resetMessages <- function() rm(list = ls(BayesianTools:::messagesShown), envir = BayesianTools:::messagesShown)
times <- function(x) { if (coda::is.mcmc.list(x)) x <- x[[1]]; as.vector(time(x)) }

test_that("start = \"autoburnin\" discards the first half only for runMCMC output without burn-in (#328)", {
  set.seed(1)
  m <- run(iterations = 999) # 1000 rows
  resetMessages()
  expect_message(a <- getSample(m), "first half")
  expect_equal(a, getSample(m, start = 501))
  expect_silent(getSample(m)) # message once per session
  expect_equal(nrow(getSample(m, start = 1)), 1000)
  expect_equal(nrow(getSample(m, end = 600)), 300) # half of the rows up to end
  dz <- run("DEzs", iterations = 3000) # 3 internal chains of 1000 rows
  expect_equal(getSample(dz, coda = TRUE), getSample(dz, coda = TRUE, start = 501))
  expect_equal(DIC(dz), DIC(dz, start = 501))
  l <- run(iterations = 999, nrChains = 2)
  expect_equal(getSample(l), getSample(l, start = 501))
  # with burn-in, SMC, convertCoda and matrix input: all rows
  b <- run(iterations = 1000, burnin = 200)
  expect_equal(getSample(b), getSample(b, start = 1))
  smc <- runMCMC(bs, "SMC", list(initialParticles = 100, message = FALSE))
  expect_equal(nrow(getSample(smc)), 100)
  expect_equal(nrow(getSample(convertCoda(getSample(m, start = 1, coda = TRUE)))), 1000)
  expect_equal(nrow(getSample(getSample(m, start = 1), thin = 1)), 1000)
  expect_error(getSample(m, start = "first"), "\"autoburnin\" or a number")
})

test_that("a continued run keeps the burn-in of its first run; old objects use settings$burnin (#328)", {
  set.seed(1)
  m <- runMCMC(run(iterations = 999), settings = list(iterations = 1000))
  expect_equal(m$info$burnin, 0)
  expect_equal(getSample(m), getSample(m, start = 1001))
  b <- runMCMC(run(iterations = 1000, burnin = 200), settings = list(iterations = 1000))
  expect_equal(b$settings$burnin, 0)
  expect_equal(getSample(b), getSample(b, start = 1)) # the first run had a burn-in
  old <- b
  old$info$burnin <- NULL
  expect_equal(getSample(old), getSample(old, start = 901)) # falls back to settings$burnin = 0
  old$info$recording <- NULL
  resetMessages()
  expect_message(x <- getSample(old, coda = TRUE, start = 1), "not known")
  expect_equal(range(times(x)), c(1, nrow(old$chain)))
})

test_that("coda time attributes count recorded iterations (#194)", {
  set.seed(1)
  x <- getSample(run(iterations = 1000, burnin = 100, thin = 10), coda = TRUE)
  expect_equal(c(start(x), end(x), coda::thin(x)), c(110, 1000, 10))
  expect_equal(range(times(getSample(run(iterations = 1000), coda = TRUE, start = 1))), c(0, 1000)) # start value is iteration 0
  # DE family: generations; burn-in and thin count iterations / generations as in runMCMC
  dz <- run("DEzs", iterations = 3000, burnin = 600, thin = 5)
  expect_equal(range(times(getSample(dz, coda = TRUE))), c(205, 1000))
  expect_equal(range(times(getSample(dz, coda = TRUE, start = 3, thin = 2))), c(215, 995))
  cont <- runMCMC(dz, settings = list(iterations = 1500))
  expect_equal(range(times(getSample(cont, coda = TRUE))), c(205, 1500))
  expect_equal(cont$info$recording, c(start = 205, end = 1500, thin = 5))
  # Twalk: iterations per walker
  tw <- run("Twalk", iterations = 2000, burnin = 100, thin = 2)
  expect_equal(range(times(getSample(tw, coda = TRUE))), c(102, 1000))
  expect_equal(range(times(getSample(runMCMC(tw), coda = TRUE))), c(102, 2000))
  # convertCoda keeps the time attributes of its input
  cc <- convertCoda(coda::mcmc(matrix(rnorm(200), ncol = 2), start = 51, thin = 5))
  expect_equal(range(times(getSample(cc, coda = TRUE))), c(51, 546))
  # not equally spaced: rows, with a message
  resetMessages()
  irr <- run("DEzs", iterations = 3000, thin = 10) # start population, then generations 10, 20, ...
  expect_true(is.na(irr$info$recording))
  expect_message(x <- getSample(irr, coda = TRUE, start = 1), "not equally spaced")
  expect_equal(range(times(x)), c(1, nrow(irr$chain[[1]])))
  expect_true(is.na(runMCMC(dz, settings = list(iterations = 600, burnin = 300))$info$recording)) # new burn-in leaves a gap
  # summary reports rows and iterations
  out <- capture.output(summary(dz))
  expect_true(any(grepl("Samples per chain: 160 (rows 1 to 160, generations 205 to 1000)", out, fixed = TRUE)))
})

test_that("gelmanDiagnostics(): coda's autoburnin works on rows, as before; MAP() searches all rows", {
  set.seed(1)
  l <- run(iterations = 999, nrChains = 3)
  expect_equal(gelmanDiagnostics(l)$psrf, coda::gelman.diag(getSample(l, coda = TRUE, thin = "auto"), autoburnin = FALSE)$psrf)
  # with burn-in, the same samples as with row labels (the results before 0.2.1)
  b <- run(iterations = 1500, burnin = 500, nrChains = 3)
  rows <- coda::mcmc.list(lapply(getSample(b, coda = TRUE), function(ch) coda::mcmc(as.matrix(ch))))
  expect_equal(gelmanDiagnostics(b)$mpsrf, coda::gelman.diag(rows)$mpsrf)
  expect_equal(gelmanDiagnostics(b, start = 100)$mpsrf, coda::gelman.diag(window(rows, start = 100))$mpsrf)
  dz <- run("DEzs", iterations = 1500)
  dz$chain[[1]][1, 3] <- max(dz$chain[[1]][, 3]) + 1 # highest posterior in the burn-in
  expect_equal(MAP(dz)$parametersMAP, dz$chain[[1]][1, 1:2])
})

test_that("tracePlot() and plotDiagnostic() run with burn-in and thinning (#330)", {
  pdf(NULL); on.exit(dev.off())
  set.seed(1)
  l <- run(iterations = 1000, burnin = 200, thin = 2, nrChains = 2)
  expect_no_error(tracePlot(l))
  expect_no_warning(plotDiagnostic(l, start = 20, plotPSRF = FALSE)) # gave "end is greater" warnings
  expect_no_error(tracePlot(getSample(l, coda = TRUE)))
  expect_no_error(plotDiagnostic(run(iterations = 1000, nrChains = 3), whichParameters = 1)) # failed before 0.2.1
  labs <- NULL
  local_mocked_bindings(traceplot = function(x, xlab, ...) labs <<- c(labs, xlab), .package = "coda")
  tracePlot(run("DEzs", iterations = 300))
  tracePlot(getSample(l, coda = TRUE))
  expect_equal(unique(labs), c("Generations", "Iterations"))
})

test_that("tracePlot() marks where start = \"autoburnin\" begins, also with end; units of mixed sampler lists", {
  pdf(NULL); on.exit(dev.off())
  set.seed(1)
  dz <- run("DEzs", iterations = 3000) # 1000 rows per internal chain, generations 1 to 1000
  lines <- NULL
  local_mocked_bindings(abline = function(v, ...) lines <<- c(lines, v))
  tracePlot(dz)
  expect_equal(unique(lines), 501)
  lines <- NULL
  expect_no_error(tracePlot(dz, end = 100)) # failed when the line was beyond end
  expect_equal(unique(lines), 51)
  lines <- NULL
  tracePlot(run("DEzs", iterations = 3000, burnin = 300))
  expect_null(lines)
  # runs with different recorded generations: rows, also in summary()
  mixed <- createMcmcSamplerList(list(run("DEzs", iterations = 3000, burnin = 300), run("DEzs", iterations = 3600, burnin = 900)))
  expect_equal(BayesianTools:::getSampleChains(mixed)$unit, "rows")
  capture.output(s <- suppressMessages(summary(mixed)))
  expect_null(s$recorded)
  expect_equal(summaryValues(dz)$recorded, list(first = 501, last = 1000, unit = "generations"))
})
