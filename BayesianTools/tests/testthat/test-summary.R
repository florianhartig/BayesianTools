context("summary of MCMC output")

set.seed(1)
bsSum <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))

test_that("summary() applies start to MAP, DIC and Gelman-Rubin (#295)", {
  out <- runMCMC(bsSum, "DEzs", list(iterations = 3000, message = FALSE))
  txt <- capture.output(summary(out, start = 500))
  expect_true(any(grepl(round(DIC(out, start = 500)$DIC, 3), txt[grepl("DIC", txt)], fixed = TRUE)))
  # one population sampler run: no Gelman-Rubin for its internal chains
  expect_true(any(grepl("not computed", txt)))
  expect_false(any(grepl("psf", txt)))
  txtC <- capture.output(summary(out, printCorrelation = TRUE, start = 500))
  expect_equal(as.numeric(strsplit(trimws(txtC[length(txtC)]), " +")[[1]][3]), round(cor(getSample(out, start = 500)), 3)[2, 1])

  outL <- runMCMC(bsSum, "Metropolis", list(iterations = 2000, nrChains = 2, message = FALSE))
  txtL <- capture.output(summary(outL, start = 500))
  psrf <- round(gelmanDiagnostics(outL, start = 500)$mpsrf, 3)
  expect_true(any(grepl(paste("psrf: ", psrf), txtL, fixed = TRUE)))
  expect_true(any(grepl(round(DIC(outL, start = 500)$DIC, 3), txtL[grepl("DIC", txtL)], fixed = TRUE)))
})

test_that("MAP() and summary() work for convertCoda() objects without info", {
  cc <- convertCoda(coda::mcmc(matrix(rnorm(2000), ncol = 2)))
  expect_warning(m <- MAP(cc), "no posterior values")
  expect_true(all(is.na(m$parametersMAP)))
  expect_length(m$parametersMAP, 2)
  expect_output(suppressWarnings(summary(cc)), "Par 1")

  # independent chains from coda: Gelman-Rubin is reported
  ccL <- convertCoda(coda::mcmc.list(coda::mcmc(matrix(rnorm(2000), ncol = 2)), coda::mcmc(matrix(rnorm(2000), ncol = 2))))
  txt <- capture.output(suppressWarnings(summary(ccL)))
  expect_true(any(grepl("psf", txt)))
  expect_false(any(grepl("not computed", txt)))
})

test_that("MAP(), DIC(), WAIC() and plotTimeSeriesResults(prior = TRUE) work for an smcSamplerList", {
  bs <- createBayesianSetup(function(x, sum = TRUE) { v <- dnorm(x, log = TRUE); if (sum) sum(v) else v }, lower = c(-5, -5), upper = c(5, 5))
  L <- createSmcSamplerList(runMCMC(bs, "SMC", list(message = FALSE)), runMCMC(bs, "SMC", list(message = FALSE)))
  expect_length(MAP(L)$parametersMAP, 2)
  expect_true(is.finite(DIC(L)$DIC))
  expect_true(is.finite(WAIC(L, numSamples = 100)$WAIC1))
  pdf(NULL); on.exit(dev.off())
  expect_error(suppressWarnings(plotTimeSeriesResults(L, model = function(p) rep(p[1], 10), observed = rnorm(10), prior = TRUE)), NA)
})
