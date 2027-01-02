context("summary of MCMC output")

set.seed(1)
bsSum <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))

test_that("summary() applies start to MAP, DIC and Gelman-Rubin (#295)", {
  out <- runMCMC(bsSum, "DEzs", list(iterations = 3000, message = FALSE))
  txt <- capture.output(summary(out, start = 500))
  expect_true(any(grepl(round(DIC(out, start = 500)$DIC, 3), txt[grepl("DIC", txt)], fixed = TRUE)))
  # one population sampler run: no Gelman-Rubin for its internal chains
  expect_true(any(grepl("not computed", txt)))
  expect_false(any(grepl("psrf +MAP", txt)))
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
  expect_true(any(grepl("psrf +MAP", txt)))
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

test_that("summary() invisibly returns the printed values (#168)", {
  out <- runMCMC(bsSum, "Metropolis", list(iterations = 2000, message = FALSE))
  capture.output(expect_invisible(s <- summary(out)))
  expect_named(s, c("sampler", "chains", "iterations", "rows", "recorded", "rejectionRate", "effectiveSize", "runtime",
                    "parameters", "DIC", "convergence", "correlations"))
  expect_equal(s$parameters[, "median"], apply(getSample(out), 2, median))
  expect_equal(s$DIC, DIC(out)$DIC)
  expect_equal(s$correlations, cor(getSample(out)))
  txt <- capture.output(summary(out))
  expect_true(any(grepl(paste("Rejection rate: ", round(s$rejectionRate, 3)), txt, fixed = TRUE)))
  expect_false(any(grepl("Correlations", txt)))
})

test_that("summary(): rejection rate is not computed from a thinned chain", {
  set.seed(2)
  out <- runMCMC(bsSum, "Metropolis", list(iterations = 3000, adapt = FALSE, message = FALSE))
  capture.output(s <- summary(out))
  # thinning in summary() / getSample() does not change the rejection rate
  txt <- capture.output(summary(out, thin = 10))
  expect_true(any(grepl(paste("Rejection rate: ", round(s$rejectionRate, 3)), txt, fixed = TRUE)))
  # thinning during sampling hides rejected steps: the rate is not reported
  outT <- runMCMC(bsSum, "Metropolis", list(iterations = 3000, thin = 10, message = FALSE))
  txtT <- capture.output(sT <- summary(outT))
  expect_true(is.na(sT$rejectionRate))
  expect_true(any(grepl("not available for chains thinned during sampling", txtT)))
  # the same for a coda chain thinned before convertCoda()
  cc <- coda::mcmc(getSample(out), thin = 10)
  invisible(capture.output(sC <- suppressWarnings(summary(convertCoda(cc))))) # MAP warns: no posterior values
  expect_true(is.na(sC$rejectionRate))
})

test_that("summary() of an mcmcSamplerList: printCorrelation (#279)", {
  outL <- runMCMC(bsSum, "Metropolis", list(iterations = 1000, nrChains = 2, message = FALSE))
  expect_true(any(grepl("Correlations", capture.output(summary(outL)))))
  txt <- capture.output(s <- summary(outL, printCorrelation = FALSE))
  expect_false(any(grepl("Correlations", txt)))
  expect_equal(dim(s$correlations), c(2, 2))
  expect_true("psrf" %in% colnames(s$parameters))
})

test_that("summary() of SMC output reports the MCMC parameter table (#127)", {
  smc <- runMCMC(bsSum, "SMC", list(initialParticles = 200, message = FALSE))
  txt <- capture.output(s <- summary(smc))
  expect_true(any(grepl("median", txt)))
  expect_true(any(grepl("DIC", txt)))
  expect_false(any(grepl("Rejection rate|Gelman", txt)))
  expect_equal(s$logZ, smc$info$logZ)
  expect_equal(s$particles, 200)
  expect_equal(colnames(s$parameters), c("MAP", "2.5%", "median", "97.5%"))
  L <- createSmcSamplerList(smc, smc)
  txtL <- capture.output(sL <- summary(L, printCorrelation = TRUE))
  expect_equal(sL$chains, 2)
  expect_true(any(grepl("Correlations", txtL)))
})

test_that("summary() works with one recorded row per chain", {
  one <- runMCMC(bsSum, "Metropolis", list(iterations = 100, burnin = 99, message = FALSE))
  expect_equal(nrow(getSample(one)), 1)
  expect_output(s <- summary(one), "Samples per chain: 1 (rows 1 to 1, iterations 100 to 100)", fixed = TRUE)
  expect_true(is.na(s$rejectionRate))
  expect_true(is.na(s$effectiveSize))
  expect_output(s <- summary(createMcmcSamplerList(list(one, one))), "fewer than 2 samples")
  expect_true(is.na(s$convergence))
  oneDE <- runMCMC(bsSum, "DEzs", list(iterations = 30, burnin = 27, message = FALSE))
  expect_output(summary(oneDE), "Samples per chain: 1 (rows 1 to 1, generations 10 to 10)", fixed = TRUE)
})

test_that("MAP(), DIC() and summary() with whichParameters", {
  bs3 <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 3), upper = rep(10, 3))
  out <- runMCMC(bs3, "Metropolis", list(iterations = 1000, message = FALSE))
  m <- MAP(out, whichParameters = c(1, 3))
  expect_equal(m$parametersMAP, MAP(out)$parametersMAP[c(1, 3)])
  expect_equal(DIC(out, whichParameters = c(1, 3))$DIC, DIC(out)$DIC)
  expect_equal(DIC(out, which = c(1, 3))$DIC, DIC(out)$DIC)
  capture.output(s <- summary(out, whichParameters = c(1, 3)))
  expect_equal(rownames(s$parameters), c("par 1", "par 3"))
})

test_that("summary(): no rejection rate if an earlier part of the run was thinned", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))
  st <- function(thin) list(iterations = 1000, thin = thin, message = FALSE)
  rate <- function(first, second) {
    out <- runMCMC(runMCMC(bs, "Metropolis", st(first)), settings = st(second))
    capture.output(s <- summary(out))
    s$rejectionRate
  }
  expect_true(is.na(rate(10, 1)))
  expect_true(is.na(rate(1, 10)))
  expect_gt(rate(1, 1), 0.2)
})

test_that("chains of different length: the error names the lengths, and end cuts them", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))
  out <- createMcmcSamplerList(lapply(c(300, 600), function(n) runMCMC(bs, "Metropolis", list(iterations = n, message = FALSE))))
  expect_error(summary(out), "301, 601 rows; use end = 301")
  capture.output(s <- summary(out, end = 301))
  expect_equal(s$iterations, 151)
})

test_that("DIC(): warning if the effective number of parameters is negative", {
  bs <- createBayesianSetup(function(x) log(dnorm(x, -5) + dnorm(x, 5)), lower = -10, upper = 10) # the mean lies between two modes
  out <- convertCoda(coda::mcmc(c(-5, 5)), info = cbind(0, rep(dnorm(0, log = TRUE), 2), 0), likelihood = bs$likelihood$density)
  expect_warning(d <- DIC(out), "pD is negative")
  expect_lt(d$pD, 0)
})

test_that("summary() shows parameters of small and large scale", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x, c(4e-4, 2.5e5), c(5e-5, 2e4), log = TRUE)), lower = c(0, 0), upper = c(0.01, 1e6))
  set.seed(1)
  out <- runMCMC(bs, "DEzs", list(iterations = 3000, message = FALSE))
  txt <- capture.output(s <- summary(out))
  shown <- function(i) as.numeric(tail(strsplit(grep(paste0("^par ", i, " "), txt, value = TRUE), " +")[[1]], 4))
  expect_equal(shown(1), unname(signif(s$parameters[1, ], 3)))
  expect_equal(shown(2), unname(round(s$parameters[2, ], 3)))
  expect_equal(trimws(formatParameters(c(0, -0.012345, 0.1, 123456.7891, 1e200, NA, NaN))),
               c("0.000", "-0.0123", "0.100", "123456.789", "1e+200", "NA", "NaN"))
})

test_that("the multivariate psrf leaves out parameters fixed by lower == upper", {
  bs <- createBayesianSetup(function(x) sum(dnorm(x[c(1, 3)], log = TRUE)), prior = createPrior(lower = c(-5, 1, -5), upper = c(5, 1, 5)))
  set.seed(1)
  out <- runMCMC(bs, "DEzs", list(iterations = 1200, nrChains = 2, message = FALSE))
  pdf(NULL); on.exit(dev.off())
  g <- gelmanDiagnostics(out, plot = TRUE)
  free <- gelmanDiagnostics(out, whichParameters = c(1, 3))
  expect_true(is.finite(g$mpsrf))
  expect_equal(g$mpsrf, free$mpsrf)
  expect_equal(g$psrf[c(1, 3), ], free$psrf)
  expect_true(all(is.nan(g$psrf[2, ])))
  capture.output(s <- summary(out))
  expect_equal(s$convergence, g$mpsrf)
  expect_equal(gelmanDiagnostics(out, whichParameters = c("par 2", "par 3"))$mpsrf, NA) # one free parameter
})
