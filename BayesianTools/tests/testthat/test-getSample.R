set.seed(1)
y <- rnorm(20)
bs1 <- createBayesianSetup(function(x, sum = TRUE) {
  l <- dnorm(y, x[1], 1, log = TRUE); if (sum) sum(l) else l }, lower = -5, upper = 5)
out1 <- runMCMC(bs1, "Metropolis", list(iterations = 1999, message = FALSE)) # 2000 rows: start value + 1999 iterations

bs2 <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))
out2 <- runMCMC(bs2, "Metropolis", list(iterations = 1999, message = FALSE))
dz <- runMCMC(bs2, "DEzs", list(iterations = 3000, message = FALSE)) # 3 internal chains of 1000
smc <- runMCMC(bs2, "SMC", list(initialParticles = 200))

test_that("one parameter keeps the matrix dimension (#294)", {
  expect_true(is.matrix(getSample(out1, thin = 10)))
  expect_equal(dim(getSample(out1, start = 1, thin = 10, whichParameters = 1)), c(200, 1))
  expect_equal(dim(getSample(smc, whichParameters = 1)), c(200, 1))
  expect_equal(dim(getSample(getSample(out1), numSamples = 10)), c(10, 1))
  w <- WAIC(out1)
  expect_true(w$pWAIC1 > 0.3 && w$pWAIC1 < 3)
  expect_false(is.na(w$WAIC2))
  capture.output(ml <- marginalLikelihood(out1, method = "Bridge"))
  expect_true(is.finite(ml$ln.ML))
})

test_that("coda output has correct time attributes (#294)", {
  x <- getSample(out2, coda = TRUE, start = 1, thin = 10)
  expect_equal(range(time(x)), c(0, 1990)) # iterations; the start value is iteration 0 (#194)
  x <- getSample(out2, coda = TRUE, numSamples = 100)
  expect_equal(nrow(x), 100)
  expect_length(time(x), 100)
  x <- getSample(dz, coda = TRUE, start = 101, thin = 10)
  expect_equal(range(time(x[[1]])), c(101, 991))
  expect_silent(coda::gelman.diag(x))
  expect_s3_class(getSample(smc, coda = TRUE), "mcmc")
  smcList <- structure(list(smc, smc), class = c("smcSamplerList", "bayesianOutput"))
  expect_s3_class(getSample(smcList, coda = TRUE), "mcmc.list")
  expect_equal(dim(getSample(smcList, numSamples = 50)), c(50, 2))
  # input with mcpar start / thin not 1: start, end and numSamples refer to rows
  x <- getSample(coda::mcmc(getSample(out2, start = 1), start = 1001, thin = 5), coda = TRUE, start = 11, numSamples = 4)
  expect_equal(as.vector(time(x)), c(1051, 4366, 7681, 10996))
  expect_warning(x <- getSample(coda::mcmc(getSample(out2, start = 1)), end = 3000, coda = TRUE), "end is greater")
  expect_equal(nrow(x), 2000)
})

test_that("whichParameters keeps likelihood columns with parametersOnly = FALSE (#219)", {
  x <- getSample(out2, parametersOnly = FALSE, whichParameters = 2)
  expect_equal(colnames(x), c("par 2", "Lposterior", "Llikelihood", "Lprior"))
  expect_equal(x[, 1], getSample(out2)[, 2])
  expect_equal(colnames(getSample(dz, parametersOnly = FALSE, whichParameters = "par 1")),
               c("par 1", "Lposterior", "Llikelihood", "Lprior"))
  expect_error(getSample(out2, whichParameters = "par 3"), "do not exist")
})

test_that("numSamples works for coda objects (#176)", {
  x <- getSample(dz, coda = TRUE)
  expect_equal(nrow(getSample(x, numSamples = 100)), 100)
  expect_equal(nrow(getSample(x[[1]], numSamples = 100)), 100)
  expect_message(y <- getSample(x, numSamples = 100, coda = TRUE), "changed to 102")
  expect_equal(sapply(y, nrow), rep(34, 3))
  expect_message(y <- getSample(getSample(out2, start = 1), numSamples = 1001, coda = TRUE), "changed to 1000")
  expect_equal(range(time(y)), c(1, 1999)) # spans the whole chain
  expect_equal(nrow(getSample(as.data.frame(getSample(out2)), numSamples = 10)), 10)
})

test_that("automatic thinning is consistent across classes (#57)", {
  m <- matrix(rnorm(2 * 30000), ncol = 2)
  expect_equal(nrow(getSample(m, thin = "auto")), 5000)
  expect_equal(nrow(getSample(getSample(m, thin = "auto"), thin = "auto")), 5000)
  expect_equal(nrow(getSample(m[1:8000, ], thin = "auto")), 8000)
  expect_equal(nrow(getSample(coda::mcmc(m), thin = "auto")), 5000)
  big <- runMCMC(bs2, "DEzs", list(iterations = 30000, message = FALSE)) # 3 x 10000
  expect_equal(nrow(getSample(getSample(big, thin = "auto"), thin = "auto")), 5001)
  expect_equal(sapply(getSample(big, coda = TRUE, thin = "auto"), nrow), rep(5000, 3))
})

test_that("numSamples and thin interact consistently, with one warning (#154)", {
  expect_equal(nrow(getSample(out2, numSamples = 100)), 100)
  expect_equal(nrow(getSample(out2, thin = 10, numSamples = 50)), 50)
  expect_warning(x <- getSample(out2, start = 1, thin = 10, numSamples = 1e5), "numSamples is greater")
  expect_equal(nrow(x), 200)
  expect_equal(nrow(getSample(dz, numSamples = 1000)), 1000)
  expect_equal(nrow(getSample(dz, numSamples = 999)), 999)
  l <- createMcmcSamplerList(list(dz, dz, dz))
  expect_equal(nrow(getSample(l, numSamples = 1000)), 1000)
  expect_equal(sapply(getSample(l, coda = TRUE, start = 1), nrow), rep(1000, 9))
  expect_message(x <- getSample(l, coda = TRUE, start = 1, numSamples = 1000), "changed to 1008")
  expect_equal(sum(sapply(x, nrow)), 1008)
})

test_that("gelmanDiagnostics passes thin to getSample", {
  g <- gelmanDiagnostics(dz, thin = 10)$psrf
  expect_equal(g, coda::gelman.diag(getSample(dz, coda = TRUE, thin = 10))$psrf)
  expect_false(isTRUE(all.equal(g, gelmanDiagnostics(dz, thin = 1)$psrf)))
  pdf(NULL)
  expect_no_error(gelmanDiagnostics(dz, plot = TRUE, start = 101, bin.width = 20))
  dev.off()
})

test_that("start, end and thin are checked", {
  expect_error(getSample(out2, start = 0), "at least 1")
  expect_error(getSample(out2, start = 100, end = 50), "not greater than end")
  x <- getSample(out2, coda = TRUE, thin = 2.5)
  expect_equal(coda::thin(x), 2)
  expect_equal(nrow(getSample(out2, start = 1.5, end = 4)), 4) # 1.5:4 gave 3 rows
  l <- createMcmcSamplerList(list(out2, runMCMC(bs2, "Metropolis", list(iterations = 1000, message = FALSE))))
  expect_error(getSample(l, coda = TRUE), "equal length")
})

test_that("mergeChains accepts a list with one chain (#203)", {
  expect_equal(mergeChains(list(out2)), getSample(out2))
  expect_equal(mergeChains(list(dz$chain[[1]])), as.matrix(dz$chain[[1]]), ignore_attr = TRUE)
  expect_equal(mergeChains(list(smc)), getSample(smc))
  expect_equal(dim(mergeChains(dz$chain)), c(3000, 5))
  expect_equal(nrow(mergeChains(list(out2, out2), start = 1, thin = 10)), 400)
  expect_equal(mergeChains(list(createMcmcSamplerList(list(out2)))), getSample(out2))
})

test_that("numSamples takes the same number of samples from each chain, equally spaced", {
  for (n in list(c(2000, 2000), c(500, 500, 500))) {
    l <- lapply(seq_along(n), function(i) cbind(chain = i, row = seq_len(n[i])))
    for (k in c(1, 2, 7, 1000, sum(n) - 1, sum(n))) {
      x <- getSample(l, numSamples = k)
      perChain <- tabulate(x[, 1], length(n))
      expect_equal(sum(perChain), k)
      expect_lte(diff(range(perChain)), 1) # before: 1999 and 1 for 2 chains of 2000 rows and numSamples = 2000
      for (i in which(perChain > 2)) expect_lte(diff(range(diff(x[x[, 1] == i, 2]))), 1)
      expect_false(any(duplicated(x)))
    }
  }
  expect_equal(getSample(l, numSamples = 1500), getSample(l))
  # chains of different length: in proportion to the length
  expect_equal(tabulate(getSample(list(cbind(1, 1:1000), cbind(2, 1:300)), numSamples = 130)[, 1]), c(100, 30))
})
