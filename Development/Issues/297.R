# Issues: #297 (plot functions), #298 (predictive pairing), #296 (calibrationTest; see 296.R).
# Run from Development/Issues: BT_LIB=<lib> Rscript 297.R (writes to output/, not committed).
# Purpose: run plotting functions to a pdf device and check shown values where checkable
#          (tracePlot, correlationPlot, marginalPlot incl. prior, plotTimeSeries,
#          plotTimeSeriesResults, plotDiagnostic, plotSensitivity); check VSEM (C vs R,
#          carbon mass balance, VSEMcreateLikelihood), testFunctions, GOF,
#          getPredictiveIntervals, calibrationTest.
# Seed: 21 (and fixed seeds per block). Expected run time: ~2-4 min.
# Package: BayesianTools 0.1.9 (master ffa631c), lib from env var BT_LIB.
# R and package versions: see sessionInfo() at the end.

dir.create("output", showWarnings = FALSE)
lib <- Sys.getenv("BT_LIB", unset = NA)
if (is.na(lib)) library(BayesianTools) else library(BayesianTools, lib.loc = lib)
set.seed(21)
chk <- function(name, expr) {
  out <- tryCatch(expr, error = function(e) paste("ERROR:", conditionMessage(e)))
  cat("\n---", name, "---\n"); print(out); invisible(out)
}
pdf(file.path("output", "297_plots.pdf"))

ll2 <- function(x, sum = TRUE) { v <- dnorm(c(x[1] - 1, x[2] + 1), log = TRUE); if (sum) sum(v) else v }
bs2 <- createBayesianSetup(ll2, lower = c(-5, -5), upper = c(5, 5), names = c("a", "b"))
bs1 <- createBayesianSetup(function(x) dnorm(x, log = TRUE), lower = -5, upper = 5)
m2 <- runMCMC(bs2, "Metropolis", settings = list(iterations = 23000, message = FALSE))
m1 <- runMCMC(bs1, "Metropolis", settings = list(iterations = 3000, message = FALSE))
d2 <- runMCMC(bs2, "DEzs", settings = list(iterations = 6000, message = FALSE))
L2 <- createMcmcSamplerList(list(d2, runMCMC(bs2, "DEzs", settings = list(iterations = 6000, message = FALSE))))

## tracePlot ---------------------------------------------------------------
chk("tracePlot Metropolis 23000 iterations (thin='auto' -> 4)", {tracePlot(m2); "ok"})
chk("tracePlot Metropolis thin = 1", {tracePlot(m2, thin = 1); "ok"})
chk("tracePlot DEzs", {tracePlot(d2); "ok"})
chk("tracePlot DEzs thin = 7", {tracePlot(d2, thin = 7); "ok"})
chk("tracePlot 1 par thin = 10", {tracePlot(m1, thin = 10); "ok"})
chk("tracePlot mcmcSamplerList", {tracePlot(L2); "ok"})

## correlationPlot ----------------------------------------------------------
for (dens in c("smooth", "corellipseCor", "ellipse")) chk(paste("correlationPlot", dens), {correlationPlot(d2, density = dens); "ok"})
chk("correlationPlot density = F", {correlationPlot(d2, density = FALSE); "ok"})
chk("correlationPlot list", {correlationPlot(L2); "ok"})

## marginalPlot -------------------------------------------------------------
chk("marginalPlot default (prior = TRUE for bayesianOutput)", {marginalPlot(d2); "ok"})
chk("marginalPlot singlePanel", {marginalPlot(d2, singlePanel = TRUE); "ok"})
chk("marginalPlot violin", {marginalPlot(d2, type = "v"); "ok"})
chk("marginalPlot whichParameters = 2 with prior", {marginalPlot(d2, whichParameters = 2); "ok"})
chk("marginalPlot which = 2 with prior", {marginalPlot(d2, which = 2); "ok"})
chk("marginalPlot prior matrix", {marginalPlot(d2, prior = bs2$prior$sampler(1000)); "ok"})
chk("marginalPlot list", {marginalPlot(L2); "ok"})
chk("marginalPlot 1 par", {marginalPlot(m1); "ok"})
chk("marginalPlot matrix", {marginalPlot(getSample(d2)); "ok"})

## plotDiagnostic, plotSensitivity, plot methods -----------------------------
d2s <- runMCMC(bs2, "DEzs", settings = list(iterations = 1500, message = FALSE))
chk("plotDiagnostic DEzs", {plotDiagnostic(d2s); "ok"})
chk("plotDiagnostic list", {plotDiagnostic(createMcmcSamplerList(list(d2s, d2s))); "ok"})
chk("plotSensitivity values equal posterior density", {
  ps <- plotSensitivity(bs2)
  c(a = isTRUE(all.equal(ps$a$resp, sapply(ps$a$par, function(p) bs2$posterior$density(c(p, 0))))),
    b = isTRUE(all.equal(ps$b$resp, sapply(ps$b$par, function(p) bs2$posterior$density(c(0, p))))))})
chk("plot(mcmcSampler), plot(smc)", {plot(d2); plot(runMCMC(bs2, "SMC", settings = list(initialParticles = 300, iterations = 3))); "ok"})

## plotTimeSeries / predictive intervals --------------------------------------
model <- function(p) p[1] * (1:10) / 10
errorFun <- function(mean, par) rnorm(length(mean), mean, par[2])
chk("plotTimeSeries", {plotTimeSeries(observed = rnorm(10), predicted = 1:10 / 10); "ok"})

# Pairing of model output and error parameters after thinning in getPredictiveIntervals:
# rows 1..1000 have sd = 0.001, rows 1001..5000 sd = 1 (e.g. an un-removed burn-in).
set.seed(22)
parMat <- cbind(rnorm(5000, 1, 0.1), c(rep(0.001, 1000), rep(1, 4000)))
pI <- getPredictiveIntervals(parMat, model, numSamples = 1000, quantiles = c(0.025, 0.975), error = errorFun)
sel <- round(seq(1, 5000, len = 1000))
predCorrect <- t(sapply(sel, function(i) errorFun(model(parMat[i, ]), parMat[i, ])))
chk("prediction interval width at t=10: BT vs. correct pairing",
    c(BT = unname(diff(pI$posteriorPredictivePredictionInterval[, 10])), correct = unname(diff(quantile(predCorrect[, 10], c(.025, .975))))))
chk("getPredictiveDistribution 1-parameter matrix", dim(getPredictiveDistribution(matrix(rnorm(3000), ncol = 1), function(p) p * 1:3)))

# plotTimeSeriesResults without error: is any prediction drawn?
obs <- model(c(1, 0.2)) + rnorm(10, 0, 0.2)
ll_ts <- function(x) sum(dnorm(obs, model(x), x[2], log = TRUE))
bsTS <- createBayesianSetup(ll_ts, lower = c(0, 0.01), upper = c(2, 1))
outTS <- runMCMC(bsTS, "DEzs", settings = list(iterations = 3000, message = FALSE))
chk("getPredictiveIntervals(error = NULL) element names", names(getPredictiveIntervals(getSample(outTS), model, error = NULL)))
trace(plotTimeSeries, quote(cat("plotTimeSeries called with predicted =", if (is.null(predicted)) "NULL" else "values",
                               "; confidenceBand =", if (is.null(confidenceBand)) "NULL" else "values", "\n")), print = FALSE)
chk("plotTimeSeriesResults error = NULL", {plotTimeSeriesResults(outTS, model, obs, plotResiduals = FALSE); "ok"})
chk("plotTimeSeriesResults with error", {plotTimeSeriesResults(outTS, model, obs, error = errorFun); "ok"})
untrace(plotTimeSeries)

## GOF ----------------------------------------------------------------------
o <- rnorm(50); p <- o + rnorm(50, 0.3, 0.5)
g <- GOF(o, p)
lmc <- lm(I(o - mean(o)) ~ I(p - mean(o)))
chk("GOF vs direct", rbind(GOF = unlist(g), direct = c(sqrt(mean((p - o)^2)), mean(abs(p - o)), coef(lmc)[2], coef(lmc)[1], summary(lmc)$r.squared)))

## testFunctions --------------------------------------------------------------
sig <- emulator::corr.matrix(cbind(c(0.2, 0.3, 0.3503)), scales = 1)
chk("testDensityMultiNormal vs dmvnorm", testDensityMultiNormal(c(0.1, 0.2, 0.3)) - mvtnorm::dmvnorm(c(0.1, 0.2, 0.3), sigma = sig, log = TRUE))
chk("generateTestDensityMultiNormal sampler cov vs sigma (max abs diff)", {set.seed(23); max(abs(cov(generateTestDensityMultiNormal(sample = TRUE)(1e5)) - sig))})
chk("testDensityBanana normalised? (grid integral)", {gx <- seq(-8, 8, 0.02); gy <- seq(-6, 40, 0.02)
  sum(exp(outer(gx, gy, Vectorize(function(a, b) testDensityBanana(c(a, b)))))) * 0.02^2})
chk("testDensityNormal sum = FALSE", testDensityNormal(c(0, 1), sum = FALSE) - dnorm(c(0, 1), log = TRUE))
chk("testLinearModel", testLinearModel(c(2, 1), env = 0:2))

## VSEM -----------------------------------------------------------------------
set.seed(24)
PAR <- VSEMcreatePAR(1:1000)
ref <- VSEMgetDefaults()
outC <- VSEM(ref$best, PAR); outR <- VSEM(ref$best, PAR, C = FALSE)
chk("VSEM C vs R max abs diff", max(abs(outC - outR)))
chk("VSEM column names", colnames(outC))
# carbon balance per step: change in total C should equal -NEE
tot <- rowSums(outC[, c("Cv", "Cs", "CR")])
dTot <- diff(c(sum(ref$best[9:11]), tot))
chk("VSEM mass balance: max |dTotal + NEE| and relative to mean |NEE|", c(max(abs(dTot + outC[, "NEE"])), max(abs(dTot + outC[, "NEE"])) / mean(abs(outC[, "NEE"]))))
# same with explicit Euler using states of the previous day (reference implementation)
vsemEuler <- function(p, PAR) { Cv <- p[9]; Cs <- p[10]; Cr <- p[11]; o <- matrix(NA, length(PAR), 4)
  for (i in seq_along(PAR)) { G <- PAR[i] * p[3] * (1 - exp(-p[1] * p[2] * Cv)); NPP <- (1 - p[4]) * G
    Rh <- Cs / p[6]; nCv <- Cv + p[8] * NPP - Cv / p[5]; nCr <- Cr + (1 - p[8]) * NPP - Cr / p[7]
    nCs <- Cs + Cr / p[7] + Cv / p[5] - Cs / p[6]; o[i, ] <- c(Rh + p[4] * G - G, nCv, nCs, nCr); Cv <- nCv; Cs <- nCs; Cr <- nCr }
  o }
oE <- vsemEuler(ref$best, PAR); totE <- rowSums(oE[, 2:4])
chk("explicit Euler reference: max |dTotal + NEE|", max(abs(diff(c(sum(ref$best[9:11]), totE)) + oE[, 1])))
chk("VSEM vs explicit Euler: max relative difference per column", apply(abs(outC - oE) / abs(oE), 2, max))

set.seed(25)
bsV <- VSEMcreateLikelihood()
refPars <- VSEMgetDefaults(); refPars[12, ] <- c(0.1, 0.001, 0.5)
chk("VSEMcreateLikelihood posterior at reference parameters", bsV$posterior$density(refPars$best[c(1:6, 12)]))
llV <- VSEMcreateLikelihood(likelihoodOnly = TRUE)
chk("VSEMcreateLikelihood(likelihoodOnly = TRUE) at reference parameters", llV(refPars$best[c(1:6, 12)]))
chk("dev.cur() after VSEMcreateLikelihood(plot = FALSE) - draws anyway?", {dev.off(); n0 <- length(dev.list()); VSEMcreateLikelihood(); c(before = n0, after = length(dev.list()))})
pdf(file.path("output", "297_plots_b.pdf"))

## calibrationTest: type I error of the KS test under a correct posterior -----
# conjugate normal: theta ~ N(0,1), y_j ~ N(theta, 1), j=1..5; exact posterior draws
set.seed(26)
pvals <- replicate(200, {
  th <- rnorm(50)
  postList <- lapply(th, function(t) { y <- rnorm(5, t); sn2 <- 1 / (1 + 5); matrix(rnorm(100, sn2 * sum(y), sqrt(sn2)), ncol = 1, dimnames = list(NULL, "theta")) })
  suppressWarnings(calibrationTest(postList, matrix(th, ncol = 1, dimnames = list(NULL, "theta")))$p.value)
})
chk("calibrationTest: fraction p < 0.05 under correct posterior (nominal 0.05)", mean(pvals < 0.05))

dev.off()
sessionInfo()
