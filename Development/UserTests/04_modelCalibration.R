# User-perspective test 4: calibration of a process model (VSEM, as in the vignette) with simulated data,
# posterior predictive plots, sensitivity, goodness of fit, SMC output and model selection by Bayes factors
source("Development/UserTests/helper.R")
set.seed(4)

# 1. VSEM with simulated data: the true parameters should lie in the 95% credible intervals
PAR = VSEMcreatePAR(1:1000)
refPars = VSEMgetDefaults(); refPars[12, ] = c(2, 0.1, 4); rownames(refPars)[12] = "error-sd"
obs = VSEM(refPars$best[1:11], PAR); obs[, 1] = 1000 * obs[, 1]
obs = obs + rnorm(length(obs), sd = refPars$best[12])
parSel = c(1:6, 12)
predictNEE = function(par){ x = refPars$best; x[parSel] = par; 1000 * VSEM(x[1:11], PAR)[, 1] }
likelihood = function(par, sum = TRUE){
  x = refPars$best; x[parSel] = par
  pred = VSEM(x[1:11], PAR); pred[, 1] = 1000 * pred[, 1]
  ld = dnorm(c(pred[, 1:4] - obs[, 1:4]), sd = x[12], log = TRUE)
  if(sum) sum(ld) else ld
}
prior = createUniformPrior(lower = refPars$lower[parSel], upper = refPars$upper[parSel], best = refPars$best[parSel])
setup = createBayesianSetup(likelihood, prior, names = rownames(refPars)[parSel])
out = chk("VSEM DEzs, 3 chains", runMCMC(setup, settings = list(iterations = 30000, nrChains = 3, message = FALSE)))
d = draws(out)
ci = getCredibleIntervals(d)
inside = refPars$best[parSel] >= ci[1, ] & refPars$best[parSel] <= ci[2, ]
addLog("VSEM: true parameters inside the 95% credible intervals", "all, or all but one", sum(!inside) <= 1,
       value = paste0(sum(inside), " of ", length(inside), if(any(!inside)) paste0("; outside: ", paste(colnames(d)[!inside], collapse = ", ")) else ""))
g = chk("VSEM gelmanDiagnostics", gelmanDiagnostics(out))
if(!is.null(g)) near("VSEM multivariate psrf", g$mpsrf, 1, tol = 0.1)
chk("VSEM summary", summary(out), show = TRUE)
chk("VSEM plot", plot(out), png = "04_VSEM_plot")
chk("VSEM correlationPlot", correlationPlot(out), png = "04_VSEM_correlationPlot")
chk("VSEM marginalPlot with prior", marginalPlot(out, prior = TRUE), png = "04_VSEM_marginalPlot")
errorNEE = function(mean, par) rnorm(length(mean), mean = mean, sd = par[7])
chk("plotTimeSeriesResults posterior", plotTimeSeriesResults(out, model = predictNEE, observed = obs[, 1], error = errorNEE), png = "04_VSEM_timeSeriesResults")
chk("plotTimeSeriesResults prior", plotTimeSeriesResults(out, model = predictNEE, observed = obs[, 1], error = errorNEE, prior = TRUE, plotResiduals = FALSE), png = "04_VSEM_timeSeriesPrior")
pi95 = getPredictiveIntervals(d, predictNEE, numSamples = 300, error = errorNEE)
near("VSEM coverage of 95% predictive intervals (NEE)", mean(obs[, 1] > pi95$posteriorPredictivePredictionInterval[1, ] & obs[, 1] < pi95$posteriorPredictivePredictionInterval[2, ]), 0.95, tol = 0.03)
chk("plotSensitivity", plotSensitivity(setup), png = "04_VSEM_sensitivity")
chk("VSEM plotDiagnostic", plotDiagnostic(out), png = "04_VSEM_plotDiagnostic")

# 2. GOF
xg = runif(500, -1, 1); yg = 0.2 + 0.9 * xg + rnorm(500, sd = 0.5)
gof = chk("GOF", GOF(yg, 0.2 + 0.9 * xg, plot = TRUE), png = "04_GOF")
if(!is.null(gof)) near("GOF rmse", gof$rmse, sqrt(mean((yg - 0.2 - 0.9 * xg)^2)), tol = 1e-8)

# 3. SMC output
n = 50; x = runif(n, -2, 2); y = 1 + 0.5 * x + rnorm(n)
llA = function(par) sum(dnorm(y, par[1] + par[2] * x, sd = 1, log = TRUE))
llB = function(par) sum(dnorm(y, par[1], sd = 1, log = TRUE))
setupA = createBayesianSetup(llA, lower = c(-10, -10), upper = c(10, 10))
setupB = createBayesianSetup(llB, lower = -10, upper = 10)
smc1 = runMCMC(setupA, sampler = "SMC", settings = list(message = FALSE))
smc2 = runMCMC(setupA, sampler = "SMC", settings = list(message = FALSE))
chk("print SMC", print(smc1), show = TRUE)
chk("summary SMC", summary(smc1), show = TRUE)
chk("plot SMC", plot(smc1), png = "04_SMC_plot")
l = chk("createSmcSamplerList", createSmcSamplerList(smc1, smc2))
if(!is.null(l)) chk("summary smcSamplerList", summary(l), show = TRUE)
chk("restart SMC", runMCMC(smc1), expect = "error")
chk("SMC with nrChains = 2", runMCMC(setupA, sampler = "SMC", settings = list(nrChains = 2, message = FALSE)))

# 4. model selection: the slope model should win, Bayes factor close to the analytic one
logZ = function(X){ S = solve(crossprod(X)); m = S %*% crossprod(X, y)
  sum(dnorm(y, X %*% m, 1, log = TRUE)) + ncol(X) / 2 * log(2 * pi) + 0.5 * log(det(S)) - ncol(X) * log(20) }
lnBF = logZ(cbind(1, x)) - logZ(matrix(1, n))
outA = runMCMC(setupA, settings = list(message = FALSE)); outB = runMCMC(setupB, settings = list(message = FALSE))
near("log Bayes factor, Chib", marginalLikelihood(outA)$ln.ML - marginalLikelihood(outB)$ln.ML, lnBF, tol = 0.7)
near("log Bayes factor, SMC logZ", smc1$info$logZ - runMCMC(setupB, sampler = "SMC", settings = list(message = FALSE))$info$logZ, lnBF, tol = 0.7)

saveLog("04_modelCalibration")
