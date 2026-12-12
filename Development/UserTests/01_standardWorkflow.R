# User-perspective test 1: the standard workflow of the vignette on a model with a known posterior.
# Linear regression with known residual sd and a wide uniform prior: the posterior is the normal
# distribution N(lm coefficients, sd^2 (X'X)^-1), and the evidence is known analytically.
# Every sampler is run with its default settings, as a first-time user would do.
source("Development/UserTests/helper.R")
set.seed(1)

n = 50; x = runif(n, -2, 2); y = 1 + 0.5 * x + rnorm(n)
ll = function(par, sum = TRUE){
  ld = dnorm(y, par[1] + par[2] * x, sd = 1, log = TRUE)
  if(sum) sum(ld) else ld
}
setup = createBayesianSetup(ll, lower = c(-10, -10), upper = c(10, 10), names = c("intercept", "slope"))

# known posterior and evidence (the uniform prior truncates nothing of relevance)
X = cbind(1, x); Sigma = solve(crossprod(X)); mu = as.numeric(Sigma %*% crossprod(X, y)); sds = sqrt(diag(Sigma))
logZ = ll(mu) + log(2 * pi) + 0.5 * log(det(Sigma)) - log(20^2)

# 1. all samplers with default settings: posterior mean, sd and correlation
for(s in getPossibleSamplerTypes()$BTname){
  st = list(message = FALSE)
  if(s != "SMC") st$nrChains = 3
  out = chk(paste(s, "runMCMC with defaults"), runMCMC(setup, sampler = s, settings = st))
  if(is.null(out)) next
  d = if(s == "SMC") getSample(out) else draws(out)
  near(paste(s, "posterior mean (in posterior sd)"), colMeans(d), mu, tol = 0.2, scale = sds)
  near(paste(s, "posterior sd (relative)"), apply(d, 2, sd), sds, tol = 0.2, scale = sds)
  near(paste(s, "posterior correlation"), cor(d)[1, 2], cov2cor(Sigma)[1, 2], tol = 0.1)
}

# 2. outputs of one standard run (DEzs, 3 chains)
out = runMCMC(setup, settings = list(iterations = 30000, nrChains = 3, message = FALSE))
chk("print", print(out), show = TRUE)
chk("summary", summary(out), show = TRUE)
chk("plot", plot(out), png = "01_plot")
chk("tracePlot", tracePlot(out), png = "01_tracePlot")
chk("marginalPlot", marginalPlot(out), png = "01_marginalPlot")
chk("marginalPlot with prior", marginalPlot(out, prior = TRUE), png = "01_marginalPlotPrior")
chk("correlationPlot", correlationPlot(out), png = "01_correlationPlot")
chk("plotDiagnostic", plotDiagnostic(out), png = "01_plotDiagnostic")
g = chk("gelmanDiagnostics", gelmanDiagnostics(out, plot = TRUE), png = "01_gelman")
if(!is.null(g)) near("gelmanDiagnostics multivariate psrf", g$mpsrf, 1, tol = 0.05)

d = draws(out)
near("MAP (in posterior sd)", MAP(out)$parametersMAP, mu, tol = 0.3, scale = sds)
ci = getCredibleIntervals(d)
near("getCredibleIntervals 95% (in posterior sd)", ci, rbind(mu - 1.96 * sds, mu + 1.96 * sds), tol = 0.3, scale = rep(sds, each = 2))
# DIC and WAIC use the whole chain by default, including the burn-in: with start = 1, pD and pWAIC2
# are far too large (known, noted for 0.2.1); with the burn-in removed, both should be about 2
burn = round(0.3 * nrow(getSample(out, coda = TRUE)[[1]]))
for(st in c(1, burn)){
  dic = chk(paste("DIC, start =", st), DIC(out, start = st))
  if(!is.null(dic)) near(paste("DIC effective number of parameters (2 for a flat prior), start =", st), dic$pD, 2, tol = 0.5)
  waic = chk(paste("WAIC, start =", st), WAIC(out, start = st))
  if(!is.null(waic)) near(paste("WAIC pWAIC2 (about 2), start =", st), waic$pWAIC2, 2, tol = 0.7)
}

# 3. getSample options
chk("getSample numSamples = 500 gives 500 rows", stopifnot(nrow(getSample(out, numSamples = 500)) == 500))
chk("getSample whichParameters = 2", stopifnot(identical(colnames(getSample(out, whichParameters = 2)), "slope")))
chk("getSample parametersOnly = FALSE adds Lposterior, Llikelihood, Lprior",
    stopifnot(all(c("Lposterior", "Llikelihood", "Lprior") %in% colnames(getSample(out, parametersOnly = FALSE)))))
chk("getSample coda = TRUE gives an mcmc.list with 9 chains (3 runs x 3 internal DEzs chains)",
    stopifnot(inherits(getSample(out, coda = TRUE), "mcmc.list"), length(getSample(out, coda = TRUE)) == 9))
chk("getSample thin = 10 keeps every 10th row", stopifnot(nrow(getSample(out, thin = 10)) == ceiling(nrow(getSample(out)) / 10)))
chk("getSample start and end", stopifnot(nrow(getSample(out, start = 101, end = 200, coda = TRUE)[[1]]) == 100))

# 4. restart, combining runs, prior and posterior densities
out2 = chk("restart: runMCMC(out) continues the run", runMCMC(out, settings = list(iterations = 6000, message = FALSE)))
if(!is.null(out2)) chk("restart extends the chains", stopifnot(nrow(getSample(out2, coda = TRUE)[[1]]) > nrow(getSample(out, coda = TRUE)[[1]])))
l = chk("createMcmcSamplerList of two runs", createMcmcSamplerList(list(runMCMC(setup, settings = list(message = FALSE)), runMCMC(setup, settings = list(message = FALSE)))))
if(!is.null(l)) chk("summary of a sampler list", summary(l), show = TRUE)
near("setup$posterior$density at the mode = likelihood + log prior", setup$posterior$density(mu), ll(mu) - log(400), tol = 1e-8)

# 5. marginal likelihood (analytic log evidence logZ)
for(m in c("Chib", "Bridge", "Prior")){
  mlik = chk(paste("marginalLikelihood", m), marginalLikelihood(out, method = m, numSamples = if(m == "Prior") 1e5 else 1000))
  if(!is.null(mlik)) near(paste("marginalLikelihood", m, "log evidence"), mlik$ln.ML, logZ, tol = 0.5)
}
# the harmonic mean estimator is known to be unreliable: should warn, value only for information
mlik = chk("marginalLikelihood HM warns", marginalLikelihood(out, method = "HM"))
if(!is.null(mlik)) cat("   HM log evidence", mlik$ln.ML, "vs. analytic", logZ, "
")
smc = runMCMC(setup, sampler = "SMC", settings = list(message = FALSE))
near("SMC log evidence", smc$info$logZ, logZ, tol = 0.5)

# 6. posterior predictive: 95% intervals of the observations should cover about 95%
model = function(par) par[1] + par[2] * x
pi95 = chk("getPredictiveIntervals with error model",
           getPredictiveIntervals(d, model, numSamples = 500, error = function(mean, par) rnorm(length(mean), mean, 1)))
if(!is.null(pi95)) near("coverage of 95% predictive intervals", mean(y > pi95$posteriorPredictivePredictionInterval[1, ] & y < pi95$posteriorPredictivePredictionInterval[2, ]), 0.95, tol = 0.07)

saveLog("01_standardWorkflow")
