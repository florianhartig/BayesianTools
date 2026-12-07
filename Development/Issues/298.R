# Reprex for #298 (pairing of predictions and error parameters after thinning) for getPredictiveIntervals() and getDharmaResiduals(); the issue text has only the first. Fixed in master de0f809 (PR #310), decisions in 298.md.
# Run from the repository root: Rscript Development/Issues/298.R. R 4.6.2.
suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE))
set.seed(22)
model <- function(p) p[1] * (1:10) / 10
errorFun <- function(mean, par) rnorm(length(mean), mean, par[2])
parMat <- cbind(rnorm(5000, 1, 0.1), c(rep(0.001, 1000), rep(1, 4000)))  # first 1000 rows: tiny error sd
pI <- getPredictiveIntervals(parMat, model, numSamples = 1000, quantiles = c(0.025, 0.975), error = errorFun)
print(diff(pI$posteriorPredictivePredictionInterval[, 10]))  # master: ~0.4; correct pairing: ~3.9
dh <- BayesianTools:::getDharmaResiduals(model, parMat, numSamples = 1000, observed = model(c(1, 1)) + rnorm(10), error = errorFun, plot = FALSE)
print(sd(dh$simulatedResponse[10, ]))  # master: small; correct pairing: ~0.9
