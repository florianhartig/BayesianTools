# Issue: #295 (summary start/end, Gelman line); also WAIC with one parameter (related #73).
# Run from Development/Issues: BT_LIB=<lib> Rscript 295.R (writes to output/, not committed).
# Purpose: check DIC, WAIC, MAP against closed forms for a conjugate normal model;
#          check gelmanDiagnostics, summary/print methods and getVolume against
#          direct computation from getSample.
#
# Model: y_k,i ~ N(mu_k, 1), i = 1..n (n = 20), k = 1, 2; prior mu_k ~ N(0, 2^2).
#   Posterior mu_k ~ N(mn_k, sn2), sn2 = 1/(1/s0^2 + n).
#   DIC: pD = sum_k n * sn2 (exact for this model); Dhat = -2 logL(posterior mean).
#   WAIC: lppd_i = log N(y_i | mn, 1 + sn2);
#         pWAIC2 = sum_i (2 sn2^2 + 4 sn2 d_i^2) / 4, d_i = y_i - mn
#         pWAIC1 = 2 sum_i [lppd_i - (c - (sn2 + d_i^2)/2)], c = -log(2 pi)/2.
# Exact posterior draws are inserted into a Metropolis sampler object (as in 104.R)
# so that the estimators are checked without sampler error.
#
# Seed: 11 (data), replicates set.seed(3000 + r). Expected run time: ~1-2 min.
# Package: BayesianTools 0.1.9 (master ffa631c), lib from env var BT_LIB.
# R and package versions: see sessionInfo() at the end.

dir.create("output", showWarnings = FALSE)
lib <- Sys.getenv("BT_LIB", unset = NA)
if (is.na(lib)) library(BayesianTools) else library(BayesianTools, lib.loc = lib)

set.seed(11)
n <- 20; s0 <- 2
y <- cbind(rnorm(n, 1), rnorm(n, -1))
ll <- function(x, sum = TRUE) {
  v <- c(dnorm(y[, 1], x[1], 1, log = TRUE), dnorm(y[, 2], x[2], 1, log = TRUE))
  if (sum) sum(v) else v
}
prior <- createPrior(density = function(x) sum(dnorm(x, 0, s0, log = TRUE)), sampler = function(n = 1) rnorm(2, 0, s0))
bs <- createBayesianSetup(ll, prior = prior, names = c("mu1", "mu2"))
sn2 <- 1 / (1 / s0^2 + n); mn <- sn2 * colSums(y)

## closed forms
pD_true <- 2 * n * sn2
Dhat_true <- -2 * ll(mn)
DIC_true <- Dhat_true + 2 * pD_true
d <- c(y[, 1] - mn[1], y[, 2] - mn[2])
lppd_true <- sum(dnorm(d, 0, sqrt(1 + sn2), log = TRUE))
pW2_true <- sum((2 * sn2^2 + 4 * sn2 * d^2) / 4)
pW1_true <- 2 * sum(dnorm(d, 0, sqrt(1 + sn2), log = TRUE) - (-0.5 * log(2 * pi) - (sn2 + d^2) / 2))
WAIC2_true <- -2 * (lppd_true - pW2_true)
WAIC1_true <- -2 * (lppd_true - pW1_true)

set.seed(12)
template <- runMCMC(bs, "Metropolis", settings = list(iterations = 200, message = FALSE))
exact <- function(nDraw = 20000) {
  th <- cbind(rnorm(nDraw, mn[1], sqrt(sn2)), rnorm(nDraw, mn[2], sqrt(sn2)))
  template$chain <- cbind(th, bs$posterior$density(th, returnAll = TRUE))
  template
}

nRep <- 30
dic <- t(sapply(1:nRep, function(r) { set.seed(3000 + r); unlist(DIC(exact())[c("DIC", "pD", "Dhat")]) }))
waic <- t(sapply(1:nRep, function(r) { set.seed(3000 + r); unlist(suppressMessages(WAIC(exact()))[c("WAIC1", "WAIC2", "lppd", "pWAIC1", "pWAIC2")]) }))
cmp <- function(est, truth) cbind(truth = truth, mean = colMeans(est), bias = colMeans(est) - truth,
                                  se = apply(est, 2, sd) / sqrt(nrow(est)),
                                  p = sapply(seq_along(truth), function(j) t.test(est[, j], mu = truth[j])$p.value))
cat("\n===== DIC vs closed form (30 replicates of 20000 exact draws) =====\n")
print(round(cmp(dic, c(DIC_true, pD_true, Dhat_true)), 4))
cat("\n===== WAIC vs closed form (30 replicates, default numSamples = 1000) =====\n")
print(round(cmp(waic, c(WAIC1_true, WAIC2_true, lppd_true, pW1_true, pW2_true)), 4))
if (requireNamespace("loo", quietly = TRUE)) {
  set.seed(13); smp <- exact()
  LLmat <- t(apply(getSample(smp), 1, ll, sum = FALSE))
  cat("\nloo::waic on the same 20000 draws:\n"); print(loo::waic(LLmat)$estimates)
} else cat("\nloo not installed - loo comparison not run\n")

## WAIC with a 1-parameter model ---------------------------------------------
y1 <- y[, 1]
ll1 <- function(x, sum = TRUE) { v <- dnorm(y1, x, 1, log = TRUE); if (sum) sum(v) else v }
bs1 <- createBayesianSetup(ll1, prior = createPrior(function(x) dnorm(x, 0, s0, log = TRUE), function(n = 1) rnorm(1, 0, s0)))
set.seed(14)
out1 <- runMCMC(bs1, "Metropolis", settings = list(iterations = 20000, message = FALSE))
sn2_1 <- 1 / (1 / s0^2 + n); mn1 <- sn2_1 * sum(y1); d1 <- y1 - mn1
cat("\n===== WAIC, 1 parameter =====\n")
cat("closed-form WAIC2:", -2 * (sum(dnorm(d1, 0, sqrt(1 + sn2_1), log = TRUE)) - sum((2 * sn2_1^2 + 4 * sn2_1 * d1^2) / 4)), "\n")
print(tryCatch(suppressMessages(WAIC(out1, start = 2000)), error = function(e) paste("ERROR:", conditionMessage(e))))
cat("DIC 1 par:\n"); print(unlist(DIC(out1, start = 2000)[c("DIC", "pD")])); cat("closed-form DIC, pD:", -2 * ll1(mn1) + 2 * n * sn2_1, n * sn2_1, "\n")

## MAP ----------------------------------------------------------------------
set.seed(15)
out <- runMCMC(bs, "DEzs", settings = list(iterations = 9000, message = FALSE))
s <- getSample(out, parametersOnly = FALSE)
cat("\n===== MAP =====\n")
print(MAP(out)); cat("direct: "); print(s[which.max(s[, 3]), ])
cat("MAP(start = 1000) uses start? ", isTRUE(all.equal(MAP(out, start = 1000)$parametersMAP,
                                                     {s2 <- getSample(out, parametersOnly = FALSE, start = 1000); s2[which.max(s2[, 3]), 1:2]})), "\n")
L <- createMcmcSamplerList(list(out, runMCMC(bs, "DEzs", settings = list(iterations = 9000, message = FALSE))))
cat("MAP list: "); print(MAP(L)$parametersMAP)

## gelmanDiagnostics --------------------------------------------------------
cat("\n===== gelmanDiagnostics =====\n")
g1 <- gelmanDiagnostics(out)
g2 <- coda::gelman.diag(getSample(out, coda = TRUE))
cat("equal to coda::gelman.diag(getSample(coda=TRUE)) [default autoburnin = TRUE discards first half]: ", isTRUE(all.equal(g1, g2)), "\n")
g3 <- coda::gelman.diag(getSample(out, coda = TRUE), autoburnin = FALSE)
cat("psrf with / without coda autoburnin: ", round(g1$psrf[, 1], 4), " / ", round(g3$psrf[, 1], 4), "\n")
cat("thin argument passed on? gelmanDiagnostics(out, thin = 50) identical to default: ",
    isTRUE(all.equal(gelmanDiagnostics(out, thin = 50), g1)), "; with coda thin=50: ",
    tryCatch(round(coda::gelman.diag(getSample(out, coda = TRUE, thin = 50))$psrf[, 1], 4),
             error = function(e) paste("ERROR:", conditionMessage(e))), "\n")
pdf(file.path("output", "295_gelmanplot.pdf"))
cat("plot = TRUE: "); print(tryCatch({gelmanDiagnostics(out, plot = TRUE); "ok"}, error = function(e) paste("ERROR:", conditionMessage(e))))
cat("plot = TRUE with start: "); print(tryCatch({gelmanDiagnostics(out, plot = TRUE, start = 100); "ok"}, error = function(e) paste("ERROR:", conditionMessage(e))))
dev.off()

## summary.mcmcSampler (DEzs: internal chains) ------------------------------
cat("\n===== summary(out) (DEzs) =====\n")
so <- capture.output(summary(out)); cat(so, sep = "\n")
cat("\nGelman line printed: ", grep("psrf", so, value = TRUE), "\n")
cat("direct quantiles:\n"); print(round(apply(getSample(out), 2, quantile, c(.025, .5, .975)), 3))
cat("direct mpsrf: ", round(coda::gelman.diag(getSample(out, coda = TRUE))$mpsrf, 3), "\n")
cat("\n===== summary(out, start = 2000): psrf/MAP/DIC from start? =====\n")
so2 <- capture.output(summary(out, start = 2000)); cat(so2, sep = "\n")
cat("psrf full chain: ", round(gelmanDiagnostics(out)$psrf[, 1], 3), " psrf start=2000: ", round(gelmanDiagnostics(out, start = 2000)$psrf[, 1], 3), "\n")
cat("DIC full / start=2000: ", round(DIC(out)$DIC, 3), round(DIC(out, start = 2000)$DIC, 3), "\n")

cat("\n===== summary(mcmcSamplerList) =====\n")
cat(capture.output(summary(L)), sep = "\n")
cat("\n===== summary(Metropolis, 1 par) =====\n")
print(tryCatch(cat(capture.output(summary(out1)), sep = "\n"), error = function(e) paste("ERROR:", conditionMessage(e))))
set.seed(16)
outD1 <- runMCMC(bs1, "DEzs", settings = list(iterations = 3000, message = FALSE))
cat("\n===== summary(DEzs, 1 par) =====\n")
print(tryCatch(cat(capture.output(summary(outD1)), sep = "\n"), error = function(e) paste("ERROR:", conditionMessage(e))))
cat("\n===== summary(smcSampler) =====\n")
outS <- runMCMC(bs, "SMC", settings = list(initialParticles = 500, iterations = 5))
print(summary(outS))

## getVolume ----------------------------------------------------------------
cat("\n===== getVolume =====\n")
print(getVolume(out, prior = TRUE))
cat("direct det(cov): ", det(cov(getSample(out))), "\n")
print(tryCatch(getVolume(out1), error = function(e) paste("ERROR 1 par:", conditionMessage(e))))
print(tryCatch(getVolume(L, prior = TRUE), error = function(e) paste("ERROR list:", conditionMessage(e))))

sessionInfo()
