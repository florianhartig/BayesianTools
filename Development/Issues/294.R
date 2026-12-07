# Issue: #294 (getSample with one parameter, coda metadata). Part of the review of master ffa631c.
# Run from Development/Issues: BT_LIB=<lib> Rscript 294.R (writes to output/, not committed).
# Purpose: correctness checks of getSample (thin, start, end, numSamples, coda,
#          parametersOnly, whichParameters, reportDiagnostics) for mcmcSampler
#          (Metropolis, DEzs), mcmcSamplerList, smcSampler, matrix, coda inputs,
#          including 1-parameter edge cases; also createSmcSamplerList, convertCoda.
# Seed: 2. Expected run time: < 1 min.
# Package: BayesianTools 0.1.9 (master ffa631c), lib from env var BT_LIB.
# R and package versions: see sessionInfo() at the end.

dir.create("output", showWarnings = FALSE)
lib <- Sys.getenv("BT_LIB", unset = NA)
if (is.na(lib)) library(BayesianTools) else library(BayesianTools, lib.loc = lib)
set.seed(2)

res <- list()
chk <- function(name, expr) {
  out <- tryCatch(expr, error = function(e) paste("ERROR:", conditionMessage(e)),
                  warning = function(w) paste("WARNING:", conditionMessage(w)))
  cat("\n---", name, "---\n"); print(out); res[[name]] <<- out
  invisible(out)
}
shape <- function(x) if (is.null(dim(x))) paste("vector, length", length(x)) else paste(class(x)[1], paste(dim(x), collapse = " x "))

ll2 <- function(x) sum(dnorm(x, log = TRUE))
bs2 <- createBayesianSetup(ll2, lower = c(-5, -5), upper = c(5, 5), names = c("a", "b"))
bs1 <- createBayesianSetup(function(x) dnorm(x, log = TRUE), lower = -5, upper = 5, names = "a")

m2 <- runMCMC(bs2, "Metropolis", settings = list(iterations = 1000, message = FALSE))
m1 <- runMCMC(bs1, "Metropolis", settings = list(iterations = 1000, message = FALSE))
d2 <- runMCMC(bs2, "DEzs", settings = list(iterations = 3000, message = FALSE))
d1 <- runMCMC(bs1, "DEzs", settings = list(iterations = 3000, message = FALSE))
s2 <- runMCMC(bs2, "SMC", settings = list(initialParticles = 400, iterations = 3))
# SMC refuses 1-parameter problems ("can not be applied to a univariate distribution"), so no s1

## Metropolis, single chain --------------------------------------------------
chk("M2 rows: default / start=101 / start=101,end=200", c(nrow(getSample(m2)), nrow(getSample(m2, start = 101)), nrow(getSample(m2, start = 101, end = 200))))
chk("M2 start/end values identical to raw chain", all.equal(unname(getSample(m2, start = 101, end = 200)), unname(m2$chain[101:200, 1:2])))
chk("M2 thin=10 picks rows 1,11,...", all.equal(unname(getSample(m2, thin = 10)), unname(m2$chain[seq(1, 1000, 10), 1:2])))
chk("M2 numSamples=100 nrow", nrow(getSample(m2, numSamples = 100)))
chk("M2 thin=10 + numSamples=50 (numSamples silently ignored?)", nrow(getSample(m2, thin = 10, numSamples = 50)))
chk("M2 parametersOnly=F colnames", colnames(getSample(m2, parametersOnly = FALSE)))
chk("M2 whichParameters=2", shape(getSample(m2, whichParameters = 2)))
chk("M2 coda=T class / mcpar", {x <- getSample(m2, coda = TRUE, start = 101, thin = 10); list(class(x), attr(x, "mcpar"), nrow(x), coda::niter(x))})
chk("M2 coda=T thin=10: time() consistent with nrow", {x <- getSample(m2, coda = TRUE, thin = 10); c(length(time(x)), nrow(x))})
chk("M2 thin='auto'", nrow(getSample(m2, thin = "auto")))
chk("M2 reportDiagnostics", names(getSample(m2, reportDiagnostics = TRUE)))
chk("M2 thin > nrow", nrow(getSample(m2, thin = 5000)))

## Metropolis, 1 parameter --------------------------------------------------
chk("M1 default shape", shape(getSample(m1)))
chk("M1 thin=10 shape", shape(getSample(m1, thin = 10)))
chk("M1 thin=10 + whichParameters=1", shape(getSample(m1, thin = 10, whichParameters = 1)))
chk("M1 thin=10 coda=T", {x <- getSample(m1, thin = 10, coda = TRUE); list(class(x), shape(x), colnames(x))})
chk("M1 numSamples=10", shape(getSample(m1, numSamples = 10)))
chk("M1 parametersOnly=F thin=10", shape(getSample(m1, parametersOnly = FALSE, thin = 10)))

## DEzs (3 internal chains) --------------------------------------------------
chk("D2 nrow default (3 chains x 1000)", nrow(getSample(d2)))
chk("D2 coda=T length/nrow", {x <- getSample(d2, coda = TRUE); c(length(x), nrow(x[[1]]))})
chk("D2 start=501 nrow (per chain 500)", nrow(getSample(d2, start = 501)))
chk("D2 numSamples=100 nrow", nrow(getSample(d2, numSamples = 100)))
chk("D2 numSamples=100 coda=T rows per chain", {x <- getSample(d2, numSamples = 100, coda = TRUE); sapply(x, nrow)})
chk("D2 combined rows interleave chains", {
  x <- getSample(d2); all.equal(unname(x[1:3, ]), unname(rbind(d2$chain[[1]][1, 1:2], d2$chain[[2]][1, 1:2], d2$chain[[3]][1, 1:2])))})
chk("D1 thin=10 shape", shape(getSample(d1, thin = 10)))
chk("D1 thin=10 coda=T", {x <- getSample(d1, thin = 10, coda = TRUE); list(class(x), sapply(x, function(y) shape(y)))})
chk("D1 thin=10 whichParameters=1", shape(getSample(d1, thin = 10, whichParameters = 1)))

## mcmcSamplerList -----------------------------------------------------------
L2 <- createMcmcSamplerList(list(m2, runMCMC(bs2, "Metropolis", settings = list(iterations = 1000, message = FALSE))))
chk("L2 nrow", nrow(getSample(L2)))
chk("L2 start=501 thin=5", nrow(getSample(L2, start = 501, thin = 5)))
chk("L2 coda=T", {x <- getSample(L2, coda = TRUE); list(class(x), length(x))})
chk("L2 reportDiagnostics=T (ignored?)", class(getSample(L2, reportDiagnostics = TRUE)))
LD <- createMcmcSamplerList(list(d2, d2))
chk("L(DEzs) coda=T length", length(getSample(LD, coda = TRUE)))
L1 <- createMcmcSamplerList(list(m1, m1))
chk("L1 thin=10 shape", shape(getSample(L1, thin = 10)))

## smcSampler ----------------------------------------------------------------
chk("S2 shape", shape(getSample(s2)))
chk("S2 coda=T (returns mcmc?)", class(getSample(s2, coda = TRUE)))
chk("S2 whichParameters=1", shape(getSample(s2, whichParameters = 1)))
chk("S2 numSamples=10 rows used", {x <- getSample(s2, numSamples = 10); nrow(x)})
chk("createSmcSamplerList(s2, s2)", class(createSmcSamplerList(s2, s2)))

## matrix / coda inputs ------------------------------------------------------
M <- matrix(rnorm(2000), ncol = 2, dimnames = list(NULL, c("a", "b")))
chk("matrix default thin ('auto' -> ?) nrow", nrow(getSample(M)))
chk("matrix thin=1 nrow", nrow(getSample(M, thin = 1)))
chk("matrix numSamples=10 (thin='auto' default)", nrow(getSample(M, numSamples = 10)))
chk("matrix parametersOnly ignored (no posterior columns available anyway)", ncol(getSample(M, parametersOnly = TRUE)))
chk("data.frame numSamples=10 (passed on?)", nrow(getSample(as.data.frame(M), numSamples = 10, thin = 1)))
cm <- coda::mcmc(M)
chk("coda mcmc coda=F start=101", nrow(getSample(cm, start = 101)))
chk("coda mcmc coda=T start=101 (window uses iteration index)", nrow(getSample(cm, start = 101, coda = TRUE)))
cml <- coda::mcmc.list(coda::mcmc(M), coda::mcmc(M))
chk("coda mcmc.list coda=F nrow", nrow(getSample(cml)))
chk("coda mcmc.list coda=T numSamples=10 (ignored?)", sapply(getSample(cml, coda = TRUE, numSamples = 10), nrow))

## convertCoda ---------------------------------------------------------------
cc <- convertCoda(cm)
chk("convertCoda + getSample", shape(getSample(cc)))
chk("convertCoda names", colnames(getSample(cc)))

## mergeChains ---------------------------------------------------------------
chk("mergeChains(list(m2, m2)) nrow", nrow(mergeChains(list(m2, m2))))

saveRDS(res, file.path("output", "294_results.rds"))
sessionInfo()
