# Issues: (a) #297, (b) #293, (c) convertCoda (not posted), (d) #292, (e) WAIC 1 parameter (related #73).
# Run from Development/Issues: BT_LIB=<lib> Rscript 297-followups.R (writes to output/, not committed).
# Purpose: follow-up checks for findings of 293.R, 294.R, 104.R, 295.R and 297.R:
#   (a) marginalPlot(whichParameters = j) pairs the posterior of parameter j with the prior of parameter 1
#   (b) Metropolis start value outside the prior: no warning from checkStart (vector input)
#   (c) convertCoda objects: MAP / summary / DIC
#   (d) external parallel likelihood: a feasible row is set to -Inf when it is the only feasible row
#   (e) WAIC with a 1-parameter model: what is passed to the likelihood
# Seed: 31. Expected run time: < 1 min.
# Package: BayesianTools 0.1.9 (master ffa631c), lib from env var BT_LIB.
# R and package versions: see sessionInfo() at the end.

dir.create("output", showWarnings = FALSE)
lib <- Sys.getenv("BT_LIB", unset = NA)
if (is.na(lib)) library(BayesianTools) else library(BayesianTools, lib.loc = lib)
set.seed(31)
chk <- function(name, expr) {
  out <- tryCatch(expr, error = function(e) paste("ERROR:", conditionMessage(e)))
  cat("\n---", name, "---\n"); print(out); invisible(out)
}
pdf(file.path("output", "297-followups_plots.pdf"))

## (a) marginalPlot with whichParameters and prior = TRUE -------------------
# parameter a: prior U(0, 1); parameter b: prior U(100, 200)
bs <- createBayesianSetup(function(x) dnorm(x[1], 0.5, 0.1, log = TRUE) + dnorm(x[2], 150, 10, log = TRUE),
                          lower = c(0, 100), upper = c(1, 200), names = c("a", "b"))
out <- runMCMC(bs, "DEzs", settings = list(iterations = 3000, message = FALSE))
seen <- NULL
trace(BayesianTools:::marginalPlotDensity, quote(seen <<- list(post = range(posteriorMat), prior = range(priorMat), xrange = xrange)),
      print = FALSE, where = asNamespace("BayesianTools"))
chk("marginalPlot(out, whichParameters = 2): ranges of posterior / prior / x-axis", {marginalPlot(out, whichParameters = 2); seen})
untrace(BayesianTools:::marginalPlotDensity, where = asNamespace("BayesianTools"))

## (b) start value outside prior --------------------------------------------
chk("Metropolis startValue outside prior: warnings", {
  w <- NULL
  o <- withCallingHandlers(runMCMC(bs, "Metropolis", settings = list(iterations = 500, startValue = c(5, 500), message = FALSE)),
                           warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  list(warnings = w, firstRow = o$chain[1, ])})

## (c) convertCoda ----------------------------------------------------------
cc <- convertCoda(coda::mcmc(matrix(rnorm(2000), ncol = 2)))
chk("MAP(convertCoda)", MAP(cc))
chk("summary(convertCoda)", capture.output(summary(cc)))

## (d) external parallel: only one feasible row ------------------------------
llExt <- function(x) { if (!is.matrix(x)) stop("expects matrix"); apply(x, 1, function(p) sum(dnorm(p, log = TRUE))) }
bsX <- createBayesianSetup(llExt, lower = c(-1, -1), upper = c(1, 1), parallel = "external")
chk("external: rows (0,0) feasible, (2,0) infeasible", suppressMessages(bsX$posterior$density(rbind(c(0, 0), c(2, 0)))))
chk("external: rows (0,0), (0.1,0) feasible, (2,0) infeasible", suppressMessages(bsX$posterior$density(rbind(c(0, 0), c(0.1, 0), c(2, 0)))))
chk("reference: posterior at (0,0)", sum(dnorm(c(0, 0), log = TRUE)) - log(4))

## (e) WAIC, 1 parameter: arguments seen by the likelihood ----------------------
y <- rnorm(20, 1)
calls <- list()
ll1 <- function(x, sum = TRUE) { calls[[length(calls) + 1]] <<- length(x); v <- dnorm(y, x, 1, log = TRUE); if (sum) sum(v) else v }
bs1 <- createBayesianSetup(ll1, lower = -5, upper = 5)
o1 <- runMCMC(bs1, "Metropolis", settings = list(iterations = 2000, message = FALSE))
calls <- list()
w1 <- suppressMessages(WAIC(o1, numSamples = 100))
chk("WAIC 1 par: number of likelihood calls and length of x per call", c(nCalls = length(calls), lengthX = unique(unlist(calls))))

dev.off()
sessionInfo()
