# Issue: #328 (default start = "autoburnin" of getSample), with #194 (iteration labels) and #330 (plotDiagnostic axes).
# Run from Development/Issues: Rscript 328.R  (loads the package source with pkgload::load_all("../../BayesianTools")).
# Purpose: numbers for the decision record 328.md and the NEWS entry: DIC pD, WAIC pWAIC2 and the
#          posterior sd of the intercept for the example of #328 (DEzs defaults, burnin = 0, 3 x 3334 rows),
#          with start = 1 (the default up to 0.2.0) and with the new default start = "autoburnin"
#          (first half of each internal chain discarded), and for comparison start = 1000 rows.
# Exact values for this data set (flat prior on (-10, 10)^2, n = 50, sd = 1): pD = 2, pWAIC2 = 1.47.
# Seeds: data set.seed(1) as in #328; runs set.seed(s), s = 1..5. Run time: about 1 min.
# Package: BayesianTools branch i328-burnin (0.2.0.9000); R and package versions: sessionInfo() at the end.

pkgload::load_all("../../BayesianTools", quiet = TRUE)

set.seed(1)
n = 50; x = runif(n, -2, 2); y = 1 + 0.5 * x + rnorm(n)
ll = function(par, sum = TRUE){ ld = dnorm(y, par[1] + par[2] * x, sd = 1, log = TRUE); if(sum) sum(ld) else ld }
setup = createBayesianSetup(ll, lower = c(-10, -10), upper = c(10, 10))

res <- do.call(rbind, lapply(1:5, function(s) {
  set.seed(s)
  out <- runMCMC(setup, settings = list(message = FALSE))
  do.call(rbind, lapply(list("1" = 1, "autoburnin" = "autoburnin", "1000" = 1000), function(st) data.frame(
    seed = s, start = as.character(st), rowsUsed = nrow(getSample(out, start = st)) / 3,
    pD = DIC(out, start = st)$pD, pWAIC2 = WAIC(out, start = st)$pWAIC2,
    sdPar1 = sd(getSample(out, start = st)[, 1]))))
}))
print(res, digits = 3, row.names = FALSE)
print(aggregate(cbind(pD, pWAIC2, sdPar1) ~ start, res, function(v) signif(range(v), 3)))
sessionInfo()
