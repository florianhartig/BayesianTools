# Checks the suspected causes of the Twalk "hop" and "blow" bias by patching
# Gfun in the namespace (corrected proposal densities) and re-running the
# move-restricted samplers. Seeds 1..8, R 4.6.2, BayesianTools master ffa631c.
# Run time: about 3 min.
btLib <- Sys.getenv("BT_LIB", unset = NA)
if (is.na(btLib)) library(BayesianTools) else library(BayesianTools, lib.loc = btLib)
source("targets.R")
GfunFixed <- function(case, npSel, pSel, h, x, x2) {
  switch(case,
    "blow" = { sigma <- max(pSel * abs(x2 - x))
      if (npSel > 0) npSel * log(sigma) + 0.5 * sum((pSel * (h - x2))^2) / sigma^2 else 0 },
    "hop" = { sigma <- max(pSel * abs(x2 - x)) / 3
      if (npSel > 0) npSel * log(sigma) + 0.5 * sum((h - x)^2) / sigma^2 else 0 })
}
run <- function(tname, st, n, reps = 8) {
  tg <- makeTarget(tname)
  s <- sapply(1:reps, function(r) { set.seed(r)
    o <- suppressWarnings(runMCMC(tg$setup, "Twalk", c(st, list(iterations = n, message = FALSE))))
    sd(extractDraws(o, tg$setup$numPars)[, 1]) })
  c(mean.sd = mean(s), se = sd(s) / sqrt(reps))
}
cfg <- list(hop = list("normal1", list(Ptrav = 0, Pwalk = 0, Pblow = 0), 1e5),
            blow = list("iid6", list(Ptrav = 0.25, Pwalk = 0.25, Pblow = 0.5), 2e5))
orig <- get("Gfun", envir = asNamespace("BayesianTools"))
for (k in names(cfg)) {
  a <- do.call(run, cfg[[k]])
  assignInNamespace("Gfun", GfunFixed, "BayesianTools")
  b <- do.call(run, cfg[[k]])
  assignInNamespace("Gfun", orig, "BayesianTools")
  cat(k, "- true sd 1 | original:", round(a, 4), "| patched Gfun:", round(b, 4), "\n")
}
sessionInfo()
