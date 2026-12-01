# Check whether the wrong T-walk hop/blow densities (Gfun) explain #67
# (jumps into regions of very low posterior on the VSEM example).
# Runs the default Twalk with the original and with corrected Gfun
# (same densities as in twalk-patch-check.R), 3 seeds each, 60000 iterations.
# Package: BayesianTools master ffa631c; R 4.6.2; run time about 45 s.
# Result (1 Dec 2026): original min log posterior -9816 / -9106 / -10040,
# corrected -8452 / -8459 / -8452 (maximum -8442 in all runs).
library(BayesianTools)
set.seed(123)
PAR <- VSEMcreatePAR(1:1000)
refPars <- VSEMgetDefaults()
refPars[12,] <- c(2, 0.1, 4); rownames(refPars)[12] <- "error-sd"
referenceData <- VSEM(refPars$best[1:11], PAR); referenceData[,1] = 1000 * referenceData[,1]
obs <- referenceData + rnorm(length(referenceData), sd = refPars$best[12])
parSel = c(1:6, 12)
likelihood <- function(par, sum = TRUE){
  x = refPars$best; x[parSel] = par
  predicted <- VSEM(x[1:11], PAR); predicted[,1] = 1000 * predicted[,1]
  diff <- c(predicted[,1:4] - obs[,1:4])
  llValues <- dnorm(diff, sd = x[12], log = TRUE)
  if (sum == FALSE) return(llValues) else return(sum(llValues))
}
bs <- createBayesianSetup(likelihood, lower = refPars$lower[parSel], upper = refPars$upper[parSel], names = rownames(refPars)[parSel])
GfunFixed <- function(case, npSel, pSel, h, x, x2) {
  switch(case,
    "blow" = { sigma <- max(pSel * abs(x2 - x))
      if (npSel > 0) npSel * log(sigma) + 0.5 * sum((pSel * (h - x2))^2) / sigma^2 else 0 },
    "hop" = { sigma <- max(pSel * abs(x2 - x)) / 3
      if (npSel > 0) npSel * log(sigma) + 0.5 * sum((h - x)^2) / sigma^2 else 0 })
}
orig <- get("Gfun", envir = asNamespace("BayesianTools"))
t0 <- Sys.time()
for (v in c("original", "patched")) {
  if (v == "patched") assignInNamespace("Gfun", GfunFixed, "BayesianTools")
  for (sd in 1:3) {
    set.seed(sd)
    out <- suppressWarnings(runMCMC(bs, "Twalk", list(iterations = 60000, message = FALSE)))
    x <- getSample(out, parametersOnly = FALSE, start = 2000)
    lp <- x[, "Lposterior"]
    cat(v, "seed", sd, ": max LP", round(max(lp)), " fraction LP < max-1000:", mean(lp < max(lp) - 1000),
        " min LP", round(min(lp)), "\n")
  }
}
print(Sys.time() - t0)
