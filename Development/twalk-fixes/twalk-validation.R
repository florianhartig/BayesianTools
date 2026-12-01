# Validation of the T-walk fixes for #291 (hop/blow proposal densities, restart)
# and #67 (jumps to very low posterior values on the VSEM example).
# Compares the corrected Gfun (branch) with the previous Gfun (master 5d9921e,
# copied below as GfunOld) on the same seeds.
# Run from the repository root: Rscript Development/twalk-fixes/twalk-validation.R
# Needs devtools. Seeds: set.seed(r) per replicate, set.seed(1:3) for VSEM, set.seed(123) for VSEM data.
# Single-threaded, about 15 min (R 4.6.2). Results and interpretation: NOTES.md in this folder.
devtools::load_all("BayesianTools", quiet = TRUE)
cat("BayesianTools", as.character(packageVersion("BayesianTools")), "|", R.version.string, "\n")

GfunOld <- function(case, npSel, pSel, h, x, x2){
  switch(case,
         "blow"= {
           sigma <- max(pSel*abs(x2 - x))
           if(npSel > 0) return((npSel/2)*log(2*pi) + npSel*log(sigma) + 0.5*sumSquare(h - x2)/(sigma^2))
           else return(0)
         },
         "hop" = {
           sigma <- max(pSel*abs(x2 - x))/3
           if (npSel > 0) return((npSel/2)*log(2*pi) - npSel*log(3) + npSel*log(sigma) + 0.5*9*sumSquare((h - x))/(sigma^2))
           else return(0)
         })
}
environment(GfunOld) <- asNamespace("BayesianTools")
GfunNew <- get("Gfun", envir = asNamespace("BayesianTools"))
useGfun <- function(f) assignInNamespace("Gfun", f, "BayesianTools")
run <- function(bs, settings) suppressWarnings(runMCMC(bs, "Twalk", c(settings, message = FALSE)))
summ <- function(v) sprintf("%.4f (se %.4f)", mean(v), sd(v) / sqrt(length(v)))

bs1 <- createBayesianSetup(function(x) dnorm(x, log = TRUE), lower = -10, upper = 10)
bs6 <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 6), upper = rep(10, 6))

tests <- list(
  hopOnly = list(bs = bs1, reps = 8, s = list(iterations = 1e5, Ptrav = 0, Pwalk = 0, Pblow = 0)),
  blow50 = list(bs = bs6, reps = 8, s = list(iterations = 2e5, Ptrav = 0.25, Pwalk = 0.25, Pblow = 0.5)),
  default = list(bs = bs6, reps = 8, s = list(iterations = 2e5))
)
for (version in c("old", "new")) {
  useGfun(if (version == "old") GfunOld else GfunNew)
  for (tn in names(tests)) {
    tt <- tests[[tn]]
    res <- t(sapply(1:tt$reps, function(r) {
      set.seed(r)
      x <- getSample(run(tt$bs, tt$s), start = tt$s$iterations / 20) # discard first 10 % per chain
      c(mean = mean(x), sd = mean(apply(x, 2, sd))) # averaged over parameters
    }))
    cat(version, tn, ": mean", summ(res[, "mean"]), " sd", summ(res[, "sd"]), "\n")
  }
}

# VSEM example of #67 (7 parameters, default settings)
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
bsV <- createBayesianSetup(likelihood, lower = refPars$lower[parSel], upper = refPars$upper[parSel], names = rownames(refPars)[parSel])
for (version in c("old", "new")) {
  useGfun(if (version == "old") GfunOld else GfunNew)
  for (sd in 1:3) {
    set.seed(sd)
    lp <- getSample(run(bsV, list(iterations = 60000)), parametersOnly = FALSE, start = 2000)[, "Lposterior"]
    cat(version, "VSEM seed", sd, ": max LP", round(max(lp)), " min LP", round(min(lp)),
        " fraction LP < max - 100:", signif(mean(lp < max(lp) - 100), 2), "\n")
  }
}

# Restart (branch code only)
useGfun(GfunNew)
set.seed(1)
o1 <- run(bs6, list(iterations = 2000))
o2 <- suppressWarnings(runMCMC(o1, settings = list(iterations = 2000, message = FALSE)))
cat("restart: rows before", nrow(getSample(o1)), " after", nrow(getSample(o2)), "\n")
