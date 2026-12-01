# Validation of the DEzs fixes for #209 (blocking crash during burn-in),
# #283 (blocking + snooker gives a wrong posterior) and #274 (parallel DEzs
# gives a too narrow posterior in all internal chains but the last), plus the
# DREAMzs snooker update, whose reference point was one of the difference points.
#
# Usage (from the repository root):
#   Rscript Development/dezs-fixes/validateDEzsFixes.R <label>
# <label> only names the output file (e.g. "master" or "fixed"); the script
# loads the package source in BayesianTools/ with devtools::load_all(), so
# check out the commit to be tested first.
# Output: Development/dezs-fixes/output/results-<label>.rds and the printed log.
#
# Recorded runs: R 4.6.2, devtools 2.5.2, BayesianTools 0.1.9 source,
# master ffa631c ("before") and branch dezs-fixes ("after"; merged as 0985006, PR #286). Seed 1 for every case.

args <- commandArgs(trailingOnly = TRUE)
label <- if (length(args)) args[1] else "run"
suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE))
cat("R", R.version.string, "| devtools", as.character(packageVersion("devtools")),
    "| git", system("git rev-parse --short HEAD", intern = TRUE), "\n")

res <- list()

# helper: sd per parameter (rows) and internal chain (columns)
sdPerChain <- function(out) {
  sapply(out$chain, function(ch) apply(ch[, 1:(ncol(ch) - 3), drop = FALSE], 2, sd))
}

## 1) #209: correlation / random blocking computed during the burn-in ----------
ll1 <- function(p) sum(dnorm(p, log = TRUE))
bs1 <- createBayesianSetup(ll1, lower = rep(-10, 3), upper = rep(10, 3))
for (type in c("correlation", "random")) {
  set.seed(1)
  r <- tryCatch({
    runMCMC(bs1, "DEzs", settings = list(iterations = 6000, burnin = 3000, message = FALSE,
                                         blockUpdate = list(type)))
    "ok"
  }, error = function(e) paste("error:", conditionMessage(e)))
  cat("#209", type, ":", r, "\n")
  res[[paste0("i209_", type)]] <- r
}

## 2) #283: 3-D normal, sd 1, cor(1,3) = 0.8, pSnooker = 1, groups c(1,1,2) ----
S <- diag(3); S[1, 3] <- S[3, 1] <- 0.8
Si <- solve(S)
ll2 <- function(p) -0.5 * sum(p * (Si %*% p))
block <- list("user", groups = c(1, 1, 2), pSel = 1, groupStart = 100, groupIntervall = 1e6)
for (par in c(FALSE, TRUE)) {
  bs2 <- createBayesianSetup(if (par) function(x) if (is.matrix(x)) apply(x, 1, ll2) else ll2(x) else ll2,
                             lower = rep(-10, 3), upper = rep(10, 3), parallel = if (par) "external" else FALSE)
  set.seed(1)
  o <- runMCMC(bs2, "DEzs", settings = list(iterations = 150000, burnin = 15000, message = FALSE,
                                            pSnooker = 1, blockUpdate = block))
  x <- getSample(o)
  r <- list(sd = apply(x, 2, sd), cor13 = cor(x[, 1], x[, 3]), sdChain = sdPerChain(o))
  cat("#283 parallel =", par, ": sd", round(r$sd, 3), "| cor13", round(r$cor13, 3), "\n")
  res[[paste0("i283_parallel", par)]] <- r
}

## 2b) same with group numbers that have a gap (c(1, 1, 3)), serial -------------
set.seed(1)
o <- runMCMC(createBayesianSetup(ll2, lower = rep(-10, 3), upper = rep(10, 3)), "DEzs",
             settings = list(iterations = 150000, burnin = 15000, message = FALSE, pSnooker = 1,
                             blockUpdate = modifyList(block, list(groups = c(1, 1, 3)))))
x <- getSample(o)
r <- list(sd = apply(x, 2, sd), cor13 = cor(x[, 1], x[, 3]))
cat("#283 groups c(1,1,3) : sd", round(r$sd, 3), "| cor13", round(r$cor13, 3), "\n")
res$i283_gapGroups <- r

## 3) #274: 10-D N(5, 2), flat prior, parallel = "external" -------------------
ll3 <- function(x) sum(dnorm(x, mean = 5, sd = 2, log = TRUE))
ll3mat <- function(x) if (is.matrix(x)) apply(x, 1, ll3) else ll3(x)
prior3 <- createPrior(density = function(x) 0, sampler = function(n = 1) matrix(rnorm(10 * n), nrow = n))
for (par in c(FALSE, TRUE)) {
  bs3 <- createBayesianSetup(likelihood = if (par) ll3mat else ll3, prior = prior3,
                             parallel = if (par) "external" else FALSE)
  set.seed(1)
  o <- runMCMC(bs3, "DEzs", settings = list(iterations = 150000, burnin = 15000, message = FALSE))
  r <- list(sdChain = sdPerChain(o))
  cat("#274 parallel =", par, ": mean sd per internal chain (target 2):",
      round(colMeans(r$sdChain), 3), "\n")
  res[[paste0("i274_parallel", par)]] <- r
}

## 4) DREAMzs snooker update (reference point equal to a difference point) ---
bs4 <- createBayesianSetup(ll2, lower = rep(-10, 3), upper = rep(10, 3))
for (ps in c(0, 1)) {
  set.seed(1)
  o <- runMCMC(bs4, "DREAMzs", settings = list(iterations = 150000, burnin = 15000, message = FALSE, pSnooker = ps))
  x <- getSample(o)
  r <- list(sd = apply(x, 2, sd), cor13 = cor(x[, 1], x[, 3]))
  cat("DREAMzs pSnooker =", ps, ": sd", round(r$sd, 3), "| cor13", round(r$cor13, 3), "\n")
  res[[paste0("dreamzs_pSnooker", ps)]] <- r
}

dir.create("Development/dezs-fixes/output", showWarnings = FALSE, recursive = TRUE)
saveRDS(res, file.path("Development/dezs-fixes/output", paste0("results-", label, ".rds")))
