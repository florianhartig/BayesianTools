# Validation of the DREAM / DREAMzs / DEzs fixes (#193, #205, #192, #235, #299)
# against a known posterior.
#
# Usage (from the repository root):
#   Rscript Development/dream-fixes/validateDreamFixes.R <label>
# Reports posterior sd, mean, cor(1,3), acceptance rate and mean effective sample
# size (coda::effectiveSize of the parameters, summed over the internal chains).
# <label> only names the output file (e.g. "master" or "fixed"); the script
# loads the package source in BayesianTools/ with devtools::load_all(), so
# check out the commit to be tested first. Runs single-threaded (~5 min).
# Output: Development/dream-fixes/output/results-<label>.rds and the printed log.

# Recorded runs (numbers in notes.md): R 4.6.2, devtools 2.5.2, BayesianTools source of master 0985006
# ("before") and of branch dream-fixes ("after"). Seed 1 for every case.
args <- commandArgs(trailingOnly = TRUE)
label <- if (length(args)) args[1] else "run"
suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE))
cat(R.version.string, "| devtools", as.character(packageVersion("devtools")),
    "| git", system("git rev-parse --short HEAD", intern = TRUE), "\n")

res <- list()
run <- function(name, expr) {
  r <- tryCatch(expr, error = function(e) paste("error:", conditionMessage(e)))
  res[[name]] <<- r
  if (is.character(r)) cat(name, ":", r, "\n")
  r
}

# target: 3-D normal, sd = 1, cor(1,3) = 0.8, means 0
S <- diag(3); S[1, 3] <- S[3, 1] <- 0.8
Si <- solve(S)
ll <- function(p) -0.5 * sum(p * (Si %*% p))
bs <- createBayesianSetup(ll, lower = rep(-10, 3), upper = rep(10, 3))

summ <- function(name, out) {
  x <- getSample(out)
  acc <- mean(sapply(out$chain, function(ch) mean(diff(ch[, 1]) != 0)))
  ess <- mean(coda::effectiveSize(getSample(out, coda = TRUE)))
  r <- list(sd = apply(x, 2, sd), mean = colMeans(x), cor13 = cor(x[, 1], x[, 3]), acc = acc, ess = ess, n = nrow(x))
  cat(sprintf("%-28s sd %s | mean %s | cor13 %.3f | acc %.2f | ESS %5.0f | n %d\n", name,
              paste(sprintf("%.3f", r$sd), collapse = "/"), paste(sprintf("%+.3f", r$mean), collapse = "/"),
              r$cor13, r$acc, r$ess, r$n))
  res[[name]] <<- r
}

## 1) posterior accuracy, burn-in covers the adaptation (default 20 %) --------
cases <- list(
  DREAM            = list(sampler = "DREAM",   s = list()),
  DREAMzs_pCRfalse = list(sampler = "DREAMzs", s = list(pCRupdate = FALSE)),
  DREAMzs_pCRtrue  = list(sampler = "DREAMzs", s = list(pCRupdate = TRUE)),
  DREAMzs_snooker5 = list(sampler = "DREAMzs", s = list(pSnooker = 0.5)),
  DREAMzs_thin5    = list(sampler = "DREAMzs", s = list(thin = 5)),
  DEzs_zUpdate10   = list(sampler = "DEzs",    s = list(zUpdateFrequency = 10))
)
for (nm in names(cases)) {
  set.seed(1)
  s <- modifyList(list(iterations = 150000, burnin = 45000, message = FALSE), cases[[nm]]$s)
  o <- run(nm, runMCMC(bs, cases[[nm]]$sampler, settings = s))
  if (!is.character(o)) summ(nm, o)
}

## 2) #193: same seed, burnin 0 vs 300 -> identical trajectories --------------
ll3 <- generateTestDensityMultiNormal(sigma = "no correlation")
bs3 <- createBayesianSetup(ll3, lower = rep(-10, 3), upper = rep(10, 3))
for (sampler in c("DREAM", "DREAMzs")) {
  set.seed(1234); o1 <- runMCMC(bs3, sampler, list(iterations = 3000, burnin = 0, message = FALSE))
  set.seed(1234); o2 <- runMCMC(bs3, sampler, list(iterations = 3000, burnin = 300, message = FALSE))
  same <- isTRUE(all.equal(tail(as.matrix(o1$chain[[1]]), 100), tail(as.matrix(o2$chain[[1]]), 100),
                           check.attributes = FALSE))
  cat("#193", sampler, ": last 100 samples identical with burnin 0 / 300:", same, "\n")
  res[[paste0("i193_", sampler)]] <- same
}

## 3) #205 / #235 / #299: settings that stopped with an error -----------------
for (sampler in c("DREAM", "DREAMzs")) {
  set.seed(1)
  r <- run(paste0("i205_", sampler), {
    runMCMC(bs3, sampler, list(iterations = 3000, updateInterval = 2, pCRupdate = TRUE, message = FALSE)); "ok"
  })
  cat("#205", sampler, "updateInterval = 2 < nCR = 3:", r, "\n")
}
flat <- createBayesianSetup(function(x) if (all(abs(x) < 1e-3)) 0 else -Inf, lower = rep(-1, 2), upper = rep(1, 2))
set.seed(1)
r <- run("i235", {
  runMCMC(flat, "DREAMzs", list(iterations = 600, pCRupdate = TRUE, startValue = matrix(0, 3, 2), message = FALSE)); "ok"
})
cat("#235 no chain moves during pCR adaptation:", r, "\n")
set.seed(1)
bs2 <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))
r <- run("i299", { runMCMC(bs2, "DEzs", list(iterations = 300, zUpdateFrequency = 10, message = FALSE)); "ok" })
cat("#299 DEzs zUpdateFrequency = 10:", r, "\n")

dir.create("Development/dream-fixes/output", showWarnings = FALSE)
saveRDS(res, paste0("Development/dream-fixes/output/results-", label, ".rds"))
