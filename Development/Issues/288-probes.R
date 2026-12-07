# Targeted probes for defects found by reading the sampler code (review of
# master ffa631c, Nov 2026). Each block prints the observed behaviour; the
# expected behaviour is in the comment. Issues per block: P1, P2 #288; P3 #289;
# P4 #299 (fixed); P5 #193 (fixed, PR #303); P6 #291 (fixed); P7 #306;
# P8 DREAM partner selection (fixed, PR #303); P9 SMC, comment on PR #212.
# Seed 1 at the start of each block. R 4.6.2, BayesianTools master ffa631c.
# Run time: about 1 min.
# Run from Development/Issues: BT_LIB=<lib> Rscript 288-probes.R (prints only).

btLib <- Sys.getenv("BT_LIB", unset = NA)
if (is.na(btLib)) library(BayesianTools) else library(BayesianTools, lib.loc = btLib)

ll <- function(x) sum(dnorm(x, log = TRUE))
bs1 <- createBayesianSetup(ll, lower = -10, upper = 10)
bs2 <- createBayesianSetup(ll, lower = c(-10, -10), upper = c(10, 10))
q <- function(expr) suppressWarnings(suppressMessages(expr))

cat("\n## P1 Metropolis thin > 1: rejected recorded iterations copy the last *recorded* row,\n",
    "## not the current state. Expected: recorded rows are the state every 10th iteration.\n")
set.seed(1)
o <- q(runMCMC(bs1, "Metropolis", list(iterations = 20000, thin = 10, optimize = FALSE, message = FALSE)))
ch <- o$chain[, 1]
cat("acceptance rate:", round(o$acceptanceRate, 3),
    "| share of recorded rows identical to previous recorded row:", round(mean(diff(ch) == 0), 3),
    "\n(for a correctly thinned chain this share is P(no acceptance in 10 steps), roughly (1-acc)^10)\n")

cat("\n## P2 Metropolis burnin: first recorded row after burn-in repeats the start value if the\n",
    "## proposal is rejected (copy of chain[counter-1] = start row instead of current state).\n")
hits <- 0
for (s in 1:200) {
  set.seed(s)
  o <- q(runMCMC(bs1, "Metropolis", list(iterations = 600, burnin = 500, optimize = FALSE,
                                          startValue = 8, message = FALSE)))
  hits <- hits + (o$chain[2, 1] == 8)
}
cat("runs (of 200) whose first post-burnin row equals the start value 8 (after 500 burn-in steps):", hits, "\n")

cat("\n## P3 DE / DEzs / DREAM / DREAMzs burnin: the start population is kept as row 1.\n")
for (s in c("DE", "DEzs", "DREAM", "DREAMzs")) {
  set.seed(1)
  X0 <- matrix(rep(c(9, 9.5, -9, -9.5), length.out = 8), ncol = 2)
  if (s == "DE") X0 <- rbind(X0, c(8, -8), c(-8, 8))
  o <- q(runMCMC(bs2, s, list(iterations = 3000, burnin = 1500, startValue = X0, message = FALSE)))
  cat(s, ": row 1 of chain 1 =", round(o$chain[[1]][1, 1:2], 2), " (start was", X0[1, ], ")\n")
}

cat("\n## P4 DEzs zUpdateFrequency = 10 with n.iter a multiple of 10 (expected: runs)\n")
set.seed(1)
r <- try(q(runMCMC(bs2, "DEzs", list(iterations = 300, zUpdateFrequency = 10, message = FALSE))))
cat("DEzs zUpdateFrequency=10:", if (inherits(r, "try-error")) r else "ok", "\n")

cat("\n## P5 DREAMzs thin = 10 / burnin (Z update is keyed on the recorded-sample counter)\n")
for (st in list(list(thin = 10), list(burnin = 600))) {
  set.seed(1)
  r <- try(q(runMCMC(bs2, "DREAMzs", c(list(iterations = 3000, message = FALSE), st))))
  cat("DREAMzs", names(st), st[[1]], ":", if (inherits(r, "try-error")) r else
    paste("ok, nrow(Z) =", nrow(r$Z), ", duplicated Z rows:", sum(duplicated(r$Z))), "\n")
}

cat("\n## P6 Twalk restart: expected 2x the samples, new ones appended\n")
set.seed(1)
o1 <- q(runMCMC(bs2, "Twalk", list(iterations = 2000, message = FALSE)))
o2 <- q(runMCMC(o1, settings = list(iterations = 2000, message = FALSE)))
cat("rows before:", nrow(o1$chain[[1]]), "rows after restart:", nrow(o2$chain[[1]]),
    "| first 1000 rows identical:", isTRUE(all.equal(unname(o1$chain[[1]][, 1]), unname(o2$chain[[1]][1:1000, 1]))), "\n")

cat("\n## P7 Metropolis / DEzs restart (control): expected rows to roughly double\n")
set.seed(1)
o1 <- q(runMCMC(bs2, "Metropolis", list(iterations = 2000, message = FALSE)))
o2 <- q(runMCMC(o1, settings = list(iterations = 2000, message = FALSE)))
cat("Metropolis rows:", nrow(o1$chain), "->", nrow(o2$chain), "\n")
o1 <- q(runMCMC(bs2, "DEzs", list(iterations = 3000, message = FALSE)))
o2 <- q(runMCMC(o1, settings = list(iterations = 3000, message = FALSE)))
cat("DEzs rows per chain:", nrow(o1$chain[[1]]), "->", nrow(o2$chain[[1]]), "\n")

cat("\n## P8 DREAM partner selection with Npop = 4, DEpairs = 2 (default for <= 2 parameters):\n",
    "## sample(v, 1) with length(v) == 1 samples from 1:v, so the current chain i or an\n",
    "## already used partner can be selected. Replicates the selection code of mcmcDREAM.R.\n")
set.seed(1)
Npop <- 4; DEpairs <- 2; bad <- 0; nrep <- 1e4
for (r in 1:nrep) {
  i <- sample(Npop, 1)
  s1 <- sample((1:Npop)[-i], DEpairs, replace = FALSE)
  s2 <- numeric(DEpairs)
  for (k in 1:DEpairs) s2[k] <- sample((1:Npop)[-c(i, s1[k], s2[1:k])], 1)
  bad <- bad + any(s2 == i)
}
cat("share of proposals whose second partner set contains the current chain i:", bad / nrep, "\n")

cat("\n## P9 SMC transition kernel (code check): acceptance uses posterior (LL + prior) raised to\n",
    "## the tempering power instead of LL, and the stale likelihood of the resampled particle\n",
    "## in resampling step j > 1. See samplers-validation.R for the resulting bias.\n")

sessionInfo()
