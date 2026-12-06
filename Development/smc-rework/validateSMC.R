# Validation of the reworked smcSampler (adaptive tempering, mutation on the
# tempered distribution) on targets with known posteriors, and comparison of
# settings to choose the defaults.
#
# Usage (from the repository root):
#   Rscript Development/smc-rework/validateSMC.R <nWorkers> <reps> <caseRegex> [label]
# The script loads the package source in BayesianTools/ with devtools::load_all()
# on each worker, so check out the commit to be tested first. Every combination
# of setting x target is run <reps> times (seed = 1e5 * case + 1e3 * target + rep).
# Per run: mean, sd and CDF at the true 10/50/90 % quantiles of x1, the
# Laloy & Vrugt distance D to an exact sample, the error of the log marginal
# likelihood (info$logZ), the number of posterior evaluations and the time.
# Output: Development/smc-rework/output/validateSMC-<label>.rds (not committed);
# notes.md summarizes the results.
#
# Recorded runs (numbers in notes.md): R 4.6.2, devtools 2.5.2, see the git
# hash printed in the log; 2000 particles, 10 replicates, 6 workers.

args <- commandArgs(trailingOnly = TRUE)
nWorkers <- if (length(args) >= 1) as.integer(args[1]) else 4
reps <- if (length(args) >= 2) as.integer(args[2]) else 10
caseFilter <- if (length(args) >= 3) args[3] else "."
label <- if (length(args) >= 4) args[4] else "run"
nParticles <- 2000

# ---- targets with known posteriors ------------------------------------------
makeTarget <- function(name) {
  switch(name,
    # two independent conjugate normal means, informative N(0, 2^2) prior
    conj2 = {
      y <- c(1.37, 0.44, 1.86, 1.13, 0.96, 0.24, 1.55, 0.87, 2.01, 0.63)
      ll1 <- function(p) sum(dnorm(y, p[1], 1, log = TRUE)) + sum(dnorm(y, p[2], 1, log = TRUE))
      prior <- createPrior(density = function(x) sum(dnorm(x, 0, 2, log = TRUE)),
                           sampler = function(n = 1) matrix(rnorm(2 * n, 0, 2), ncol = 2),
                           lower = c(-20, -20), upper = c(20, 20))
      prec <- 10 + 1 / 4; m <- sum(y) / prec; s <- sqrt(1 / prec)
      list(setup = createBayesianSetup(function(x) if (is.matrix(x)) apply(x, 1, ll1) else ll1(x), prior = prior),
           mean = m, sd = s, q = qnorm(c(.1, .5, .9), m, s),
           exact = function(n) matrix(rnorm(2 * n, m, s), ncol = 2),
           logZ = 2 * mvtnorm::dmvnorm(y, rep(0, 10), diag(10) + 4, log = TRUE))
    },
    # 3-d correlated normal with different scales, flat prior (+-20 sd)
    mvn3 = {
      sds <- c(1, 2, 0.5); R <- matrix(c(1, .8, .3, .8, 1, .5, .3, .5, 1), 3)
      Sigma <- diag(sds) %*% R %*% diag(sds)
      list(setup = createBayesianSetup(function(x) mvtnorm::dmvnorm(x, sigma = Sigma, log = TRUE),
                                       lower = -20 * sds, upper = 20 * sds),
           mean = 0, sd = 1, q = qnorm(c(.1, .5, .9)),
           exact = function(n) mvtnorm::rmvnorm(n, sigma = Sigma),
           logZ = -sum(log(40 * sds)))
    },
    # 2-d standard normal truncated by a uniform prior on [-1.5, 1.5]
    bounded = {
      a <- 1.5; Z <- pnorm(a) - pnorm(-a)
      list(setup = createBayesianSetup(function(x) if (is.matrix(x)) rowSums(dnorm(x, log = TRUE)) else sum(dnorm(x, log = TRUE)),
                                       lower = c(-a, -a), upper = c(a, a)),
           mean = 0, sd = sqrt(1 - 2 * a * dnorm(a) / Z), q = qnorm(pnorm(-a) + c(.1, .5, .9) * Z),
           exact = function(n) matrix(qnorm(pnorm(-a) + runif(2 * n) * Z), ncol = 2),
           logZ = 2 * log(Z) - 2 * log(2 * a))
    },
    # 2-d bimodal: 0.5 N((-3,-3), I) + 0.5 N((3,3), I), flat prior on [-10, 10]^2
    bimodal = {
      dens <- function(x) { x <- matrix(x, ncol = 2)
        log(0.5 * exp(rowSums(dnorm(x, -3, log = TRUE))) + 0.5 * exp(rowSums(dnorm(x, 3, log = TRUE)))) }
      cdf <- function(v) 0.5 * pnorm(v, -3) + 0.5 * pnorm(v, 3)
      list(setup = createBayesianSetup(dens, lower = c(-10, -10), upper = c(10, 10)),
           mean = 0, sd = sqrt(10), q = sapply(c(.1, .5, .9), function(p) uniroot(function(v) cdf(v) - p, c(-10, 10))$root),
           exact = function(n) { k <- sample(c(-3, 3), n, replace = TRUE); cbind(k + rnorm(n), k + rnorm(n)) },
           logZ = -log(400))
    })
}
targets <- c("conj2", "mvn3", "bounded", "bimodal")

# ---- settings ----------------------------------------------------------------
grid <- expand.grid(mutate.method = c("DE", "Metropolis"), resamplingSteps = c(2, 5, 10, 20),
                    proposalScale = c(0.5, 1), ess.limit = c(0.5, 0.9), stringsAsFactors = FALSE)
grid$case <- with(grid, paste0(mutate.method, "_S", resamplingSteps, "_g", proposalScale, "_a", ess.limit))
grid <- grid[grepl(caseFilter, grid$case), ]

tasks <- list()
for (ci in seq_len(nrow(grid))) for (ti in seq_along(targets)) for (r in seq_len(reps))
  tasks[[length(tasks) + 1]] <- list(ci = ci, settings = as.list(grid[ci, 1:4]), case = grid$case[ci],
                                     target = targets[ti], rep = r, seed = 1e5 * ci + 1e3 * ti + r)

runTask <- function(tk) {
  set.seed(tk$seed)
  tg <- makeTarget(tk$target)
  t0 <- proc.time()[3]
  nEval <- 0
  ll <- tg$setup$likelihood$density
  res <- tryCatch({
    out <- do.call(smcSampler, c(list(bayesianSetup = tg$setup, initialParticles = nParticles), tk$settings))
    P <- out$particles
    nIter <- length(out$info$exponents)
    data.frame(mean = mean(P[, 1]), sd = sd(P[, 1]),
               F10 = mean(P[, 1] < tg$q[1]), F50 = mean(P[, 1] < tg$q[2]), F90 = mean(P[, 1] < tg$q[3]),
               D = getSampleDistance(tg$exact(1e5), P, type = "D"),
               logZerr = out$info$logZ - tg$logZ,
               nIter = nIter, nEval = nParticles * (1 + nIter * tk$settings$resamplingSteps + 5),
               acc = mean(out$info$acceptance), unique = nrow(unique(P)), error = NA_character_)
  }, error = function(e) data.frame(mean = NA, sd = NA, F10 = NA, F50 = NA, F90 = NA, D = NA, logZerr = NA,
                                    nIter = NA, nEval = NA, acc = NA, unique = NA, error = conditionMessage(e)))
  cbind(case = tk$case, as.data.frame(tk$settings), target = tk$target, rep = tk$rep,
        res, truthMean = tg$mean, truthSd = tg$sd, time = proc.time()[3] - t0)
}

library(parallel)
cl <- makeCluster(nWorkers)
clusterExport(cl, c("makeTarget", "nParticles"))
clusterEvalQ(cl, {
  suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE))
  # below-normal priority (Windows only, ignored elsewhere)
  try(system(sprintf("wmic process where processid=%d CALL setpriority \"below normal\"", Sys.getpid()),
             show.output.on.console = FALSE, ignore.stdout = TRUE, ignore.stderr = TRUE), silent = TRUE)
  NULL
})
cat(R.version.string, "| devtools", as.character(packageVersion("devtools")),
    "| git", system("git rev-parse --short HEAD", intern = TRUE), "\n")
t0 <- Sys.time()
res <- do.call(rbind, parLapplyLB(cl, tasks[order(-sapply(tasks, function(t) t$settings$resamplingSteps))], runTask))
stopCluster(cl)
cat("Total run time:", format(Sys.time() - t0), "\n")

dir.create("Development/smc-rework/output", showWarnings = FALSE)
saveRDS(list(results = res, grid = grid, reps = reps, nParticles = nParticles, sessionInfo = sessionInfo()),
        sprintf("Development/smc-rework/output/validateSMC-%s.rds", label))

# ---- summary: bias t-values over replicates and efficiency --------------------
tval <- function(x, v) (mean(x) - v) / (sd(x) / sqrt(length(x)))
summ <- do.call(rbind, lapply(split(res, list(res$case, res$target), drop = TRUE), function(d) data.frame(
  case = d$case[1], target = d$target[1], errors = sum(!is.na(d$error)),
  sd = mean(d$sd), t.sd = tval(d$sd, d$truthSd[1]), t.mean = tval(d$mean, d$truthMean[1]),
  t.F50 = tval(d$F50, 0.5), D = mean(d$D), logZerr = mean(d$logZerr), sd.logZ = sd(d$logZerr),
  nEval = mean(d$nEval), time = mean(d$time))))
print(summ[order(summ$target, summ$case), ], digits = 3, row.names = FALSE)
