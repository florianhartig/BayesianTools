# Issue: #104 (Chib estimator, comment of 1 Dec 2026); also HM underflow and NN message (not posted).
# Run from Development/Issues: BT_LIB=<lib> Rscript 104.R (writes to output/, not committed).
# Purpose: check marginalLikelihood() (methods "Chib", "HM", "Prior", "Bridge", plus
#          "NN" and an invalid method) against the closed-form evidence of a conjugate
#          normal model, separating bias from Monte Carlo noise by replication.
#
# Model (2 independent parameters, k = 1, 2):
#   y_k,i ~ N(mu_k, sigma^2), i = 1..n, sigma known;  prior mu_k ~ N(m0, s0^2)
#   Closed form: y_k ~ MVN(m0 * 1, sigma^2 I + s0^2 11'),  log Z = sum_k log dmvnorm(y_k)
#   Posterior: mu_k | y ~ N(mn_k, sn^2), sn^2 = 1 / (1/s0^2 + n/sigma^2),
#              mn_k = sn^2 (m0/s0^2 + sum(y_k)/sigma^2)
#
# To isolate the estimators from sampler error, the main runs use a Metropolis
# mcmcSampler object whose chain is replaced by exact iid posterior draws (with the
# correct posterior / likelihood / prior columns). One check also uses a real DEzs run.
#
# Seed: 3 (data), replicate r uses set.seed(1000 + r). Expected run time: ~3-6 min.
# Package: written for BayesianTools 0.1.9 (master ffa631c); rerun for the fix of #104 with
#          master a2fe2b9 (before) and the fix of #104 (after), lib from env var BT_LIB.
#          Results and decision: 104.md. Since the fix, chibPost() below is equivalent to the package code.
# R and package versions: see sessionInfo() at the end.

dir.create("output", showWarnings = FALSE)
lib <- Sys.getenv("BT_LIB", unset = NA)
if (is.na(lib)) library(BayesianTools) else library(BayesianTools, lib.loc = lib)

sigma <- 1; n <- 20; nRep <- 30
makeCase <- function(m0, s0, trueMu, seed = 3) {
  set.seed(seed)
  y <- cbind(rnorm(n, trueMu[1], sigma), rnorm(n, trueMu[2], sigma))
  ll <- function(x) sum(dnorm(y[, 1], x[1], sigma, log = TRUE)) + sum(dnorm(y[, 2], x[2], sigma, log = TRUE))
  prior <- createPrior(density = function(x) sum(dnorm(x, m0, s0, log = TRUE)),
                       sampler = function(n = 1) rnorm(2, m0, s0))
  bs <- createBayesianSetup(ll, prior = prior, names = c("mu1", "mu2"))
  logZ <- sum(sapply(1:2, function(k) mvtnorm::dmvnorm(y[, k], rep(m0, n), sigma^2 * diag(n) + s0^2, log = TRUE)))
  sn2 <- 1 / (1 / s0^2 + n / sigma^2)
  mn <- sn2 * (m0 / s0^2 + colSums(y) / sigma^2)
  list(y = y, ll = ll, bs = bs, logZ = logZ, sn2 = sn2, mn = mn, m0 = m0, s0 = s0)
}

# template sampler object (short run), chain replaced by exact posterior draws
exactSampler <- function(case, template, nDraw = 20000) {
  th <- cbind(rnorm(nDraw, case$mn[1], sqrt(case$sn2)), rnorm(nDraw, case$mn[2], sqrt(case$sn2)))
  pa <- case$bs$posterior$density(th, returnAll = TRUE)
  template$chain <- cbind(th, pa)
  colnames(template$chain) <- c("mu1", "mu2", "Lposterior", "Llikelihood", "Lprior")
  template
}

methods <- c("Chib", "HM", "Prior", "Bridge")
cases <- list(weakPrior = makeCase(m0 = 0, s0 = 2, trueMu = c(1, -1)),
              strongPrior = makeCase(m0 = 0, s0 = 0.3, trueMu = c(1, -1)))

results <- list()
for (cn in names(cases)) {
  case <- cases[[cn]]
  set.seed(4)
  template <- runMCMC(case$bs, "Metropolis", settings = list(iterations = 200, message = FALSE))
  est <- matrix(NA, nRep, length(methods), dimnames = list(NULL, methods))
  for (r in 1:nRep) {
    set.seed(1000 + r)
    smp <- exactSampler(case, template)
    for (m in methods) {
      est[r, m] <- suppressWarnings(suppressMessages(
        tryCatch(marginalLikelihood(smp, method = m, numSamples = if (m == "Prior") 1e5 else 1000)$ln.ML,
                 error = function(e) NA)))
    }
  }
  tab <- t(apply(est, 2, function(e) {
    tt <- if (sum(!is.na(e)) > 2 && sd(e, na.rm = TRUE) > 0) t.test(e, mu = case$logZ)$p.value else NA
    c(truth = case$logZ, mean = mean(e), bias = mean(e) - case$logZ, sd = sd(e),
      se = sd(e) / sqrt(sum(!is.na(e))), p_t.test = tt)
  }))
  cat("\n===== case:", cn, " (m0 =", case$m0, ", s0 =", case$s0, ", n =", n, "per parameter), nRep =", nRep, "=====\n")
  print(round(tab, 4))
  results[[cn]] <- list(est = est, tab = tab)
}

## Real sampler (DEzs) on the strong-prior case, 5 replicates ---------------
case <- cases$strongPrior
estD <- matrix(NA, 5, length(methods), dimnames = list(NULL, methods))
for (r in 1:5) {
  set.seed(2000 + r)
  out <- runMCMC(case$bs, "DEzs", settings = list(iterations = 30000, message = FALSE))
  for (m in methods) estD[r, m] <- suppressWarnings(suppressMessages(
    tryCatch(marginalLikelihood(out, method = m, start = 2000, numSamples = if (m == "Prior") 1e5 else 1000)$ln.ML, error = function(e) NA)))
}
cat("\n===== DEzs runs, strong prior: truth", round(case$logZ, 4), "=====\n"); print(round(estD, 4))
results$DEzs <- estD

## Chib with likelihood-ratio vs posterior-ratio: re-implementation for comparison
## (Chib & Jeliazkov 2001, eq. 9: alpha uses the full posterior ordinate ratio)
chibPost <- function(smp, bs, numSamples = 1000) {
  ch <- smp$chain; x <- ch[, 1:2]; post <- ch[, 3]
  i <- which.max(post); ts <- x[i, ]; V <- cov(x)
  g <- sample.int(nrow(x), numSamples, replace = TRUE)
  q.g <- mvtnorm::dmvnorm(x[g, ], ts, V)
  a.g <- pmin(1, exp(post[i] - post[g]))
  tj <- mvtnorm::rmvnorm(numSamples, ts, V)
  a.j <- pmin(1, exp(bs$posterior$density(tj) - post[i]))
  ch[i, 4] + ch[i, 5] - log(mean(a.g * q.g) / mean(a.j))
}
estCP <- sapply(1:nRep, function(r) { set.seed(1000 + r); smp <- exactSampler(case, template); set.seed(5000 + r); chibPost(smp, case$bs) })
cat("\n===== Chib with posterior-ratio alpha (reference implementation), strong prior =====\n")
print(round(c(truth = case$logZ, mean = mean(estCP), bias = mean(estCP) - case$logZ, se = sd(estCP) / sqrt(nRep)), 4))
results$chibPosterior <- estCP

## HM underflow with many data points ----------------------------------------
set.seed(6)
yBig <- rnorm(2000)
bsBig <- createBayesianSetup(function(x) sum(dnorm(yBig, x[1], exp(x[2]), log = TRUE)), lower = c(-1, -1), upper = c(1, 1))
outBig <- runMCMC(bsBig, "Metropolis", settings = list(iterations = 3000, message = FALSE))
cat("\n===== HM with log-likelihood around", round(max(getSample(outBig, parametersOnly = FALSE)[, 4])), "=====\n")
print(suppressWarnings(marginalLikelihood(outBig, method = "HM", start = 1000)$ln.ML))
lik <- getSample(outBig, parametersOnly = FALSE, start = 1000)[, 4]
cat("HM computed on log scale: ", -(log(mean(exp(-lik - max(-lik)))) + max(-lik)), "\n")

## Invalid method names ------------------------------------------------------
cat("\n===== method = 'NN' and 'foo' =====\n")
print(tryCatch(marginalLikelihood(smp, method = "NN"), error = function(e) conditionMessage(e)))
print(tryCatch(marginalLikelihood(smp, method = "foo"), error = function(e) conditionMessage(e)))

## Beta prior on [0, 10]: methods that use the prior density disagree ---------
set.seed(7)
yb <- cbind(rnorm(20, 4, 1), rnorm(20, 6, 1))
llb <- function(x) sum(dnorm(yb[, 1], x[1], 1, log = TRUE)) + sum(dnorm(yb[, 2], x[2], 1, log = TRUE))
bsb <- createBayesianSetup(llb, prior = createBetaPrior(a = 2, b = 2, lower = c(0, 0), upper = c(10, 10)))
outb <- runMCMC(bsb, "DEzs", settings = list(iterations = 30000, message = FALSE))
# reference: numerical integration of likelihood * correctly normalised prior on a grid
gx <- seq(0, 10, length.out = 1001); dx <- diff(gx)[1]
lz1 <- log(sum(exp(sapply(gx, function(m) sum(dnorm(yb[, 1], m, 1, log = TRUE))) + dbeta(gx / 10, 2, 2, log = TRUE) - log(10))) * dx)
lz2 <- log(sum(exp(sapply(gx, function(m) sum(dnorm(yb[, 2], m, 1, log = TRUE))) + dbeta(gx / 10, 2, 2, log = TRUE) - log(10))) * dx)
cat("\n===== Beta prior on [0,10], 2 parameters: grid truth", round(lz1 + lz2, 3), "; 2*log(10) =", round(2 * log(10), 3), "=====\n")
set.seed(8)
print(sapply(c("Chib", "Prior", "Bridge"), function(m) suppressWarnings(suppressMessages(
  marginalLikelihood(outb, method = m, start = 2000, numSamples = if (m == "Prior") 1e5 else 1000)$ln.ML))))

## 1-parameter model: which methods run? -------------------------------------
set.seed(9)
y1 <- rnorm(20, 1)
bs1 <- createBayesianSetup(function(x) sum(dnorm(y1, x, 1, log = TRUE)),
                           prior = createPrior(function(x) dnorm(x, 0, 2, log = TRUE), function(n = 1) rnorm(1, 0, 2)))
out1 <- runMCMC(bs1, "Metropolis", settings = list(iterations = 20000, message = FALSE))
lz1p <- mvtnorm::dmvnorm(y1, rep(0, 20), diag(20) + 4, log = TRUE)
cat("\n===== 1 parameter: truth", round(lz1p, 3), "=====\n")
print(sapply(methods, function(m) suppressWarnings(tryCatch(
  marginalLikelihood(out1, method = m, start = 2000, numSamples = if (m == "Prior") 1e5 else 1000)$ln.ML,
  error = function(e) paste("ERROR:", conditionMessage(e))))))

saveRDS(results, file.path("output", "104_results.rds"))
sessionInfo()
