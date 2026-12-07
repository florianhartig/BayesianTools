# Reprexes of the issues from the review of master ffa631c (Nov 2026), with the
# output observed then. Blocks and issues: I01-I03 #288; I04 #290; I05, I16 SMC
# (comment on PR #212, code only here); I06, I07 #291; I08 #299; I09 #289;
# I10, I11 #293; I12, I13 #292; I14, I15 #294; I17 #104; I18 marginalLikelihood
# "NN" error message (not posted; "HM" underflow is in 104.R); I19 #295; I20 #296; I21-I24 #297, #298.
# Every block is self-contained and starts with set.seed(1) where random.
# R 4.6.2, BayesianTools master ffa631c. Run time: about 3 min.
# Run from Development/Issues: BT_LIB=<lib> Rscript 288-reprexes.R (prints only).
btLib <- Sys.getenv("BT_LIB", unset = NA)
if (is.na(btLib)) library(BayesianTools) else library(BayesianTools, lib.loc = btLib)
hdr <- function(s) cat("\n=====", s, "=====\n")
q <- function(e) suppressWarnings(suppressMessages(e))
bs1 <- createBayesianSetup(function(x) dnorm(x, log = TRUE), lower = -10, upper = 10)

hdr("I01 Metropolis thin")
set.seed(1)
out <- q(runMCMC(bs1, "Metropolis", list(iterations = 2e5, thin = 10, optimize = FALSE, message = FALSE)))
x <- getSample(out)
print(c(sd = sd(x), shareRepeated = mean(diff(x) == 0), acceptance = out$acceptanceRate))

hdr("I01b Metropolis burnin")
set.seed(1)
first <- replicate(100, q(runMCMC(bs1, "Metropolis", list(iterations = 600, burnin = 500,
  startValue = 8, optimize = FALSE, message = FALSE)))$chain[2, 1])
print(c(runsFirstSampleEqualsStart = sum(first == 8)))

hdr("I02 DR")
set.seed(1)
sds <- sapply(1:5, function(i) sd(getSample(q(runMCMC(bs1, "DR", list(iterations = 1e5, message = FALSE))))))
print(c(meanSd = mean(sds), se = sd(sds) / sqrt(5)))

hdr("I03 AM 1 parameter")
set.seed(1)
bsW <- createBayesianSetup(function(x) dnorm(x, sd = 2, log = TRUE), lower = -20, upper = 20)
print(try(q(runMCMC(bsW, "AM", list(iterations = 5000, message = FALSE))), silent = TRUE))
bsN <- createBayesianSetup(function(x) dnorm(x, sd = 0.3, log = TRUE), lower = -20, upper = 20)
set.seed(1)
o <- q(runMCMC(bsN, "AM", list(iterations = 5000, message = FALSE)))
print(c(adaptedCovariance = o$proposalGenerator$covariance, posteriorVar = 0.09))

hdr("I04 DREAMzs snooker")
library(mvtnorm)
Sigma <- diag(c(1, 2)) %*% matrix(c(1, .8, .8, 1), 2) %*% diag(c(1, 2))
bsM <- createBayesianSetup(function(x) dmvnorm(x, sigma = Sigma, log = TRUE), lower = c(-20, -40), upper = c(20, 40))
set.seed(1)
sds <- sapply(1:5, function(i) sd(getSample(q(runMCMC(bsM, "DREAMzs",
  list(iterations = 1.5e5, pSnooker = 0.5, message = FALSE))))[, 1]))
print(c(meanSd = mean(sds), se = sd(sds) / sqrt(5)))

hdr("I05 SMC")
y <- c(1.37, 0.44, 1.86, 1.13, 0.96, 0.24, 1.55, 0.87, 2.01, 0.63)
ll <- function(p) sum(dnorm(y, p[1], 1, log = TRUE)) + sum(dnorm(y, p[2], 1, log = TRUE))
prior <- createPrior(density = function(x) sum(dnorm(x, 0, 2, log = TRUE)),
                     sampler = function(n = 1) matrix(rnorm(2 * n, 0, 2), ncol = 2),
                     lower = c(-20, -20), upper = c(20, 20))
bsC <- createBayesianSetup(ll, prior = prior)
set.seed(1)
res <- t(sapply(1:5, function(i) { s <- getSample(q(runMCMC(bsC, "SMC", list(initialParticles = 5000))))[, 1]
  c(mean = mean(s), sd = sd(s)) }))
print(rbind(SMC = colMeans(res), se = apply(res, 2, sd) / sqrt(5),
            exact = c(sum(y) / 10.25, sqrt(1 / 10.25))))

hdr("I06 Twalk hop")
set.seed(1)
sds <- sapply(1:3, function(i) sd(getSample(q(runMCMC(bs1, "Twalk",
  list(iterations = 1e5, Ptrav = 0, Pwalk = 0, Pblow = 0, message = FALSE))))[, 1]))
print(c(meanSd = mean(sds)))
bs6 <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, 6), upper = rep(10, 6))
set.seed(1)
sds <- sapply(1:3, function(i) sd(getSample(q(runMCMC(bs6, "Twalk",
  list(iterations = 2e5, Ptrav = 0.25, Pwalk = 0.25, Pblow = 0.5, message = FALSE))))[, 1]))
print(c(blowMeanSd = mean(sds)))

hdr("I07 Twalk restart")
bs2 <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-10, -10), upper = c(10, 10))
set.seed(1)
o1 <- q(runMCMC(bs2, "Twalk", list(iterations = 2000, message = FALSE)))
o2 <- q(runMCMC(o1, settings = list(iterations = 2000, message = FALSE)))
print(c(before = nrow(getSample(o1)), afterRestart = nrow(getSample(o2))))

hdr("I08 DEzs zUpdateFrequency")
set.seed(1)
print(try(q(runMCMC(bs2, "DEzs", list(iterations = 300, zUpdateFrequency = 10, message = FALSE))), silent = TRUE))

hdr("I09 burnin keeps start population")
set.seed(1)
X0 <- matrix(c(9, 9.5, -9, -9.5, 9, 9.5, -9, -9.5), ncol = 2)
o <- q(runMCMC(bs2, "DEzs", list(iterations = 3000, burnin = 1500, startValue = X0, message = FALSE)))
print(getSample(o, coda = TRUE)[[1]][1, ])

hdr("I10 createBetaPrior")
p <- createBetaPrior(2, 3, 0, 10)
xg <- seq(0, 10, length.out = 2e5)
print(c(integral = sum(exp(sapply(xg[-c(1, 2e5)], p$density))) * diff(xg)[1]))

hdr("I11 checkStart")
pr <- createUniformPrior(c(0, 0, 0), c(1, 1, 1))
print(tryCatch(pr$checkStart(c(5, 5, 5)), warning = function(w) conditionMessage(w)))
print(tryCatch(pr$checkStart(matrix(c(5, 5, 5), 1)), warning = function(w) conditionMessage(w)))

hdr("I12 external posterior")
bsX <- createBayesianSetup(function(x) apply(x, 1, function(p) sum(dnorm(p, log = TRUE))),
                           lower = c(-1, -1), upper = c(1, 1), parallel = "external")
print(bsX$posterior$density(rbind(c(0, 0), c(2, 0))))
print(bsX$posterior$density(rbind(c(0, 0), c(0.5, 0))))

hdr("I13 createLikelihood matrix input")
lik <- createLikelihood(function(x) if (x[1] > 0) stop("boom") else sum(dnorm(x, log = TRUE)))
print(lik$density(c(1, 0)))
print(try(lik$density(rbind(c(1, 0), c(-1, 0))), silent = TRUE))
lik2 <- createLikelihood(function(x) sum(dnorm(x, log = TRUE)))
print(try(lik2$density(rbind(c(0, 0))), silent = TRUE))

hdr("I14 1-parameter dimension loss")
set.seed(1)
m1 <- q(runMCMC(bs1, "Metropolis", list(iterations = 5000, message = FALSE)))
print(class(getSample(m1, thin = 10)))
print(try(getSample(m1, thin = 10, whichParameters = 1), silent = TRUE))
set.seed(1)
y1 <- rnorm(20)
bsW1 <- createBayesianSetup(function(x, sum = TRUE) { l <- dnorm(y1, x[1], 1, log = TRUE); if (sum) sum(l) else l },
                            lower = -5, upper = 5)
w1 <- q(runMCMC(bsW1, "Metropolis", list(iterations = 5000, message = FALSE)))
print(WAIC(w1))
print(try(marginalLikelihood(w1, method = "Bridge"), silent = TRUE))

hdr("I15 getSample coda thin")
set.seed(1)
m2 <- q(runMCMC(bs2, "Metropolis", list(iterations = 5000, message = FALSE)))
print(try(time(getSample(m2, coda = TRUE, thin = 10)), silent = TRUE))

hdr("I16 createSmcSamplerList")
set.seed(1)
s1 <- q(runMCMC(bs2, "SMC", list(initialParticles = 200)))
print(try(createSmcSamplerList(s1, s1), silent = TRUE))
print(class(getSample(s1, coda = TRUE)))

hdr("I17 Chib with informative prior")
set.seed(1)
n <- 20; yy <- matrix(rnorm(2 * n, 1), ncol = 2); tau <- 0.3
llC <- function(p) sum(dnorm(yy[, 1], p[1], 1, log = TRUE)) + sum(dnorm(yy[, 2], p[2], 1, log = TRUE))
prC <- createPrior(density = function(x) sum(dnorm(x, 0, tau, log = TRUE)),
                   sampler = function(n = 1) matrix(rnorm(2 * n, 0, tau), ncol = 2), lower = c(-10, -10), upper = c(10, 10))
bsCh <- createBayesianSetup(llC, prior = prC)
exactLogZ <- sum(sapply(1:2, function(j) mvtnorm::dmvnorm(yy[, j], rep(0, n), diag(n) + tau^2, log = TRUE)))
oC <- q(runMCMC(bsCh, "DEzs", list(iterations = 60000, message = FALSE)))
print(c(exact = exactLogZ, Chib = marginalLikelihood(oC, method = "Chib")$ln.ML,
        Prior = marginalLikelihood(oC, method = "Prior", numSamples = 1e5)$ln.ML))

hdr("I18 marginalLikelihood HM / NN")
print(try(marginalLikelihood(m2, method = "NN"), silent = TRUE))

hdr("I19 summary")
set.seed(1)
d2 <- q(runMCMC(bs2, "DEzs", list(iterations = 6000, message = FALSE)))
summary(d2)
print(identical(gelmanDiagnostics(d2, thin = 1)$psrf, gelmanDiagnostics(d2, thin = 50)$psrf))

hdr("I20 calibrationTest -> see 296.R")

hdr("I21, I23, I24: see 297-followups.R and 297.R")
pdf(NULL)

hdr("I22 plotDiagnostic list")
set.seed(1)
ml <- q(runMCMC(bs2, "Metropolis", list(iterations = 3000, nrChains = 2, message = FALSE)))
print(try(plotDiagnostic(ml), silent = TRUE))
dev.off()

sessionInfo()
