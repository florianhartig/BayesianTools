# User-perspective test 2: priors, likelihood helpers and BayesianSetup options
# (names, parallel evaluation, start values). Sampling from a prior alone must reproduce the prior.
source("Development/UserTests/helper.R")
set.seed(2)

# 1. prior constructors: sampler and density
p = createUniformPrior(lower = c(0, -5), upper = c(1, 5))
chk("print uniform prior", print(p), show = TRUE)
s = p$sampler(5000)
chk("uniform prior sampler within bounds", stopifnot(all(s[, 1] >= 0 & s[, 1] <= 1 & s[, 2] >= -5 & s[, 2] <= 5)))
near("uniform prior density", p$density(c(0.5, 0)), -log(10), tol = 1e-10)
chk("uniform prior density outside bounds is -Inf", stopifnot(p$density(c(2, 0)) == -Inf))

p = createBetaPrior(a = 2, b = 5, lower = 0, upper = 10)
near("beta prior sampler mean", mean(p$sampler(1e4)), 10 * 2 / 7, tol = 0.05)
near("beta prior density", p$density(3), dbeta(0.3, 2, 5, log = TRUE) - log(10), tol = 1e-8)

p = createTruncatedNormalPrior(mean = 0, sd = 1, lower = -1, upper = 2)
tnMean = (dnorm(-1) - dnorm(2)) / (pnorm(2) - pnorm(-1))
near("truncated normal prior sampler mean", mean(p$sampler(1e4)), tnMean, tol = 0.03)
chk("truncated normal prior sampler within bounds", stopifnot(all(abs(p$sampler(1000) - 0.5) <= 1.5)))
near("truncated normal prior density", p$density(0.5), log(dnorm(0.5) / (pnorm(2) - pnorm(-1))), tol = 1e-6)

# 2. MCMC on the prior alone (flat likelihood) reproduces the prior
pr = createPrior(density = function(x) dbeta(x[1], 2, 5, log = TRUE) + dnorm(x[2], 0, 2, log = TRUE),
                 sampler = function(n = 1) cbind(rbeta(n, 2, 5), rnorm(n, 0, 2)),
                 lower = c(0, -20), upper = c(1, 20))
setupPrior = createBayesianSetup(function(x) 0, prior = pr, names = c("b", "n"))
for(s in c("Metropolis", "DEzs", "DREAMzs", "Twalk", "SMC")){
  out = chk(paste(s, "on the prior alone"), runMCMC(setupPrior, sampler = s, settings = list(message = FALSE)))
  if(is.null(out)) next
  d = if(s == "SMC") getSample(out) else draws(out)
  near(paste(s, "prior mean"), colMeans(d), c(2 / 7, 0), tol = 0.2, scale = c(sqrt(10 / 392), 2))
  near(paste(s, "prior sd (relative)"), apply(d, 2, sd), c(sqrt(10 / 392), 2), tol = 0.2, scale = c(sqrt(10 / 392), 2))
}

# 3. createPriorDensity: a prior fitted to a posterior sample
n = 50; x = runif(n, -2, 2); y = 1 + 0.5 * x + rnorm(n)
ll = function(par) sum(dnorm(y, par[1] + par[2] * x, sd = 1, log = TRUE))
setup = createBayesianSetup(ll, lower = c(-10, -10), upper = c(10, 10))
out = runMCMC(setup, settings = list(message = FALSE))
pd = chk("createPriorDensity from a run", createPriorDensity(out))
if(!is.null(pd)){
  near("createPriorDensity sampler mean equals posterior mean (in posterior sd)", colMeans(pd$sampler(5000)), colMeans(draws(out)), tol = 0.15, scale = apply(draws(out), 2, sd))
  chk("createPriorDensity density is finite at the posterior mean", stopifnot(is.finite(pd$density(colMeans(draws(out))))))
  chk("createPriorDensity as prior of a new setup", runMCMC(createBayesianSetup(ll, prior = pd), settings = list(iterations = 3000, message = FALSE)))
}

# 4. likelihood helpers
pred = rnorm(20); obs = pred + rnorm(20, sd = 0.5)
near("likelihoodIidNormal equals sum of dnorm", likelihoodIidNormal(pred, obs, 0.5), sum(dnorm(obs, pred, 0.5, log = TRUE)), tol = 1e-10)
obsNA = obs; obsNA[3] = NA
near("likelihoodIidNormal ignores NA observations", likelihoodIidNormal(pred, obsNA, 0.5), sum(dnorm(obs[-3], pred[-3], 0.5, log = TRUE)), tol = 1e-10)
near("likelihoodAR1 with a = 0 equals the iid likelihood", likelihoodAR1(pred, obs, 0.5, a = 0), likelihoodIidNormal(pred, obs, 0.5), tol = 1e-8)
chk("likelihoodAR1 with NA observations", likelihoodAR1(pred, obsNA, 0.5, a = 0.3), expect = "error")

# 5. BayesianSetup options
chk("print BayesianSetup", print(setup), show = TRUE)
chk("posterior density of a parameter matrix returns a vector",
    stopifnot(length(setup$posterior$density(matrix(0, 4, 2))) == 4))
truth = coef(lm(y ~ x)); se = sqrt(diag(solve(crossprod(cbind(1, x)))))
setupPar = chk("createBayesianSetup with parallel = 2", createBayesianSetup(ll, lower = c(-10, -10), upper = c(10, 10), parallel = 2))
if(!is.null(setupPar)){
  out = chk("DEzs with parallel = 2", runMCMC(setupPar, settings = list(message = FALSE)))
  if(!is.null(out)) near("DEzs with parallel = 2: posterior mean (in posterior sd)", colMeans(draws(out)), truth, tol = 0.2, scale = se)
  chk("stopParallel", stopParallel(setupPar))
}
llMat = function(par) if(is.matrix(par)) apply(par, 1, ll) else ll(par)
setupExt = createBayesianSetup(llMat, lower = c(-10, -10), upper = c(10, 10), parallel = "external")
out = chk("DEzs with parallel = 'external'", runMCMC(setupExt, settings = list(message = FALSE)))
if(!is.null(out)) near("DEzs with parallel = 'external': posterior mean (in posterior sd)", colMeans(draws(out)), truth, tol = 0.2, scale = se)

# start values
out = chk("DEzs with startValue matrix of 3 rows", runMCMC(setup, settings = list(startValue = matrix(c(0, 0, 1, 1, -1, -1), 3, byrow = TRUE), iterations = 3000, message = FALSE)))
# with the default optimize = TRUE, the chain starts at the optimum found from startValue
out = chk("Metropolis with startValue vector, optimize = FALSE", runMCMC(setup, sampler = "Metropolis", settings = list(startValue = c(1, 0.5), optimize = FALSE, iterations = 3000, message = FALSE)))
if(!is.null(out)) chk("Metropolis chain starts at startValue", stopifnot(all(getSample(out, start = 1)[1, ] == c(1, 0.5))))

saveLog("02_priorsAndSetup")
