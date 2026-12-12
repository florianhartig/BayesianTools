# User-perspective test 3: typical user mistakes; for each call, check that the error, warning or
# message tells the user what went wrong and what to do (read the E:, W: and M: lines of the output)
source("Development/UserTests/helper.R")
set.seed(3)

n = 50; x = runif(n, -2, 2); y = 1 + 0.5 * x + rnorm(n)
ll = function(par) sum(dnorm(y, par[1] + par[2] * x, sd = 1, log = TRUE))
setup = createBayesianSetup(ll, lower = c(-10, -10), upper = c(10, 10))
st = list(iterations = 3000, message = FALSE)

# setup
chk("no prior and no lower / upper", createBayesianSetup(ll), expect = "error")
chk("lower larger than upper", createBayesianSetup(ll, lower = c(10, -10), upper = c(-10, 10)), expect = "error")
chk("lower and upper of different length (upper is recycled)", createBayesianSetup(ll, lower = c(-10, -10), upper = 10))
chk("names of wrong length", runMCMC(createBayesianSetup(ll, lower = c(-10, -10), upper = c(10, 10), names = "a"), settings = st), expect = "error")
# an error in the likelihood is caught, reported as a message and the value set to -Inf
chk("likelihood with an error", runMCMC(createBayesianSetup(function(p) stop("model crashed"), lower = c(-10, -10), upper = c(10, 10)), settings = st))
chk("likelihood returning a vector", runMCMC(createBayesianSetup(function(p) dnorm(y, p[1], log = TRUE), lower = c(-10, -10), upper = c(10, 10)), settings = st), expect = "error")
chk("likelihood returning NA at some parameters",
    runMCMC(createBayesianSetup(function(p) if(p[1] > 2) NA else ll(p), lower = c(-10, -10), upper = c(10, 10)), settings = st))
# known problems (0.2.1): the run does not stop if the likelihood is never finite; the error for a likelihood
# returning a vector, for nrChains = 0 and for settings given as a vector does not name the problem;
# Metropolis prints an error from nearPD for a start value outside the prior; prior constructors accept invalid values
chk("likelihood returning NaN everywhere", runMCMC(createBayesianSetup(function(p) NaN, lower = c(-10, -10), upper = c(10, 10)), settings = st), expect = "error")
chk("likelihood returning a positive density (not log)", runMCMC(createBayesianSetup(function(p) exp(ll(p)), lower = c(-10, -10), upper = c(10, 10)), settings = st))

# runMCMC arguments
chk("unknown sampler name", runMCMC(setup, sampler = "Metropolos", settings = st), expect = "error")
chk("misspelled setting (iteration)", runMCMC(setup, settings = list(iteration = 3000, message = FALSE)))
chk("startValue outside the prior", runMCMC(setup, sampler = "Metropolis", settings = c(st, list(startValue = c(20, 0)))), expect = "error")
chk("startValue of wrong length", runMCMC(setup, sampler = "Metropolis", settings = c(st, list(startValue = c(1, 2, 3)))), expect = "error")
chk("burnin larger than iterations", runMCMC(setup, settings = list(iterations = 1000, burnin = 2000, message = FALSE)), expect = "error")
chk("very few iterations (100)", runMCMC(setup, settings = list(iterations = 100, message = FALSE)))
chk("nrChains = 0", runMCMC(setup, settings = list(nrChains = 0, message = FALSE)), expect = "error")
chk("settings as a vector instead of a list", runMCMC(setup, settings = c(iterations = 3000)), expect = "error")
chk("model function instead of BayesianSetup", runMCMC(ll, settings = st), expect = "error")

# functions on the output
out1 = runMCMC(setup, settings = st)
chk("gelmanDiagnostics on a single DEzs run (3 internal chains)", gelmanDiagnostics(out1))
outM = runMCMC(setup, sampler = "Metropolis", settings = st)
chk("gelmanDiagnostics on a single Metropolis chain", gelmanDiagnostics(outM), expect = "error")
chk("getSample with start beyond the chain", getSample(out1, start = 1e6), expect = "error")
chk("getSample with numSamples larger than the sample", nrow(getSample(out1, numSamples = 1e6)))
chk("getSample with whichParameters out of range", getSample(out1, whichParameters = 5), expect = "error")
chk("WAIC with a likelihood without sum argument", WAIC(out1), expect = "error")
chk("marginalLikelihood with unknown method", marginalLikelihood(out1, method = "foo"), expect = "error")
chk("summary on very short run", summary(runMCMC(setup, settings = list(iterations = 30, message = FALSE))), show = TRUE)
out1d = runMCMC(createBayesianSetup(function(p) dnorm(p, log = TRUE), lower = -5, upper = 5), settings = st)
chk("plot of a run with 1 parameter", plot(out1d), png = "03_plot1d")
chk("marginalPlot of a run with 1 parameter", marginalPlot(out1d), png = "03_marginalPlot1d")
chk("correlationPlot of a run with 1 parameter", correlationPlot(out1d), expect = "error")

# priors
chk("createBetaPrior with negative shape", createBetaPrior(a = -1, b = 2), expect = "error")
chk("createUniformPrior with lower = upper", createUniformPrior(lower = 1, upper = 1), expect = "error")
chk("createTruncatedNormalPrior with sd = 0", createTruncatedNormalPrior(mean = 0, sd = 0, lower = -1, upper = 1), expect = "error")

# plotTimeSeries helpers
chk("plotTimeSeries with observed of wrong length", plotTimeSeries(observed = 1:10, predicted = 1:5), expect = "error")

saveLog("03_userMistakes")
