# Issues: #292 (likelihood of parameter matrices), #293 (createBetaPrior, checkStart).
# Run from Development/Issues: BT_LIB=<lib> Rscript 293.R (writes to output/, not committed).
# Review of the exported functions except the samplers; results of all scripts of this
# review (104, 293-297) are summarised in Development/Validation/README.md.
# Purpose: correctness checks of createBayesianSetup, createPrior and helpers,
#          createLikelihood (incl. parallel options), createPosterior, checkStart.
# Seed: 1 (set below). Expected run time: < 1 min (starts a 2-core cluster).
# Package: BayesianTools 0.1.9, master ffa631c,
#          loaded from a local library given by env var BT_LIB (default: installed).
# R and package versions: see sessionInfo() at the end.

dir.create("output", showWarnings = FALSE)
lib <- Sys.getenv("BT_LIB", unset = NA)
if (is.na(lib)) library(BayesianTools) else library(BayesianTools, lib.loc = lib)
set.seed(1)

res <- list()
chk <- function(name, expr) {
  out <- tryCatch(expr, error = function(e) paste("ERROR:", conditionMessage(e)),
                  warning = function(w) paste("WARNING:", conditionMessage(w)))
  cat("\n---", name, "---\n"); print(out); res[[name]] <<- out
  invisible(out)
}

## 1. Prior samplers and densities -------------------------------------------
pu <- createUniformPrior(lower = 0, upper = 2)
chk("uniform 1par sampler()", pu$sampler())
chk("uniform 1par sampler(1) dim", dim(pu$sampler(1)))
chk("uniform 1par sampler(5) dim", dim(pu$sampler(5)))
chk("uniform 1par density vector", pu$density(1))
chk("uniform 1par density matrix", pu$density(matrix(c(0.5, 1, 3), ncol = 1)))
pu3 <- createUniformPrior(lower = c(0, 0, 0), upper = c(1, 2, 4))
chk("uniform 3par density = -log(8)", c(pu3$density(c(.5, .5, .5)), -log(8)))
chk("uniform 3par sampler(1) dim", dim(pu3$sampler(1)))

# Beta prior on [lower, upper] != [0,1]: is the density normalised?
pb <- createBetaPrior(a = 2, b = 3, lower = 0, upper = 10)
xs <- seq(0, 10, length.out = 200001)
integral <- sum(exp(sapply(xs[-c(1, length(xs))], pb$density))) * diff(xs)[1]
chk("beta prior on [0,10]: integral of exp(density) (should be 1)", integral)
chk("beta prior on [0,10]: missing log Jacobian -log(10)", log(integral))
# check with a 'lower > upper' first element only
chk("beta prior wrong bounds partially", tryCatch({createBetaPrior(2, 3, lower = c(0, 5), upper = c(1, 4)); "no error"}, error = function(e) conditionMessage(e)))

# truncated normal: normalised?
ptn <- createTruncatedNormalPrior(mean = 0, sd = 1, lower = -1, upper = 3)
xs2 <- seq(-1, 3, length.out = 100001)
chk("truncnorm integral (should be 1)", sum(exp(sapply(xs2[-c(1, length(xs2))], ptn$density))) * diff(xs2)[1])

# createPrior without lower/upper: print method
pnob <- createPrior(density = function(x) sum(dnorm(x, log = TRUE)), sampler = function(n = 1) rnorm(2))
chk("print.prior without bounds", capture.output(print(pnob)))
chk("print.prior with only upper", capture.output(print(createPrior(density = function(x) 0, sampler = function() runif(2), upper = c(1, 1)))))

# checkStart with a vector start value outside the prior
chk("checkStart vector outside prior (expect warning)", pu3$checkStart(c(5, 5, 5)))
chk("checkStart matrix outside prior (expect warning)", pu3$checkStart(matrix(c(5, 5, 5), nrow = 1)))

# density returning NA
pna <- createPrior(density = function(x) NA_real_, lower = 0, upper = 1)
chk("prior density returning NA", pna$density(0.5))

# createPriorDensity with 1 parameter
s1 <- runMCMC(createBayesianSetup(function(x) dnorm(x, log = TRUE), lower = -5, upper = 5),
              settings = list(iterations = 2000, message = FALSE), sampler = "Metropolis")
chk("createPriorDensity 1 par", {pd <- createPriorDensity(s1); c(pd$sampler(), pd$density(0))})
s2 <- runMCMC(createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = c(-5, -5), upper = c(5, 5)),
              settings = list(iterations = 3000, message = FALSE), sampler = "Metropolis")
chk("createPriorDensity 2 par sampler(1)/density", {pd2 <- createPriorDensity(s2); list(pd2$sampler(), pd2$density(c(0, 0)), dim(pd2$sampler(3)))})

## 2. Setup names, best, lower, upper ----------------------------------------
ll2 <- function(x) sum(dnorm(x, log = TRUE))
bs <- createBayesianSetup(ll2, lower = c(-1, -1), upper = c(1, 1))
chk("default names", bs$names)
chk("default best", bs$info$priorBest)
bs_n <- createBayesianSetup(ll2, prior = createUniformPrior(c(-1, -1), c(1, 1), best = c(0.2, 0.3)), names = c("a", "b"))
chk("names + best from prior", list(bs_n$names, bs_n$info$priorBest, bs_n$prior$best))
chk("print BayesianSetup", capture.output(print(bs_n)))
chk("prior function + lower/upper", {
  b <- createBayesianSetup(ll2, prior = function(x) sum(dnorm(x, log = TRUE)), lower = c(-3, -3), upper = c(3, 3)); b$prior$density(c(0, 0))})

## 3. Posterior: vector vs matrix, returnAll ---------------------------------
X <- rbind(c(0, 0), c(0.5, -0.5), c(2, 0)) # 3rd row outside prior
chk("posterior vector vs matrix",
    rbind(vector = c(bs$posterior$density(X[1, ]), bs$posterior$density(X[2, ]), bs$posterior$density(X[3, ])),
          matrix = bs$posterior$density(X)))
chk("returnAll vector (outside prior)", bs$posterior$density(X[3, ], returnAll = TRUE))
chk("returnAll matrix (outside prior row 3)", bs$posterior$density(X, returnAll = TRUE))
# exactly one feasible row with 2 parameters
chk("matrix with exactly one feasible row", bs$posterior$density(X[c(1, 3), ], returnAll = TRUE))

# 1-parameter setup
bs1 <- createBayesianSetup(function(x) dnorm(x, log = TRUE), lower = -2, upper = 2)
chk("1 par matrix density", bs1$posterior$density(matrix(c(0, 1, 3), ncol = 1)))
chk("1 par numPars / names", list(bs1$numPars, bs1$names))

## 4. Error handling: vector vs matrix --------------------------------------
llErr <- function(x) if (x[1] > 0.5) stop("boom") else sum(dnorm(x, log = TRUE))
bsE <- createBayesianSetup(llErr, lower = c(-1, -1), upper = c(1, 1))
chk("likelihood error, vector input (caught -> -Inf)", suppressMessages(bsE$posterior$density(c(0.9, 0))))
chk("likelihood error, matrix input", suppressMessages(bsE$posterior$density(rbind(c(0, 0), c(0.9, 0)))))
llNaN <- function(x) if (x[1] > 0.5) NaN else sum(dnorm(x, log = TRUE))
bsN <- createBayesianSetup(llNaN, lower = c(-1, -1), upper = c(1, 1))
chk("likelihood NaN, vector input", suppressMessages(bsN$posterior$density(c(0.9, 0))))
chk("likelihood NaN, matrix input", suppressMessages(bsN$posterior$density(rbind(c(0, 0), c(0.9, 0)))))

## 5. createLikelihood defaults (catchDuplicates = TRUE) ---------------------
lk <- createLikelihood(ll2)  # default catchDuplicates = T, parallel = F
chk("createLikelihood default, matrix with duplicates", lk$density(rbind(c(0, 0), c(0, 0), c(1, 1))))
chk("createLikelihood default, matrix all rows identical", lk$density(rbind(c(0, 0), c(0, 0))))
chk("createLikelihood default, matrix 1 row", lk$density(rbind(c(0, 0))))
chk("reference values", c(ll2(c(0, 0)), ll2(c(1, 1))))

## 6. Parallel options ------------------------------------------------------
bsP <- createBayesianSetup(ll2, lower = c(-1, -1), upper = c(1, 1), parallel = 2,
                           parallelOptions = list(variables = "ll2", packages = list("BayesianTools"), dlls = NULL))
chk("parallel = 2: matrix density", bsP$posterior$density(X))
chk("parallel = 2: vector density", bsP$posterior$density(X[1, ]))
chk("parallel = 2: number of workers", length(bsP$likelihood$cl))
stopParallel(bsP)

llExt <- function(x) { if (!is.matrix(x)) stop("external likelihood got non-matrix input"); apply(x, 1, ll2) }
bsX <- createBayesianSetup(llExt, lower = c(-1, -1), upper = c(1, 1), parallel = "external")
chk("external: matrix density", bsX$posterior$density(X))
chk("external: matrix with one feasible row", suppressMessages(bsX$posterior$density(X[c(1, 3), ])))
chk("external: vector density", suppressMessages(bsX$posterior$density(X[1, ])))
# external likelihood with 1 parameter
llExt1 <- function(x) { if (!is.matrix(x)) stop("non-matrix"); dnorm(x[, 1], log = TRUE) }
bsX1 <- createBayesianSetup(llExt1, lower = -2, upper = 2, parallel = "external")
chk("external 1 par: matrix", bsX1$posterior$density(matrix(c(0, 1, 3), ncol = 1)))

# parallel = 1 (numeric): how many cores?
chk("parallel = 1 is.numeric branch -> parallel == T is TRUE", 1 == TRUE)

## 7. likelihoodAR1 vs. exact multivariate normal ----------------------------
n <- 50; a <- 0.6; sdv <- 0.8
res_ar <- as.numeric(arima.sim(list(ar = a), n = n, sd = sdv))
Sig <- sdv^2 / (1 - a^2) * a^abs(outer(1:n, 1:n, "-"))
chk("likelihoodAR1 vs dmvnorm", c(BT = likelihoodAR1(predicted = res_ar, observed = rep(0, n), sd = sdv, a = a),
                                 exact = mvtnorm::dmvnorm(res_ar, sigma = Sig, log = TRUE)))
chk("likelihoodIidNormal NA handling", likelihoodIidNormal(c(1, 2, 3), c(1, NA, 3), 1) - 2 * dnorm(0, log = TRUE))

saveRDS(res, file.path("output", "293_results.rds"))
sessionInfo()
