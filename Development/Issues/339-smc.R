# #339: smcSampler(mutate.method = "DE") with and without the setting discrete (numbers in 339.md)
# Run from the repository root: Rscript Development/Issues/339-smc.R (about 2 minutes). R 4.6.2; BayesianTools: master 928a957 plus the #339 change, loaded with devtools::load_all("BayesianTools"). Seeds 1 to 3.

suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE))
w <- c(0.1, 0.2, 0.3, 0.4)
bs <- createBayesianSetup(function(p) dnorm(p[1], 1, 1, log = TRUE) + log(w[p[2]]),
  prior = createPrior(density = function(p) dunif(p[1], -10, 10, log = TRUE) + log(p[2] %in% 1:4),
    sampler = function(n = 1) cbind(runif(n, -10, 10), sample.int(4, n, replace = TRUE)), lower = c(-10, 1), upper = c(10, 4)))
# k ~ Poisson(5) on 0:30, y | k: N(k, 0.3) -> strongly dependent
bs2 <- createBayesianSetup(function(p) dnorm(p[1], p[2], 0.3, log = TRUE) + dpois(p[2], 5, log = TRUE),
  prior = createPrior(density = function(p) dunif(p[1], -5, 40, log = TRUE) + log(p[2] %in% 0:30),
    sampler = function(n = 1) cbind(runif(n, -5, 40), sample(0:30, n, replace = TRUE)), lower = c(-5, 0), upper = c(40, 30)))
for(d in list(NULL, 2)) for(sd in 1:3){
  set.seed(sd)
  x <- suppressWarnings(getSample(runMCMC(bs, "SMC", settings = list(initialParticles = 500, discrete = d, message = FALSE))))
  x2 <- suppressWarnings(getSample(runMCMC(bs2, "SMC", settings = list(initialParticles = 500, discrete = d, message = FALSE))))
  cat("discrete", if(is.null(d)) "NULL" else d, "seed", sd, ":", round(prop.table(table(factor(x[,2], levels = 1:4))), 3),
      "| dep: mean", round(mean(x2[,2]), 2), "var", round(var(x2[,2]), 2), "unique k", length(unique(x2[,2])), "\n")
}
