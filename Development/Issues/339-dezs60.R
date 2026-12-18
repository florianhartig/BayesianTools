# Issue: #339. Follow-up to 339.R: 60 further replicates of DEzs with the setting discrete on
# case A (issue example), with the default pSnooker = 0.1 and with pSnooker = 0, to check the
# deviation of p4 seen in 339.R. Seeds 101:160 (set.seed(seed) before each run). Prints the mean frequencies and z = (mean - truth) / se.
# Run from the repository root: Rscript Development/Issues/339-dezs60.R (~15 min, 6 worker processes)
# R 4.6.2; BayesianTools: master fee221b plus the #339 change, loaded with devtools::load_all("BayesianTools").

library(parallel); cl <- makeCluster(6)
invisible(clusterEvalQ(cl, {suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE))
  w <- c(0.1, 0.2, 0.3, 0.4)
  prior <- createPrior(density = function(p) dunif(p[1], -10, 10, log = TRUE) + log(p[2] %in% 1:4),
     sampler = function(n = 1) cbind(runif(n, -10, 10), sample.int(4, n, replace = TRUE)), lower = c(-10, 1), upper = c(10, 4))
  bs <- createBayesianSetup(function(p) dnorm(p[1], 1, 1, log = TRUE) + log(w[p[2]]), prior = prior); NULL}))
for(ps in c(0.1, 0)){
 r <- parSapply(cl, 101:160, function(seed, ps){ set.seed(seed)
   x <- getSample(runMCMC(bs, "DEzs", settings = list(iterations = 30000, burnin = 3000, discrete = 2, pSnooker = ps, message = FALSE)), start = 1)
   prop.table(table(factor(x[, 2], levels = 1:4)))}, ps = ps)
 m <- rowMeans(r); se <- apply(r, 1, sd)/sqrt(ncol(r))
 cat("pSnooker", ps, "mean", round(m, 4), " z", round((m - c(.1,.2,.3,.4))/se, 2), "\n")}
stopCluster(cl)
