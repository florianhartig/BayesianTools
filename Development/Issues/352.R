# Issue: #352 (DREAM, DREAMzs: difference pairs share chains). Efficiency of the pair selection; results in 357.md.
# Run from the repository root:  Rscript Development/Issues/352.R <workers> <n> [package]   (n = 200 repetitions: 12 min, 8 workers, Mac M5 Pro)
# With 'package', DREAM of the installed version is tested as it is; library in BT_LIB (default: installed copy).
# Target: normal with variances 1 and correlations 0.5 in d dimensions; 20000 iterations, first third discarded.
# Seeds: 1000 * d + repetition. R 4.6.2; BayesianTools: installed version of master 80fa735; the variant "distinct" is patched into the samplers of that commit.
# The configuration with DEpairs = 1 includes the jump direction error fixed with #352, for d > 1.

library(parallel)
a <- commandArgs(TRUE); reps <- as.integer(a[2]); package <- "package" %in% a

init <- function(package, lib){
  suppressMessages(if(nzchar(lib)) library(BayesianTools, lib.loc = lib) else library(BayesianTools)); if(package) return(NULL)
  ns <- asNamespace("BayesianTools")
  for(f in c("DREAM", "DREAMzs")){
    s <- system(sprintf("git show 80fa735:BayesianTools/R/mcmc%s.R", f), intern = TRUE)
    all <- if(f == "DREAM") "(1:Npop)[-i]" else "1:M"
    for(i in grep("# Get indices of parameters that are updated", s)) s[i] <- paste0("if(distinct){ rr <- sample(", all, ", 2 * settings$DEpairs); selectedChains1 <- rr[1:settings$DEpairs]; selectedChains2 <- rr[-(1:settings$DEpairs)] }",
      if(f == "DREAM") "\nzero <<- c(zero, all(tabulate(selectedChains1, Npop) == tabulate(selectedChains2, Npop)))")
    unlockBinding(f, ns); assign(f, eval(parse(text = s), new.env(parent = ns)), ns)
  }
}

one <- function(tk){
  d <- tk$d; distinct <<- tk$distinct; zero <<- NULL; P <- solve(diag(0.5, d) + 0.5)
  bs <- createBayesianSetup(function(x) -0.5 * sum(x * (P %*% x)), lower = rep(-10, d), upper = rep(10, d)); set.seed(tk$rep + 1000 * d)
  o <- runMCMC(bs, tk$sampler, c(list(iterations = 20000, message = FALSE), tk$set))
  z <- unlist(lapply(o$chain, function(m) m[-(1:(nrow(m) %/% 3)), 1]))
  c(1e4 * mean(z)^2, 1e4 * (mean(z^2) - 1)^2, if(length(zero)) mean(zero) else NA)
}

cl <- makeCluster(as.integer(a[1])); invisible(clusterCall(cl, init, package, Sys.getenv("BT_LIB")))
for(d in c(1, 2, 3, 5, 10)) for(cf in if(package) list(list("DREAM", NA)) else c(list(list("DREAM", FALSE), list("DREAM", TRUE, list(startValue = max(5, 2 * d)))),
    if(d < 3) list(list("DREAM", TRUE, list(DEpairs = 1))), list(list("DREAMzs", FALSE), list("DREAMzs", TRUE)))){
  set <- if(length(cf) > 2) cf[[3]] else list()
  r <- do.call(rbind, parLapplyLB(cl, lapply(1:reps, function(k) list(sampler = cf[[1]], distinct = cf[[2]], set = set, d = d, rep = k)), one))
  cat(sprintf("d = %2d %-7s %-11s %-14s mse mean %5.1f (se %.1f) | mse var %5.1f (se %.1f) | zero jumps %.3f\n", d, cf[[1]], if(package) "package" else if(cf[[2]]) "distinct" else "overlapping",
    paste(names(set), unlist(set), collapse = " "), mean(r[, 1]), sd(r[, 1]) / sqrt(reps), mean(r[, 2]), sd(r[, 2]) / sqrt(reps), mean(r[, 3])))
}
stopCluster(cl)
