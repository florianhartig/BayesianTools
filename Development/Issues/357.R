# Issue: #357 (DEzs: all internal chains at one point, no further movement). Comparison of possible fixes; results in 357.md.
# Run from the repository root:  Rscript Development/Issues/357.R <workers> <part> <n> [package]
#   With 'package', the installed version is tested as it is (it must contain the change); otherwise the variants are compared.
#   The library with the version to use is given in the environment variable BT_LIB (default: installed copy).
#   part "freq":    n seeds of the regression of the issue, 900 iterations; doubtful runs are continued for 15000 (50000 seeds: 23 min, 8 workers, Mac M5 Pro)
#   part "recover": n repetitions started from a collapsed state (60: 2 min)
#   part "blocks":  n seeds of the regression with one block per parameter (2000: 3 min)
#   part "steps":   steps that decrease the log posterior by more than 20 in 3000 iterations, n seeds of the regression (5000), variant 0 or 'package'
#   part "rate":    only with 'package': how often the rule acts for normal targets, n seeds (1000)
# Seeds: 1 to n. R 4.6.2; BayesianTools: installed version of master 80fa735; the variants are patched into mcmcDEzs.R of that commit.
#
# Variants (V):
#   0  master 80fa735              E  noise eps.add = 1e-6 * sd(initial Z) per parameter in every DE proposal
#   K  zUpdateFrequency = 10       G  gamma = 1 replaced by U(0.95, 1.05) per parameter
#   F  reject a copy of the state of another chain
#   R  if 5 random rows of Z are equal: jump sd(Z) * 10^U(-6, 0) * N(0, 1) instead of the DE jump
#   S  while all chains are at one point (in the current block): gamma * 10^U(-6, 0), except for gamma = 1  <- implemented
#   T  as S, but jump sd(Z) * 10^U(-6, 0) * N(0, 1)
#   A  as S, but noise 1e-6 * sd(initial Z) * N(0, 1) added if the jump is zero

library(parallel)
a <- commandArgs(TRUE); part <- a[2]; n <- as.integer(a[3]); package <- "package" %in% a

init <- function(package, lib){
  suppressMessages(if(nzchar(lib)) library(BayesianTools, lib.loc = lib) else library(BayesianTools))
  ns <- asNamespace("BayesianTools"); V <<- "package"; nTrig <<- 0
  if(package){ # count how often the rule acts
    rule <- ns$shrinkCollapsed; unlockBinding("shrinkCollapsed", ns)
    assign("shrinkCollapsed", function(gamma_par, ...){ g <- rule(gamma_par, ...); nTrig <<- nTrig + !identical(g, gamma_par); g }, ns)
  } else patchDEzs(ns)
  # regression of the issue; the setup is created before the seed is set
  x <<- -14.5:14.5
  ll <<- function(p) sum(dnorm(y, mean = p[1] + p[2] * x + p[3] * x^2, sd = p[4], log = TRUE))
  setup <<- createBayesianSetup(ll, lower = c(-5, -5, -5, 0.01), upper = c(5, 5, 5, 100))
  newData <<- function(k){ nTrig <<- 0; set.seed(k); y <<- x + x^2 + rnorm(30, sd = 10) }
  settings <<- function(it, ...) c(list(iterations = it, message = FALSE), if(V == "K") list(zUpdateFrequency = 10), list(...))
  NULL
}

patchDEzs <- function(ns){
  s <- system("git show 80fa735:BayesianTools/R/mcmcDEzs.R", intern = TRUE)
  put <- function(pattern, new, which = 1){ i <- grep(pattern, s, fixed = TRUE)[which]; s[i] <<- paste(new, collapse = "\n") } # which = 2: sequential code
  put("Npop <- nrow(X)", "Npop <- nrow(X); tol <- 1e-14 * apply(abs(rbind(X, Z)), 2, max); eps0 <- 1e-6 * apply(Z, 2, sd)")
  put("gamma_par = F1 # to be able", "if(runif(1) < pGamma1){ gamma_par = if(V == 'G') 1 + runif(Npar, -0.05, 0.05) else F1", 2)
  put("rr = sample.int(M, 2, replace = FALSE)", c(
    "idx <- Member[!disc[Member]]; one <- FALSE",
    "if(V %in% c('S', 'T', 'A')) one <- Npop > 1 && length(idx) > 0 && all(abs(t(X[, idx, drop = FALSE]) - X[i, idx]) <= tol[idx])",
    "nTrig <<- nTrig + one; isF1 <- identical(gamma_par, F1); r3 <- rr",
    "if(one && V == 'S' && !isF1) gamma_par <- gamma_par * 10^runif(1, -6, 0)",
    "rr = sample.int(M, 2, replace = FALSE)"), 2)
  put("x_prop <- roundDiscrete(x_prop, X[i,], which(disc))", c(
    "rw <- function() apply(Z[1:M, , drop = FALSE], 2, sd) * 10^runif(1, -6, 0) * rnorm(Npar)",
    "if(V == 'E') x_prop <- x_prop + eps0 * rnorm(Npar)",
    "if(V == 'R' && all(Z[c(rr[2], r3), ] == rep(Z[rr[1], ], each = 4))){ nTrig <<- nTrig + 1; x_prop <- X[i, ] + rw() }",
    "if(one && V == 'T' && !isF1) x_prop[idx] <- X[i, idx] + rw()[idx]",
    "if(one && V == 'A' && all(abs(x_prop[idx] - X[i, idx]) <= tol[idx])) x_prop[idx] <- x_prop[idx] + (eps0 * rnorm(Npar))[idx]",
    "x_prop <- roundDiscrete(x_prop, X[i,], which(disc))"))
  put("logfitness_x_prop <- FUN(x_prop, returnAll = T)", c("logfitness_x_prop <- FUN(x_prop, returnAll = T)",
    "if(V == 'F' && any(colSums(abs(t(X[-i, , drop = FALSE]) - x_prop) <= tol) == Npar)){ nTrig <<- nTrig + 1; logfitness_x_prop[1] <- -Inf }"), 2)
  unlockBinding("DEzs", ns)
  assign("DEzs", eval(parse(text = s), new.env(parent = ns)), ns)
}

freq <- function(k){
  newData(k); o <- runMCMC(setup, settings = settings(900)); trig <- nTrig
  ch <- simplify2array(lapply(o$chain, function(m) m[, 1:4])); g <- dim(ch)[1]
  same <- all(ch[g, , ] == ch[g, , 1])
  few <- nrow(unique(do.call(rbind, lapply(1:3, function(j) ch[(g - 99):g, , j])))) <= 4
  late <- NA # distinct vectors in the last 2500 generations of the continued run
  if(same || few) late <- nrow(unique(do.call(rbind, lapply(runMCMC(o, settings = settings(15000))$chain, function(m) tail(m[, 1:4], 2500)))))
  c(k, trig, same, few, late)
}

recover <- function(tk){ # correlated 3-d normal, scales 1e-6, 1, 1e6, prior without bounds; all chains and 'age' generations of Z at one point
  V <<- tk$V; nTrig <<- 0; sc <- c(1e-6, 1, 1e6); P <- solve(diag(0.2, 3) + 0.8)
  prior <- createPrior(density = function(p) sum(dnorm(p / sc, 0, 100, log = TRUE)), sampler = function(n = 1) t(t(matrix(rnorm(3 * n, 0, 20), n, 3)) * sc))
  bs <- createBayesianSetup(function(p){ u <- p / sc; -0.5 * sum(u * (P %*% u)) }, prior = prior)
  set.seed(tk$rep); point <- c(5, -4, 6) * sc
  o <- runMCMC(bs, "DEzs", settings(9000, startValue = matrix(point, 3, 3, byrow = TRUE), Z = rbind(prior$sampler(30), matrix(point, 3 * tk$age, 3, byrow = TRUE))))
  u <- t(t(o$chain[[1]][, 1:3]) / sc); hit <- which(rowSums(u * (u %*% P)) < 7.8)[1] # first generation of chain 1 inside the 95 % region
  data.frame(V = tk$V, age = tk$age, generations = if(is.na(hit)) Inf else hit)
}

blocks <- function(k){
  newData(k); o <- runMCMC(setup, settings = settings(6000, blockUpdate = list("user", groups = 1:4, groupStart = 50, groupIntervall = 1e6)))
  c(k, nTrig, min(apply(simplify2array(lapply(o$chain, function(m) tail(m[, 1:4], 1000))), 2, function(z) length(unique(c(z))))))
}

steps <- function(k){ newData(k); min(sapply(runMCMC(setup, settings = settings(3000))$chain, function(m) min(diff(m[, 5])))) }

rate <- function(k, d, parallel, chains){
  nTrig <<- 0; ll <- function(p) if(is.matrix(p)) rowSums(dnorm(p, log = TRUE)) else sum(dnorm(p, log = TRUE)); set.seed(k)
  runMCMC(createBayesianSetup(ll, lower = rep(-10, d), upper = rep(10, d), parallel = parallel), "DEzs", list(iterations = 6000, startValue = chains, message = FALSE))
  nTrig > 0
}

cl <- makeCluster(as.integer(a[1])); clusterExport(cl, c("patchDEzs", "freq", "recover", "blocks", "steps", "rate"))
invisible(clusterCall(cl, init, package, Sys.getenv("BT_LIB")))
setV <- function(v) invisible(clusterCall(cl, function(v){ V <<- v; NULL }, v))
if(part == "freq") for(v in if(package) "package" else c("0", "S", "R", "F", "G", "E", "K")){
  setV(v); r <- do.call(rbind, parLapplyLB(cl, 1:n, freq, chunk.size = 50))
  cat(v, "| rule acted:", sum(r[, 2] > 0), "| all chains equal at the end:", sum(r[, 3]), "| at most 4 states in 100 generations:", sum(r[, 4]), "| at most 4 states after continuing:", sum(r[, 5] <= 4, na.rm = TRUE), "\n")
}
if(part == "recover"){
  tk <- expand.grid(rep = 1:n, age = c(1, 50, 1000, 5000), V = if(package) "package" else c("0", "S", "R", "F", "G", "E", "K", "T", "A"), stringsAsFactors = FALSE)
  r <- do.call(rbind, parLapplyLB(cl, split(tk, seq_len(nrow(tk))), recover, chunk.size = 2))
  print(aggregate(generations ~ V + age, r, function(g) c(reached = mean(is.finite(g)), median = median(g))))
}
if(part == "blocks") for(v in if(package) "package" else c("0", "S", "T", "A")){
  setV(v); r <- do.call(rbind, parLapplyLB(cl, 1:n, blocks, chunk.size = 20))
  cat(v, "| rule acted:", sum(r[, 2] > 0), "| a parameter with at most 3 values in the last 1000 generations:", sum(r[, 3] <= 3), "\n")
}
if(part == "steps"){
  setV(if(package) "package" else "0"); r <- unlist(parLapplyLB(cl, 1:n, steps, chunk.size = 20))
  cat("runs with a step of the log posterior below -20:", sum(r < -20), "of", n, "| lowest:", min(r), "\n")
}
if(part == "rate"){
  for(d in c(1, 2, 3, 5)) for(parallel in list(FALSE, "external"))
    cat("d =", d, "parallel =", parallel, "| share of runs in which the rule acted:", mean(unlist(parLapplyLB(cl, 1:n, rate, d, parallel, 3))), "\n")
  cat("d = 3, 2 internal chains:", mean(unlist(parLapplyLB(cl, 1:n, rate, 3, FALSE, 2))), "\n")
}
stopCluster(cl)
