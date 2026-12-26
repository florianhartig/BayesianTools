# Issue #284: checkpoint file for runMCMC()
# Purpose: numbers in 284.md. (1) Is a run in chunks (continued with runMCMC(out)) the same as one long run?
#          (2) Is a run resumed exactly after R was killed? (3) Time and file size of one save
# Run: Rscript Development/Issues/284.R from the repository root; library with BayesianTools in BT_LIB (about 3 minutes, 10 R processes)
# Seeds: 1 to 3 in the code; R 4.6.2, BayesianTools 0.2.0.9000 (master a086662 + checkpoint argument)

lib <- Sys.getenv("BT_LIB", NA) # also used by the child processes
library(BayesianTools, lib.loc = if(!is.na(lib)) lib)
ll <- function(x) sum(dnorm(x, 0:2, 1, log = TRUE))
bs <- createBayesianSetup(ll, lower = rep(-10, 3), upper = rep(10, 3))
chain <- function(o) unname(do.call(rbind, lapply(if(is.list(o$chain)) o$chain else list(o$chain), as.matrix)))

## child process for part 2: starts (setup) or continues a run and kills R at the given likelihood call; saves at every iteration
a <- commandArgs(TRUE)
if(length(a)){
  calls <- 0
  llKill <- function(x){ calls <<- calls + 1; if(calls == as.numeric(a[3])) tools::pskill(Sys.getpid(), 9); ll(x) }
  settings <- if(a[1] == "SMC") list(initialParticles = 100, message = FALSE) else list(iterations = 600, burnin = 90, thin = 3, nrChains = 2, message = FALSE)
  set.seed(3)
  out <- if(file.exists(a[2])) runMCMC(a[2]) else
    runMCMC(createBayesianSetup(llKill, lower = rep(-10, 3), upper = rep(10, 3)), a[1], settings, checkpoint = if(a[2] != "none") list(file = a[2], interval = 0))
  saveRDS(list(getSample(out, start = 1), runif(1)), a[4])
  quit()
}

## 1: 5 chunks of 1800 iterations and one run of 9000, same seed
samplers <- setdiff(getPossibleSamplerTypes()$BTname, "SMC")
for(thin in c(1, 7)) for(s in samplers){
  set.seed(1); one <- runMCMC(bs, s, list(iterations = 9000, thin = thin, message = FALSE))
  set.seed(1); chunks <- runMCMC(bs, s, list(iterations = 1800, thin = thin, message = FALSE))
  for(i in 2:5) chunks <- runMCMC(chunks)
  cat("thin", thin, s, "chunks identical to one run:", isTRUE(all.equal(chain(one), chain(chunks))), "\n")
}

## 2: R is killed twice (at likelihood call 350, and 100 calls later) and the run is continued; samplers in parallel
script <- "Development/Issues/284.R"
child <- function(...) system2(file.path(R.home("bin"), "Rscript"), c(shQuote(script), ...), stdout = FALSE, stderr = FALSE)
killTwice <- function(s){
  f <- tempfile(); full <- tempfile(); resumed <- tempfile()
  child(s, "none", Inf, shQuote(full))
  child(s, shQuote(f), 350, shQuote(resumed)); child(s, shQuote(f), 100, shQuote(resumed))
  stopifnot(!file.exists(resumed)) # R was killed
  child(s, shQuote(f), Inf, shQuote(resumed))
  identical(readRDS(full), readRDS(resumed))
}
cl <- parallel::makeCluster(10)
parallel::clusterExport(cl, c("script", "child"))
result <- parallel::parSapplyLB(cl, c(samplers, "SMC"), killTwice)
parallel::stopCluster(cl)
cat(paste(names(result), "killed twice and continued, identical to the uninterrupted run:", result, "\n"), sep = "")

## 3: time and size of one save, with the whole chain of 1e5 and 1e6 iterations allocated
for(n in c(1e5, 1e6)) for(p in c(3, 10)) for(s in c("Metropolis", "DEzs")){
  bs <- createBayesianSetup(function(x) sum(dnorm(x, log = TRUE)), lower = rep(-10, p), upper = rep(10, p))
  f <- tempfile()
  bs$prior$density <- local({ density <- bs$prior$density; function(x) if(file.exists(f)) stop("saved") else density(x) })
  bs$posterior <- createPosterior(bs$prior, bs$likelihood)
  settings <- list(iterations = n, message = FALSE)
  if(s == "Metropolis") settings$optimize <- FALSE
  try(runMCMC(bs, s, settings, checkpoint = f), silent = TRUE) # stops after the first save
  t <- system.time({ x <- readRDS(f); saveRDS(x, f, compress = FALSE); readRDS(f) })[[3]]
  cat(format(n), "iterations,", p, "parameters,", s, ": file", round(file.size(f) / 1e6, 1), "MB, save and check about", round(t, 2), "s\n")
  unlink(f)
}
