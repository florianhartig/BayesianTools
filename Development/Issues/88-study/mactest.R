# Issue #88 study: test before moving the main run to another computer (here: Mac Mini).
# Usage, from this folder: Rscript mactest.R <outdir> <workers> <set>
#   set = repro:  banana d = 5 and 50, bound d = 5; scenario iid1e3, replicate 1, all estimator groups. Run it twice with
#                 different worker counts on the new computer (results identical) and once on the old one (compare with
#                 mactest-compare.R: rounding differences, and other random draws where they change a discrete step).
#   set = timing: banana d = 100 and gauss d = 500, scenario ar1e5 (largest sample), groups fast, reject, mixture, flow;
#                 runs all four d = 500 jobs at once with >= 4 workers (up to about 55 GB; flow alone 25 GB), unlike run.R.
# Every job runs as in run.R (own R process, one thread, seeds from config.R, time limit), with its own truth cache in
# <outdir>, so the true updates are recomputed in each run. Also saved: the first draws of the test and fitting samples.
source("run.R") # defines runJob; the driver part does not run when sourced
args <- commandArgs(TRUE); outDir <- args[1]; workers <- as.integer(args[2]); set <- args[3]
dir.create(file.path(outDir, "truth"), recursive = TRUE, showWarnings = FALSE)
if(.Platform$OS.type != "windows") tools::psnice(value = 10)
lib <- c(normalizePath("lib"), .libPaths())
jobs <- switch(set,
  repro = expand.grid(group = names(groups), scenario = "iid1e3", rep = 1, shape = c("banana", "banana", "bound"), stringsAsFactors = FALSE),
  timing = expand.grid(group = c("fast", "reject", "mixture", "flow"), scenario = "ar1e5", rep = 1, shape = c("banana", "gauss"), stringsAsFactors = FALSE))
jobs$d <- if(set == "repro") rep(c(5, 50, 5), each = length(groups)) else rep(c(100, 500), each = 4)
jobs$id <- jobId(jobs$shape, jobs$d, jobs$scenario, jobs$rep, jobs$group)
jobs <- jobs[order(-jobs$d), ] # largest first

one <- function(i){
  j <- jobs[i, ]; t0 <- Sys.time()
  res <- tryCatch(callr::r(runJob, args = list(j$shape, j$d, j$scenario, j$rep, j$group, here, NULL,
                                               normalizePath(file.path(outDir, "truth", truthName(j$shape, j$d, j$rep)), mustWork = FALSE)),
                           libpath = lib, env = jobEnv(),
                           timeout = timeLimit[j$group]), error = function(e) resultRows(j$shape, j$d, j$scenario, j$rep, groups[[j$group]], conditionMessage(e)))
  res$tJob <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  saveRDS(res, file.path(outDir, paste0(j$id, ".rds")))
  j$id
}
cl <- parallel::makeCluster(workers)
parallel::clusterExport(cl, c("jobs", "runJob", "here", "lib", "outDir", "timeLimit", "groups", "resultRows", "updStats", "truthName", "jobEnv"))
invisible(parallel::parLapplyLB(cl, seq_len(nrow(jobs)), one)); parallel::stopCluster(cl)

# draws of the targets (same seeds as runJob), to compare the random number streams between computers
if(set == "repro"){ source("targets.R")
  draws <- lapply(split(jobs, paste(jobs$shape, jobs$d))[unique(paste(jobs$shape, jobs$d))], function(j){ j <- j[1, ]
    sb <- seedBase(j$shape, j$d, j$rep); set.seed(sb); target <- makeTarget(j$shape, j$d)
    set.seed(sb + 1); Xtest <- target$g(latentDraws(2e4, target$m))
    set.seed(sb + 10 + match(j$scenario, scenarios)); x <- target$g(latentDraws(1e3, target$m))
    list(Xtest = Xtest[1:200, ], x = x[1:200, ], meanTest = colMeans(Xtest), meanX = colMeans(x)) })
  saveRDS(draws, file.path(outDir, "draws.rds")) }
writeLines(c(capture.output(callr::r(function(){ for(p in c("BayesianTools", "mvtnorm", "torch", "rvinecopulib", "posterior")) library(p, character.only = TRUE)
  sessionInfo() }, libpath = lib)), paste("workers:", workers)), file.path(outDir, "sessionInfo.txt"))
