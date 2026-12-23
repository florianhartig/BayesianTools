# Issue #88 density estimator study: main run for the synthetic targets (see plan.md and README.md).
# Design, seeds and time limits: config.R. Package versions and the git commit of each run: results/<mode>/sessionInfo.txt.
#
# Usage, from this folder: Rscript run.R [workers] [pilot]   (default 6 workers)
# Each job (configuration x scenario x replicate x estimator group) runs in its own R process (callr) with a time
# limit and writes results/<mode>/raw/<job>.rds when it ends; finished jobs are skipped on a restart.

here <- normalizePath(".")
source("config.R")

# ---------------------------------------------------------------- one job
runJob <- function(shape, d, scenario, rep, group, here, ckpt = NULL, truthFile = NULL){
  setwd(here)
  source("config.R"); source("targets.R"); source("estimators.R")
  if(group == "flow") library(torch) # loading torch uses random numbers: before set.seed()
  sb <- seedBase(shape, d, rep)

  set.seed(sb); target <- makeTarget(shape, d)

  # held-out draws of p for the KL; nTruth draws of p (in chunks) for the true update, which depends only on
  # (shape, d, rep) and is therefore computed once and shared by the jobs through truthFile
  set.seed(sb + 1)
  Xtest <- target$g(latentDraws(2e4, target$m)); lpTest <- target$logp(Xtest)
  logL <- function(u, X){ M <- X %*% t(u$A); colSums(dnorm(t(M), u$y, u$sig, log = TRUE)) }
  if(!is.null(truthFile) && file.exists(truthFile)) updates <- readRDS(truthFile) else {
    Xp <- target$g(latentDraws(1e5, target$m))
    sdP <- apply(Xp, 2, sd)
    updates <- lapply(list(moderate = c(k = min(d, 5), c = 1 / sqrt(3)), strong = c(k = 1, c = 1 / sqrt(99))), function(u){
      A <- matrix(rnorm(u["k"] * d), u["k"]) / rep(sdP, each = u["k"]) # each parameter contributes on its own scale
      P <- Xp %*% t(A); sig <- u["c"] * apply(P, 2, sd)
      thetaStar <- target$g(latentDraws(1, target$m))
      list(A = A, sig = sig, y = as.vector(A %*% t(thetaStar)) + sig * rnorm(u["k"]))
    })
    acc <- lapply(updates, function(u) isAccumulator(colMeans(Xp)))
    for(i in seq_len(nTruth / 1e5)){
      if(i > 1) Xp <- target$g(latentDraws(1e5, target$m))
      for(nm in names(updates)) acc[[nm]]$add(Xp, logL(updates[[nm]], Xp))
    }
    rm(Xp)
    for(nm in names(updates)) updates[[nm]]$truth <- acc[[nm]]$result()
    if(!is.null(truthFile)){ tmp <- sprintf("%s.%d.tmp", truthFile, Sys.getpid()); saveRDS(updates, tmp); file.rename(tmp, truthFile) }
  }

  # sample
  set.seed(sb + 10 + match(scenario, scenarios))
  x <- switch(scenario,
    iid1e3 = target$g(latentDraws(1e3, target$m)),
    iid1e4 = target$g(latentDraws(1e4, target$m)),
    ar1e5 = target$g(latentDraws(1e5, target$m, rhoForESS(1e5, 1e3))),
    ar1e5thin = { set.seed(sb + 10 + match("ar1e5", scenarios)); target$g(latentDraws(1e5, target$m, rhoForESS(1e5, 1e3)))[seq(100, 1e5, 100), ] })

  out <- lapply(groups[[group]], function(est){
    set.seed(sb + 100 + match(est, names(estimators)))
    res <- resultRows(shape, d, scenario, rep, est)
    xFit <- x
    if(est == "vine" && d >= vineMaxD && nrow(x) > vineMaxN) xFit <- x[round(seq(nrow(x) / vineMaxN, nrow(x), length.out = vineMaxN)), ]
    res$n <- nrow(xFit)
    t0 <- proc.time()[3]
    fit <- tryCatch(if(est == "flow") fitFlow(xFit, target$lower, target$upper, ckpt = ckpt) else estimators[[est]](xFit, target$lower, target$upper),
                    error = function(e) e)
    res$tFit <- proc.time()[3] - t0
    if(inherits(fit, "error")){ res$error <- conditionMessage(fit); return(res) }
    res$info <- fit$info
    tryCatch({
      t0 <- proc.time()[3]; lq <- fit$logq(Xtest); res$tEval1000 <- (proc.time()[3] - t0) / nrow(Xtest) * 1000
      lq[is.nan(lq)] <- -Inf
      res$kl <- mean(lpTest - lq); res$klFinite <- mean((lpTest - lq)[is.finite(lq)]); res$nonFinite <- mean(!is.finite(lq))
      t0 <- proc.time()[3]; Xq <- fit$r(1e5); res$tSample <- proc.time()[3] - t0
      Xq <- Xq[rowSums(!is.finite(Xq)) == 0, , drop = FALSE]
      lqq <- fit$logq(Xq[1:min(1e4, nrow(Xq)), , drop = FALSE])
      res$qNonFinite <- mean(!is.finite(lqq)) # draws of q at which q itself is 0: a defect of the estimator
      lw <- target$logp(Xq[1:min(1e4, nrow(Xq)), , drop = FALSE]) - lqq
      lw[is.nan(lw) | lw == -Inf] <- min(lw[is.finite(lw)], 0) - 700 # draws of q outside the support of p: weight 0
      res$khat <- if(any(lw == Inf)) Inf else posterior::pareto_khat(lw, tail = "right", r_eff = 1, are_log_weights = TRUE)
      for(nm in names(updates)){
        u <- updates[[nm]]; mq <- isMoments(Xq, logL(u, Xq)); mp <- u$truth
        z <- (mq$mean - mp$mean) / mp$sd
        res[paste0(nm, updStats)] <-
          list(mq$logZ - mp$logZ, sqrt(mean(z^2)), max(abs(z)), sqrt(mean(log(mq$sd / mp$sd)^2)), max(abs(log(mq$sd / mp$sd))), mp$ess, mq$ess)
      }
    }, error = function(e) res$error <<- paste("evaluation:", conditionMessage(e)))
    res
  })
  do.call(rbind, out)
}

# ---------------------------------------------------------------- driver
# Crash safety: every job writes one result file when it ends (temporary name, then renamed); a restart skips
# finished jobs and deletes partial files; flows resume from their checkpoints; one runner per mode (lock file with
# PID and process start time, so that a reused PID is not mistaken for a runner). Errors and time-outs are stored as
# results; a job process that dies without a result (killed, out of memory) is retried once, and at the next start.
# Workers default to MACJOB_CORES (Mac compute jobs), else 6; jobs start only while their memory estimates fit memBudget;
# driver.log gives the peak memory of each job (sampled every 5 s on Windows, else 2 s; a lower bound).
if(sys.nframe() == 0){
  args <- commandArgs(TRUE)
  workers <- if(length(args) >= 1) as.integer(args[1]) else if(nzchar(Sys.getenv("MACJOB_CORES"))) as.integer(Sys.getenv("MACJOB_CORES")) else 6
  stopifnot(isTRUE(workers >= 1))
  pilot <- length(args) >= 2 && args[2] == "pilot"
  out <- if(pilot) "results/pilot" else "results/main"
  dir.create(file.path(out, "raw"), recursive = TRUE, showWarnings = FALSE); dir.create(file.path(out, "ckpt"), showWarnings = FALSE)
  dir.create(file.path(out, "truth"), showWarnings = FALSE)
  logf <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf(...), "\n", file = file.path(out, "driver.log"), append = TRUE)
  # processes are identified by PID and start time; ps_handle() fails or ps_is_running() is FALSE for a reused PID
  procLine <- function(pid) sprintf("%d %.6f", pid, as.numeric(ps::ps_create_time(ps::ps_handle(pid))))
  procAlive <- function(line){ v <- as.numeric(strsplit(line, " ")[[1]])
    h <- tryCatch(ps::ps_handle(as.integer(v[1]), as.POSIXct(v[2], origin = "1970-01-01")), error = function(e) NULL)
    if(is.null(h) || !isTRUE(ps::ps_is_running(h))) NULL else h }
  lock <- file.path(out, "runner.pid")
  if(file.exists(lock) && length(l <- readLines(lock)) && !is.null(procAlive(l[1])) && as.integer(strsplit(l[1], " ")[[1]][1]) != Sys.getpid()){
    logf("runner %s is active, this one (%d) exits", l[1], Sys.getpid()); quit(save = "no") }
  myLock <- procLine(Sys.getpid()); writeLines(myLock, lock)
  # job processes of a killed runner may keep running (on Windows callr's supervisor does not stop them): stop them
  pidFile <- file.path(out, "jobs.pids")
  if(file.exists(pidFile)) for(l in readLines(pidFile)) if(!is.null(h <- procAlive(l))){
    for(ch in tryCatch(ps::ps_children(h, recursive = TRUE), error = function(e) list())) try(ps::ps_kill(ch), silent = TRUE)
    try(ps::ps_kill(h), silent = TRUE); logf("stopped job process %s of a previous runner", l) }
  writeLines(character(0), pidFile)
  # low priority, inherited by the jobs
  if(.Platform$OS.type == "windows") system2("powershell", c("-NoProfile", "-Command", sprintf("(Get-Process -Id %d).PriorityClass = 'BelowNormal'", Sys.getpid()))) else tools::psnice(value = 10)
  saveAtomic <- function(obj, f){ saveRDS(obj, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f) }
  unlink(list.files(file.path(out, c("raw", "truth")), "\\.tmp$", full.names = TRUE))
  lib <- normalizePath("lib")
  commit <- if(file.exists("commit.txt")) readLines("commit.txt", 1) else # commit.txt: written when the folder is copied to another computer
    tryCatch(system2("git", c("rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE), error = function(e) "unknown", warning = function(w) "unknown")
  rFiles <- c("config.R", "targets.R", "estimators.R", "run.R")
  cat(c(paste("==== start", format(Sys.time())), paste("git commit:", commit), paste("md5", rFiles, tools::md5sum(rFiles)), paste("workers:", workers),
               callr::r(function(){ for(p in c("BayesianTools", "mvtnorm", "torch", "rvinecopulib", "posterior", "ps", "callr")) library(p, character.only = TRUE)
                 capture.output(sessionInfo()) }, libpath = c(lib, .libPaths())), ""), file = file.path(out, "sessionInfo.txt"), sep = "\n", append = TRUE)
  reps <- if(pilot) 1 else 1:nRep
  cfg <- if(pilot) subset(configs, d %in% c(5, 50)) else configs
  # jobs with d >= 500 first, largest memory first (only one flow at d = 500 fits the budget at once, so they would
  # otherwise form a long tail); then replicates in
  # blocks of 5 (for d >= 50 only blocks 1 and 2), so that early results cover all configurations; fast groups first
  jobs <- expand.grid(group = names(groups), scenario = scenarios, cfg = seq_len(nrow(cfg)), rep = reps, stringsAsFactors = FALSE)
  jobs <- jobs[!(jobs$group == "vine" & cfg$d[jobs$cfg] > vineMaxD) & !(cfg$d[jobs$cfg] >= 50 & jobs$rep > nRepLarge), ]
  jobs$block <- (jobs$rep - 1) %/% 5
  jobs <- jobs[order(cfg$d[jobs$cfg] < 500, -memEst(cfg$d[jobs$cfg], jobs$group) * (cfg$d[jobs$cfg] >= 500), jobs$block, match(jobs$group, names(groups)), cfg$d[jobs$cfg], jobs$cfg, jobs$scenario, jobs$rep), ]
  jobs$shape <- cfg$shape[jobs$cfg]; jobs$d <- cfg$d[jobs$cfg]
  jobs$id <- jobId(jobs$shape, jobs$d, jobs$scenario, jobs$rep, jobs$group)
  jobs$mem <- memEst(jobs$d, jobs$group)
  stopifnot(max(jobs$mem) <= memBudget) # otherwise the driver would wait forever
  jobs$tries <- 0
  nTotal <- nrow(jobs)
  resultFile <- function(id) file.path(out, "raw", paste0(id, ".rds"))
  jobs <- jobs[!file.exists(resultFile(jobs$id)), ]
  logf("start (PID %d): %d of %d jobs left, %d workers", Sys.getpid(), nrow(jobs), nTotal, workers)
  # on Windows, start a job only while the total CPU load is below 80 % (machine shared with interactive work)
  cpuLoad <- function() if(.Platform$OS.type != "windows") 0 else suppressWarnings(as.numeric(system2("powershell", c("-NoProfile", "-Command",
    "(Get-CimInstance Win32_Processor | Measure-Object LoadPercentage -Average).Average"), stdout = TRUE)))
  hourly <- function(){ # progress summary, appended once per hour
    f <- list.files(file.path(out, "raw"), "\\.rds$", full.names = TRUE)
    nFail <- sum(vapply(f, function(x) any(!is.na(readRDS(x)$error)), NA))
    el <- as.numeric(difftime(Sys.time(), tStart, units = "hours")); rate <- (length(f) - nDone0) / el
    cat(sprintf("%s  done %d / %d jobs, %d with failures or time-outs, %.1f jobs/h, ETA %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"),
                length(f), nTotal, nFail, rate, if(rate > 0) format(Sys.time() + (nTotal - length(f)) / rate * 3600, "%Y-%m-%d %H:%M") else "unknown"),
        file = file.path(out, "hourly.txt"), append = TRUE)
  }
  tStart <- Sys.time(); nDone0 <- nTotal - nrow(jobs); lastHourly <- Sys.time()
  lastStart <- Sys.time() - 3600
  # Windows: one job start per 5 s, so that the CPU load check sees the previous start; elsewhere all free workers at once
  startGap <- if(.Platform$OS.type == "windows") 5 else 0; pollSec <- if(.Platform$OS.type == "windows") 5 else 2
  running <- list(); next_ <- 1
  killTree <- function(p){ h <- p$as_ps_handle(); for(ch in tryCatch(ps::ps_children(h, recursive = TRUE), error = function(e) list())) try(ps::ps_kill(ch), silent = TRUE); p$kill() }
  while(next_ <= nrow(jobs) || length(running) > 0){
    while(length(running) < workers && next_ <= nrow(jobs) && as.numeric(difftime(Sys.time(), lastStart, units = "secs")) >= startGap){
      load <- if(length(running) == 0) 0 else cpuLoad()
      if(!length(load) || is.na(load)){ load <- 0; logf("CPU load not readable, starting jobs without the load check") }
      if(load >= 80) break
      free <- memBudget - sum(vapply(running, function(r) r$job$mem, 0))
      if(jobs$mem[next_] > free){ # memory: start a job that fits instead, or wait
        k <- which(jobs$mem[next_:nrow(jobs)] <= free)[1]
        if(is.na(k)) break
        k <- next_ + k - 1; jobs[next_:k, ] <- jobs[c(k, next_:(k - 1)), ] } # move it forward, keeping the order of the rest
      lastStart <- Sys.time()
      j <- jobs[next_, ]; next_ <- next_ + 1
      p <- callr::r_bg(runJob, args = list(j$shape, j$d, j$scenario, j$rep, j$group, here, normalizePath(file.path(out, "ckpt", j$id), mustWork = FALSE),
                                           normalizePath(file.path(out, "truth", truthName(j$shape, j$d, j$rep)), mustWork = FALSE)),
                       libpath = c(lib, .libPaths()), env = jobEnv(),
                       supervise = TRUE)
      running[[j$id]] <- list(p = p, start = Sys.time(), job = j, peak = 0)
    }
    Sys.sleep(pollSec)
    for(id in names(running)){
      r <- running[[id]]
      el <- as.numeric(difftime(Sys.time(), r$start, units = "secs"))
      ckptFiles <- file.path(out, "ckpt", paste0(id, c(".pt", ".rds")))
      mem <- tryCatch(ps::ps_memory_info(r$p$as_ps_handle())[["rss"]] / 2^20, error = function(e) 0) # MB, sampled every pollSec seconds
      r$peak <- running[[id]]$peak <- max(r$peak, mem)
      if(!r$p$is_alive()){
        res <- tryCatch(r$p$get_result(), error = function(e) e)
        if(inherits(res, "error")){ # no result: the process died or the job setup failed; retried once, then at the next start
          logf("%s failed after %.0f s (try %d, peak memory %.0f MB): %s", id, el, r$job$tries + 1, r$peak, conditionMessage(res))
          if(r$job$tries == 0){ r$job$tries <- 1; jobs <- rbind(jobs, r$job) }
        } else { saveAtomic(res, resultFile(id)); logf("%s done in %.0f s, peak memory %.0f MB", id, el, r$peak); unlink(ckptFiles) }
        running[[id]] <- NULL
      } else if(el > timeLimit[r$job$group]){
        killTree(r$p)
        res <- resultRows(r$job$shape, r$job$d, r$job$scenario, r$job$rep, groups[[r$job$group]], sprintf("timeout (%d s)", timeLimit[r$job$group]))
        saveAtomic(res, resultFile(id)); unlink(ckptFiles)
        logf("%s timeout, peak memory %.0f MB", id, r$peak); running[[id]] <- NULL
      }
    }
    writeLines(vapply(running, function(r) sprintf("%d %.6f", r$p$get_pid(), as.numeric(r$p$get_start_time())), ""), pidFile) # live jobs; no system call, so a job that just ended cannot make this fail
    done <- sub("_r[0-9]+_.*$", "", sub("\\.rds$", "", list.files(file.path(out, "raw"), "\\.rds$")))
    writeLines(c(format(Sys.time()), sprintf("%-40s %d", names(table(done)), table(done))), file.path(out, "progress.txt"))
    if(difftime(Sys.time(), lastHourly, units = "mins") >= 60){ hourly(); lastHourly <- Sys.time() }
  }
  hourly(); nLeft <- if(nrow(jobs)) sum(!file.exists(resultFile(unique(jobs$id)))) else 0
  if(nLeft == 0){ logf("finished"); writeLines(format(Sys.time()), file.path(out, "finished.txt")) } else logf("stopped with %d jobs without result (failed twice); a restart retries them", nLeft)
  if(isTRUE(readLines(lock, 1) == myLock)) unlink(lock) # only the own lock
}
