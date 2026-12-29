# Validation of the stationary distribution of all runMCMC samplers against
# targets with known posteriors. Design, run commands and reference result: README.md.
#
# Usage: Rscript samplers-validation.R <nWorkers> <reps> <scale> <caseRegex>
#   scale multiplies the iteration numbers (1 = full run); caseRegex selects
#   configurations. Seeds: 1e4 * case index + 100 * target index + replicate,
#   so new cases are appended at the end of `cases`.
# Package: the BayesianTools version installed in the library given in BT_LIB
#   (default: installed copy). R 4.6.2.
# Output: output/samplers-validation-<date>-scale<scale>-<regex letters>.rds
#   (gitignored; samplers-analysis.R reads this pattern).

args <- commandArgs(trailingOnly = TRUE)
nWorkers <- if (length(args) >= 1) as.integer(args[1]) else 4
reps     <- if (length(args) >= 2) as.integer(args[2]) else 10
scale    <- if (length(args) >= 3) as.numeric(args[3]) else 1
caseFilter <- if (length(args) >= 4) args[4] else "."   # regex on case names
btLib    <- Sys.getenv("BT_LIB", unset = NA)

N <- function(n) round(n * scale)

# ---- sampler configurations --------------------------------------------------
# each: sampler, settings (iterations added below), targets, iterations
allT <- c("normal1", "mvn3", "trunc", "bimodal", "conjugate")
cases <- list(
  Metropolis      = list("Metropolis", list(), allT, 1e5),
  Metropolis_noOpt= list("Metropolis", list(optimize = FALSE), allT, 1e5),
  AM              = list("AM", list(), allT, 1e5),
  DR              = list("DR", list(), allT, 1e5),
  DRAM            = list("DRAM", list(), allT, 1e5),
  Metropolis_thin10 = list("Metropolis", list(thin = 10), c("normal1", "mvn3"), 5e5),
  Metropolis_gibbs  = list("Metropolis", list(gibbsProbabilities = c(1, 1, 1)), "mvn3", 1e5),
  DE              = list("DE", list(), allT, 1.5e5),
  DE_eps          = list("DE", list(eps = 0.01), c("normal1", "mvn3"), 1.5e5),
  DEzs            = list("DEzs", list(), allT, 1.5e5),
  DEzs_noSnooker  = list("DEzs", list(pSnooker = 0), c("mvn3", "bimodal"), 1.5e5),
  DEzs_snooker05  = list("DEzs", list(pSnooker = 0.5), c("mvn3", "bimodal"), 1.5e5),
  DEzs_parallelExt= list("DEzs", list(pSnooker = 0.5), c("mvn3"), 1.5e5, parallel = "external"),
  DREAM           = list("DREAM", list(), allT, 1.5e5),
  DREAMzs         = list("DREAMzs", list(), allT, 1.5e5),
  DREAMzs_snooker05 = list("DREAMzs", list(pSnooker = 0.5), c("mvn3", "bimodal"), 1.5e5),
  DREAMzs_noSnooker = list("DREAMzs", list(pSnooker = 0), c("mvn3", "bimodal"), 1.5e5),
  Twalk           = list("Twalk", list(), c(allT, "iid6"), 2e5),
  Twalk_hopOnly   = list("Twalk", list(Ptrav = 0, Pwalk = 0, Pblow = 0), c("normal1", "mvn3"), 1e5),
  Twalk_blowHalf  = list("Twalk", list(Ptrav = 0.25, Pwalk = 0.25, Pblow = 0.5), c("iid6", "mvn3"), 2e5),
  SMC             = list("SMC", list(initialParticles = 5000), c(allT, "conjugate2"), NA),
  # added Dec 2026: settings that showed bugs in #274, #283, #192, #193, #299 (need master 22a6e4b or later)
  DEzs_block      = list("DEzs", list(pSnooker = 0.5, blockUpdate = list("user", groups = c(1, 1, 2),
                         groupStart = 100, groupIntervall = 1e6)), "mvn3", 1.5e5),
  DEzs_blockParallelExt = list("DEzs", list(pSnooker = 0.5, blockUpdate = list("user", groups = c(1, 1, 2),
                         groupStart = 100, groupIntervall = 1e6)), "mvn3", 1.5e5, parallel = "external"),
  DEzs_parallelExt6 = list("DEzs", list(), "iid6", 1.5e5, parallel = "external"),
  DEzs_zUpdate10  = list("DEzs", list(zUpdateFrequency = 10), "mvn3", 1.5e5),
  DREAMzs_pCR     = list("DREAMzs", list(pCRupdate = TRUE), "mvn3", 1.5e5),
  DREAMzs_thin5   = list("DREAMzs", list(thin = 5), "mvn3", 1.5e5),
  # added Dec 2026: adaptation from the thinned chain after #288 (needs the master commit that fixes #288 point 1)
  AM_thin10       = list("AM", list(thin = 10), c("normal1", "mvn3"), 5e5),
  # added Dec 2026: discrete parameters with the setting discrete (#339)
  DE_discrete     = list("DE", list(discrete = 2), "discrete4", 1.5e5),
  DEzs_discrete   = list("DEzs", list(discrete = 2), "discrete4", 1.5e5),
  DEzs_discreteBlockParallelExt = list("DEzs", list(discrete = 2, blockUpdate = list("random", groupStart = 100)), "discrete4", 1.5e5, parallel = "external"),
  DREAM_discrete  = list("DREAM", list(discrete = 2), "discrete4", 1.5e5),
  DREAMzs_discrete = list("DREAMzs", list(discrete = 2), "discrete4", 1.5e5),
  # added Dec 2026: a single difference pair, wrong jump direction before #352
  DREAM_pairs1    = list("DREAM", list(DEpairs = 1), "mvn3", 1.5e5),
  DREAMzs_pairs1  = list("DREAMzs", list(DEpairs = 1), "mvn3", 1.5e5),
  # added Dec 2026: parameters fixed by lower == upper
  DEzs_fixed      = list("DEzs", list(), "normal2fixed3", 1.5e5),
  DEzs_fixedParallelExt = list("DEzs", list(), "normal2fixed3", 1.5e5, parallel = "external"),
  DREAMzs_fixed   = list("DREAMzs", list(), "normal2fixed3", 1.5e5),
  DREAM_fixed     = list("DREAM", list(), "normal2fixed3", 1.5e5),
  Twalk_fixed     = list("Twalk", list(), "normal2fixed3", 2e5),
  AM_fixed        = list("AM", list(), "normal2fixed3", 1e5),
  DRAM_fixed      = list("DRAM", list(), "normal2fixed3", 1e5),
  DE_eps_fixed    = list("DE", list(eps = 0.01), "normal2fixed3", 1.5e5),
  # added Dec 2026: likelihood -Inf in half of the prior
  Metropolis_half = list("Metropolis", list(), "half2", 1e5),
  AM_half         = list("AM", list(), "half2", 1e5),
  DR_half         = list("DR", list(), "half2", 1e5),
  DRAM_half       = list("DRAM", list(), "half2", 1e5),
  DE_half         = list("DE", list(), "half2", 1.5e5),
  DREAM_half      = list("DREAM", list(), "half2", 1.5e5),
  Twalk_half      = list("Twalk", list(), "half2", 2e5)
)
allTargets <- c(allT, "iid6", "conjugate2", "discrete4", "normal2fixed3", "half2")

tasks <- list()
for (ci in seq_along(cases)) {
  if (!grepl(caseFilter, names(cases)[ci])) next
  cs <- cases[[ci]]
  for (ti in seq_along(cs[[3]])) for (r in seq_len(reps)) {
    tasks[[length(tasks) + 1]] <- list(case = names(cases)[ci], sampler = cs[[1]], settings = cs[[2]],
                                       target = cs[[3]][ti], iterations = cs[[4]],
                                       parallel = if (is.null(cs$parallel)) FALSE else cs$parallel,
                                       seed = 1e4 * ci + 100 * match(cs[[3]][ti], allTargets) + r, rep = r)
  }
}

runTask <- function(tk) {
  set.seed(tk$seed)
  tg <- makeTarget(tk$target, parallel = tk$parallel)
  st <- tk$settings
  st$message <- FALSE
  if (tk$sampler != "SMC") st$iterations <- N(tk$iterations)
  t0 <- proc.time()[3]
  res <- tryCatch({
    out <- suppressWarnings(suppressMessages(withCallingHandlers(runMCMC(tg$setup, tk$sampler, st),
      warning = function(w) if (grepl("not finite for any recorded sample", conditionMessage(w))) stop(conditionMessage(w))))) # counts as a failed run
    d <- extractDraws(out, tg$setup$numPars)
    s <- tg$stats(d)
    data.frame(case = tk$case, target = tk$target, rep = tk$rep, stat = names(s), value = unname(s),
               truth = unname(tg$truth[names(s)]), nDraws = nrow(d), error = NA_character_)
  }, error = function(e) data.frame(case = tk$case, target = tk$target, rep = tk$rep, stat = NA, value = NA,
                                    truth = NA, nDraws = NA, error = conditionMessage(e)))
  res$time <- proc.time()[3] - t0
  res
}

library(parallel)
cl <- makeCluster(nWorkers)
clusterExport(cl, c("btLib", "N", "scale"))
clusterEvalQ(cl, {
  if (is.na(btLib)) library(BayesianTools) else library(BayesianTools, lib.loc = btLib)
  source("targets.R")
  # run workers at below-normal priority (Windows only, ignored elsewhere)
  try(system(sprintf("wmic process where processid=%d CALL setpriority \"below normal\"", Sys.getpid()),
             show.output.on.console = FALSE, ignore.stdout = TRUE, ignore.stderr = TRUE), silent = TRUE)
  NULL
})
# longest tasks first for better load balancing
ord <- order(-sapply(tasks, function(t) ifelse(is.na(t$iterations), 1e5, t$iterations)))
t0 <- Sys.time()
res <- parLapplyLB(cl, tasks[ord], runTask)
stopCluster(cl)
res <- do.call(rbind, res)
cat("Total run time:", format(Sys.time() - t0), "\n")

dir.create("output", showWarnings = FALSE)
outFile <- sprintf("output/samplers-validation-%s-scale%s-%s.rds", format(Sys.Date()), scale,
                   gsub("[^A-Za-z0-9]", "", caseFilter))
saveRDS(list(results = res, cases = cases, reps = reps, scale = scale, sessionInfo = sessionInfo()), outFile)
cat("Saved", outFile, "\n")
print(sessionInfo())
