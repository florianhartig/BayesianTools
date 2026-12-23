# Issue #88 density estimator study: design shared by the runner and the job processes (run.R).
shapes <- c("gauss", "banana", "funnel", "funnelMild", "bound", "boundMix", "ridge", "multimodal", "heavy")
scenarios <- c("iid1e3", "iid1e4", "ar1e5", "ar1e5thin")
# estimators sampled by rejection from the untransformed fit (full, shrink, mixture) are slow for bounded targets,
# so they run in jobs of their own: a time-out then does not take the fast estimators with it
groups <- list(fast = c("transform", "t", "factor"), reject = c("full", "shrink"), mixture = c("mixture", "mixtureT"),
               vine = "vine", flow = "flow")
timeLimit <- c(fast = 3600, reject = 3600, mixture = 3600, vine = 3600, flow = 4 * 3600) # seconds; flows checkpoint every 30 min
vineMaxD <- 50     # vine: d <= 50 only (pilot: no fit within 1 h at d = 50 with n >= 1e4)
vineMaxN <- 1e3    # vine: fitted on at most this many draws (evenly thinned) for d >= 50
nRep <- 20
nRepLarge <- 10    # replicates for d >= 50 (compute time; decided 22 Dec 2026)
memBudget <- 38    # GB for all running jobs (Mac reservation 40 GB); jobs start only while their estimates below fit
# peak memory per job in GB, from the main run (23 Dec 2026): flow at d = 500 up to 24.5, other groups at d = 500 up to
# 9.3, reject and mixture at d = 50 and 100 up to 6.2, all others up to 2.4
memEst <- function(d, group) ifelse(d >= 500, ifelse(group == "flow", 25, 10), ifelse(d >= 50 & group %in% c("reject", "mixture"), 6.5, 3))
nTruth <- 1e6      # draws of p for the true update (importance sampling, in chunks of 1e5)

configs <- do.call(rbind, lapply(shapes, function(sh){
  ds <- c(5, 20, 50, 100)
  if(sh == "multimodal") ds <- c(5, 20, 50)
  if(sh %in% c("gauss", "boundMix")) ds <- c(ds, 500)
  data.frame(shape = sh, d = ds)
}))

# Seeds: seedBase = 1e8 * shape index + 1e5 * d + 1e3 * replicate (offsets below 1e3 cannot reach another replicate,
# d or shape; at most about 9.5e8 < 2^31). Target instance seedBase, test and truth draws seedBase + 1, sample
# seedBase + 10 + scenario index (the thinned chain is the thinned 1e5 chain), fit seedBase + 100 + estimator index.
seedBase <- function(shape, d, rep) 1e8 * match(shape, shapes) + 1e5 * d + 1e3 * rep

# names of result and truth files, and the environment of the job processes (used by run.R and mactest.R)
jobId <- function(shape, d, scenario, rep, group) sprintf("%s_d%d_%s_r%02d_%s", shape, d, scenario, rep, group)
truthName <- function(shape, d, rep) sprintf("%s_d%d_r%02d.rds", shape, d, rep)
jobEnv <- function() c(callr::rcmd_safe_env(), OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

# accumulates self-normalised importance sampling moments over chunks of draws (log-sum-exp scaling); draws are
# centred at `center` (e.g. the mean of the first chunk) so that the variance does not lose precision
isAccumulator <- function(center){
  m <- -Inf; s0 <- 0; s1 <- 0; s2 <- 0; sw2 <- 0; n <- 0
  add <- function(X, logw){
    logw[is.nan(logw)] <- -Inf; X <- sweep(X, 2, center); n <<- n + length(logw)
    mNew <- max(m, logw)
    if(!is.finite(mNew)) return(invisible())
    f <- exp(m - mNew); w <- exp(logw - mNew)
    s0 <<- s0 * f + sum(w); s1 <<- s1 * f + colSums(X * w); s2 <<- s2 * f + colSums(X^2 * w); sw2 <<- sw2 * f^2 + sum(w^2)
    m <<- mNew
  }
  result <- function(){ mu <- s1 / s0
    list(logZ = m + log(s0 / n), mean = mu + center, sd = sqrt(pmax(s2 / s0 - mu^2, 0)), ess = s0^2 / sw2) }
  list(add = add, result = result)
}
isMoments <- function(X, logw){ a <- isAccumulator(colMeans(X)); a$add(X, logw); a$result() }

# result rows: every row has all columns, also for errors and time-outs
updStats <- c("_dlogZ", "_rmsMean", "_maxMean", "_rmsLogSd", "_maxLogSd", "_essP", "_essQ")
resultRows <- function(shape, d, scenario, rep, estimator, error = NA_character_){
  res <- data.frame(shape = shape, d = d, scenario = scenario, rep = rep, estimator = estimator, error = error, info = NA_character_,
                    n = NA, tFit = NA, tEval1000 = NA, tSample = NA, kl = NA, klFinite = NA, nonFinite = NA, khat = NA, qNonFinite = NA)
  res[as.vector(outer(c("moderate", "strong"), updStats, paste0))] <- NA_real_
  res
}
