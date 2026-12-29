#' Run an MCMC or SMC sampler on a BayesianSetup
#' @description Samples the posterior of a BayesianSetup with one of the MCMC samplers of the package or with the SMC sampler, and returns the samples together with the setup and the settings. The same function continues a previous run: given the output of runMCMC instead of a BayesianSetup, it samples further from the last state; given the name of a checkpoint file, it continues an interrupted run.
#' @author Florian Hartig
#' @param bayesianSetup either a BayesianSetup (see \code{\link{createBayesianSetup}}), or the output of a previous call of runMCMC (class bayesianOutput), which continues that run (see Details), or the name of a checkpoint file, which continues an interrupted run (see Checkpoint file in Details). A plain function is not accepted; wrap it with createBayesianSetup() first.
#' @param sampler sampling algorithm to be run. Default is DEzs. Options are "Metropolis", "AM", "DR", "DRAM", "DE", "DEzs", "DREAM", "DREAMzs", "Twalk", "SMC". For details see the help of the individual functions. For "SMC", the settings are the arguments of \code{\link{smcSampler}} (e.g. initialParticles, ess.limit, resamplingSteps); iterations, burnin, thin and startValue do not apply, and nrChains runs independent SMCs. When a run is continued from its output, the sampler of that run is used and this argument is ignored; with a checkpoint file, it cannot be given.
#' @param settings list with settings for each sampler (a value that is not a list gives an error). If a setting is not provided, defaults (see \code{\link{applySettingsDefault}}) will be used. When continuing a run, settings that are not provided or given as NULL keep the values of the previous run.
#' @param checkpoint optional name of a file in which the state of the run is saved every 5 minutes, or a list with the name and another interval in minutes, e.g. list(file = "run1.ckpt", interval = 30). After a crash, runMCMC("run1.ckpt") continues the run (see Details). NULL (default): no file is written.
#' @details
#' \strong{Samplers.} If in doubt, use the default "DEzs" (\code{\link{DEzs}}): it needs no tuning and adapts its proposals to correlated posteriors (ter Braak & Vrugt, 2008). Run it with nrChains = 3 or more, because convergence diagnostics such as \code{\link{gelmanDiagnostics}} compare independent runs. The samplers, with the settings that define "AM", "DR" and "DRAM" and the mechanisms by which a chain can jump between separated modes of the posterior:
#'
#' | Sampler | Proposal | Jumps between modes | Parallel |
#' |:--|:--|:--|:--|
#' | "Metropolis" | normal around the current state | rarely (local steps) | no |
#' | "AM" | adapt = `r applySettingsDefault(sampler = "AM")$adapt`: covariance adapted | rarely | no |
#' | "DR" | DRlevels = `r applySettingsDefault(sampler = "DR")$DRlevels`: smaller 2nd try | rarely | no |
#' | "DRAM" | adapt = `r applySettingsDefault(sampler = "DRAM")$adapt`, DRlevels = `r applySettingsDefault(sampler = "DRAM")$DRlevels` | rarely | no |
#' | "DE" | difference of two chains | gamma = 0.98 at times (f < 0) | no |
#' | "DEzs" | difference of two past states | gamma = 1 (pGamma1), snooker | yes |
#' | "DREAM" | as DE, subset of parameters | gamma = 1 (probability 0.2) | no |
#' | "DREAMzs" | as DEzs, subset of parameters | gamma = 1 (0.2), snooker | yes |
#' | "Twalk" | two walkers, four moves | traverse and blow moves | no |
#' | "SMC" | particles, prior to posterior | tempering from the prior | yes |
#'
#' "Metropolis" (\code{\link{Metropolis}}) is efficient for unimodal posteriors of moderate dimension; by default it starts from an optimization of the posterior, and it accepts a user-defined proposal, e.g. for Metropolis-within-Gibbs updates (see \code{\link{createProposalGenerator}}).
#'
#' "DE" and "DREAM" (\code{\link{DE}}, \code{\link{DREAM}}) propose only from the current states of the internal chains and therefore need a larger population than "DEzs" and "DREAMzs", which draw from an archive of past states. The DREAM samplers update a random subset of the parameters in each step, which was designed for posteriors with many parameters (Vrugt et al., 2009).
#'
#' "SMC" (\code{\link{smcSampler}}) also estimates the marginal likelihood (see \code{\link{marginalLikelihood}}); for a unimodal posterior and a likelihood that cannot run in parallel, the MCMC samplers are often more efficient. "Twalk" (\code{\link{Twalk}}) needs no tuning. "Parallel": the sampler evaluates its proposals as a matrix, which can be evaluated in parallel if this is activated in \code{\link{createBayesianSetup}}; the independent runs of nrChains are not run in parallel (combine separate runs with \code{\link{createMcmcSamplerList}} instead).
#'
#' \strong{Input.} runMCMC is started with one of
#' 1. a BayesianSetup with prior and likelihood, created with \code{\link{createBayesianSetup}},
#' 2. an object of class bayesianOutput created by runMCMC. This continues the previous run with the same sampler (SMC runs cannot be continued). The continued run behaves as one longer run: it starts from the last state (Twalk with thin > 1: from the last recorded row), applies no second burn-in and keeps the thinning. A single run can only be continued with nrChains = 1, and a list of runs keeps its number of chains; a new startValue or proposalGenerator is ignored with a message. If the BayesianSetup evaluates the likelihood on a cluster (parallel = TRUE or a number of cores) and this cluster is no longer available, e.g. in a new R session or after \code{\link{stopParallel}}, a new cluster with the same number of cores and parallelOptions is created and stored in the returned object (the cores must be available, and the objects the likelihood needs must exist in the new session).
#' 3. the name of a checkpoint file, which continues an interrupted run (see Checkpoint file below); no other arguments can be given.
#'
#' \strong{Settings.} Settings for the sampler are provided as a list. The settings common to all MCMC samplers, with their defaults (for "SMC", the settings are the arguments of \code{\link{smcSampler}}):
#'
#' ```{r, echo = FALSE, results = "asis"}
#' cat(docSettingsTable(c(Default = "DEzs"), c(
#'   startValue = "start values; NULL: drawn from the prior; Metropolis, AM, DR and DRAM start at the optimum with optimize = TRUE (see below)",
#'   iterations = "number of iterations",
#'   burnin = "iterations that are not recorded",
#'   thin = "interval at which samples are recorded",
#'   consoleUpdates = "interval of the progress bar (see below)",
#'   parallel = "NULL: the setting of the BayesianSetup (not Twalk)",
#'   message = "print progress messages",
#'   nrChains = "number of independent runs of the sampler"
#' )))
#' ```
#'
#' The further settings of each sampler and their defaults are described in its help (linked above); \code{\link{applySettingsDefault}} returns them, and runMCMC reports settings that the sampler does not use in a message. Details on the common settings:
#' * startValue: for the DE family samplers, a matrix with one row per internal chain, a number giving the population size (sampled from the prior), or a function that returns such a matrix. Without startValue, the population has 3 times as many internal chains as parameters for DE, the larger of 4 and twice the number of parameters for DREAM, and 3 internal chains for DEzs and DREAMzs; the zs variants also sample their Z matrix (setting Z). Twalk needs a matrix with two rows, one per walker, or a function (see \code{\link{Twalk}}); a function given as startValue or Z is called once for each run of nrChains, and its value is checked, used and stored in the settings of the output (for the Metropolis samplers with optimize = TRUE, the optimised value); give the function again if you reuse these settings for new runs; for SMC, use the setting initialParticles. Start values given in settings that lie outside the prior give an error (start values drawn from the prior sampler give a warning). A start value that Metropolis, AM, DR, DRAM, DE, DREAM or Twalk has drawn from the prior itself (no startValue; for DE and DREAM also a number of internal chains) and that has a log posterior of -Inf is drawn again, at most 100 times (not counted in iterations); given start values are not changed. A run in which no recorded sample has a finite posterior stops with an error. To give different start values to the runs of nrChains > 1, provide a list with one element per run.
#' * iterations: for the DE and DREAM samplers, the number of posterior evaluations summed over all internal chains; for Twalk, summed over both walkers (see the help of the samplers).
#' * burnin: must not be negative and must be smaller than iterations. When a run is continued, the burn-in is not applied again unless burnin is given in settings.
#' * consoleUpdates: in iterations (generations for DE and DREAM samplers, steps per walker for Twalk). The progress bar counts in the unit of the setting iterations: for the DE and DREAM samplers, generations x internal chains (the total is iterations rounded up to whole generations), for Twalk, steps x 2 (the total is iterations rounded down to an even number). In an interactive R session the bar is redrawn in place; otherwise (e.g. Rscript, knitr) a line is printed at most every 10 % from 10 seconds on, and at the end of each chain. logp is the current log posterior (the median over the internal chains of population samplers).
#' * nrChains: a positive whole number. It does not control the internal chains of the population samplers: nrChains = 3 with a DEzs startValue of 4 rows runs 3 independent DEzs runs with 4 internal chains each. The Metropolis samplers with optimize = TRUE (the default) start all runs at nearly the same optimum, so use optimize = FALSE for overdispersed start values, e.g. for the Gelman-Rubin diagnostic.
#'
#' \strong{Checkpoint file.} For long runs, checkpoint = "run1.ckpt" saves the state of the run to this file at the first iteration and then every 5 minutes (at the next iteration; for SMC, at the next tempering step, which can take much longer). If R crashes or is stopped, runMCMC("run1.ckpt") continues from the last saved iteration, with the sampler and the settings in the file, and goes on saving to it. The result is identical to that of an uninterrupted run, for all samplers and with nrChains > 1. Notes:
#' * The file contains the BayesianSetup, but not the packages, global variables and compiled code that the prior and the likelihood use. In a new R session, load or create them first, e.g. by running the script up to the call of runMCMC, and use the same version of BayesianTools. A compiled function (e.g. from Rcpp::sourceCpp) must be called inside an R function and not be used directly as prior or likelihood. One or two saved values of the prior and the likelihood are calculated again, and the run stops if they differ (not possible for likelihoods that draw random numbers).
#' * With parallel = TRUE or a number of cores, a new cluster is created if needed. Random numbers drawn on the workers are not restored.
#' * Work before the first iteration (optimization of the start values, initial particles of SMC) is not saved. With nrChains > 1, a finished chain is saved at the first iteration of the next one.
#' * An existing file is not overwritten by a new run. If the first save fails, the run stops; later failures give a warning. After the run, the file contains the output, which runMCMC("run1.ckpt") returns. To sample further, use e.g. runMCMC(out, checkpoint = "run2.ckpt").
#' * For a chain that was interrupted, info$runtime counts only the time since the run was last continued.
#'
#' \strong{Discrete parameters} can be sampled with "Metropolis", "AM" and "SMC" (mutate.method = "Metropolis") using a proposal generator with otherDistribution, see \code{\link{createProposalGenerator}}, and with "DE", "DEzs", "DREAM", "DREAMzs" and "SMC" (mutate.method = "DE") using the setting discrete for parameters with whole-number values, see \code{\link{DEzs}}. "DR", "DRAM" and "Twalk" do not support them. For the samplers that do not support them, a discrete parameter can be given a continuous prior (e.g. uniform on 0.5 to 4.5 for the values 1 to 4) and be rounded in the likelihood; its samples then need to be rounded as well.
#'
#' @return For the MCMC samplers, an object of class mcmcSampler (nrChains = 1) or mcmcSamplerList (nrChains > 1, a list of mcmcSampler objects); for "SMC", an object of class smcSampler or smcSamplerList (see \code{\link{smcSampler}}). All have the superclass bayesianOutput. An mcmcSampler contains the BayesianSetup (setup), the settings with the defaults filled in (settings), the chain (chain; for population samplers an mcmc.list with one element per internal chain, with the log posterior, log likelihood and log prior in the columns LP, LL and LPr), the last state of the sampler for continuing the run, and info with the runtime and the sessionInfo of the run (for mcmcSamplerList: per chain). Extract the samples as a matrix or coda object with \code{\link{getSample}}; summaries and plots are given by \code{\link{summary.mcmcSampler}}, \code{\link{print.mcmcSampler}}, \code{\link{plot.mcmcSampler}} and the corresponding methods for the other classes. The posterior can be summarized as a new prior with \code{\link{createPriorDensity}}.
#' @references ter Braak, C. J. F. & Vrugt, J. A. (2008). Differential Evolution Markov Chain with snooker updater and fewer chains. Statistics and Computing, 18, 435-446. \doi{10.1007/s11222-008-9104-9}
#'
#' Vrugt, J. A., ter Braak, C. J. F., Diks, C. G. H., Robinson, B. A., Hyman, J. M. & Higdon, D. (2009). Accelerating Markov chain Monte Carlo simulation by differential evolution with self-adaptive randomized subspace sampling. International Journal of Nonlinear Sciences and Numerical Simulation, 10, 273-290. \doi{10.1515/IJNSNS.2009.10.3.273}
#' @example /inst/examples/mcmcRun.R
#' @seealso \code{\link{createBayesianSetup}} to define the posterior, \code{\link{applySettingsDefault}} for the default settings, \code{\link{getSample}}, \code{\link{tracePlot}} and \code{\link{gelmanDiagnostics}} for the output, \code{\link{createMcmcSamplerList}} to combine runs, \code{\link{marginalLikelihood}}, \code{\link{DIC}} and \code{\link{WAIC}} for model comparison
#' @family samplers
#' @export
runMCMC <- function(bayesianSetup , sampler = "DEzs", settings = NULL, checkpoint = NULL){
  
  ptm <- proc.time()  
  if(!is.null(settings) && !is.list(settings)) stop("settings must be a list, e.g. settings = list(iterations = 3000)")
  if(is.character(bayesianSetup)){ # continue the run of a checkpoint file (#284)
    if(!missing(sampler) || !is.null(settings) || !is.null(checkpoint)) stop("runMCMC: a run is continued from its checkpoint file with the sampler and the settings in the file, so no other arguments can be given")
    return(resumeCheckpointed(bayesianSetup))
  }
  if(!inherits(bayesianSetup, c("BayesianSetup", "bayesianOutput"))) stop("runMCMC requires a class of type BayesianOutput or BayesianSetup")
  if(!is.null(checkpoint)) return(runCheckpointed(bayesianSetup, sampler, settings, checkpoint))
  if(is.null(likelihoodProblems$n)){ # not in the recursive call for several chains
    likelihoodProblems$n <- c(error = 0, value = 0)
    on.exit(countLikelihoodMessages(), add = TRUE)
  }
 
  ######## RESTART ########## 
  
  if("bayesianOutput" %in% class(bayesianSetup)){
    
    # TODO - the next statements should have assertions in case someone overwrites the existing setting or similar
    
    previousMcmcSampler <- bayesianSetup
    given <- settings
    burninGiven <- !is.null(settings$burnin)
    # burn-in of the first run, for getSample(start = "autoburnin") (#328); objects of older versions only have the settings
    firstBurnin <- if(is.null(bayesianSetup$info$burnin)) bayesianSetup$settings$burnin else bayesianSetup$info$burnin
    
    
    # Catch the settings in case of nrChains > 1
    if(!("mcmcSamplerList" %in% class(previousMcmcSampler) |  "smcSamplerList" %in% class(previousMcmcSampler) )){
      if(is.null(settings)) settings <- previousMcmcSampler$settings
      setup <- previousMcmcSampler$setup
      sampler <- previousMcmcSampler$settings$sampler
      previousSettings <- previousMcmcSampler$settings
      previousRuntime <- getRuntime(previousMcmcSampler)
    } else{ 
      if(is.null(settings)) settings <- previousMcmcSampler[[1]]$settings
      settings$nrChains <- length(previousMcmcSampler)
      setup <- previousMcmcSampler[[1]]$setup
      sampler <- previousMcmcSampler[[1]]$settings$sampler
      previousSettings <- previousMcmcSampler[[1]]$settings
    }
    
    # Set settings$sampler (only needed if new settings are supplied)
    settings$sampler <- sampler
    
    ignored <- Filter(function(s) !is.null(settings[[s]]) && !identical(settings[[s]], previousSettings[[s]]), c("startValue", "proposalGenerator"))
    if(length(ignored) && is.null(progressChain$chain) && !isFALSE(c(settings$message, previousSettings$message)[1])) message("runMCMC: a continued run uses the last state and the proposal of the previous run; the new setting(s) ", paste(ignored, collapse = ", "), " are ignored")

    # overwrite new settings; NULL keeps the previous value instead of deleting the entry (#302)
    for(name in names(settings)) if(!is.null(settings[[name]])) previousSettings[[name]] <- settings[[name]]
    
    settings <- previousSettings
    settings$runtime <- settings$sessionInfo <- NULL # moved to info (#152)
    if(!burninGiven) settings$burnin <- 0 # fixes #291, #306 (no second burn-in when continuing a run)
    
    # Check if previous settings will be new default
    
    previousMcmcSampler$settings <- applySettingsDefault(settings = settings, sampler = settings$sampler, check = TRUE)
    
    restart <- TRUE

    
  ## NOT RESTART STARTS HERE ###################
    
  }else{
    restart <- FALSE

    if(is.null(settings$parallel)) settings$parallel <- bayesianSetup$parallel
    if(is.numeric(settings$parallel)) settings$parallel <- TRUE      

    setup <- checkBayesianSetup(bayesianSetup, parallel = settings$parallel)
    settings <- applySettingsDefault(settings = settings, sampler = sampler, check = TRUE)
  }
  
  ###### END RESTART ##############
  
  
  # TODO - the following statement should be removed once all further functions access settings$sampler instead of sampler
  # At the moment only the same sampler can be used to restart sampling.
  sampler = settings$sampler
  
  #### Assertions
  if(!is.numeric(settings$nrChains) || length(settings$nrChains) != 1 || !isTRUE(settings$nrChains >= 1 && settings$nrChains %% 1 == 0)) stop("nrChains must be a positive whole number, but is ", paste(settings$nrChains, collapse = ", "))
  if(restart && settings$nrChains > 1 && inherits(previousMcmcSampler, "mcmcSampler")) stop("a run of a single chain can only be continued with nrChains = 1; start a new run for more chains")
  if(!restart && setup$numPars == 1) if(!getPossibleSamplerTypes()$univariatePossible[which(getPossibleSamplerTypes()$BTname == settings$sampler)]) stop("This sampler can not be applied to a univariate distribution")

  if(restart == T) if(!getPossibleSamplerTypes()$restartable[which(getPossibleSamplerTypes()$BTname == settings$sampler)]) stop("This sampler can not be restarted")
  
  # fixes #199: a new cluster if the stored one is no longer available (after the checks, so that a run that stops creates none);
  # in a list, all chains that shared the old cluster get the same new one
  if(restart){
    previousMcmcSampler <- renewCluster(previousMcmcSampler)
    setup <- getSetup(previousMcmcSampler)
  }
  
  if(!restart && sampler != "SMC" && is.data.frame(settings$startValue)){
    metropolis <- sampler %in% c("Metropolis", "AM", "DR", "DRAM")
    if(metropolis && nrow(settings$startValue) == 1) settings$startValue <- unlist(settings$startValue, use.names = FALSE)
    else stop("startValue must not be a data.frame; use ", if(metropolis) "a vector, or a list with one vector per chain" else "as.matrix() for a matrix with one row per internal chain", call. = FALSE)
  }

  ########### Recursive call for multiple chains or restarting a sampler list
  if(settings$nrChains > 1 ||
     (restart && inherits(bayesianSetup, "mcmcSamplerList"))){

    if(!restart && is.list(settings$startValue) && length(settings$startValue) < settings$nrChains) stop("startValue is a list with ", length(settings$startValue), " element(s), but nrChains is ", settings$nrChains, "; give one element per chain")

    # Initialize output list
    out <- if(isCheckpointed(environment())) as.list(checkpointRun$chains) else list() # chains that were finished before a resumed run was interrupted (#284)
    
    # Run several samplers
    on.exit(progressChain$chain <- NULL, add = TRUE)
    for(i in setdiff(seq_len(settings$nrChains), seq_along(out))){
      progressChain$chain <- c(i, settings$nrChains) # "chain i/n" in the progress bar (#324)
      
      settingsTemp <- if(restart) given else settings # each run of a list continues with its own settings, apart from the given ones
      settingsTemp$nrChains <- 1 # avoid infinite loop
      settingsTemp$currentChain <- i
      
      if(restart){
        out[[i]] <- runMCMC(bayesianSetup = previousMcmcSampler[[i]], settings = settingsTemp)
      }else{
        if(is.list(settings$startValue)) settingsTemp$startValue = settings$startValue[[i]]
        out[[i]] <- runMCMC(bayesianSetup = setup, sampler = settings$sampler, settings = settingsTemp)
      }
      saveChains(out)
    }
    if(settings$sampler == "SMC") class(out) = c("smcSamplerList", "bayesianOutput")
    else class(out) = c("mcmcSamplerList", "bayesianOutput")
    if(!isFALSE(settings$message)) message("runMCMC terminated after ", round((proc.time() - ptm)[3], 2), " seconds")
    return(out)
    
  ######### END RECURSIVE CALL 
  # MAIN RUN FUNCTION HERE  
  }else{
    
    # a function given as startValue or Z is called once, here, so that the checked values are the ones used
    for(s in if(!restart && sampler != "SMC") c("startValue", if(sampler %in% c("DEzs", "DREAMzs")) "Z")) if(is.function(settings[[s]])){
      value <- if(isTRUE(checkpointRun$resuming) && isCheckpointed(environment())) savedSetting(s) else callStart(settings[[s]], if(sampler == "Twalk") 2)
      if(!is.numeric(value) || !(is.matrix(value) || sampler %in% c("Metropolis", "AM", "DR", "DRAM"))) stop("the function given as ", s, " must return a numeric ", if(sampler %in% c("Metropolis", "AM", "DR", "DRAM")) "vector" else "matrix with one parameter vector per row", call. = FALSE)
      settings[[s]] <- value
    }

    if(!restart && sampler != "SMC"){
      population <- !(sampler %in% c("Metropolis", "AM", "DR", "DRAM"))
      for(s in c("startValue", if(sampler %in% c("DEzs", "DREAMzs")) "Z")){
        value <- settings[[s]]
        if(is.data.frame(value)) stop(s, " must not be a data.frame; use as.matrix()", call. = FALSE)
        if(anyNA(value)) stop(s, " must not contain NA", call. = FALSE)
        if(population && is.numeric(value) && !is.matrix(value) && (length(value) != 1 || sampler == "Twalk")) stop(s, " must be a matrix with one parameter vector per row", if(sampler == "Twalk") " (two rows)" else " or a single number of rows drawn from the prior", ", but is a vector of length ", length(value), call. = FALSE)
      }
      X <- settings$startValue
      if(is.matrix(X) && nrow(X) > 1 && (sampler == "Twalk" || sampler %in% c("DE", "DREAM") && isTRUE(settings$eps == 0)) && nrow(unique(X)) == 1 && ncol(X) == setup$numPars &&
         !(sampler != "Twalk" && all(getDiscrete(settings$discrete, setup$numPars, setup$names, X) | isFixed(setup)))) warning("all rows of startValue are identical, so ", sampler, " cannot move away from this point; give different start values", call. = FALSE)
    }

    # check start values 
    startValue = settings$startValue
    if(sampler %in% c("DE", "DEzs", "DREAM", "DREAMzs") && is.numeric(startValue) && !is.matrix(startValue) && length(startValue) == 1) startValue = NULL # number of chains, not a start value (#293)
    nValues <- if(sampler %in% c("Metropolis", "AM", "DR", "DRAM")) length(startValue) else ncol(startValue)
    if(!restart && sampler != "SMC" && length(nValues) && !is.null(startValue) && nValues != setup$numPars) stop("startValue must have one value per parameter (", setup$numPars, "), but has ", nValues, call. = FALSE)
    draws <- setup$prior$checkStart(startValue)
    usesDiscrete <- sampler %in% c("DE", "DEzs", "DREAM", "DREAMzs") || (sampler == "SMC" && isTRUE(settings$mutate.method == "DE"))
    if(!restart && !isTRUE(settings$currentChain > 1) && !(usesDiscrete && !is.null(settings$discrete)) && is.matrix(draws)){ # fixes #339 (discrete parameters were sampled wrongly without a warning)
      int <- which(apply(draws, 2, function(v) all(v %% 1 == 0) && length(unique(v)) > 1))
      proposal <- if(!usesDiscrete) settings[[if(sampler == "SMC") "proposal" else "proposalGenerator"]]
      if(!is.null(proposal$otherDistribution)) int <- setdiff(int, which(as.logical(proposal$otherDistributionLocation)))
      if(length(int)) warning("BT runMCMC: the prior draws of parameter(s) ", paste(setup$names[int], collapse = ", "), " are all whole numbers. ",
                              if(sampler %in% c("Twalk", "DR", "DRAM")) paste(sampler, "does not support discrete parameters")
                              else if(!usesDiscrete) paste0("If they are discrete, use a proposal with otherDistribution (see createProposalGenerator); otherwise ", sampler, " cannot sample them correctly")
                              else paste0("If they are discrete, give them in the setting discrete; otherwise ", sampler, " cannot sample them correctly"),
                              " (see the help of runMCMC).", call. = FALSE)
    }
    
    
    if (sampler == "Metropolis" || sampler == "AM" || sampler == "DR" || sampler == "DRAM"){
      if(restart == FALSE){
        mcmcSampler <- Metropolis(bayesianSetup = setup, settings = settings)
        mcmcSampler <- sampleMetropolis(mcmcSampler = mcmcSampler, iterations = settings$iterations)
      } else {
        mcmcSampler <- sampleMetropolis(mcmcSampler = previousMcmcSampler, iterations = settings$iterations) 
      }
    }
    
    

    ############## Differential Evolution #####################
    if (sampler == "DE"){
      
      if(restart == F) out <- DE(bayesianSetup = setup, settings = settings)
      else out <- DE(bayesianSetup = previousMcmcSampler, settings = settings)
      
      #out <- DE(bayesianSetup = bayesianSetup, settings = list(startValue = NULL, iterations = settings$iterations, burnin = settings$burnin, eps = settings$eps, parallel = settings$parallel, consoleUpdates = settings$consoleUpdates,
       #            blockUpdate = settings$blockUpdate, currentChain = settings$currentChain))
      
      mcmcSampler = list(
        setup = setup,
        settings = settings,
        chain = out$Draws,
        X = out$X,
        generationsDone = out$generationsDone,
        sampler = "DE"
      )
    }
    
    ############## Differential Evolution with snooker update
    if (sampler == "DEzs"){
      # check z matrix
      if(!is.null(settings$Z)) setup$prior$checkStart(settings$Z,z = TRUE)
      
      if(restart == F) out <- DEzs(bayesianSetup = setup, settings = settings)
      else out <- DEzs(bayesianSetup = previousMcmcSampler, settings = settings)
      
      mcmcSampler = list(
        setup = setup,
        settings = settings,
        chain = out$Draws,
        X = out$X,
        Z = out$Z,
        generationsDone = out$generationsDone,
        sampler = "DEzs"
      )
    }
    
    ############## DREAM   
    if (sampler == "DREAM"){
      
      if(restart == F) out <- DREAM(bayesianSetup = setup, settings = settings)
      else out <- DREAM(bayesianSetup = previousMcmcSampler, settings = settings)

      mcmcSampler = list(
        setup = setup,
        settings = settings,
        chain = out$chains,
        pCR = out$pCR,
        sampler = "DREAM",
        X = out$X,
        generationsDone = out$generationsDone
      )
    }
    
    ############## DREAMzs   
    if (sampler == "DREAMzs"){
        # check z matrix
        if(!is.null(settings[["Z"]])) setup$prior$checkStart(settings[["Z"]], z = TRUE) # exact match, settings$Z matches ZupdateFrequency (#302)
      
        if(restart == F) out <- DREAMzs(bayesianSetup = setup, settings = settings)
        else out <- DREAMzs(bayesianSetup = previousMcmcSampler, settings = settings)
      
        mcmcSampler = list(
        setup = setup,
        settings = settings,
        chain = out$chains,
        pCR = out$pCR,
        sampler = "DREAMzs",
        X = out$X,
        Z = out$Z,
        generationsDone = out$generationsDone
        )
      
    }
    
    if(sampler == "Twalk"){
      if(!restart) mcmcSampler <- Twalk(bayesianSetup = setup, settings = settings)
      else mcmcSampler <- Twalk(bayesianSetup = previousMcmcSampler, settings = settings)
      mcmcSampler$setup <- setup
      mcmcSampler$sampler <- "Twalk"
    }
    
    
    if ((sampler != "SMC")){
      mcmcSampler$info$burnin <- if(restart) firstBurnin else settings$burnin
      mcmcSampler$info$maxThin <- max(settings$thin, if(restart) c(bayesianSetup$settings$thin, bayesianSetup$info$maxThin)) # of all runs, for the rejection rate in summary()
      mcmcSampler$info$recording <- recordingLabels(mcmcSampler, settings, restart, bayesianSetup$info$recording)
      checkFinitePosterior(mcmcSampler$chain)
      class(mcmcSampler) <- c("mcmcSampler", "bayesianOutput")
    }
    
    ############# SMC #####################
    
    if (sampler == "SMC"){

      smcSettings <- settings[intersect(names(settings), names(formals(smcSampler)))]
      mcmcSampler <- do.call(smcSampler, c(list(bayesianSetup = setup), smcSettings))
      mcmcSampler$settings = settings
    }

    # runtime and sessionInfo belong to the run, not to the settings (#152)
    runtime <- proc.time() - ptm
    if(restart && !is.null(previousRuntime)) runtime <- previousRuntime + runtime
    mcmcSampler$info$runtime = runtime
    mcmcSampler$info$sessionInfo = utils::sessionInfo()
    if(!isFALSE(settings$message) && is.null(progressChain$chain)){ # with several chains, shown once at the end
      message("runMCMC terminated after ", round(mcmcSampler$info$runtime[3], 2), " seconds")
    }
    return(mcmcSampler)
  }
}


# calls a function given as start values; n is only passed to functions with arguments
callStart <- function(f, n = NULL) if(!is.null(n) && length(formals(args(f)))) f(n) else f()


#bayesianSetup = bayesianSetup, initialParticles = settings$initialParticles, iterations = settings$iterations, resampling = settings$resampling, resamplingSteps = settings$resamplingSteps, proposal = settings$proposal, adaptive = settings$adaptive, parallel = settings$parallel


#' Complete a settings list with the defaults of a sampler
#' @description Completes a settings list for \code{\link{runMCMC}} with the default values of the given sampler, and optionally reports settings that this sampler does not use. Called by runMCMC and the samplers; call it directly to see the defaults of a sampler.
#' @author Florian Hartig
#' @param settings optional list with settings that are used instead of the defaults
#' @param sampler one of the samplers in \code{\link{runMCMC}} (see \code{\link{getPossibleSamplerTypes}})
#' @param check logical, if TRUE, a message lists the settings that the sampler does not use
#' @details The defaults common to all MCMCs (startValue, iterations, burnin, thin, consoleUpdates, parallel, message and nrChains) are described in \code{\link{runMCMC}}; the sampler-specific settings in the help of the samplers (\code{\link{Metropolis}}, \code{\link{DE}}, \code{\link{DEzs}}, \code{\link{DREAM}}, \code{\link{DREAMzs}}, \code{\link{Twalk}}, \code{\link{smcSampler}}). For "SMC", the defaults are those of the arguments of smcSampler.
#' @return The settings list, with the default of every setting that was not given, and the element sampler. Stops with an error for an unknown sampler, or if burnin is negative or not smaller than iterations.
#' @example inst/examples/applySettingsDefaultHelp.R
#' @seealso \code{\link{runMCMC}}, which uses the settings; \code{\link{getPossibleSamplerTypes}} for the names of the samplers
#' @family samplers
#' @export
applySettingsDefault<-function(settings=NULL, sampler = "DEzs", check = FALSE){
  
  if(is.null(settings)) settings = list()
  
  if(!is.null(sampler)){
    if(!is.null(settings$sampler)) {
      # TODO: this is a bit hacky. The best would prabably be to change the Metropolis function to allow AM, DR and DRAM
      #       arguments and call applySettingsDefault for those
      if (settings$sampler %in% c("AM", "DR", "DRAM") && sampler == "Metropolis") {
        sampler <- settings$sampler
      }
      if(settings$sampler != sampler) {
        warning("sampler argument overwrites an existing settings$sampler in applySettingsDefault. This only makes sense if one wants to take over settings from one sampler to another")
      }
    }
    settings$sampler = sampler
  }
  
  if(!settings$sampler %in% getPossibleSamplerTypes()$BTname) stop("unknown sampler \"", settings$sampler, "\"; possible samplers are ", paste(getPossibleSamplerTypes()$BTname, collapse = ", "))
  

  mcmcDefaults <- list(startValue = NULL,
                          iterations = 10000,
                          burnin = 0,
                          thin = 1,
                          consoleUpdates = 100,
                          parallel = NULL,
                          message = TRUE)
  
  #### Metropolis ####
  if(settings$sampler %in% c("AM", "DR", "DRAM", "Metropolis")){

    defaultSettings <- c(mcmcDefaults, list(optimize = T,
                                               proposalGenerator = NULL,
                                               adapt = F,
                                               adaptationInterval = 500,
                                               adaptationNotBefore = 3000,
                                               DRlevels = 1 ,
                                               proposalScaling = NULL,
                                               adaptationDepth = NULL,
                                               temperingFunction = NULL,
                                               proposalGenerator = NULL,
                                               gibbsProbabilities = NULL))   

    if (settings$sampler %in% c("AM", "DRAM")) defaultSettings$adapt <- TRUE 
    if (settings$sampler %in% c("DR", "DRAM")) defaultSettings$DRlevels <- 2
  }
  
  #### DE Family ####
  if(settings$sampler %in% c("DE", "DEzs")){
    defaultSettings <- c(mcmcDefaults, list(currentChain = 1,
                                               discrete = NULL,
                                               blockUpdate = list("none", 
                                                                  k = NULL, 
                                                                  h = NULL, 
                                                                  pSel = NULL, 
                                                                  pGroup = NULL, 
                                                                  groupStart = 1000, 
                                                                  groupIntervall = 1000)
                                               ))
    
    if (settings$sampler == "DE"){
      defaultSettings$f <- -2.38 # TODO CHECK
      defaultSettings$eps <- 0 # DE only; DEzs uses eps.add (#223)

    }

    if (settings$sampler == "DEzs"){
      defaultSettings$f <- 2.38
      defaultSettings <- c(defaultSettings, list(Z = NULL,
                                                 zUpdateFrequency = 1,
                                                 pSnooker = 0.1,
                                                 pGamma1 = 0.1,
                                                 eps.mult =0.2,
                                                 eps.add = 0))
    }
          
  }
  
  #### DREAM Family ####
  
  if(settings$sampler %in% c("DREAM", "DREAMzs")){  
    defaultSettings <- c(mcmcDefaults, list(nCR = 3,
                                               currentChain = 1,
                                               discrete = NULL,
                                               f = 2.38, 
                                               eps = 0,
                                               e = 5e-2,
                                               DEpairs = 2,
                                               adaptation = 0.2,
                                               updateInterval = 10))

    if (settings$sampler == "DREAM"){
      defaultSettings$pCRupdate <- TRUE
    }
    
    if (settings$sampler == "DREAMzs"){
      defaultSettings = c(defaultSettings, list(
        pCRupdate = FALSE,
        Z = NULL,
        ZupdateFrequency = 10,
        pSnooker = 0.1
      ))
    }  
  }
  
  #### Twalk ####
  
  if (settings$sampler == "Twalk"){
    defaultSettings = c(mcmcDefaults, 
                        list(at = 6, 
                           aw = 1.5, 
                           pn1 = NULL, 
                           Ptrav = 0.4918, 
                           Pwalk = NULL, 
                           Pblow = NULL))
    defaultSettings$parallel = NULL
  }
  
  #### SMC ####
  
  if (settings$sampler == "SMC"){
    # defaults are taken from smcSampler, so that both stay identical
    # defaults must be literals; the deprecated arguments are not added
    defaultSettings = c(lapply(formals(smcSampler)[setdiff(names(formals(smcSampler)), c("bayesianSetup", "iterations", "resampling"))], eval),
                        list(currentChain = 1))
  }
  

  
  ## CHECK DEFAULTS

  if(check){
    nam = c(names(defaultSettings), "sampler", "nrChains", "currentChain",
            "runtime", "sessionInfo", "parallel") # runtime, sessionInfo: settings of older versions (#152)
    if(settings$sampler == "SMC") nam <- c(nam, "iterations", "resampling") # deprecated, smcSampler warns
    
    ind <- which((names(settings) %in% nam == FALSE))
    
    nam_n <- names(settings)[ind]
    if(!is.null(defaultSettings$blockUpdate)){ # misspelled elements, the first one is the type of blocking
      block <- setdiff(names(settings$blockUpdate)[-1], c(names(defaultSettings$blockUpdate), "groups"))
      if(length(block)) nam_n <- c(nam_n, paste0("blockUpdate$", block))
    }
    for(i in seq_along(nam_n)) nam_n[i] <- paste(nam_n[i], " ")
    
    if(length(nam_n) > 0){
      message("Parameter(s) ", nam_n , " not used in ", settings$sampler, "\n")
    }
  }
  
  defaultSettings$nrChains = 1
  settings$runtime <- settings$sessionInfo <- NULL # moved to the sampler's info (#152)
  
  nam = names(defaultSettings)
  
  for (i in 1:length(defaultSettings)){
    if(! nam[i] %in% names(settings)){
      addition = list( defaultSettings[[i]])
      names(addition) = nam[i]
      settings = c(settings, addition)
    }
  }    

  
  if (! is.null(settings$burnin) && ! is.null(settings$iterations)){ # SMC has no iterations
    if (!isTRUE(settings$burnin >= 0)) stop("setting burnin must be 0 or a positive number")
    if (settings$burnin >= settings$iterations) stop("BayesianTools::applySettingsDefault - setting burnin must be smaller than setting iterations, otherwise no samples are recorded")
  }
  if(settings$sampler != "SMC" && !isFALSE(settings$message) && !isTRUE(settings$consoleUpdates > 0)) stop("consoleUpdates must be a positive number")

  return(settings)  
}


#' Start value and proposal generator of the Metropolis sampler
#' @description Creates the default proposal generator of \code{\link{Metropolis}} (a normal proposal with standard deviation 1/50 of the prior range per parameter, or 1 for parameters without two finite bounds, before the scaling factor of \code{\link{createProposalGenerator}}) and the start value (the centre of the prior range, if not given). With settings$optimize = TRUE (ignored for a proposal with otherDistribution), it sets the start value to the optimum of the posterior (with one parameter only if it is not worse than the given start value) and the proposal covariance to the inverse of the negative Hessian there.
#' @author Florian Hartig
#' @param proposalGenerator proposal generator; if NULL, a new one is created
#' @param bayesianSetup an object of class BayesianSetup created by \code{\link{createBayesianSetup}}
#' @param settings list with settings (startValue, optimize, gibbsProbabilities, message)
#' @return A list with the elements proposalGenerator and settings (with the new startValue).
#' @keywords internal
setupStartProposal <- function(proposalGenerator = NULL, bayesianSetup, settings){
  
  # Proposal
  range = (bayesianSetup$prior$upper - bayesianSetup$prior$lower) / 50
  
  if(is.null(settings$startValue)) settings$startValue = (bayesianSetup$prior$upper + bayesianSetup$prior$lower) / 2
  
  if (length(range) != bayesianSetup$numPars) range = rep(1,bayesianSetup$numPars)
  range[!is.finite(range)] = 1 # fixes #349 (infinite prior bounds gave an infinite proposal sd)

  if(is.null(proposalGenerator)){
    proposalGenerator = createProposalGenerator(range, gibbsProbabilities = settings$gibbsProbabilities)
  }

  ####### OPTIMIZATION
  
  if (settings$optimize == T && !is.null(proposalGenerator$otherDistribution)){ # would move discrete start values (#206)
    settings$optimize = FALSE
    if(is.null(settings$message) || settings$message == TRUE) message("BT runMCMC: optimize = TRUE is ignored for a proposalGenerator with otherDistribution; the start values and covariance are used as given")
  }
  
  if (settings$optimize == T && !isTRUE(checkpointRun$resuming)){
    if(is.null(settings$message) || settings$message == TRUE){
    message("BT runMCMC: trying to find optimal start and covariance values")
    }
    
    target <- function(x){
      out <- bayesianSetup$posterior$density(x)
      if (out == -Inf) out =  -1e20 # rnorm(1, mean = -1e20, sd = 1e-20)
      return(out)
    }
    
    try( {
      if(bayesianSetup$numPars > 1) optresul <- optim(par=settings$startValue,fn=target, method="Nelder-Mead", hessian=F, control=list("fnscale"=-1, "maxit" = 10000))
      else {
        lower = if (is.null(bayesianSetup$prior$lower)) -Inf else bayesianSetup$prior$lower
        upper = if (is.null(bayesianSetup$prior$upper)) Inf else bayesianSetup$prior$upper
        method = if (all(is.finite(c(lower, upper)))) "Brent" else "L-BFGS-B" # Brent needs finite bounds (#349)
        optresul <- optim(par=settings$startValue,fn=target, method=method, hessian=F, control=list("fnscale"=-1, "maxit" = 10000), lower = lower, upper = upper)
      }
      # Brent ignores the start value and can end at a worse point, e.g. in a region where the density is zero or constant
      if(bayesianSetup$numPars == 1){
        seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE) # a likelihood that draws random numbers must not change seeded runs
        if(optresul$value < target(settings$startValue)) optresul$par = settings$startValue
        if(!is.null(seed)) assign(".Random.seed", seed, envir = globalenv())
      }
      if(optresul$value == -1e20) optresul$par = settings$startValue
      settings$startValue = optresul$par
      outside = FALSE
      hessian = numDeriv::hessian(function(x) {out <- target(x); if (out == -1e20) outside <<- TRUE; out}, optresul$par)
      
     
      # keep the start covariance if the Hessian reaches outside the prior (mode on a bound: near-zero covariance) or nearPD fails (e.g. flat posterior)
      covariance = if (outside) NULL else tryCatch(as.matrix(Matrix::nearPD(MASS::ginv(-hessian))$mat), error = function(e) NULL)
      if (!is.null(covariance)) proposalGenerator$covariance = covariance
      #proposalGenerator$covariance = MASS::ginv(-optresul$hessian)
      
      if(is.null(settings$message) || settings$message == TRUE){
      message("BT runMCMC: Optimization finished, setting startValues to ",
              paste(signif(settings$startValue, 4), collapse = " "), " - Setting covariance to ",
              paste(apply(signif(proposalGenerator$covariance, 4), 1, paste, collapse = " "), collapse = "; "))
      }
      
      proposalGenerator = updateProposalGenerator(proposalGenerator)
      
    }
    , silent = FALSE)
  }  
  out = list(proposalGenerator = proposalGenerator, settings = settings)
  return(out)
}

#' List the samplers of runMCMC and their properties
#' @description Lists the samplers that \code{\link{runMCMC}} accepts, and whether they can sample a single parameter and continue a previous run.
#' @return A list with the elements BTname (the sampler names for the argument sampler of runMCMC), univariatePossible (logical: can sample a posterior with one parameter) and restartable (logical: a run can be continued by passing its output to runMCMC), each with one entry per sampler, and the unused empty lists possibleSettings and possibleSettingsName.
#' @seealso \code{\link{applySettingsDefault}} for the settings of each sampler
#' @examples
#' samplers <- getPossibleSamplerTypes()
#' samplers$BTname
#' # samplers whose runs cannot be continued
#' samplers$BTname[!samplers$restartable]
#' @family samplers
#' @export
#' @author Florian Hartig
getPossibleSamplerTypes <- function(){
  
  out = list(
    BTname = c("AM", "DR", "DRAM", "Metropolis", "DE", "DEzs", "DREAM", "DREAMzs", "Twalk", "SMC"),
    possibleSettings = list() ,
    possibleSettingsName = list() ,
    
    univariatePossible = c(T, T, T, T, T, T, T, T, T, T),
    restartable = c(T, T, T, T, T, T, T, T, T, F)
  )

  return(out)
} 