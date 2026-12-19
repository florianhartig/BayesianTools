#' Main wrapper function to start MCMCs, particle MCMCs and SMCs
#' @author Florian Hartig
#' @param bayesianSetup either a BayesianSetup (see \code{\link{createBayesianSetup}}), a function, or a BayesianOutput created by runMCMC. The latter allows to continue a previous MCMC run. See details for how to restart a sampler. 
#' @param sampler sampling algorithm to be run. Default is DEzs. Options are "Metropolis", "AM", "DR", "DRAM", "DE", "DEzs", "DREAM", "DREAMzs", "Twalk", "SMC". For details see the help of the individual functions. For "SMC", the settings are the arguments of \code{\link{smcSampler}} (e.g. initialParticles, ess.limit, resamplingSteps); iterations, burnin, thin and startValue do not apply, and nrChains runs independent SMCs. 
#' @param settings list with settings for each sampler (a value that is not a list gives an error). If a setting is not provided, defaults (see \code{\link{applySettingsDefault}}) will be used. When continuing a run, settings that are not provided or given as NULL keep the values of the previous run.
#' @details The runMCMC function can be started with either one of 
#' 
#' 1. an object of class BayesianSetup with prior and likelihood function (created with \code{\link{createBayesianSetup}}). check if appropriate parallelization options are used - many samplers can make use of parallelization if this option is activated when the class is created.
#' 2.  a log posterior or other target function, 
#' 3.  an object of class BayesianOutput created by runMCMC. The latter allows to continue a previous MCMC run. The continued run behaves as one longer run: it starts from the last state, applies no second burn-in and keeps the thinning. If the BayesianSetup evaluates the likelihood on a cluster (parallel = TRUE or a number of cores) and this cluster is no longer available, e.g. in a new R session or after \code{\link{stopParallel}}, a new cluster with the same number of cores and parallelOptions is created and stored in the returned object (the cores must be available, and the objects the likelihood needs must exist in the new session). 
#' 
#' Settings for the sampler are provided as a list. You can see the default values by running \code{\link{applySettingsDefault}} with the respective sampler name. The following settings can be used for all MCMCs:
#' 
#' * startValue (no default) start values for the MCMC. For the DE family samplers, this is a matrix with one row per internal chain, a number giving the population size (number of internal chains, sampled from the prior), or a function that samples the population; see the help of the samplers for the required minimal population (DE: more chains than parameters; DREAM: at least DEpairs + 2). If start values are not provided, they are sampled from the prior. Start values given in settings that lie outside the prior give an error (start values drawn from the prior sampler give a warning). A run in which no recorded sample has a finite posterior stops with an error.
#' * iterations (10000) the MCMC iterations
#' * burnin (0) number of iterations that are not recorded; must be smaller than iterations. When a run is continued, the burn-in is not applied again unless burnin is given in settings
#' * thin (1) thinning while sampling 
#' * consoleUpdates (100) update frequency of the progress bar, in iterations (generations for DE and DREAM samplers, steps per walker for Twalk). In an interactive R session the bar is redrawn in place; otherwise (e.g. Rscript, knitr) a line is printed at most every 10 % from 10 seconds on, and at the end of each chain. logp is the current log posterior (the median over the internal chains of population samplers)
#' * parallel (NULL) whether parallelization is to be used
#' * message (TRUE) if progress messages are to be printed
#' * nrChains (1) the number of independent MCMC chains to be run (a positive whole number). Note that this is not controlling the internal number of chains in population MCMCs such as DE, so if you run nrChains = 3 with a DEzs startValue that is a 4xparameter matrix (= 4 internal chains), you will run independent DEzs runs with 4 internal chains each. 
#' 
#' The MCMC samplers will have a number of additional settings, which are described in the Vignette (run vignette("BayesianTools", package="BayesianTools") and in the help of the samplers. See \code{\link{Metropolis}} for Metropolis based samplers, \code{\link{DE}} and \code{\link{DEzs}} for standard differential evolution samplers, \code{\link{DREAM}} and \code{\link{DREAMzs}} for DREAM sampler, \code{\link{Twalk}} for the Twalk sampler, and \code{\link{smcSampler}} for Sequential Monte Carlo sampling. Note that the samplers "AM", "DR", and "DRAM" are special cases of the "Metropolis" sampler and are shortcuts for predefined settings ("AM": adapt=TRUE; "DR": DRlevels=2; "DRAM": adapt=TRUE, DRlevels=2).
#' 
#' Note that even if you specify parallel = T, this will only turn on internal parallelization of the samplers. The independent samplers controlled by nrChains are not evaluated in parallel, so if time is an issue it will be better to run the MCMCs individually and then combine them via \code{\link{createMcmcSamplerList}} into one joint object. 
#' 
#' Note that DE and DREAM variants as well as T-walk start from a population (for SMC, use the setting initialParticles). For the DE family, startValue can be a matrix with one row per internal chain, a number of internal chains, or a function (see above); T-walk needs a matrix with two rows, one for each of its two walkers, or a function (see \code{\link{Twalk}}). Default (NULL) sets the population size for DE to 3 x dimensions of parameters, for DREAM to the larger of 4 and 2 x dimensions of parameters and for DEzs and DREAMzs to three, sampled from the prior. Note also that the zs variants of DE and DREAM require two populations, the current population and the z matrix (a kind of memory) - if you want to set both, provide the population as startValue and the z matrix as the setting Z.
#' 
#' Discrete parameters can be sampled with "Metropolis", "AM" and "SMC" (mutate.method = "Metropolis") using a proposal generator with otherDistribution, see \code{\link{createProposalGenerator}}, and with "DE", "DEzs", "DREAM", "DREAMzs" and "SMC" (mutate.method = "DE") using the setting discrete for parameters with whole-number values, see \code{\link{DEzs}}. "DR", "DRAM" and "Twalk" do not support them. For the samplers that do not support them, a discrete parameter can be given a continuous prior (e.g. uniform on 0.5 to 4.5 for the values 1 to 4) and be rounded in the likelihood; its samples then need to be rounded as well.
#' 
#' setting startValue for sampling with nrChains > 1 : if you want to provide different start values for the different chains, provide them as a list
#' 
#' @return The function returns an object of class mcmcSampler (if one chain is run) or mcmcSamplerList. Both have the superclass bayesianOutput. The runtime and the sessionInfo of the run are stored in out$info$runtime and out$info$sessionInfo (for mcmcSamplerList: per chain). It is possible to extract the samples as a coda object or matrix with \code{\link{getSample}}. Other S3 classes that are implemented include \code{\link{summary.mcmcSampler}} or \code{\link{summary.mcmcSamplerList}}, \code{\link{print.mcmcSampler}} or \code{\link{print.mcmcSamplerList}}, \code{\link{plot.mcmcSampler}} or \code{\link{plot.mcmcSamplerList}}
#' 
#' 
#' It is also possible to summarize the posterior as a new prior via \code{\link{createPriorDensity}}.
#' @example /inst/examples/mcmcRun.R
#' @seealso \code{\link{createBayesianSetup}} 
#' @export 
runMCMC <- function(bayesianSetup , sampler = "DEzs", settings = NULL){
  
  ptm <- proc.time()  
  if(!is.null(settings) && !is.list(settings)) stop("settings must be a list, e.g. settings = list(iterations = 3000)")
 
  ######## RESTART ########## 
  
  if("bayesianOutput" %in% class(bayesianSetup)){
    
    # TODO - the next statements should have assertions in case someone overwrites the existing setting or similar
    
    previousMcmcSampler <- bayesianSetup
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
    
    # overwrite new settings; NULL keeps the previous value instead of deleting the entry (#302)
    for(name in names(settings)) if(!is.null(settings[[name]])) previousSettings[[name]] <- settings[[name]]
    
    settings <- previousSettings
    settings$runtime <- settings$sessionInfo <- NULL # moved to info (#152)
    if(!burninGiven) settings$burnin <- 0 # fixes #291, #306 (no second burn-in when continuing a run)
    
    # Check if previous settings will be new default
    
    previousMcmcSampler$settings <- applySettingsDefault(settings = settings, sampler = settings$sampler, check = TRUE)
    
    restart <- TRUE

    
  ## NOT RESTART STARTS HERE ###################
    
  }else if(inherits(bayesianSetup, "BayesianSetup")){
    restart <- FALSE

    if(is.null(settings$parallel)) settings$parallel <- bayesianSetup$parallel
    if(is.numeric(settings$parallel)) settings$parallel <- TRUE      

    setup <- checkBayesianSetup(bayesianSetup, parallel = settings$parallel)
    settings <- applySettingsDefault(settings = settings, sampler = sampler, check = TRUE)
  } else stop("runMCMC requires a class of type BayesianOutput or BayesianSetup")
  
  ###### END RESTART ##############
  
  
  # TODO - the following statement should be removed once all further functions access settings$sampler instead of sampler
  # At the moment only the same sampler can be used to restart sampling.
  sampler = settings$sampler
  
  #### Assertions
  if(!is.numeric(settings$nrChains) || length(settings$nrChains) != 1 || !isTRUE(settings$nrChains >= 1 && settings$nrChains %% 1 == 0)) stop("nrChains must be a positive whole number, but is ", paste(settings$nrChains, collapse = ", "))
  if(!restart && setup$numPars == 1) if(!getPossibleSamplerTypes()$univariate[which(getPossibleSamplerTypes()$BTname == settings$sampler)]) stop("This sampler can not be applied to a univariate distribution")

  if(restart == T) if(!getPossibleSamplerTypes()$restartable[which(getPossibleSamplerTypes()$BTname == settings$sampler)]) stop("This sampler can not be restarted")
  
  # fixes #199: a new cluster if the stored one is no longer available (after the checks, so that a run that stops creates none);
  # in a list, all chains that shared the old cluster get the same new one
  if(restart){
    newSetup <- renewParallelSetup(setup)
    if(!identical(newSetup$likelihood$cl, setup$likelihood$cl)){
      if(inherits(previousMcmcSampler, "mcmcSamplerList")){
        for(i in seq_along(previousMcmcSampler)) if(identical(previousMcmcSampler[[i]]$setup$likelihood$cl, setup$likelihood$cl)) previousMcmcSampler[[i]]$setup <- newSetup
      } else previousMcmcSampler$setup <- newSetup
      setup <- newSetup
    }
  }
  
  ########### Recursive call for multiple chains or restarting a sampler list
  if(settings$nrChains > 1 ||
     (restart && inherits(bayesianSetup, "mcmcSamplerList"))){

    # Initialize output list
    out<- list()
    
    # Run several samplers
    on.exit(progressChain$chain <- NULL, add = TRUE)
    for(i in 1:settings$nrChains){
      progressChain$chain <- c(i, settings$nrChains) # "chain i/n" in the progress bar (#324)
      
      settingsTemp <- settings
      settingsTemp$nrChains <- 1 # avoid infinite loop
      settingsTemp$currentChain <- i
      
      if(restart){
        out[[i]] <- runMCMC(bayesianSetup = previousMcmcSampler[[i]], settings = settingsTemp)
      }else{
        if(is.list(settings$startValue)) settingsTemp$startValue = settings$startValue[[i]]
        out[[i]] <- runMCMC(bayesianSetup = setup, sampler = settings$sampler, settings = settingsTemp)
      }
    }
    if(settings$sampler == "SMC") class(out) = c("smcSamplerList", "bayesianOutput")
    else class(out) = c("mcmcSamplerList", "bayesianOutput")
    return(out)
    
  ######### END RECURSIVE CALL 
  # MAIN RUN FUNCTION HERE  
  }else{
    
    # check start values 
    startValue = settings$startValue
    if(sampler %in% c("DE", "DEzs", "DREAM", "DREAMzs") && is.numeric(startValue) && length(startValue) == 1) startValue = NULL # number of chains, not a start value (#293)
    draws <- setup$prior$checkStart(startValue)
    if((sampler %in% c("DE", "DEzs", "DREAM", "DREAMzs", "Twalk") || (sampler == "SMC" && isTRUE(settings$mutate.method == "DE"))) && !restart && !isTRUE(settings$currentChain > 1) && (sampler == "Twalk" || is.null(settings$discrete)) && is.matrix(draws)){ # fixes #339 (discrete parameters were sampled wrongly without a warning)
      int <- which(apply(draws, 2, function(v) all(v %% 1 == 0) && length(unique(v)) > 1))
      if(length(int)) warning("BT runMCMC: the prior draws of parameter(s) ", paste(setup$names[int], collapse = ", "), " are all whole numbers. ",
                              if(sampler == "Twalk") "Twalk does not support discrete parameters" else paste0("If they are discrete, give them in the setting discrete; otherwise ", sampler, " cannot sample them correctly"),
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
        lCR = out$lCR,
        X = out$X,
        delta = out$delta,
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
        JumpRates = out$JumpRates,
        X = out$X,
        Z = out$Z,
        generationsDone = out$generationsDone
        )
      
    }
    
    if(sampler == "Twalk"){
      if(!restart){
        if(is.null(settings$startValue)){
          settings$startValue = bayesianSetup$prior$sampler(2)
        }
        mcmcSampler <- Twalk(bayesianSetup = setup, settings = settings)
      }else{
        mcmcSampler <- Twalk(bayesianSetup = previousMcmcSampler, settings = settings)
      }
      mcmcSampler$setup <- setup
      mcmcSampler$sampler <- "Twalk"
    }
    
    
    if ((sampler != "SMC")){
      mcmcSampler$info$burnin <- if(restart) firstBurnin else settings$burnin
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
    if(is.null(settings$message) || settings$message == TRUE){
      message("runMCMC terminated after ", round(mcmcSampler$info$runtime[3], 2), " seconds")
    }
    return(mcmcSampler)
  }
}


#bayesianSetup = bayesianSetup, initialParticles = settings$initialParticles, iterations = settings$iterations, resampling = settings$resampling, resamplingSteps = settings$resamplingSteps, proposal = settings$proposal, adaptive = settings$adaptive, parallel = settings$parallel


#' Provides the default settings for the different samplers in runMCMC
#' @author Florian Hartig
#' @param settings optional list with parameters that will be used instead of the defaults
#' @param sampler one of the samplers in \code{\link{runMCMC}} 
#' @param check logical determines whether parameters should be checked for consistency
#' @details 
#' 
#' The following settings can be used for all MCMCs:
#' 
#' startValue (no default) start values for the MCMC. For the DE family samplers, a matrix with one row per internal chain, a number giving the population size, or a function. If start values are not provided, they are sampled from the prior.
#' 
#' iterations (10000) the MCMC iterations
#' 
#' burnin (0) number of iterations that are not recorded, smaller than iterations; not applied again when a run is continued, unless given
#' 
#' thin (1) thinning while sampling
#' 
#' consoleUpdates (100) update frequency of the progress bar
#' 
#' parallel (NULL) whether parallelization is to be used
#' 
#' message (TRUE) if progress messages are to be printed
#' 
#' nrChains (1) the number of independent MCMC chains to be run. Note that this is not controlling the internal number of chains in population MCMCs such as DE, so if you run nrChains = 3 with a DEzs startValue that is a 4xparameter matrix (= 4 internal chains), you will run independent DEzs runs with 4 internal chains each.
#' 
#' For more details, see \code{\link{runMCMC}} 
#' 
#' 
#' @example inst/examples/mcmcRun.R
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
  
  if(!settings$sampler %in% getPossibleSamplerTypes()$BTname) stop("trying to set values for a sampler that does not exist")
  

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
    for(i in 1:length(nam_n)) nam_n[i] <- paste(nam_n[i], " ")
    
    if(length(ind) > 0){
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
    if (settings$burnin >= settings$iterations) stop("BayesianTools::applySettingsDefault - setting burnin must be smaller than setting iterations, otherwise no samples are recorded")
  }

  return(settings)  
}


#' Help function to find start values and proposalGenerator settings
#' @author Florian Hartig
#' @param proposalGenerator proposal generator
#' @param bayesianSetup either an object of class bayesianSetup created by \code{\link{createBayesianSetup}} (recommended), or a log target function 
#' @param settings list with settings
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
  
  if (settings$optimize == T){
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
      settings$startValue = optresul$par
      outside = FALSE
      hessian = numDeriv::hessian(function(x) {out <- target(x); if (out == -1e20) outside <<- TRUE; out}, optresul$par)
      
     
      if (!outside) proposalGenerator$covariance = as.matrix(Matrix::nearPD(MASS::ginv(-hessian))$mat) # Hessian outside the prior (mode on a bound) gave a near-zero covariance; keep the start covariance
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

#' Returns possible sampler types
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