#' Evaluate a function for a matrix of parameter vectors, optionally in parallel
#' 
#' @description Turns a function of one parameter vector into a function that evaluates a matrix of parameter vectors (one per row), either serially or in parallel on an R socket cluster. \code{\link{createLikelihood}} and \code{\link{createBayesianSetup}} use it for parallel = TRUE, "auto" or a number of cores.
#' 
#' @param fun function to be changed to parallel execution; takes one parameter vector
#' @param parallel FALSE (default): the rows are evaluated one after the other, without cluster. TRUE or "auto": a cluster with n-1 of the n detected cores. A number: a cluster with this number of workers (an error if it exceeds the number of detected cores). Other values, including "external", give an error; "external" is handled by \code{\link{createLikelihood}}.
#' @param parallelOptions a list with the elements 'packages', 'variables' and 'dlls' (see Details); only used with a cluster.
#' 
#' * 'packages': names of the R packages required to run fun; "all" (default): all attached packages.
#' * 'variables': names of the objects in the global environment needed to run fun; "all" (default): all objects of the global environment.
#' * 'dlls': paths of the DLLs needed to run fun; "all": all loaded DLLs; NULL (default): none.
#' 
#' @details With a cluster, the packages, objects and DLLs given in parallelOptions are loaded on the workers when the cluster is created; elements that are not given keep their default, and an element set to NULL loads nothing. By default, all attached packages and all objects of the global environment are copied, which can be slow for a large workspace. Instead, the packages and objects can be listed explicitly, or functions of packages can be called with their namespace in fun (e.g. BayesianTools::VSEM() instead of VSEM()).
#' 
#' With a cluster, an error of fun for one parameter row gives -Inf for that row and a message in the main process (during \code{\link{runMCMC}}, repeated messages are not shown).
#' 
#' @return A list with the elements parallelFun, a function(parMat, ...) that evaluates fun for each row of the matrix parMat (further arguments are passed to fun) and returns a vector with one value per row, or a matrix with one row per parameter vector if fun returns several values; and cl, the cluster (an object of class cluster; a character string without cluster). Stop the cluster with parallel::stopCluster(cl), or with \code{\link{stopParallel}} for a BayesianSetup.
#' 
#' @note Can be used to make functions compatible with the package sensitivity, which evaluates a matrix of parameter vectors.
#' @family BayesianSetup
#' 
#' @author Florian Hartig
#' @example /inst/examples/generateParallelExecuter.R
#' @export
#' 
generateParallelExecuter <- function(fun, parallel = F, parallelOptions = list(variables = "all", packages = "all", dlls = NULL)){
  
  if (parallel == F){
    parallelFun <- function(parMat, ...){
      res <- apply(parMat, 1, fun, ...)
      if(! is.null(dim(res))) res = t(res) # to have results row-wise if multiple results are returned
      return(res)
    } 
    cl <- "Cluster not defined for bayesianSetup if parallel = FALSE"
  }else{
    
    #library(foreach)
    #library(iterators)
   # library(parallel)
    if (is.numeric(parallel)){ # checked first, because 1 == TRUE
      cores <- parallel
      if (cores > parallel::detectCores()) stop("BayesianTools: error - more cores specified than available on this machine")
    } else if (isTRUE(parallel) || identical(parallel, "auto")){
      cores <- parallel::detectCores() - 1
    } else stop("BayesianTools: error wrong argument to parallel")
    
    # get variables, packages, dlls in current workspace here if defaults are set in parameters
    
    cl <- parallel::makeCluster(cores)
    
    
    # update the parallelOptions based on user settings.
    defaultParallelOptions <- list(variables = "all", packages = "all", dlls = NULL)
    parallelOptions <- modifyList(defaultParallelOptions, as.list(parallelOptions)) # as.list: parallelOptions = NULL
    
    
    # get loaded packages
    if(is.null(parallelOptions$packages[1])) packages <- parallelOptions$packages
    else if(parallelOptions$packages[1] == "all") packages <- (.packages())
    else packages <- parallelOptions$packages
    
    # get loaded DLLs
    if(is.null(parallelOptions$dlls[1])) dlls <- parallelOptions$dlls
    else if(parallelOptions$dlls[1] == "all"){
      tmpdlls <- getLoadedDLLs()
      dlls <- vector(mode = "character", length = length(tmpdlls))
      counter <- 0
      for(i in tmpdlls){
        counter <- counter+1
        dlls[counter] <- i[[2]]
      }
    }else dlls <- unlist(parallelOptions$dlls)
 
    
    # get objects in global environment
    if(is.null(parallelOptions$variables[1])) objects = NULL
    else if(parallelOptions$variables[1] == "all") objects <- ls(envir = .GlobalEnv)
    else objects <- unlist(parallelOptions$variables)

    # function to export packages and dlls
    packageFun <- function(packages = NULL, dlls = NULL) {
      if(!is.null(packages)){
      for(i in packages) library(i, character.only = TRUE)
      }
      if(!is.null(dlls)){
       for(i in dlls) try(dyn.load(i), silent = T)
      }
    }
  
    # export packages, dlls and objects to cluster
    parallel::clusterCall(cl, packageFun, packages, dlls)
    parallel::clusterExport(cl, varlist = objects)
    
    #doParallel::registerDoParallel(cl)
    

    
    
    # fixes #300: errors on the workers are returned as values and reported in the main process,
    # where worker output is visible; the wrapper lives in a small environment to keep transfers small
    safeFun <- local(function(x, ...) tryCatch(fun(x, ...), error = function(e) e),
                     envir = list2env(list(fun = fun), parent = globalenv()))
    parallelFun <- function(parMat, ...){
      if (!clusterValid(cl)) stop("the cluster for the parallel evaluation was stopped, e.g. by stopParallel(), or belongs to another R session. Create the BayesianSetup again, or continue an MCMC run with out <- runMCMC(out), which creates a new cluster, and use the new output.", call. = FALSE)
      res <- parallel::parLapply(cl = cl, lapply(seq_len(nrow(parMat)), function(i) parMat[i, ]), safeFun, ...)
      for (i in which(vapply(res, inherits, logical(1), what = "error"))){
        likelihoodMessage("error", 1, "BayesianTools warning: error in the likelihood for parameters ", paste(parMat[i, ], collapse = " "),
                ": ", conditionMessage(res[[i]]), "; set to -Inf", text = conditionMessage(res[[i]]))
        res[[i]] <- -Inf
      }
      if (all(lengths(res) == 1)) return(unlist(res))
      return(do.call(rbind, res)) # results row-wise if multiple results are returned
    }
#     parallelFun <- function(parMat){
#       res <- foreach::foreach(parMat=iter(parMat, by='row'), .combine = "rbind", .packages = "BayesianTools")%dopar%{
#         fun
#       }
#       if(! is.null(dim(res))) res = t(res) # to have results row-wise if multiple results are returned
#       return(res)
#    }
    message("parallel function execution created with ", cores, " cores.")
    
  } 
  
  return(list(parallelFun = parallelFun, cl = cl))
}


# FALSE if a cluster was stopped or belongs to another R session; a connection number may be reused, so its conn_id is compared as well
clusterValid <- function(cl) tryCatch(all(vapply(cl, function(n) identical(attr(getConnection(as.integer(n$con)), "conn_id"), attr(n$con, "conn_id")), NA)), error = function(e) FALSE)


# fixes #199: the cluster stored in a BayesianSetup is invalid in a new R session (or after stopParallel());
# a continued run then creates a new cluster with the same number of cores and the same parallelOptions
renewParallelSetup <- function(setup){
  if(!is.null(setup$fixed)){ # setup from fixParameters(): renew the full setup and fix the parameters again
    full <- renewParallelSetup(setup$fixed$fullSetup)
    return(if(identical(full$likelihood$cl, setup$likelihood$cl)) setup else suppressMessages(fixParameters(full, setup$fixed$which, setup$fixed$values)))
  }
  cl <- setup$likelihood$cl
  if(!inherits(cl, "cluster")) return(setup)
  if(clusterValid(cl)) return(setup)
  env <- environment(setup$likelihood$density)
  if(!is.function(env$likelihood)) stop("the cluster of this likelihood can not be recreated (e.g. a likelihood taken from a setup of fixParameters()); create the BayesianSetup again", call. = FALSE)
  message("BayesianTools: the cluster for the parallel likelihood is no longer available (e.g. in a new R session); creating a new one.")
  setup$likelihood <- createLikelihood(env$likelihood, names = env$names, parallel = length(cl), catchDuplicates = env$catchDuplicates,
                                       sampler = env$sampler, parallelOptions = env$parallelOptions)
  setup$posterior <- createPosterior(setup$prior, setup$likelihood)
  return(setup)
}


# renewParallelSetup() for the output of runMCMC(); in a list, all chains that shared the old cluster get the same new one
renewCluster <- function(sampler){
  setup <- getSetup(sampler)
  newSetup <- renewParallelSetup(setup)
  if(identical(newSetup$likelihood$cl, setup$likelihood$cl)) return(sampler)
  if(inherits(sampler, c("mcmcSamplerList", "smcSamplerList"))){
    for(i in seq_along(sampler)) if(identical(sampler[[i]]$setup$likelihood$cl, setup$likelihood$cl)) sampler[[i]]$setup <- newSetup
  } else sampler$setup <- newSetup
  sampler
}
