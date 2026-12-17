#' Factory to generate a parallel executor of an existing function
#' 
#' @param fun function to be changed to parallel execution
#' @param parallel should a parallel R cluster be used? If set to T, the operating system will automatically detect the available cores and n-1 of the available n cores will be used. Alternatively, you can manually set the number of cores to be used
#' @param parallelOptions a list containing three lists.
#' 
#' * First, 'packages': determines the R packages required to run the likelihood function. 
#' * Second, 'variables': the objects in the global environment needed to run the likelihood function. 
#' * Third, 'dlls': the DLLs needed to run the likelihood function (see Details).
#' 
#' @details For parallelization, if option T is selected, an automatic parallelization is tried via R. Alternatively, "external" can be selected on the assumption that the likelihood has already been parallelized. In the latter case, a matrix with parameters as columns must be accepted. You can also specify which packages, objects and DLLs are exported to the cluster. By default, a copy of your workspace is exported, but depending on your workspace, this can be inefficient. As an alternative, you can specify the environments and packages in the likelihood function (e.g. BayesianTools::VSEM() instead of VSEM()).
#' 
#' With a cluster, an error of fun for one parameter row gives -Inf for that row and a message in the main process.
#' 
#' @note Can be used to make functions compatible with library sensitivity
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
      res <- parallel::parLapply(cl = cl, lapply(seq_len(nrow(parMat)), function(i) parMat[i, ]), safeFun, ...)
      for (i in which(vapply(res, inherits, logical(1), what = "error"))){
        message("BayesianTools warning: error in the likelihood for parameters ", paste(parMat[i, ], collapse = " "),
                ": ", conditionMessage(res[[i]]), "; set to -Inf")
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


# fixes #199: the cluster stored in a BayesianSetup is invalid in a new R session (or after stopParallel());
# a continued run then creates a new cluster with the same number of cores and the same parallelOptions
renewParallelSetup <- function(setup){
  if(!is.null(setup$fixed)){ # setup from fixParameters(): renew the full setup and fix the parameters again
    full <- renewParallelSetup(setup$fixed$fullSetup)
    return(if(identical(full$likelihood$cl, setup$likelihood$cl)) setup else suppressMessages(fixParameters(full, setup$fixed$which, setup$fixed$values)))
  }
  cl <- setup$likelihood$cl
  if(!inherits(cl, "cluster")) return(setup)
  # a connection number may be reused in a new session, so its conn_id is compared as well
  valid <- tryCatch(all(vapply(cl, function(n) identical(attr(getConnection(as.integer(n$con)), "conn_id"), attr(n$con, "conn_id")), NA)), error = function(e) FALSE)
  if(valid) return(setup)
  env <- environment(setup$likelihood$density)
  if(!is.function(env$likelihood)) stop("the cluster of this likelihood can not be recreated (e.g. a likelihood taken from a setup of fixParameters()); create the BayesianSetup again", call. = FALSE)
  message("BayesianTools: the cluster for the parallel likelihood is no longer available (e.g. in a new R session); creating a new one.")
  setup$likelihood <- createLikelihood(env$likelihood, names = env$names, parallel = length(cl), catchDuplicates = env$catchDuplicates,
                                       sampler = env$sampler, parallelOptions = env$parallelOptions)
  setup$posterior <- createPosterior(setup$prior, setup$likelihood)
  return(setup)
}
