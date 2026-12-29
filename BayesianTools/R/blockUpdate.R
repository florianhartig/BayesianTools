
#' Determine the groups of correlated parameters
#' @author Stefan Paul
#' @param chain array (generations x columns x internal chains) of the population sampled so far: the parameters followed by the log posterior, log likelihood and log prior
#' @param blockSettings a list with settings
#' @return list with cT (group of each parameter), pGroup and pSel, as used by getBlock
#' @keywords internal
updateGroups <- function(chain,blockSettings){
  
  settings <- getBlockSettings(blockSettings)
  blockUpdateType  <- settings$blockUpdateType
  nPar <- ncol(chain)-3
  if(nPar == 1) blockUpdateType <- "single" # a single parameter forms one group
  
  switch(blockUpdateType,
         "single" = {cT <- 1},
         "correlation" = {
         ## (Pair wise) Correlation in the parameters
         cormat <- abs(suppressWarnings(cor(chain[,1:(ncol(chain)-3),sample(1:dim(chain)[3],1)]))) # constant parameters give NA, set to 0 below
         diag(cormat) <- 0
         # Correct for NA and Inf values as this could cause error in as.dist()
         cormat[c(which(is.na(cormat)),which(cormat == Inf),which(cormat == -Inf)) ] <- 0
         tree <- hclust(as.dist(1-cormat))  # get tree based on distance(dissimilarity = 1-cor).
         if(is.null(settings$k) && is.null(settings$h)) settings$h <- 0.5 # default (#209): group parameters with |cor| >= 0.5
         cT <- cutree(tree, k = settings$k, h = settings$h) # get groups. With h we can manipulate the strength of the interaction.
         },
         "user" = { 
          cT <-  settings$groups
          if(length(cT) != nPar || anyNA(cT)) stop("blockUpdate: groups must give a group (not NA) for each parameter")
           },
         "random" = {
           k <- if(is.null(settings$k)) min(2, nPar) else settings$k # default (#209): two groups
           if(k > nPar) stop("blockUpdate: k must not be larger than the number of parameters")
           pool <- c(1:k, sample(1:k, nPar - k, replace = TRUE))
           cT <- sample(pool)
         },
         stop("blockUpdate must be a list whose first element is \"none\", \"correlation\", \"random\" or \"user\", but is \"", blockUpdateType, "\"")
  )
  
  pSel <- settings$pSel
  if(is.null(pSel)) pSel = rep(1,nPar)
  return(list(cT = cT, pGroup = settings$pGroup, pSel = pSel))
}


#' Determine the parameters in the block update
#' @param blockSettings list with cT (group of each parameter), pGroup and pSel, as returned by updateGroups
#' @return indices of the parameters to be updated
#' @keywords internal
getBlock <- function(blockSettings){
  groups <- blockSettings$cT
  pGroup <- blockSettings$pGroup
  pSel <- blockSettings$pSel
  
  
  groupIds = sort(unique(groups)) # group numbers need not be consecutive, e.g. c(1,1,3)
  nGroups = length(groupIds)
  if(nGroups == 1) return(1:length(groups))
  if (is.null(pGroup)) pGroup = rep(1,nGroups)
  if(length(pSel) > nGroups) pSel <- pSel[1:nGroups]
  pSel = c(pSel, rep(0,nGroups - length(pSel)))
  groupsToSample = sample.int(nGroups, 1, prob = pSel)
  
  if(length(pGroup) < nGroups) stop("blockUpdate: pGroup needs one value per group")
  if(groupsToSample > sum(pGroup[1:nGroups] > 0)) stop("blockUpdate: pSel selects more groups at once than there are groups with pGroup > 0; give pSel, e.g. pSel = 1")
  selectedGroups = groupIds[sample.int(nGroups,groupsToSample, prob = pGroup[1:nGroups])]
  GroupMember  <- which(is.element(groups,selectedGroups))
  return(GroupMember)
  
}


#' getblockSettings
#' @description Transforms the original settings to settings used in the model runs
#' @param blockUpdate input settings
#' @return list with block settings
#' @keywords internal
getBlockSettings <- function(blockUpdate){
  
    h <- k <- pSel <- pGroup <- groups <- NULL  
    blockUpdateType <- blockUpdate[[1]]
    
    switch(blockUpdateType,
           "correlation" = {
             h <- blockUpdate$h
             k <- blockUpdate$k
           },
           "random"={
             k <- blockUpdate$k 
           },
           "user"= {
             groups <- blockUpdate$groups
           })
    pSel <- blockUpdate$pSel
    pGroup <- blockUpdate$pGroup
    
  return(list(blockUpdateType = blockUpdateType, h = h, k = k, pSel = pSel,
              pGroup = pGroup, groups = groups))
  }

