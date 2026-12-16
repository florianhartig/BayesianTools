#' Creates a standardized posterior class
#' @description Creates a posterior object that combines a prior and a likelihood object into the log posterior density (log prior plus log likelihood) for a parameter vector or matrix. The likelihood is evaluated only where the prior is not zero.
#' @author Florian Hartig
#' @param prior an object of class prior, see \code{\link{createPrior}}
#' @param likelihood an object of class likelihood, see \code{\link{createLikelihood}}
#' @return An object of class posterior: a list with the function density(x, returnAll = FALSE), which returns the log posterior for a vector or matrix of parameters; with returnAll = TRUE, also the log likelihood and log prior.
#' 
#' @details Function is internally used in \code{\link{createBayesianSetup}} to create a standardized posterior class.
#' 
#' @export
createPosterior <- function(prior, likelihood){

  posterior <- function(x, returnAll = F){
    
    if (is.vector(x)){
      priorResult = prior$density(x) # Checking if outside prior to save calculation time
      if (! (priorResult == -Inf)) ll = likelihood$density(x)
      else ll = -Inf
      if (returnAll == F) return(ll + priorResult)    
      else return(c(ll + priorResult, ll, priorResult)) 
    
    } else if(is.matrix(x)){
      
      priorResult = prior$density(x) # Checking first if outside the prior to save calculation time
      feasible <- (! priorResult == -Inf)
      if (dim(x)[2] == 1) llResult <- likelihood$density(matrix(x[feasible, ], ncol = 1))
      else{
        if(TRUE %in% feasible) llResult <- likelihood$density(x[feasible, , drop = FALSE]) # keep a matrix if only one row is feasible
        else llResult <- -Inf 
      }
      post = priorResult
      ll = priorResult
      ll[!feasible] = -Inf
      ll[feasible] = llResult
      post[feasible] = post[feasible] + llResult
      post[!feasible] = -Inf
      if (returnAll == F) return(post)    
      else{
        out <- cbind(post, ll, priorResult)
        colnames(out) = c("posterior", "likelihood", "prior")
        return(out)    
      } 
    }
    else stop("parameter must be vector or matrix")
  }

  out<- list(density = posterior)
  class(out) <- "posterior"
  return(out)
}

# likelihood <- function(x)stop("a")
# prior <- createPrior(function(x) sum(dunif(x, log = T)))
# 
# x = createPosterior(prior, likelihood)
# 
# x$density(c(0.2,0.2))
# prior$density(c(2,2))
# 
# x = c(0.2,0.2)
