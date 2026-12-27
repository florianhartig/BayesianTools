
#' Simulate the very simple ecosystem model (VSEM)
#' @description Simulates the daily carbon dynamics of a toy forest ecosystem with three carbon pools (above-ground and below-ground vegetation, soil) driven by radiation, using a light-use efficiency model for photosynthesis. The model is used in the examples of BayesianTools as a simple stand-in for a process-based model to be calibrated.
#' @param pars a vector with the 8 parameters and the 3 initial states, in this order: KEXT, LAR, LUE, GAMMA, tauV, tauS, tauR, Av, Cv, Cs, Cr (see Details; the default values are those of \code{\link{VSEMgetDefaults}}). Values are taken by position, names are ignored.
#' @param PAR Forcing, photosynthetically active radiation (PAR) MJ /m2 /day, one value per day (e.g. from \code{\link{VSEMcreatePAR}})
#' @param C switch to choose whether to use the C++ (TRUE, default) or the R version of the model; both give the same results, C++ is much faster. 
#' @return a matrix with one row per day (value of PAR) and the columns NEE, Cv, Cs and CR (in this order): the net ecosystem exchange and the three pools at the end of each day. The column CR is the below-ground vegetation pool Cr. Units and explanations see details.
#' @import Rcpp
#' @useDynLib BayesianTools, .registration = TRUE
#' @details This Very Simple Ecosystem Model (VSEM) is a 'toy' model designed to be very simple but yet bear some resemblance to deterministic processed based ecosystem models (PBMs) that are commonly used in forest modelling.
#' 
#' The model determines the accumulation of carbon in the plant and soil from the growth of the plant via photosynthesis and senescence to the soil which respires carbon back to the atmosphere.
#' 
#' The model calculates Gross Primary Productivity (GPP) using a very simple light-use efficiency (LUE) formulation multiplied by light interception. Light interception is calculated via Beer's law with a constant light extinction coefficient operating on Leaf Area Index (LAI).
#' 
#' A parameter (GAMMA) determines the fraction of GPP that is autotrophic respiration. The Net Primary Productivity (NPP) is then allocated to above and below-ground vegetation via a fixed allocation fraction. Carbon is lost from the plant pools to a single soil pool via fixed turnover rates. Heterotrophic respiration in the soil is determined via a soil turnover rate.
#' 
#' The model equations are 
#' 
#' -- Photosynthesis
#' 
#' \deqn{LAI = LAR*Cv}
#' \deqn{GPP = PAR * LUE * (1 - \exp(-KEXT * LAI))}
#' \deqn{NPP = (1-GAMMA) * GPP}
#' 
#' -- State equations
#' \deqn{dCv/dt  = Av * NPP - Cv/tauV}
#' \deqn{dCr/dt  = (1.0-Av) * NPP - Cr/tauR}
#' \deqn{dCs/dt  = Cr/tauR + Cv/tauV - Cs/tauS}
#' 
#' The model time-step is daily; the state equations are solved with an explicit Euler step, using the pools at the start of the day.
#' 
#' -- VSEM inputs:
#' 
#' PAR    Photosynthetically active radiation (PAR) MJ /m2 /day
#' 
#' -- VSEM parameters:
#' 
#' KEXT   Light extinction coefficient m2 ground area / m2 leaf area
#' 
#' LAR    Leaf area ratio m2 leaf area / kg aboveground vegetation
#' 
#' LUE    Light-Use Efficiency (kg C MJ-1 PAR)
#' 
#' GAMMA  Autotrophic respiration as a fraction of GPP
#' 
#' Av     Allocation of NPP to aboveground vegetation (fraction; the rest goes to belowground vegetation)
#' 
#' tauV   Longevity of aboveground vegetation days
#' 
#' tauR   Longevity of belowground vegetation days
#' 
#' tauS   Residence time of soil organic matter days
#' 
#' -- VSEM states:
#' 
#' Cv     Above-ground vegetation pool kg C / m2
#' 
#' Cr     Below-ground vegetation pool kg C / m2
#' 
#' Cs     Carbon in organic matter kg C / m2
#' 
#' -- VSEM fluxes:
#' 
#' GPP   Gross Primary Productivity kg C /m2 /day
#' 
#' NPP   Net Primary Productivity kg C /m2 /day
#' 
#' NEE   Net Ecosystem Exchange kg C /m2 /day: heterotrophic plus autotrophic respiration minus GPP, i.e. Cs/tauS + GAMMA * GPP - GPP (negative values are an uptake by the ecosystem)
#' @family VSEM
#' @example /inst/examples/VSEMHelp.R
#' @export
#' @author David Cameron, R and C implementation by Florian Hartig
VSEM <- function(pars =  c(KEXT = 0.5,
                          LAR  = 1.5,
                          LUE = 0.002,
                          GAMMA = 0.4,
                          tauV = 1440,
                          tauS = 27370,
                          tauR = 1440,
                          Av = 0.5,
                          Cv = 3,
                          Cs = 15,
                          Cr = 3), 
                 PAR, C = TRUE){ 
  
  if (length(pars) < 11) stop("VSEM needs 11 parameters (see VSEMgetDefaults()), but pars has ", length(pars))

  if (C == T){
    out <- vsemC(pars, PAR)
    colnames(out) = c("NEE", "Cv", "Cs", "CR")
    
    return(out)    

  } else {
    
    numObs = length(PAR)
    KEXT  = pars[1]
    LAR   = pars[2]
    LUE   = pars[3]
    GAMMA = pars[4]
    tauV  = pars[5]
    tauS  = pars[6]
    tauR  = pars[7] 
    Av    = pars[8] 
    Cv    = pars[9] 
    Cs    = pars[10] 
    Cr    = pars[11] 
    out   = matrix(nrow = numObs, ncol = 4 )
    colnames(out) = c("NEE", "Cv", "Cs", "CR")
    for (i in 1:numObs){
      G   = PAR[i] * LUE * (1 - exp(-KEXT*LAR*Cv)) 
      NPP = (1-GAMMA)*G
      # explicit Euler step: turnover from the pools at the start of the day, so the carbon balance closes
      fV  = Cv/tauV
      fR  = Cr/tauR
      fS  = Cs/tauS
      Cv  = Cv + Av*NPP - fV
      Cr  = Cr + (1.0-Av)*NPP - fR
      Cs  = Cs + fR + fV - fS
      NEE = (fS + GAMMA*G) - G
      out[i, ] = c(NEE, Cv, Cs, Cr)
    }
    return(out)
  }
}

#' Default values and prior limits of the VSEM parameters
#' @description Returns default ("best") values and lower and upper limits for the 8 parameters and 3 initial states of the \code{\link{VSEM}} model, e.g. to define a uniform prior.
#' @export
#' @return a data.frame with 11 rows, named by parameter in the order expected by \code{\link{VSEM}} (KEXT, LAR, LUE, GAMMA, tauV, tauS, tauR, Av, Cv, Cs, Cr), and the columns best, lower and upper.
#' @family VSEM
#' @examples
#' refPars <- VSEMgetDefaults()
#' refPars
#' # uniform prior for the parameters KEXT, LAR and LUE
#' prior <- createUniformPrior(lower = refPars$lower[1:3], upper = refPars$upper[1:3])
VSEMgetDefaults <- function(){
  
  best = list(    KEXT  = 0.5,
                          LAR   = 1.5,
                          LUE   = 0.002,
                          GAMMA = 0.4,
                          tauV  = 1440,
                          tauS  = 27370,
                          tauR  = 1440, 
                          Av    = 0.5,
                          Cv    = 3.0,
                          Cs    = 15,
                          Cr    = 3.0
  )
  def = data.frame(best = unlist(best))
  def$lower = c(0.2,0.2,0.0005, 0.2, 500,4000,500, 0.2, 0,0,0)
  def$upper= c(1,3,0.004, 0.6, 3000,50000,3000, 1, 400,1000,200)  
  return(def)
}


#' Create a random radiation (PAR) time series
#' @description Creates a random daily time series of photosynthetically active radiation (PAR, MJ /m2 /day) with a seasonal cycle, as input for \code{\link{VSEM}}: PAR = 10 * |sin(pi * days / 365) + e|, with independent normal noise e of standard deviation 0.25. The values are random, use set.seed() for reproducible series.
#' @author David Cameron, R implementation by Florian Hartig
#' @param days days to calculate the PAR for 
#' @return a numeric vector with one PAR value per element of days
#' @family VSEM
#' @examples
#' PAR <- VSEMcreatePAR(1:365)
#' plot(PAR, xlab = "Day")
#' @export
VSEMcreatePAR <- function(days = 1:(3*365)){
  PAR = (abs (sin(days/365 * pi)+ rnorm(length(days)) *0.25)) *10
  return(PAR)
}


#' Simulate a VSEM dataset and create a likelihood or BayesianSetup for it
#' @author Florian Hartig
#' @description Simulates an example dataset with the \code{\link{VSEM}} model: model outputs for 1000 days of random radiation (from \code{\link{VSEMcreatePAR}}) with the default parameters plus normal observation errors. Returns a log likelihood function for this dataset, or a BayesianSetup with uniform priors. Intended for demonstrations and tests.
#' @param likelihoodOnly logical, decides whether to create only a likelihood, or a full bayesianSetup with uniform priors.
#' @param plot logical, decides whether data should be plotted
#' @param selection vector containing the indices of the selected parameters; the others are fixed at their default values (for other models, see \code{\link{fixParameters}})
#' @return If likelihoodOnly = TRUE, a log likelihood function of the selected parameters (with an argument sum; sum = FALSE returns point-wise values). Otherwise a BayesianSetup with this likelihood and uniform priors between the limits of \code{\link{VSEMgetDefaults}} (see \code{\link{createBayesianSetup}}).
#' @details The parameters are the 11 parameters and initial states of \code{\link{VSEM}} (see \code{\link{VSEMgetDefaults}}) and, as parameter 12, error-sd: the standard deviation of the observation error relative to the absolute model output (default 0.1, prior limits 0.001 and 0.5). The likelihood compares the first three outputs (NEE, Cv, Cs) with the simulated observations. The default selection c(1:6, 12) calibrates KEXT, LAR, LUE, GAMMA, tauV, tauS and error-sd. The data are random, so each call creates a different dataset; use set.seed() for reproducible results.
#' @family VSEM
#' @examples
#' set.seed(1)
#' bayesianSetup <- VSEMcreateLikelihood(plot = TRUE)
#' bayesianSetup$likelihood$density(bayesianSetup$prior$best)
#' 
#' # log likelihood function only, here for all 12 parameters
#' likelihood <- VSEMcreateLikelihood(likelihoodOnly = TRUE, selection = 1:12)
#' likelihood(c(VSEMgetDefaults()$best, 0.1))
#' @export
VSEMcreateLikelihood <- function(likelihoodOnly = F, plot = F, selection =  c(1:6, 12)){
  
  # create radiation input 
  PAR <- VSEMcreatePAR(1:1000)
  
  # create reference parameters and add one row for the SD of the observed data
  
  refPars <- VSEMgetDefaults()
  refPars[12,] <- c(0.1, 0.001, 0.5)
  rownames(refPars)[12] <- "error-sd"
  
  # create reference data 
  
  referenceData <- VSEM(refPars$best[1:11], PAR) 
  obs <- referenceData + rnorm(length(referenceData), sd = (abs(referenceData) + 1E-7) * refPars$best[12])
  
  # plot if that switch is on
  
  if(plot == T){
    oldpar <- par(mfrow = c(2,2))
    for (i in 1:4) plotTimeSeries(observed = obs[,i], predicted = referenceData[,i], main = colnames(referenceData)[i])
    par(oldpar)
  }
  
  # Create likelihood for reference data
  
  likelihood <- function(x, sum = TRUE){
    mix = refPars$best
    mix[selection] = x
    
    predicted <- VSEM(mix[1:11], PAR)
    predicted[,1] <- predicted[,1]
    diff <- c(predicted[,1:3] - obs[,1:3])
    llValues <- dnorm(diff, sd = (abs(c(predicted[,1:3])) + 0.0000001) * mix[12], log = T) 
    if (sum == FALSE) return(llValues)
    else return(sum(llValues))
  }

  if(likelihoodOnly == T) return(likelihood)
  else{

  bayesianSetup <- createBayesianSetup(likelihood, lower = refPars$lower[selection], upper = refPars$upper[selection] , best = refPars$best[selection], names = rownames(refPars)[selection])

  return(bayesianSetup)
  
  }
}


