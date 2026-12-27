#' Sample the posterior with a Sequential Monte Carlo (SMC) sampler
#'
#' @description A Sequential Monte Carlo (SMC) sampler with adaptive tempering, resampling and MCMC mutation steps (resample-move), following Speich et al. (2021).
#'
#' @param bayesianSetup an object of class BayesianSetup created by \code{\link{createBayesianSetup}}
#' @param initialParticles either the number of particles, which are then drawn from the prior (this requires a prior with a sampler, e.g. from lower / upper in \code{\link{createBayesianSetup}}), a matrix of particles drawn from the prior (rows = particles, columns = parameters), a list with elements \code{particles} (matrix) and \code{density}, a function returning the log density of the distribution the particles were drawn from, for a matrix of particles (the tempering then starts from this distribution instead of the prior), or the output of an earlier run, to add new data to that calibration (see details). Use more particles (several thousand) for many parameters, multimodal or very informative posteriors; "DE" needs at least 6, "Metropolis" at least 2 particles. An initial density must be positive wherever the posterior is positive; otherwise the intermediate distributions and logZ are biased.
#' @param ess.limit target effective sample size after each reweighting step, as a fraction of the number of particles, in (0, 1). The next tempering exponent is chosen so that the effective sample size drops to this value. Larger values (e.g. 0.9) give more, smaller tempering steps and more likelihood evaluations; smaller values fewer iterations, but a higher risk of particle degeneracy.
#' @param resamplingSteps number of MCMC mutation steps after each resampling. 0 turns the mutation off. Increase it for high-dimensional or strongly correlated posteriors, in particular when the acceptance rate is low.
#' @param lastMutateSteps number of additional mutation steps on the posterior after the last iteration, to increase the diversity of the final particles.
#' @param mutate.method MCMC kernel for the mutation steps: "DE" (default; differential evolution with snooker update, ter Braak and Vrugt, 2008), which proposes moves from the differences between particles and thus adapts to the shape of the particle cloud, or "Metropolis" (multivariate normal proposal), which can use a user-defined \code{proposal}.
#' @param proposalScale multiplicative factor for the step size of the mutation. 1 (default) corresponds to 2.38 / sqrt(2d) times the difference of two particles for "DE", and to a normal proposal with covariance 2.38^2 / d times the covariance of the particles for "Metropolis" (d = number of parameters). Reduce it (e.g. to 0.5) if the acceptance rate is very low.
#' @param adaptive for "Metropolis" only: should the proposal covariance be updated from the particles before each round of mutation steps?
#' @param proposal for "Metropolis" only: optional proposal generator created by \code{\link{createProposalGenerator}}. By default, the covariance of the initial particles is used. The proposal must be symmetric; with \code{adaptive = TRUE}, its covariance is replaced by the covariance of the particles (with otherDistribution, of the other parameters only; for discrete parameters see \code{\link{createProposalGenerator}}).
#' @param sampling resampling algorithm: "systematic" (default, lowest resampling noise), "residual" or "multinomial".
#' @param b for "DE" only: half-width of the uniform noise added to the differential evolution proposals, relative to the standard deviation of each parameter in the other half of the particles (absolute if that is 0).
#' @param discrete for "DE" only: parameters with whole-number values, given by index, by name or as a logical vector; default NULL (none). As in \code{\link{DEzs}}, the jump of a proposal is rounded at random in these parameters, with an occasional extra step of -1 or +1, and the snooker update moves only the other parameters. The initial particles must be whole numbers in these parameters, and the prior should be zero between them. For "Metropolis", use a proposal with otherDistribution instead (see \code{\link{createProposalGenerator}}).
#' @param message logical, determines whether the progress is printed: the temperature (tempering exponent, 0 to 1) and the number of the tempering step.
#' @param diagnostics optional function of the particles (matrix) that is evaluated after the mutation steps of each iteration, e.g. \code{function(particles) getSampleDistance(referenceSample, particles)}. The results are stored in \code{info$diagnostics}.
#' @param iterations deprecated and ignored. The number of iterations is determined adaptively via \code{ess.limit}; the number of MCMC steps per iteration is set by \code{resamplingSteps}.
#' @param resampling deprecated and ignored. Use \code{resamplingSteps = 0} to turn the mutation steps off, and see details for importance resampling.
#'
#' @details Usually run through \code{\link{runMCMC}} with sampler = "SMC", where the arguments of this function are given as the settings list.
#'
#' \figure{samplerSMC.png}{Left: the intermediate distributions prior^(1-beta) x posterior^beta for beta from 0 (prior) to 1 (posterior) in a 1-d example. Right: one iteration from beta = 0.05 to 0.2: the particles are reweighted, resampled (particles with high weight are copied, those with low weight drop out) and moved by MCMC steps.}
#'
#' The sampler moves the particles from the initial distribution p0 (by default the prior) to the posterior through the intermediate distributions p0^(1-beta) * posterior^beta (figure, left). In each iteration (figure, right),
#' \enumerate{
#' \item the next exponent beta is chosen so that the effective sample size of the reweighted particles equals \code{ess.limit} times the number of particles,
#' \item the particles are reweighted and resampled,
#' \item the particles are moved by \code{resamplingSteps} MCMC steps that leave the current intermediate distribution invariant. For "DE", each step updates the two halves of the particles in turn, with the differences taken from the other half, so that the update is exact for the whole population.
#' }
#' When beta has reached 1, \code{lastMutateSteps} further MCMC steps on the posterior are made. One run needs at most N x (1 + I x resamplingSteps + lastMutateSteps) likelihood evaluations (N = number of particles, I = number of iterations = length(info$exponents)); proposals outside the prior range are not evaluated.
#'
#' The sampling algorithm was slightly changed from Speich et al. (2021) in BayesianTools 0.2.0. In Speich et al. (2021), the algorithm accepts MCMC moves with the Metropolis ratio of the posterior in all iterations. Since BT 0.2.0, the moves use the ratio of the current intermediate distribution. This leaves the intermediate distributions invariant and solves the problem that with the posterior ratio, the final particle distribution could be too narrow. The effect of this change on the results of Speich et al. (2021) is documented with the code of the paper at \url{https://github.com/florianhartig/BayesianTools/tree/master/Publications/SpeichEtAl-SMCForModelCalibration}.
#'
#' \strong{When to use:} the posterior is evaluated for all particles at once, so the SMC is well suited for parallel computing (create the bayesianSetup with \code{parallel = TRUE}, or with \code{parallel = "external"} and a likelihood that takes a matrix of parameters, rows = particles, see the examples). It copes with multimodal posteriors and estimates the marginal likelihood. For models that cannot be run in parallel and have a unimodal posterior, MCMC samplers such as \code{\link{DEzs}} are often more efficient.
#'
#' \strong{Updating with new data:} to add new data to an earlier calibration, pass its output as initial particles and a setup with only the likelihood of the new data:
#' \preformatted{newSetup = createBayesianSetup(newLikelihood, lower = lower, upper = upper)
#' out2 = smcSampler(newSetup, initialParticles = out1)}
#' The output out1 contains the setup of the earlier run (out1$setup). The sampler uses its posterior, i.e. the old prior times the likelihood of the old data, as start distribution and multiplies it into the prior of newSetup; that prior must be uniform (only lower / upper, containing all particles of the earlier run), so that it does not change the result. The tempering then covers only the new data, which saves tempering steps compared to a run with all data. The result is exact and assumes that old and new data are independent given the parameters.
#'
#' Note that the likelihood of the old data is not avoided: it is evaluated internally, together with the new likelihood, for every particle in every step, so each step costs about as much as with all data. The old setup must therefore still work (e.g. its data must be available, and a parallel cluster must not be stopped). For a sequence of updates, pass out2 as initial particles of the next update; out2$setup contains the whole chain, so each density evaluation runs the likelihoods of all earlier data. If this becomes too slow, or the old likelihood cannot be evaluated any more, the old posterior can be replaced by an approximation with \code{\link{createPriorDensity}} of the old sample.
#'
#' The initial particles are the particles of an SMC run, or 1000 equally spaced draws of an MCMC run; an MCMC run should be converged, with an effective sample size of at least about 1000. For runs with several chains, the draws of all chains are used. \code{info$logZ} estimates the log marginal likelihood of the new data given the old; \code{\link{marginalLikelihood}} of out2 refers to the setup of out2, whose prior is the unnormalized old posterior, and does not estimate this quantity.
#'
#' \strong{Checking a run} (rules of thumb): the acceptance rates (\code{info$acceptance}) should not be close to 0, otherwise the particles are hardly moved (increase \code{resamplingSteps} or reduce \code{proposalScale}). Few unique particles after resampling (\code{info$survivingParticles}) indicate too few particles. Repeat the run with another seed: if the posterior summaries or \code{logZ} differ noticeably, increase the number of particles or \code{resamplingSteps}. In hierarchical models (group effects with an estimated standard deviation), the default number of steps can be too small; the posterior is then too wide and \code{logZ} too low, and more particles do not solve this. Repeat the run with a larger \code{resamplingSteps} (e.g. 40) until the standard deviations and \code{logZ} no longer change, or use an MCMC sampler.
#'
#' \strong{Importance resampling} (sampling importance resampling, SIR): with a very small \code{ess.limit} (e.g. 1e-10), beta goes to 1 in one step, and with \code{resamplingSteps = 0} and \code{lastMutateSteps = 0}, the particles are not moved. This replaces the former settings \code{iterations = 1, resampling = FALSE}.
#'
#' \strong{Marginal likelihood:} the log marginal likelihood is estimated from the weights of all iterations and stored in \code{info$logZ}. This requires a proper, normalized prior (e.g. a bounded uniform prior from lower / upper, or \code{\link{createPriorDensity}}), or a normalized density in \code{initialParticles}; with an unnormalized prior, logZ is the log of the marginal likelihood divided by the integral of that prior, and when starting from an earlier run, it is the log marginal likelihood of the new data given the old (see above). The estimate has a Monte Carlo error, which can be judged by repeating the run, and is biased downwards for small numbers of particles. The Bayes factor of two models fitted to the same data is exp(logZ1 - logZ2). Note that \code{\link{marginalLikelihood}} does not use this estimate, but computes its own from the particles.
#'
#' @return an object of class smcSampler, a list with
#' \item{particles}{the final particles (matrix, rows = particles), see also \code{\link{getSample}}}
#' \item{posteriorValues}{matrix with the log posterior, log likelihood and log prior of the particles}
#' \item{info}{information on the run, with the following elements (vectors with one value per iteration unless stated otherwise):
#' \code{exponents} (tempering exponents beta, increasing to 1; the number of iterations is their length),
#' \code{ess} (effective sample size after reweighting),
#' \code{survivingParticles} (number of unique particles after resampling),
#' \code{acceptance} (mean acceptance rate of the mutation steps; NaN if resamplingSteps = 0),
#' \code{lastAcceptance} (acceptance rate of each of the \code{lastMutateSteps} final mutation steps),
#' \code{logZ} (estimated log marginal likelihood, see details),
#' \code{runtime}, and
#' \code{diagnostics} (list with the results of \code{diagnostics}, one entry per iteration)}
#' and \code{setup} (the bayesianSetup), \code{initialParticles} and \code{proposalGenerator} (for "Metropolis"). runMCMC adds \code{settings}, and \code{info$sessionInfo}.
#'
#' @references Speich, M., Dormann, C. F., & Hartig, F. (2021). Sequential Monte-Carlo algorithms for Bayesian model calibration - A review and method comparison. Ecological Modelling, 455, 109608. \doi{10.1016/j.ecolmodel.2021.109608}
#'
#' ter Braak, C. J. F., & Vrugt, J. A. (2008). Differential Evolution Markov Chain with snooker updater and fewer chains. Statistics and Computing, 18, 435-446. \doi{10.1007/s11222-008-9104-9}
#'
#' @seealso \code{\link{runMCMC}} to run the sampler with a settings list, \code{\link{getSampleDistance}}, \code{\link{createPriorDensity}} to use the posterior as prior of a further calibration, \code{\link{createSmcSamplerList}}
#' @family samplers
#' @author Florian Hartig, Matthias Speich
#' @export
#' @example /inst/examples/SMCHelp.R
smcSampler <- function(bayesianSetup, initialParticles = 1000, ess.limit = 0.5, resamplingSteps = 10, lastMutateSteps = 5,
                       mutate.method = "DE", proposalScale = 1, adaptive = TRUE, proposal = NULL,
                       sampling = "systematic", b = 1e-04, discrete = NULL, diagnostics = NULL,
                       message = TRUE, iterations = NULL, resampling = NULL){

  if(!is.null(iterations) || !is.null(resampling)) warning("smcSampler: iterations and resampling are deprecated and ignored; the number of iterations is determined by ess.limit. ",
    "For importance resampling (before: iterations = 1, resampling = FALSE) use ess.limit = 1e-10, resamplingSteps = 0, lastMutateSteps = 0", call. = FALSE)
  if(ess.limit <= 0 || ess.limit >= 1) stop("smcSampler: ess.limit must be between 0 and 1")
  if(resamplingSteps < 0 || lastMutateSteps < 0) stop("smcSampler: resamplingSteps and lastMutateSteps must be >= 0")
  mutate.method <- match.arg(mutate.method, c("DE", "Metropolis"))
  sampling <- match.arg(sampling, c("systematic", "residual", "multinomial"))

  setup <- checkBayesianSetup(bayesianSetup)
  if(inherits(initialParticles, "bayesianOutput")){ # start from an earlier calibration (#88)
    oldSetup <- if(is.null(initialParticles$setup)) initialParticles[[1]]$setup else initialParticles$setup # lists of runs share one setup
    initialParticles <- if(inherits(initialParticles, "smcSampler")) initialParticles$particles else getSample(initialParticles, numSamples = 1000)
    newPrior <- setup$prior$density(initialParticles)
    if(any(!is.finite(newPrior)) || diff(range(newPrior)) > 1e-8) stop("smcSampler: when starting from an earlier run, the prior of the new setup must be uniform (only lower / upper) and include all particles of that run")
    setup <- smcUpdateSetup(setup, oldSetup, initialParticles)
  }

  importanceDensity <- setup$prior$density
  if(is.list(initialParticles) && !is.data.frame(initialParticles)){
    if(!is.function(initialParticles$density)) stop("smcSampler: a list in initialParticles needs the elements particles and density")
    importanceDensity <- initialParticles$density
    initialParticles <- initialParticles$particles
  }
  ptm <- proc.time()
  if(is.numeric(initialParticles) && length(initialParticles) == 1 && !is.matrix(initialParticles)) initialParticles <- setup$prior$sampler(initialParticles)
  initialParticles <- as.matrix(initialParticles)
  if(ncol(initialParticles) != setup$numPars) stop("smcSampler: the number of columns of initialParticles must equal the number of parameters")

  particles <- initialParticles
  N <- nrow(particles)
  disc <- getDiscrete(discrete, setup$numPars, setup$names, particles)
  fixed <- isFixed(setup)
  if(any(disc) && mutate.method != "DE") stop("smcSampler: the setting discrete is for mutate.method = \"DE\"; for \"Metropolis\" use a proposal with otherDistribution (see createProposalGenerator)")
  if(N < (if(mutate.method == "DE") 6 else 2)) stop("smcSampler: mutate.method = \"DE\" needs at least 6, \"Metropolis\" at least 2 particles")
  post <- smcPosterior(setup, particles)
  if(all(post[,1] == -Inf)) stop("smcSampler: all particles have zero posterior density")
  imp <- importanceDensity(particles)
  if(any(!is.finite(imp))) stop("smcSampler: initialParticles outside the support of the prior / initial density")

  if(mutate.method == "Metropolis" && is.null(proposal)){
    covar <- stats::cov(particles)
    diag(covar)[fixed] <- 1 # avoids a singular covariance; fixed parameters are not moved (see smcMutate)
    proposal <- createProposalGenerator(covar)
  }

  logw <- rep(-log(N), N)
  beta <- 0
  info <- list(exponents = numeric(0), ess = numeric(0), acceptance = numeric(0), survivingParticles = numeric(0),
               logZ = 0, diagnostics = list())

  if(message) progress <- progressBar("SMC", 1)
  resumeState()
  while(beta < 1){
    saveState() # checkpoint file (#284)

    # 1) next exponent: effective sample size of the reweighted particles = ess.limit * N
    inc <- post[,1] - imp # log weight increment per unit of beta
    reweight <- function(newBeta){
      lw <- if(newBeta == beta) logw else logw + (newBeta - beta) * inc
      lw[is.na(lw)] <- -Inf
      lw
    }
    ess <- function(newBeta){
      lw <- reweight(newBeta)
      lw <- lw - smcLogSumExp(lw)
      1 / sum(exp(2 * lw))
    }
    newBeta <- if(ess(1) >= ess.limit * N) 1 else stats::uniroot(function(x) ess(x) - ess.limit * N, c(beta, 1), tol = 1e-10)$root
    if(newBeta <= beta) newBeta <- beta + 1e-8 * (1 - beta) # many particles with zero density: the ESS drops at once, uniroot returns beta and the loop would not advance (#63)
    if(1 - newBeta < 1e-8) newBeta <- 1

    # 2) reweight and resample; the normalizing constant of the weights estimates the marginal likelihood
    lw <- reweight(newBeta)
    if(all(lw == -Inf)) stop("smcSampler: all particles have zero posterior density")
    info$logZ <- info$logZ + smcLogSumExp(lw)
    lw <- lw - smcLogSumExp(lw)
    info$exponents <- c(info$exponents, newBeta)
    info$ess <- c(info$ess, 1 / sum(exp(2 * lw)))
    beta <- newBeta

    sel <- smcResample(lw, sampling)
    particles <- particles[sel, , drop = FALSE]
    post <- post[sel, , drop = FALSE]
    imp <- imp[sel]
    info$survivingParticles <- c(info$survivingParticles, length(unique(sel)))

    # 3) move the particles with MCMC steps on the current intermediate distribution
    m <- smcMutate(setup, particles, post, imp, importanceDensity, beta, resamplingSteps, mutate.method, proposalScale, proposal, adaptive, b, disc, fixed)
    particles <- m$particles; post <- m$post; imp <- m$imp; proposal <- m$proposal
    info$acceptance <- c(info$acceptance, mean(m$acceptance))

    if(!is.null(diagnostics)) info$diagnostics[[length(info$exponents)]] <- diagnostics(particles)
    if(message && beta < 1) progress(beta, post[,1], length(info$exponents))
  }

  saveState()
  m <- smcMutate(setup, particles, post, imp, importanceDensity, 1, lastMutateSteps, mutate.method, proposalScale, proposal, adaptive, b, disc, fixed)
  info$lastAcceptance <- m$acceptance
  if(message) progress(1, m$post[,1], length(info$exponents)) # final line after the last mutation steps
  info$runtime <- proc.time() - ptm # also for direct calls, not only via runMCMC (#152)

  out <- list(setup = setup, initialParticles = initialParticles, particles = m$particles, posteriorValues = m$post,
              proposalGenerator = m$proposal, info = info)
  class(out) <- c("smcSampler", "bayesianOutput")
  return(out)
}


# Resampling: returns the indices of the selected particles; logw are log weights
smcResample <- function(logw, method = "systematic"){
  N <- length(logw)
  w <- exp(logw - smcLogSumExp(logw))
  switch(method,
         multinomial = sample.int(N, N, replace = TRUE, prob = w),
         systematic = pmin(findInterval((stats::runif(1) + 0:(N - 1)) / N, cumsum(w) / sum(w)) + 1L, N),
         residual = {
           n <- floor(N * w)
           R <- N - sum(n)
           c(rep.int(seq_len(N), n), if(R > 0) sample.int(N, R, replace = TRUE, prob = N * w - n))
         })
}


# MCMC mutation steps that leave p0^(1-beta) * posterior^beta invariant
smcMutate <- function(setup, particles, post, imp, importanceDensity, beta, steps, method, scale, proposal, adaptive, b, disc, fixed){

  N <- nrow(particles)
  d <- ncol(particles)
  acceptance <- numeric(steps)
  if(steps == 0) return(list(particles = particles, post = post, imp = imp, proposal = proposal, acceptance = acceptance))

  # log target; at beta = 1 only the posterior, so that proposals outside p0 do not give 0 * -Inf
  target <- function(post, imp) if(beta == 1) post else beta * post + (1 - beta) * imp

  if(method == "Metropolis" && adaptive) proposal <- updateProposalGenerator(proposal, particles)

  # DE: the two halves are updated in turn with differences from the other half; moving all
  # particles at once with differences from the same population is not exact for small N
  groups <- if(method == "DE"){half <- sample.int(N) <= N %/% 2; list(which(half), which(!half))} else list(seq_len(N))
  for(s in seq_len(steps)){
    nAccepted <- 0
    for(g in seq_along(groups)){
      idx <- groups[[g]]
      if(method == "Metropolis"){
        prop <- proposal$returnProposalMatrix(particles, scale = scale)
        prop[, fixed] <- particles[, fixed] # parameters with lower == upper; the proposal stays symmetric
        logHastings <- 0
      } else {
        de <- smcDEProposals(particles[idx, , drop = FALSE], particles[groups[[3 - g]], , drop = FALSE],
                             gamma = scale * 2.38 / sqrt(2 * d), b = b, disc = disc, fixed = fixed)
        prop <- de$proposals
        logHastings <- de$logHastings
      }
      propPost <- smcPosterior(setup, prop)
      propImp <- if(beta == 1) rep(NA, length(idx)) else importanceDensity(prop)
      logRatio <- target(propPost[,1], propImp) - target(post[idx, 1], imp[idx]) + logHastings
      accepted <- !is.na(logRatio) & log(stats::runif(length(idx))) < logRatio
      particles[idx[accepted], ] <- prop[accepted, ]
      post[idx[accepted], ] <- propPost[accepted, ]
      imp[idx[accepted]] <- propImp[accepted]
      nAccepted <- nAccepted + sum(accepted)
    }
    acceptance[s] <- nAccepted / N
  }
  list(particles = particles, post = post, imp = imp, proposal = proposal, acceptance = acceptance)
}


# Differential evolution proposals for the rows of x: x_i + gamma * (y_j - y_k) + noise, with distinct
# j, k from the other particles y; the noise is relative to the sd of y. For 10% of the particles a
# snooker update (ter Braak & Vrugt, 2008) with its Hastings correction; discrete parameters as in DE (#339)
smcDEProposals <- function(x, y, gamma, b, pSnooker = 0.1, disc = rep(FALSE, ncol(x)), fixed = rep(FALSE, ncol(x))){
  N <- nrow(x)
  d <- ncol(x)
  partners <- t(vapply(seq_len(N), function(i) sample.int(nrow(y), 3L), integer(3)))
  sdY <- apply(y, 2, stats::sd)
  sdY[!(sdY > 0)] <- 1
  proposals <- x + gamma * (y[partners[,1], , drop = FALSE] - y[partners[,2], , drop = FALSE]) +
    matrix(stats::runif(N * d, -b, b) * rep(sdY, each = N), ncol = d)
  proposals[, fixed] <- x[, fixed] # parameters with lower == upper are not moved, otherwise every proposal is rejected
  logHastings <- rep(0, N)

  snooker <- which(stats::runif(N) < pSnooker)
  for(i in snooker){
    z <- y[partners[i,3], ]
    xz <- x[i, ] - z
    xz[disc | fixed] <- 0
    D2 <- max(sum(xz^2), 1e-300)
    projection <- sum((y[partners[i,1], ] - y[partners[i,2], ]) * xz) / D2
    proposals[i, ] <- x[i, ] + stats::runif(1, 1.2, 2.2) * projection * xz
    D2prop <- max(sum(((proposals[i, ] - z)[!(disc | fixed)])^2), 1e-300)
    logHastings[i] <- (sum(!(disc | fixed)) - 1) / 2 * (log(D2prop) - log(D2))
  }
  if(any(disc)){
    r <- setdiff(seq_len(N), snooker)
    proposals[r, disc] <- roundDiscrete(proposals[r, disc], x[r, disc], seq_len(length(r) * sum(disc)))
  }
  list(proposals = proposals, logHastings = logHastings)
}


# setup for adding data to an earlier calibration: the old posterior is multiplied into the prior, so it is
# the start (importance) density and part of the target, and the prior sampler draws from the old sample. The last result is kept because the SMC evaluates
# the posterior and the start density for the same particles.
smcUpdateSetup <- function(setup, oldSetup, draws){
  force(draws)
  newPrior <- setup$prior$density
  oldPosterior <- oldSetup$posterior$density
  last <- NULL
  setup$prior$density <- function(x){
    if(!is.null(last) && identical(x, last$x)) return(last$value)
    value <- newPrior(x) + oldPosterior(x)
    last <<- list(x = x, value = value)
    value
  }
  setup$prior$subset <- NULL # fixParameters() would otherwise use the subset of the new prior only
  # start values of further runs on this setup (e.g. a repeated SMC run) must come from the old posterior
  setup$prior$sampler <- function(n = NULL) if(is.null(n)) draws[sample.int(nrow(draws), 1), ] else draws[sample.int(nrow(draws), n, replace = TRUE), , drop = FALSE]
  setup$posterior <- createPosterior(setup$prior, setup$likelihood)
  setup
}

# posterior density of a matrix of parameters; NA, NaN and +Inf are treated as -Inf
smcPosterior <- function(setup, particles){
  post <- setup$posterior$density(particles, returnAll = TRUE)
  post[is.na(post[,1]) | post[,1] == Inf, 1] <- -Inf
  post
}


# log(sum(exp(x))); unlike logSumExp() without messages for -Inf entries, which are frequent here
smcLogSumExp <- function(x){
  m <- max(x)
  if(m == -Inf) return(-Inf)
  m + log(sum(exp(x - m)))
}
