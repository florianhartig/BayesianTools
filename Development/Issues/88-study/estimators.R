# Issue #88 density estimator study: candidate estimators (see plan.md, section 2).
# Each estimator takes the sample x (n x d) and the bounds and returns list(logq(X), r(n), info) with a normalised
# log density for the rows of X and a sampler. Package estimators call createPriorDensity() of the BayesianTools
# version under study; the others work on the scale where bounded parameters are log / logit transformed
# (the same transformation as createPriorDensity(transform = TRUE)), with the Jacobian added.

library(BayesianTools)
library(mvtnorm)

# ---------------------------------------------------------------- package estimators
fitPackage <- function(x, lower, upper, ...){
  pr <- createPriorDensity(x, lower = lower, upper = upper, ...)
  # the inner sampler takes n directly; createPrior()'s wrapper would call it once per draw
  list(logq = function(X) pr$density(X), r = function(n) environment(pr$sampler)$sampler(n), info = "")
}

# ---------------------------------------------------------------- transformation of bounded parameters (vectorised)
boundScale <- function(lower, upper){
  tr <- BayesianTools:::boundTransform(lower, upper)
  both <- is.finite(lower) & is.finite(upper); lo <- is.finite(lower) & !both; up <- is.finite(upper) & !both
  logJ <- function(X){ # log |d forward / dx| for the rows of X
    U <- sweep(sweep(X[, both, drop = FALSE], 2, lower[both]), 2, upper[both] - lower[both], "/")
    -rowSums(log(U * (1 - U))) - sum(log(upper[both] - lower[both])) -
      rowSums(log(sweep(X[, lo, drop = FALSE], 2, lower[lo]))) - rowSums(log(-sweep(X[, up, drop = FALSE], 2, upper[up])))
  }
  inside <- function(X) rowSums(sweep(X, 2, lower, "<=") | sweep(X, 2, upper, ">=")) == 0
  list(forward = tr$forward, backward = tr$backward, logJ = logJ, inside = inside)
}
# wraps a density fitted on the transformed scale (logqY, rY) into one on the original scale
onOriginalScale <- function(bs, logqY, rY, info = ""){
  list(logq = function(X){ out <- rep(-Inf, nrow(X)); i <- bs$inside(X)
         out[i] <- logqY(bs$forward(X[i, , drop = FALSE])) + bs$logJ(X[i, , drop = FALSE]); out },
       r = function(n) bs$backward(rY(n)), info = info)
}

# ---------------------------------------------------------------- multivariate t (ECME, Liu & Rubin 1995)
fitT <- function(x, lower, upper, maxit = 100){
  bs <- boundScale(lower, upper); y <- bs$forward(x); n <- nrow(y); d <- ncol(y)
  mu <- colMeans(y); S <- cov(y); nu <- 10
  llT <- function(nu, delta, logdetS) sum(lgamma((nu + d) / 2) - lgamma(nu / 2) - d / 2 * log(nu * pi) - logdetS / 2 - (nu + d) / 2 * log1p(delta / nu))
  for(it in 1:maxit){
    U <- chol(S); delta <- colSums(backsolve(U, t(y) - mu, transpose = TRUE)^2); logdetS <- 2 * sum(log(diag(U)))
    w <- (nu + d) / (nu + delta)
    muNew <- colSums(y * w) / sum(w)
    yc <- sweep(y, 2, muNew); S <- crossprod(yc * sqrt(w)) / n
    U <- chol(S); delta <- colSums(backsolve(U, t(yc), transpose = TRUE)^2); logdetS <- 2 * sum(log(diag(U)))
    nuNew <- optimize(function(v) -llT(v, delta, logdetS), c(1, 500))$minimum # ECME step for the df
    done <- max(abs(muNew - mu) / sqrt(diag(S))) < 1e-6 && abs(nuNew - nu) < 1e-3 * nu
    mu <- muNew; nu <- nuNew
    if(done) break
  }
  if(d > 1) S <- BayesianTools:::shrinkCovariance(y, S)
  S <- S + diag(1e-10 * pmax(diag(S), 1), d)
  onOriginalScale(bs, function(Y) dmvt(Y, mu, S, df = nu, log = TRUE),
                  function(n) rmvt(n, sigma = S, df = nu, delta = mu, type = "shifted"), sprintf("df=%.1f", nu))
}

# ---------------------------------------------------------------- factor-structured covariance (rank by BIC)
fitFactor <- function(x, lower, upper, maxRank = 10){
  bs <- boundScale(lower, upper); y <- bs$forward(x); n <- nrow(y); d <- ncol(y)
  mu <- colMeans(y); s <- apply(y, 2, sd); R <- cor(y)
  ranks <- (1:maxRank)[((d - (1:maxRank))^2 - (d + (1:maxRank))) >= 0] # identifiable factor models only
  best <- list(bic = Inf, S = diag(d), r = 0)
  logLik <- function(Sig) -n / 2 * (determinant(Sig)$modulus + sum(diag(solve(Sig, R))) + d * log(2 * pi)) # correlation scale
  for(r in ranks){
    fa <- tryCatch(factanal(covmat = R, factors = r, n.obs = n, rotation = "none"), error = function(e) NULL)
    if(is.null(fa)) next
    L <- unclass(fa$loadings); Sig <- tcrossprod(L) + diag(fa$uniquenesses)
    bic <- -2 * logLik(Sig) + (d * r + d - r * (r - 1) / 2) * log(n)
    if(bic < best$bic) best <- list(bic = bic, S = Sig, r = r)
  }
  if(best$r == 0) best$S <- diag(d) # no identifiable factor model: independent parameters
  S <- best$S * outer(s, s)
  onOriginalScale(bs, function(Y) dmvnorm(Y, mu, S, log = TRUE), function(n) rmvnorm(n, mu, S), sprintf("rank=%d", best$r))
}

# ---------------------------------------------------------------- vine copula (rvinecopulib)
fitVine <- function(x, lower, upper, familySet = "all", truncLevel = Inf){
  bs <- boundScale(lower, upper); y <- bs$forward(x)
  v <- rvinecopulib::vine(y, copula_controls = list(family_set = familySet, trunc_lvl = truncLevel, cores = 1))
  onOriginalScale(bs, function(Y) log(rvinecopulib::dvine(Y, v)), function(n) rvinecopulib::rvine(n, v),
                  sprintf("trunc=%s", v$copula$structure$trunc_lvl))
}

# ---------------------------------------------------------------- RealNVP normalizing flow (torch)
# Affine coupling layers (Dinh et al. 2017) with random half masks, on the standardised transformed scale.
# Training: Adam, minibatches, early stopping on a contiguous hold-out block (last 10 % of the sample, so that
# autocorrelated draws do not leak into the validation set); the parameters with the best validation loss are kept.
# The validation loss is checked at the start (the flow starts as the identity, i.e. independent normals on the
# standardised scale) and every evalEvery steps, so that small samples, which overfit within a few hundred steps,
# keep an early state; training stops after patience checks without improvement.
# With ckpt (a file path), the training state is saved every ckptMinutes and training resumes from it after a crash
# (network weights and stopping counters; the Adam moments start anew).
fitFlow <- function(x, lower, upper, layers = 8, hidden = NULL, batch = 512, lr = 1e-3, maxSteps = 10000,
                    evalEvery = 20, patience = 50, threads = 1, ckpt = NULL, ckptMinutes = 30){
  library(torch); torch_set_num_threads(threads); try(torch_set_num_interop_threads(threads), silent = TRUE)
  bs <- boundScale(lower, upper); y <- bs$forward(x); n <- nrow(y); d <- ncol(y)
  m <- colMeans(y); s <- apply(y, 2, sd); s[s == 0] <- 1
  ys <- sweep(sweep(y, 2, m), 2, s, "/")
  torch_manual_seed(sample.int(1e6, 1))
  if(is.null(hidden)) hidden <- max(64, 2 * d)
  masks <- lapply(1:layers, function(l){ v <- numeric(d); v[sample(d, floor(d / 2))] <- 1; if(l %% 2 == 0) 1 - v else v })
  coupling <- nn_module(
    initialize = function(mask){
      self$mask <- torch_tensor(mask)
      self$net <- nn_sequential(nn_linear(d, hidden), nn_relu(), nn_linear(hidden, hidden), nn_relu(), nn_linear(hidden, 2 * d))
      nn_init_zeros_(self$net[[5]]$weight); nn_init_zeros_(self$net[[5]]$bias) # starts as the identity
    },
    st = function(xm){ o <- self$net(xm); list(torch_tanh(o[, 1:d]) * (1 - self$mask), o[, (d + 1):(2 * d)] * (1 - self$mask)) },
    forward = function(z){ xm <- z * self$mask; p <- self$st(xm); list(xm + (1 - self$mask) * (z * torch_exp(p[[1]]) + p[[2]]), p[[1]]$sum(2)) },
    inverse = function(u){ xm <- u * self$mask; p <- self$st(xm); xm + (1 - self$mask) * ((u - p[[2]]) * torch_exp(-p[[1]])) })
  flow <- nn_module(
    initialize = function(){ self$layers <- nn_module_list(lapply(masks, coupling)) },
    forward = function(z){ ld <- torch_zeros(z$size(1)); for(i in seq_along(self$layers)){ r <- self$layers[[i]](z); z <- r[[1]]; ld <- ld + r[[2]] }
      -0.5 * (z^2)$sum(2) - 0.5 * d * log(2 * pi) + ld }, # maps data to the base normal
    sample = function(k){ u <- torch_randn(k, d); for(i in rev(seq_along(self$layers))) u <- self$layers[[i]]$inverse(u); u })
  net <- flow()
  nVal <- max(100, round(0.1 * n)); iTrain <- 1:(n - nVal)
  Ytr <- torch_tensor(ys[iTrain, , drop = FALSE]); Yval <- torch_tensor(ys[-iTrain, , drop = FALSE])
  opt <- optim_adam(net$parameters, lr = lr)
  valLoss <- function() with_no_grad(-as.numeric(net(Yval)$mean()))
  best <- valLoss(); bestState <- lapply(net$state_dict(), function(t) t$clone()); bad <- 0; step <- 0
  if(!is.null(ckpt) && file.exists(paste0(ckpt, ".rds"))){
    cp <- readRDS(paste0(ckpt, ".rds")); st <- torch_load(paste0(ckpt, ".pt"))
    net$load_state_dict(st$net); bestState <- st$best; best <- cp$best; bad <- cp$bad; step <- cp$step
  }
  lastSave <- Sys.time()
  while(step < maxSteps){
    for(k in 1:evalEvery){
      idx <- sample(length(iTrain), min(batch, length(iTrain)))
      opt$zero_grad(); loss <- -net(Ytr[idx, ])$mean(); loss$backward(); opt$step()
    }
    step <- step + evalEvery
    vl <- valLoss()
    if(is.finite(vl) && vl < best - 1e-4){ best <- vl; bad <- 0; bestState <- lapply(net$state_dict(), function(t) t$clone()) }
    else bad <- bad + 1
    if(bad >= patience) break
    if(!is.null(ckpt) && difftime(Sys.time(), lastSave, units = "mins") > ckptMinutes){ # written to temporary names, then renamed
      torch_save(list(net = net$state_dict(), best = bestState), paste0(ckpt, ".pt.tmp"))
      saveRDS(list(best = best, bad = bad, step = step), paste0(ckpt, ".rds.tmp"))
      file.rename(paste0(ckpt, ".pt.tmp"), paste0(ckpt, ".pt")); file.rename(paste0(ckpt, ".rds.tmp"), paste0(ckpt, ".rds"))
      lastSave <- Sys.time()
    }
  }
  if(!is.null(bestState)) net$load_state_dict(bestState)
  logS <- sum(log(s))
  logqY <- function(Y) with_no_grad(as.numeric(net(torch_tensor(sweep(sweep(Y, 2, m), 2, s, "/")))) - logS)
  rY <- function(k) with_no_grad(sweep(sweep(as.matrix(net$sample(k)), 2, s, "*"), 2, m, "+"))
  onOriginalScale(bs, logqY, rY, sprintf("steps=%d val=%.3f", step, best))
}

# ---------------------------------------------------------------- registry
estimators <- list(
  full      = function(x, lo, up) fitPackage(x, lo, up, shrink = FALSE),
  shrink    = function(x, lo, up) fitPackage(x, lo, up),
  transform = function(x, lo, up) fitPackage(x, lo, up, transform = TRUE),
  mixture   = function(x, lo, up) fitPackage(x, lo, up, method = "mixture"),
  mixtureT  = function(x, lo, up) fitPackage(x, lo, up, method = "mixture", transform = TRUE),
  t         = fitT,
  factor    = fitFactor,
  vine      = fitVine,
  flow      = fitFlow)
