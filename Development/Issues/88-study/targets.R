# Issue #88 density estimator study: synthetic test posteriors (see plan.md, section 3).
# Every target is a deterministic map x = g(z) of latent standard normal variables z (m = latent dimension), so that
# independent draws and exactly stationary AR(1) chains with known ESS (in the latent space) are both available.
# makeTarget(shape, d) uses the session random numbers for the random instance (scales, correlations, means).
# Returns list(m, g(Z) -> X, logp(X) normalised log density, lower, upper).

library(mvtnorm)

randomCorr <- function(d, k = 3){ # factor-model correlation matrix, moderately strong correlations
  B <- matrix(rnorm(d * k), d) / sqrt(k)
  cov2cor(tcrossprod(B) + diag(d))
}

# normal part used by several shapes: mean, covariance with scales 1e-2 to 1e2, upper Cholesky factor
randomNormal <- function(d){
  sds <- 10^runif(d, -2, 2)
  S <- randomCorr(d) * outer(sds, sds)
  list(mu = rnorm(d) * sds, S = S, U = chol(S), sds = sds)
}
affine <- function(Z, N) sweep(Z %*% N$U, 2, N$mu, "+")

makeTarget <- function(shape, d){
  switch(shape,
  gauss = { # correlated normal within wide bounds, as from an old uniform prior
    N <- randomNormal(d)
    list(m = d, g = function(Z) affine(Z, N), logp = function(X) dmvnorm(X, N$mu, N$S, log = TRUE),
         lower = N$mu - 10 * N$sds, upper = N$mu + 10 * N$sds)
  },
  banana = { # pairs (1,2), (3,4), ...: y_even = z_even + 0.5 (z_odd^2 - 1), then heterogeneous scales
    s <- 10^runif(d, -2, 2); o <- seq(1, d - 1, 2)
    list(m = d,
         g = function(Z){ Z[, o + 1] <- Z[, o + 1] + 0.5 * (Z[, o]^2 - 1); sweep(Z, 2, s, "*") },
         logp = function(X){ Y <- sweep(X, 2, s, "/"); Y[, o + 1] <- Y[, o + 1] - 0.5 * (Y[, o]^2 - 1); rowSums(dnorm(Y, log = TRUE)) - sum(log(s)) },
         lower = rep(-Inf, d), upper = rep(Inf, d))
  },
  funnel = , funnelMild = { # Neal's funnel: v ~ N(0, sv^2), x_i | v ~ N(0, exp(v)), i = 2..d
    sv <- if(shape == "funnel") 3 else 1
    list(m = d,
         g = function(Z) cbind(sv * Z[, 1], Z[, -1, drop = FALSE] * exp(sv * Z[, 1] / 2)),
         logp = function(X) dnorm(X[, 1], 0, sv, log = TRUE) + rowSums(dnorm(X[, -1, drop = FALSE], 0, exp(X[, 1] / 2), log = TRUE)),
         lower = rep(-Inf, d), upper = rep(Inf, d))
  },
  bound = { # Gaussian copula with Gamma(1.2) margins, binding lower bound 0, upper bound 20
    R <- randomCorr(d); U <- chol(R)
    list(m = d,
         g = function(Z) qgamma(pnorm(Z %*% U), 1.2),
         logp = function(X){ W <- qnorm(pgamma(X, 1.2)); dmvnorm(W, sigma = R, log = TRUE) - rowSums(dnorm(W, log = TRUE)) + rowSums(dgamma(X, 1.2, log = TRUE)) }, # mass above 20 (< 1e-8 per parameter) ignored
         lower = rep(0, d), upper = rep(20, d))
  },
  boundMix = { # 20 % variance-like parameters (half-normal, lower bound 0), the rest correlated normal
    h <- seq_len(max(1, round(0.2 * d))); r <- setdiff(seq_len(d), h)
    sh <- 10^runif(length(h), -1, 1); N <- randomNormal(length(r))
    lower <- c(rep(0, length(h)), N$mu - 10 * N$sds); upper <- c(10 * sh, N$mu + 10 * N$sds) # mass beyond the bounds (< 1e-22) ignored
    list(m = d,
         g = function(Z) cbind(sweep(qnorm(0.5 + 0.5 * pnorm(Z[, h, drop = FALSE])), 2, sh, "*"), affine(Z[, r, drop = FALSE], N)),
         logp = function(X) rowSums(sweep(dnorm(sweep(X[, h, drop = FALSE], 2, sh, "/"), log = TRUE), 2, log(2 / sh), "+")) -
           length(h) * log(1 - 2 * pnorm(-10)) + dmvnorm(X[, r, drop = FALSE], N$mu, N$S, log = TRUE),
         lower = lower, upper = upper)
  },
  ridge = { # pairs identified only through their product (a * b), as for multiplicative process-model parameters
    o <- seq(1, d - 1, 2); s <- exp(runif(d, -2, 2)) # positive parameters, bounds 0 and Inf
    # log a = (u + v) / 2, log b = (u - v) / 2 with u = log(a b) ~ N(0, 0.1^2) (identified), v ~ N(0, 1.5^2) (weak)
    list(m = d,
         g = function(Z){ L <- Z; L[, o] <- (0.1 * Z[, o] + 1.5 * Z[, o + 1]) / 2; L[, o + 1] <- (0.1 * Z[, o] - 1.5 * Z[, o + 1]) / 2
           if(d %% 2 == 1) L[, d] <- 0.5 * Z[, d]
           sweep(exp(L), 2, s, "*") },
         logp = function(X){ L <- log(sweep(X, 2, s, "/")); u <- L[, o, drop = FALSE] + L[, o + 1, drop = FALSE]; v <- L[, o, drop = FALSE] - L[, o + 1, drop = FALSE]
           lp <- rowSums(dnorm(u, 0, 0.1, log = TRUE) + dnorm(v, 0, 1.5, log = TRUE)) + length(o) * log(2) # |d(u,v)/d(log a, log b)| = 2
           if(d %% 2 == 1) lp <- lp + dnorm(L[, d], 0, 0.5, log = TRUE)
           lp - rowSums(log(X)) }, # Jacobian of the log
         lower = rep(0, d), upper = rep(Inf, d))
  },
  multimodal = { # two modes of a correlated normal, shifted jointly along a random direction (Mahalanobis distance 6)
    N <- randomNormal(d); w <- rnorm(d); w <- 3 * as.vector(t(N$U) %*% (w / sqrt(sum(w^2)))) # half distance 3 in Mahalanobis units
    list(m = d + 1,
         g = function(Z) affine(Z[, -1, drop = FALSE], N) + outer(sign(Z[, 1]), w),
         logp = function(X){ a <- dmvnorm(X, N$mu + w, N$S, log = TRUE); b <- dmvnorm(X, N$mu - w, N$S, log = TRUE); pmax(a, b) + log1p(exp(-abs(a - b))) + log(0.5) },
         lower = rep(-Inf, d), upper = rep(Inf, d))
  },
  heavy = { # multivariate t with 5 df: x = mu + L z / sqrt(w / 5), w ~ chi2(5) from one latent normal
    N <- randomNormal(d)
    list(m = d + 1,
         g = function(Z) sweep(sweep(Z[, -1, drop = FALSE] %*% N$U, 1, sqrt(qchisq(pnorm(Z[, 1]), 5) / 5), "/"), 2, N$mu, "+"),
         logp = function(X) dmvt(X, N$mu, N$S, df = 5, log = TRUE),
         lower = rep(-Inf, d), upper = rep(Inf, d))
  },
  stop("unknown shape ", shape))
}

# latent draws: independent (rho = 0) or a stationary AR(1) chain per latent coordinate
latentDraws <- function(n, m, rho = 0){
  E <- matrix(rnorm(n * m), n)
  if(rho == 0) return(E)
  Z <- E; s <- sqrt(1 - rho^2)
  for(t in 2:n) Z[t, ] <- rho * Z[t - 1, ] + s * E[t, ]
  Z
}
# rho for a target ESS: ESS = n (1 - rho) / (1 + rho)
rhoForESS <- function(n, ess) (n - ess) / (n + ess)
