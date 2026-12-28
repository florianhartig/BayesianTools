# Test targets with known posteriors for samplers-validation.R.
# Sourced by samplers-validation.R. Each target returns a BayesianSetup, the
# true values of the monitored statistics, and a function computing these
# statistics from a sample matrix (rows = draws, columns = parameters).

library(mvtnorm)

# Statistics monitored for one coordinate: mean, sd, and the CDF at the true
# 10/50/90 % quantiles (should equal 0.1/0.5/0.9).
coordStats <- function(s, q) c(mean = mean(s), sd = sd(s),
                               F10 = mean(s < q[1]), F50 = mean(s < q[2]), F90 = mean(s < q[3]))

makeTarget <- function(name, parallel = FALSE) {
  switch(name,

    # 1-d standard normal, wide uniform prior
    normal1 = {
      ll <- function(x) if (is.matrix(x)) dnorm(x[, 1], log = TRUE) else dnorm(x[1], log = TRUE)
      bs <- createBayesianSetup(ll, lower = -10, upper = 10, parallel = parallel)
      q <- qnorm(c(.1, .5, .9))
      list(setup = bs,
           truth = c(x1.mean = 0, x1.sd = 1, x1.F10 = .1, x1.F50 = .5, x1.F90 = .9),
           stats = function(S) { s <- coordStats(S[, 1], q); names(s) <- paste0("x1.", names(s)); s })
    },

    # 3-d correlated normal with different scales
    mvn3 = {
      sds <- c(1, 2, 0.5)
      R <- matrix(c(1, .8, .3, .8, 1, .5, .3, .5, 1), 3)
      Sigma <- diag(sds) %*% R %*% diag(sds)
      ll <- function(x) {
        if (is.matrix(x)) dmvnorm(x, sigma = Sigma, log = TRUE) else dmvnorm(x, sigma = Sigma, log = TRUE)
      }
      bs <- createBayesianSetup(ll, lower = -20 * sds, upper = 20 * sds, parallel = parallel)
      q1 <- qnorm(c(.1, .5, .9)); q2 <- 2 * q1
      list(setup = bs,
           truth = c(x1.mean = 0, x1.sd = 1, x1.F10 = .1, x1.F50 = .5, x1.F90 = .9,
                     x2.mean = 0, x2.sd = 2, x2.F10 = .1, x2.F50 = .5, x2.F90 = .9, cor12 = .8),
           stats = function(S) {
             a <- coordStats(S[, 1], q1); names(a) <- paste0("x1.", names(a))
             b <- coordStats(S[, 2], q2); names(b) <- paste0("x2.", names(b))
             c(a, b, cor12 = cor(S[, 1], S[, 2]))
           })
    },

    # N(0.5, 1) truncated to the prior range [0, 2]
    trunc = {
      mu <- 0.5; a <- 0; b <- 2
      ll <- function(x) if (is.matrix(x)) dnorm(x[, 1], mu, log = TRUE) else dnorm(x[1], mu, log = TRUE)
      bs <- createBayesianSetup(ll, lower = a, upper = b, parallel = parallel)
      Z <- pnorm(b - mu) - pnorm(a - mu)
      m <- mu + (dnorm(a - mu) - dnorm(b - mu)) / Z
      v <- 1 + ((a - mu) * dnorm(a - mu) - (b - mu) * dnorm(b - mu)) / Z - ((dnorm(a - mu) - dnorm(b - mu)) / Z)^2
      q <- mu + qnorm(pnorm(a - mu) + c(.1, .5, .9) * Z)
      list(setup = bs,
           truth = c(x1.mean = m, x1.sd = sqrt(v), x1.F10 = .1, x1.F50 = .5, x1.F90 = .9),
           stats = function(S) { s <- coordStats(S[, 1], q); names(s) <- paste0("x1.", names(s)); s })
    },

    # bimodal: 0.5 N(-2, 1) + 0.5 N(2, 1)
    bimodal = {
      dens <- function(x) log(0.5 * dnorm(x, -2) + 0.5 * dnorm(x, 2))
      ll <- function(x) if (is.matrix(x)) dens(x[, 1]) else dens(x[1])
      bs <- createBayesianSetup(ll, lower = -10, upper = 10, parallel = parallel)
      cdf <- function(x) 0.5 * pnorm(x, -2) + 0.5 * pnorm(x, 2)
      q <- sapply(c(.1, .5, .9), function(p) uniroot(function(x) cdf(x) - p, c(-10, 10), tol = 1e-12)$root)
      list(setup = bs,
           truth = c(x1.mean = 0, x1.sd = sqrt(5), x1.F10 = .1, x1.F50 = .5, x1.F90 = .9),
           stats = function(S) { s <- coordStats(S[, 1], q); names(s) <- paste0("x1.", names(s)); s })
    },

    # conjugate normal model: y_i ~ N(mu, 1), n = 10, prior mu ~ N(0, 2^2)
    # (non-flat prior; bounds +-20 make truncation negligible)
    conjugate = {
      y <- c(1.37, 0.44, 1.86, 1.13, 0.96, 0.24, 1.55, 0.87, 2.01, 0.63)
      n <- length(y); tau0 <- 2
      ll <- function(x) {
        if (is.matrix(x)) sapply(x[, 1], function(m) sum(dnorm(y, m, 1, log = TRUE)))
        else sum(dnorm(y, x[1], 1, log = TRUE))
      }
      prior <- createPrior(density = function(x) dnorm(x[1], 0, tau0, log = TRUE),
                           sampler = function(n = 1) matrix(rnorm(n, 0, tau0), ncol = 1),
                           lower = -20, upper = 20)
      bs <- createBayesianSetup(ll, prior = prior, parallel = parallel)
      prec <- n + 1 / tau0^2; pm <- sum(y) / prec; psd <- sqrt(1 / prec)
      q <- qnorm(c(.1, .5, .9), pm, psd)
      list(setup = bs,
           truth = c(x1.mean = pm, x1.sd = psd, x1.F10 = .1, x1.F50 = .5, x1.F90 = .9),
           stats = function(S) { s <- coordStats(S[, 1], q); names(s) <- paste0("x1.", names(s)); s })
    },

    # 2-d version of the conjugate model (two independent means, same data);
    # added when SMC refused 1-d targets (before PR #315)
    conjugate2 = {
      y <- c(1.37, 0.44, 1.86, 1.13, 0.96, 0.24, 1.55, 0.87, 2.01, 0.63)
      n <- length(y); tau0 <- 2
      ll1 <- function(p) sum(dnorm(y, p[1], 1, log = TRUE)) + sum(dnorm(y, p[2], 1, log = TRUE))
      ll <- function(x) if (is.matrix(x)) apply(x, 1, ll1) else ll1(x)
      prior <- createPrior(density = function(x) sum(dnorm(x, 0, tau0, log = TRUE)),
                           sampler = function(n = 1) matrix(rnorm(2 * n, 0, tau0), ncol = 2),
                           lower = c(-20, -20), upper = c(20, 20))
      bs <- createBayesianSetup(ll, prior = prior, parallel = parallel)
      prec <- n + 1 / tau0^2; pm <- sum(y) / prec; psd <- sqrt(1 / prec)
      q <- qnorm(c(.1, .5, .9), pm, psd)
      list(setup = bs,
           truth = c(x1.mean = pm, x1.sd = psd, x1.F10 = .1, x1.F50 = .5, x1.F90 = .9),
           stats = function(S) { s <- coordStats(S[, 1], q); names(s) <- paste0("x1.", names(s)); s })
    },

    # 6-d iid standard normal (Twalk with Npar > 4 uses partial updates)
    iid6 = {
      ll <- function(x) if (is.matrix(x)) rowSums(dnorm(x, log = TRUE)) else sum(dnorm(x, log = TRUE))
      bs <- createBayesianSetup(ll, lower = rep(-10, 6), upper = rep(10, 6), parallel = parallel)
      q <- qnorm(c(.1, .5, .9))
      list(setup = bs,
           truth = c(x1.mean = 0, x1.sd = 1, x1.F10 = .1, x1.F50 = .5, x1.F90 = .9),
           stats = function(S) { s <- coordStats(S[, 1], q); names(s) <- paste0("x1.", names(s)); s })
    },
    discrete4 = { # x1 ~ N(1, 1), x2 in 1:4 with probabilities 0.1 to 0.4 (#339); needs the setting discrete = 2
      w <- c(.1, .2, .3, .4)
      ll1 <- function(x) dnorm(x[1], 1, 1, log = TRUE) + log(w[x[2]])
      ll <- function(x) if (is.matrix(x)) apply(x, 1, ll1) else ll1(x)
      prior <- createPrior(density = function(x) dunif(x[1], -10, 10, log = TRUE) + log(x[2] %in% 1:4),
                           sampler = function(n = 1) cbind(runif(n, -10, 10), sample.int(4, n, replace = TRUE)),
                           lower = c(-10, 1), upper = c(10, 4))
      list(setup = createBayesianSetup(ll, prior = prior, parallel = parallel),
           truth = c(x1.mean = 1, x2.p1 = .1, x2.p2 = .2, x2.p3 = .3, x2.p4 = .4),
           stats = function(S) c(x1.mean = mean(S[, 1]), setNames(as.vector(prop.table(table(factor(S[, 2], levels = 1:4)))), paste0("x2.p", 1:4))))
    },
    normal2fixed3 = { # x1, x2 ~ N(0, 1), three parameters fixed by lower == upper (counted by the snooker correction and by Twalk before 0.2.1)
      ll <- function(x) if (is.matrix(x)) rowSums(dnorm(x[, 1:2, drop = FALSE], log = TRUE)) else sum(dnorm(x[1:2], log = TRUE))
      bs <- createBayesianSetup(ll, prior = createPrior(lower = c(-10, -10, 1, 1, 1), upper = c(10, 10, 1, 1, 1)), parallel = parallel)
      q <- qnorm(c(.1, .5, .9))
      list(setup = bs,
           truth = c(x1.mean = 0, x1.sd = 1, x1.F10 = .1, x1.F50 = .5, x1.F90 = .9),
           stats = function(S) { s <- coordStats(S[, 1], q); names(s) <- paste0("x1.", names(s)); s })
    },
    half2 = { # x1, x2 ~ N(0, 1), x1 > 0: likelihood -Inf in half of the prior, start values drawn there are drawn again since 0.2.1
      ll <- function(x) { x <- rbind(x); ifelse(x[, 1] < 0, -Inf, rowSums(dnorm(x, log = TRUE))) }
      bs <- createBayesianSetup(ll, lower = c(-10, -10), upper = c(10, 10), parallel = parallel)
      q <- qnorm(.5 + c(.1, .5, .9) / 2)
      list(setup = bs,
           truth = c(x1.mean = sqrt(2 / pi), x1.sd = sqrt(1 - 2 / pi), x1.F10 = .1, x1.F50 = .5, x1.F90 = .9),
           stats = function(S) { s <- coordStats(S[, 1], q); names(s) <- paste0("x1.", names(s)); s })
    },
    stop("unknown target")
  )
}

# Draws from a sampler output, independent of getSample(): drop the first
# `discard` fraction of every internal chain, then stack the chains.
extractDraws <- function(out, npar, discard = 0.3) {
  if (inherits(out, "smcSampler")) return(as.matrix(out$particles)[, 1:npar, drop = FALSE])
  ch <- out$chain
  chains <- if (inherits(ch, "mcmc.list")) lapply(ch, as.matrix) else list(as.matrix(ch))
  do.call(rbind, lapply(chains, function(m) {
    m <- m[, 1:npar, drop = FALSE]
    m[(floor(discard * nrow(m)) + 1):nrow(m), , drop = FALSE]
  }))
}
