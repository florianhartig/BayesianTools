# Issue #88: scaling of density estimators for createPriorDensity() with the number of parameters
# R 4.6.2, mvtnorm 1.4.2; seeds set per configuration (see run()); results in 88-scaling-results.csv,
# summary in 88.md. Run from the repository root (master 32a1997): Rscript Development/Issues/88-scaling.R [nWorkers]
# (about 2 h with 4 workers). The csv is committed because the run takes hours; see 88.md for the mixture rows
# that come from a rerun. The estimators are standalone copies, independent of the package code.
# Metric: KL(p || q) = E_p[log p - log q] on 2000 held-out draws of the true density p (nats, lower is better).

library(mvtnorm)
library(parallel)

# ---------------------------------------------------------------- test densities
# each returns list(sample(n), logp(X), lower, upper)
corrMat <- function(d){ # factor-model correlation, moderately strong correlations
  B <- matrix(rnorm(d * 3), d) / sqrt(3)
  S <- tcrossprod(B) + diag(d)
  cov2cor(S)
}
makeShape <- function(shape, d){
  R <- corrMat(d)
  sds <- 10^runif(d, -2, 2) # heterogeneous scales
  mu <- rnorm(d) * sds
  S <- R * outer(sds, sds)
  if(shape == "gauss") return(list(
    sample = function(n) rmvnorm(n, mu, S),
    logp = function(X) dmvnorm(X, mu, S, log = TRUE),
    lower = mu - 10 * sds, upper = mu + 10 * sds)) # wide bounds, as from an old prior
  if(shape == "banana") return(list( # pairs (1,2), (3,4), ...: x_even = z_even + 0.5 (z_odd^2 - 1)
    sample = function(n){ Z <- matrix(rnorm(n * d), n); o <- seq(1, d - 1, 2); Z[, o + 1] <- Z[, o + 1] + 0.5 * (Z[, o]^2 - 1); Z },
    logp = function(X){ o <- seq(1, d - 1, 2); X[, o + 1] <- X[, o + 1] - 0.5 * (X[, o]^2 - 1); rowSums(dnorm(X, log = TRUE)) },
    lower = rep(-Inf, d), upper = rep(Inf, d)))
  if(shape == "bimodal") return(list( # x1 a two-component mixture, the rest correlated Gaussian
    sample = function(n){ X <- rmvnorm(n, mu, S); X[, 1] <- sample(c(-2, 2), n, TRUE) + 0.5 * rnorm(n); X },
    logp = function(X) log(0.5 * dnorm(X[, 1], -2, 0.5) + 0.5 * dnorm(X[, 1], 2, 0.5)) +
      dmvnorm(X[, -1, drop = FALSE], mu[-1], S[-1, -1, drop = FALSE], log = TRUE),
    lower = rep(-Inf, d), upper = rep(Inf, d)))
  if(shape == "skewbound") return(list( # Gaussian copula with Gamma(1.2) margins, lower bound 0 binds
    sample = function(n) qgamma(pnorm(rmvnorm(n, sigma = R)), 1.2),
    logp = function(X){ Z <- qnorm(pgamma(X, 1.2)); dmvnorm(Z, sigma = R, log = TRUE) - rowSums(dnorm(Z, log = TRUE)) + rowSums(dgamma(X, 1.2, log = TRUE)) },
    lower = rep(0, d), upper = rep(Inf, d)))
}

# ---------------------------------------------------------------- helpers
logsumexpRows <- function(M){ m <- apply(M, 1, max); m + log(rowSums(exp(M - m))) }
dmvnormChol <- function(X, mu, U, logdet){ # U upper Cholesky factor of the covariance
  Z <- backsolve(U, t(X) - mu, transpose = TRUE)
  -0.5 * colSums(Z^2) - 0.5 * ncol(X) * log(2 * pi) - 0.5 * logdet
}
regularise <- function(S, eps = 1e-10) S + diag(eps * pmax(diag(S), 1), nrow(S)) # as in createPriorDensity()
# log of the box mass of a mixture of normals; pmvnorm up to d = 1000, union bounds where the box is wide
logBoxMass <- function(w, mus, Ss, lower, upper){
  if(all(is.infinite(c(lower, upper)))) return(0)
  z <- sapply(seq_along(w), function(k){
    sd <- sqrt(diag(Ss[[k]]))
    tails <- sum(pnorm(lower, mus[[k]], sd) + pnorm(upper, mus[[k]], sd, lower.tail = FALSE))
    if(tails < 1e-12) return(1) # 1 - sum of marginal tails <= Z <= 1
    if(length(lower) > 1000) return(NA)
    set.seed(1); pmvnorm(lower = lower, upper = upper, mean = mus[[k]], sigma = Ss[[k]],
                         algorithm = GenzBretz(maxpts = 1e6, abseps = 1e-6, releps = 1e-4))
  })
  log(sum(w * z))
}
inBox <- function(X, lower, upper) rowSums(sweep(X, 2, lower, "<") | sweep(X, 2, upper, ">")) == 0

# ---------------------------------------------------------------- estimators
# each takes the sample x and bounds, returns function(X) log q(X)
fitGauss <- function(x, lower, upper, type = c("full", "diag", "shrink")){
  type <- match.arg(type)
  mu <- colMeans(x); S <- cov(x)
  if(type == "diag") S <- diag(diag(S), ncol(x))
  if(type == "shrink"){ # Ledoit-Wolf / Schaefer-Strimmer shrinkage of the correlation matrix towards the identity
    n <- nrow(x); Xs <- scale(x); R <- crossprod(Xs) / (n - 1)
    W <- NULL; vr <- 0
    # variance of the off-diagonal correlations, computed in blocks to save memory
    for(j in seq_len(ncol(x))){ P <- Xs * Xs[, j]; vr <- vr + sum((colSums(P^2) - colSums(P)^2 / n)[-j]) * n / (n - 1)^3 }
    lambda <- min(1, max(0, vr / (sum(R^2) - sum(diag(R)^2))))
    R <- (1 - lambda) * R; diag(R) <- 1
    sds <- sqrt(diag(S)); S <- R * outer(sds, sds)
    attr(S, "lambda") <- lambda
  }
  S <- regularise(S); U <- chol(S); logdet <- 2 * sum(log(diag(U)))
  lZ <- logBoxMass(1, list(mu), list(S), lower, upper)
  f <- function(X) ifelse(inBox(X, lower, upper), dmvnormChol(X, mu, U, logdet) - lZ, -Inf)
  attr(f, "info") <- if(type == "shrink") sprintf("lambda=%.3f", attr(S, "lambda")) else ""
  f
}

fitMixture <- function(x, lower, upper, components = 1:5, maxit = 200){
  n <- nrow(x); d <- ncol(x)
  components <- components[n / components >= 10 * d] # enough draws per component for a full covariance
  if(length(components) == 0) components <- 1
  best <- NULL
  for(K in components){
    if(K == 1){ fit <- list(w = 1, mus = list(colMeans(x)), Ss = list(regularise(cov(x)))) }
    else {
      set.seed(K); cl <- kmeans(scale(x), K, nstart = 5, iter.max = 50)$cluster # standardised: scales differ by orders of magnitude
      R <- outer(cl, 1:K, "==") * 1; ll0 <- -Inf
      for(it in 1:maxit){
        nk <- colSums(R); if(any(nk < d + 1)) break
        w <- nk / n
        mus <- lapply(1:K, function(k) colSums(x * R[, k]) / nk[k])
        Ss <- lapply(1:K, function(k){ Xc <- sweep(x, 2, mus[[k]]); regularise(crossprod(Xc * sqrt(R[, k])) / nk[k]) })
        L <- sapply(1:K, function(k){ U <- chol(Ss[[k]]); log(w[k]) + dmvnormChol(x, mus[[k]], U, 2 * sum(log(diag(U)))) })
        ll <- sum(logsumexpRows(L)); R <- exp(L - logsumexpRows(L))
        if(abs(ll - ll0) < 1e-6 * abs(ll)) break
        ll0 <- ll
      }
      if(any(colSums(R) < d + 1)) next
      fit <- list(w = w, mus = mus, Ss = Ss)
    }
    Us <- lapply(fit$Ss, chol)
    ll <- sum(logsumexpRows(sapply(seq_along(fit$w), function(k) log(fit$w[k]) + dmvnormChol(x, fit$mus[[k]], Us[[k]], 2 * sum(log(diag(Us[[k]])))))))
    bic <- -2 * ll + (K * (d + d * (d + 1) / 2) + K - 1) * log(n)
    if(is.null(best) || bic < best$bic) best <- c(fit, list(Us = Us, bic = bic, K = K))
  }
  lZ <- logBoxMass(best$w, best$mus, best$Ss, lower, upper)
  f <- function(X){
    L <- sapply(seq_along(best$w), function(k) log(best$w[k]) + dmvnormChol(X, best$mus[[k]], best$Us[[k]], 2 * sum(log(diag(best$Us[[k]])))))
    ifelse(inBox(X, lower, upper), logsumexpRows(matrix(L, nrow(X))) - lZ, -Inf)
  }
  attr(f, "info") <- sprintf("K=%d", best$K)
  f
}

fitKde <- function(x, lower, upper, m = 1000, grid = seq(0.1, 1, 0.1)){ # shrunk Gaussian KDE (Liu & West 2001), h by leave-one-out CV
  n <- nrow(x); d <- ncol(x)
  mu <- colMeans(x); S <- regularise(cov(x)); U <- chol(S)
  W <- t(backsolve(U, t(x) - mu, transpose = TRUE)) # whitened sample
  Wc <- W[unique(round(seq(1, n, length.out = min(m, n)))), , drop = FALSE]
  D2 <- outer(rowSums(Wc^2), rowSums(Wc^2), "+")
  cvScore <- function(h){ a <- sqrt(1 - min(h, 0.999)^2); h <- min(h, 0.999)
    D <- outer(rowSums(Wc^2), a^2 * rowSums(Wc^2), "+") - 2 * a * tcrossprod(Wc)
    L <- -0.5 * D / h^2; diag(L) <- -Inf
    sum(logsumexpRows(L) - log(nrow(Wc) - 1) - d * log(h)) }
  h <- min(grid[which.max(sapply(grid, cvScore))], 0.999); a <- sqrt(1 - h^2)
  C <- a * Wc; logdet <- 2 * sum(log(diag(U)))
  logq0 <- function(X){ Z <- t(backsolve(U, t(X) - mu, transpose = TRUE))
    D <- outer(rowSums(Z^2), rowSums(C^2), "+") - 2 * tcrossprod(Z, C)
    logsumexpRows(-0.5 * D / h^2) - log(nrow(C)) - d * log(h) - 0.5 * d * log(2 * pi) - 0.5 * logdet }
  lZ <- 0
  if(!all(is.infinite(c(lower, upper)))){ # Monte Carlo box mass from exact draws of the untruncated KDE
    set.seed(2); M <- 1e5; acc <- 0
    for(b in 1:10){ idx <- sample(nrow(C), M / 10, TRUE)
      Y <- sweep((C[idx, , drop = FALSE] + h * matrix(rnorm(M / 10 * d), M / 10)) %*% U, 2, mu, "+")
      acc <- acc + sum(inBox(Y, lower, upper)) }
    lZ <- log(acc / M)
  }
  f <- function(X) ifelse(inBox(X, lower, upper), logq0(X) - lZ, -Inf)
  attr(f, "info") <- sprintf("h=%.1f", h)
  f
}

fitCopula <- function(x, lower, upper, m = 1000){ # Gaussian copula with truncated marginal KDEs
  n <- nrow(x); d <- ncol(x)
  idx <- unique(round(seq(1, n, length.out = min(m, n))))
  marg <- lapply(1:d, function(j){
    c <- x[idx, j]; h <- bw.nrd0(x[, j]); lo <- lower[j]; up <- upper[j]
    mass <- pnorm((up - c) / h) - pnorm((lo - c) / h)
    list(pdf = function(v) rowMeans(dnorm(outer(v, c, "-") / h) / h / rep(mass, each = length(v))),
         cdf = function(v) rowMeans((pnorm(outer(v, c, "-") / h) - rep(pnorm((lo - c) / h), each = length(v))) / rep(mass, each = length(v))))
  })
  U <- sapply(1:d, function(j) marg[[j]]$cdf(x[, j]))
  Z <- qnorm(pmin(pmax(U, 1e-10), 1 - 1e-10))
  R <- regularise(cor(Z)); Uc <- chol(R); logdet <- 2 * sum(log(diag(Uc)))
  f <- function(X){
    P <- sapply(1:d, function(j) marg[[j]]$pdf(X[, j])); P <- matrix(P, nrow(X))
    Uu <- matrix(sapply(1:d, function(j) marg[[j]]$cdf(X[, j])), nrow(X))
    Z <- qnorm(pmin(pmax(Uu, 1e-10), 1 - 1e-10))
    out <- dmvnormChol(Z, rep(0, d), Uc, logdet) - rowSums(dnorm(Z, log = TRUE)) + rowSums(log(P))
    ifelse(inBox(X, lower, upper), out, -Inf)
  }
  attr(f, "info") <- ""
  f
}

fitTransform <- function(x, lower, upper){ # log / logit transform of bounded parameters, then normal (no truncation needed)
  tr <- function(X){ X <- as.matrix(X); J <- 0
    for(j in seq_len(ncol(X))){
      lo <- lower[j]; up <- upper[j]
      if(is.finite(lo) && is.finite(up)){ u <- (X[, j] - lo) / (up - lo); X[, j] <- qlogis(u); J <- J - log(u * (1 - u) * (up - lo)) }
      else if(is.finite(lo)){ J <- J - log(X[, j] - lo); X[, j] <- log(X[, j] - lo) }
      else if(is.finite(up)){ J <- J - log(up - X[, j]); X[, j] <- log(up - X[, j]) }
    }
    list(X = X, J = J) }
  t0 <- tr(x)
  g <- fitGauss(t0$X, rep(-Inf, ncol(x)), rep(Inf, ncol(x)), "full")
  f <- function(X){ t1 <- suppressWarnings(tr(X)); out <- g(t1$X) + t1$J; out[!is.finite(out)] <- -Inf; out }
  attr(f, "info") <- ""
  f
}

methods <- list(full = function(x, l, u) fitGauss(x, l, u, "full"),
                diag = function(x, l, u) fitGauss(x, l, u, "diag"),
                shrink = function(x, l, u) fitGauss(x, l, u, "shrink"),
                mixture = fitMixture, kde = fitKde, copula = fitCopula, transform = fitTransform)

# ---------------------------------------------------------------- one configuration
run <- function(cfg){
  set.seed(cfg$seed)
  sh <- makeShape(cfg$shape, cfg$d)
  x <- sh$sample(cfg$n); xt <- sh$sample(2000); lp <- sh$logp(xt)
  res <- list()
  for(mname in names(methods)){
    if(mname == "transform" && all(is.infinite(c(sh$lower, sh$upper)))) next
    setTimeLimit(elapsed = 900, transient = TRUE)
    r <- tryCatch({
      tf <- system.time(f <- methods[[mname]](x, sh$lower, sh$upper))[3]
      lq <- f(xt)
      te <- system.time(for(i in 1:20) f(xt[i, , drop = FALSE]))[3] / 20
      dlt <- lp - lq
      data.frame(KL = mean(dlt), KLse = sd(dlt) / sqrt(length(dlt)), nInf = sum(!is.finite(lq)),
                 fitSec = tf, evalMs = 1000 * te, info = attr(f, "info"), error = "")
    }, error = function(e) data.frame(KL = NA, KLse = NA, nInf = NA, fitSec = NA, evalMs = NA, info = "", error = conditionMessage(e)))
    setTimeLimit(elapsed = Inf)
    res[[mname]] <- cbind(cfg, method = mname, r)
  }
  do.call(rbind, res)
}

if(sys.nframe() == 0){
  args <- commandArgs(TRUE)
  nWorkers <- if(length(args)) as.integer(args[1]) else 4
  cfgs <- expand.grid(d = c(5, 10, 20, 50, 100, 200, 1000), shape = c("gauss", "banana", "bimodal", "skewbound"),
                      n = c(1000, 10000), stringsAsFactors = FALSE)
  cfgs$seed <- seq_len(nrow(cfgs))
  cfgs <- cfgs[order(-cfgs$d * cfgs$n), ] # largest first for load balancing
  cl <- makeCluster(nWorkers)
  clusterEvalQ(cl, { library(mvtnorm); Sys.setenv(OMP_NUM_THREADS = 1) })
  clusterExport(cl, setdiff(ls(), c("cl", "cfgs", "args", "nWorkers")))
  out <- parLapplyLB(cl, split(cfgs, seq_len(nrow(cfgs))), run)
  stopCluster(cl)
  out <- do.call(rbind, out)
  write.csv(out, "Development/Issues/88-scaling-results.csv", row.names = FALSE)
  print(sessionInfo())
}
