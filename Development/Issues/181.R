# Issue #181: how to pass a single parameter vector to a likelihood for parallel = "external".
# Compares four ways for different styles of likelihood; decision in 181.md. No random numbers.
# Run from any folder: Rscript Development/Issues/181.R. Base: master 82de86f (BayesianTools is not needed).
# R 4.6.2, base packages only. Runtime: seconds.

f <- function(p) sum(dnorm(p, log = TRUE))
byName <- function(p) dnorm(p["a"], log = TRUE) + dnorm(p["b"], log = TRUE)
cl <- parallel::makeCluster(1)
parCall <- function(x) if (is.matrix(x)) parallel::parApply(cl, x, 1, f) else f(x)

likelihoods <- list(
  matrixOnly      = function(x) apply(x, 1, f),
  as.matrix       = function(x) apply(as.matrix(x), 1, f),
  is.matrix       = function(x) if (is.matrix(x)) apply(x, 1, f) else f(x),
  is.vector       = function(x) if (is.vector(x)) f(x) else apply(x, 1, f),
  rbind           = function(x) apply(rbind(x), 1, f),
  index           = function(x) if (is.matrix(x)) apply(x, 1, f) else dnorm(x[1], log = TRUE) + dnorm(x[2], log = TRUE),
  names           = function(x) if (is.matrix(x)) apply(x, 1, byName) else byName(x),
  vectorOnlyNames = byName, # fails for the matrices of the samplers
  cluster         = parCall,
  clusterStopped  = parCall) # e.g. DIC() after stopCluster()

ways <- list(
  vector           = function(l, x) l(x), # up to 0.2.0
  matrix           = function(l, x) l(t(x)),
  vectorThenMatrix = function(l, x) tryCatch(l(x), error = function(e) l(t(x))),
  matrixThenVector = function(l, x) tryCatch(l(t(x)), error = function(e) l(x))) # chosen

x <- c(a = 0.2, b = -0.4)
res <- sapply(names(likelihoods), function(n) {
  if (n == "clusterStopped") parallel::stopCluster(cl)
  sapply(ways, function(w) {
    y <- tryCatch(w(likelihoods[[n]], x), error = function(e) NA)
    if (length(y) == 1 && isTRUE(all.equal(as.numeric(y), f(x)))) "ok" else "fails"
  })
})
print(t(res), quote = FALSE)
