# Issue: #285 (fixing a subset of the parameters). Why letting parameters "follow their prior"
# (cut distribution) is only documented as an example in ?fixParameters and not implemented as a
# single MCMC: compares the exact cut distribution with single-chain variants on a Gaussian toy model.
# Run from the repository root: Rscript Development/Issues/285.R (~10 s, 1 thread; base R only).
# Seed 1; R 4.6.2; written against master fee221b (0.2.0.9000). Decision note: 285.md.

# Toy: y1_i ~ N(theta + phi, 1), n = 20, mean(y1) = 1; y2_j ~ N(phi, 1), m = 20, mean(y2) = 2
# priors theta ~ N(0, 10^2), phi ~ N(0, 1). Cut: phi follows prior, theta | y1, phi.
set.seed(1); n <- 20; m <- 20; y1 <- 1; y2 <- 2
ll <- function(th, ph) -n/2*(y1 - th - ph)^2 - m/2*(y2 - ph)^2
lp <- function(th) dnorm(th, 0, 10, log = TRUE)
# exact cut: theta | y1, phi ~ N(mu(phi), v), conjugate
v <- 1/(n + 1/100); mu <- function(ph) v*n*(y1 - ph)
cutDraws <- { ph <- rnorm(1e6); rnorm(1e6, mu(ph), sqrt(v)) }
cat(sprintf("exact cut:            mean %.3f sd %.3f\n", mean(cutDraws), sd(cutDraws)))
# joint posterior marginal of theta (all parameters calibrated), by a long Gibbs sampler
gibbs <- function(N){ th <- 0; ph <- 0; out <- numeric(N)
  for(i in 1:N){ vt <- 1/(n+1/100); th <- rnorm(1, vt*n*(y1-ph), sqrt(vt))
    vp <- 1/(n+m+1); ph <- rnorm(1, vp*(n*(y1-th)+m*y2), sqrt(vp)); out[i] <- th }; out }
jt <- gibbs(2e5); cat(sprintf("joint posterior:      mean %.3f sd %.3f\n", mean(jt), sd(jt)))
# (1) one chain, phi redrawn from prior every step, likelihood of current state recomputed (naive cut)
naive <- function(N, s){ th <- 0; out <- numeric(N)
  for(i in 1:N){ ph <- rnorm(1); prop <- th + rnorm(1, 0, s)
    a <- ll(prop, ph) + lp(prop) - ll(th, ph) - lp(th); if(log(runif(1)) < a) th <- prop; out[i] <- th }; out }
for(s in c(0.05, 0.3, 1.5)){ x <- naive(2e5, s); cat(sprintf("naive cut, step %.2f: mean %.3f sd %.3f\n", s, mean(x), sd(x))) }
# (2) one chain, phi proposed from prior together with theta, stored value kept (pseudo-marginal / joint MH)
pm <- function(N, s){ th <- 0; ph <- 0; cur <- ll(th, ph) + lp(th); out <- numeric(N)
  for(i in 1:N){ pth <- th + rnorm(1, 0, s); pph <- rnorm(1); new <- ll(pth, pph) + lp(pth)
    if(log(runif(1)) < new - cur){ th <- pth; ph <- pph; cur <- new }; out[i] <- th }; out }
x <- pm(5e5, 0.3); cat(sprintf("stored, prior jumps:  mean %.3f sd %.3f\n", mean(x), sd(x)))
