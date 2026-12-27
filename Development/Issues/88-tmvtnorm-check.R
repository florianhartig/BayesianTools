# Issue #88 / #340: createPriorDensity() of this branch against the tmvtnorm-based version of master 32a1997
# (tmvtnorm 1.7, mvtnorm 1.4.2, R 4.6.2). Run from the repository root; needs git and the package tmvtnorm.
# Prints for d = 1, 2, 3, 5, 10, 30, with and without bounds: whether densities, the random number state after the
# density calls and sampler draws are identical (shrink = FALSE), the largest density difference, the change by
# shrink = TRUE, and the time per density call.
oldFile <- tempfile(fileext = ".R")
system2("git", c("show", "32a1997:BayesianTools/R/classPrior.R"), stdout = oldFile)
suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE))
e <- new.env(parent = asNamespace("BayesianTools")); sys.source(oldFile, envir = e)
old <- e$createPriorDensity
for(d in c(1, 2, 3, 5, 10, 30)){
  set.seed(d); A <- matrix(rnorm(d*d), d); S <- crossprod(A)/d + diag(d); mu <- rnorm(d)
  x <- mvtnorm::rmvnorm(2000, mu, S); xs <- scale(x); R <- crossprod(xs)/1999; v <- 2000/1999^3*(crossprod(xs^2)-1999^2*R^2/2000); o <- row(R)!=col(R); cat("lambda", sum(v[o])/sum(R[o]^2), "\n")
  lo <- mu - 1; up <- rep(Inf, d); up[1] <- mu[1] + 2
  pts <- mvtnorm::rmvnorm(30, mu, S); pts <- sweep(sweep(pts, 2, lo, pmax), 2, up, pmin) # clamped into the bounds
  for(bnd in c("bounded", "none")){
    L <- if(bnd == "bounded") lo else NULL; U <- if(bnd == "bounded") up else NULL
    po <- old(x, lower = L, upper = U); pn <- createPriorDensity(x, lower = L, upper = U, shrink = FALSE)
    set.seed(1); a <- po$density(pts); so <- .Random.seed
    set.seed(1); b <- pn$density(pts); sn <- .Random.seed
    set.seed(2); ra <- po$sampler(500); set.seed(2); rb <- pn$sampler(500)
    set.seed(3); ra1 <- po$sampler(); set.seed(3); rb1 <- pn$sampler()
    ps <- createPriorDensity(x, lower = L, upper = U, shrink = TRUE)
    ta <- system.time(for(i in 1:50) po$density(pts[1,]))[3] / 50 * 1000
    tb <- system.time(for(i in 1:50) pn$density(pts[1,]))[3] / 50 * 1000
    cat(sprintf("d=%2d %-7s dens identical=%-5s maxdiff=%.1e RNG same=%-5s sampler(500) identical=%-5s sampler() identical=%-5s | shrink maxdiff=%.1e | ms/call old=%.2f new=%.2f\n",
      d, bnd, identical(a, b), max(abs(a - b)[is.finite(a)]), identical(so, sn), identical(ra, rb), identical(ra1, rb1), max(abs(ps$density(pts) - b)[is.finite(b)]), ta, tb))
  }
}
