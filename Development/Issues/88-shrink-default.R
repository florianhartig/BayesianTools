# #88: effect of shrink in createPriorDensity() for correlated posteriors (table in 88.md, section 4).
# KL divergence from the true normal density to the fitted density, by Monte Carlo with 2000 test draws; parameters
# correlated in pairs. thin = 1, because getSample() thins a matrix to about 5000 rows by default. Seeds 1-5, R 4.6.2, mvtnorm 1.4.2. Run from the repository root (about 1 min):
#   Rscript Development/Issues/88-shrink-default.R
devtools::load_all("BayesianTools", quiet = TRUE, helpers = FALSE)
kl <- function(d, r, n, seed){
  set.seed(seed)
  S <- diag(d)
  for(i in seq(1, d - 1, 2)) S[i, i + 1] <- S[i + 1, i] <- r
  x <- mvtnorm::rmvnorm(n, sigma = S)
  test <- mvtnorm::rmvnorm(2000, sigma = S)
  sapply(c(shrink = TRUE, full = FALSE), function(s) mean(mvtnorm::dmvnorm(test, sigma = S, log = TRUE) -
    createPriorDensity(x, shrink = s, thin = 1)$density(test)))
}
for(k in list(c(2, 0.5, 1000), c(2, 0.999, 1000), c(10, 0.9, 1000), c(10, 0.99, 1000), c(20, 0.99, 10000),
              c(30, 0.5, 200), c(30, 0.9, 150), c(30, 0.99, 150)))
  cat(sprintf("d = %2.0f, r = %.3f, n = %5.0f:", k[1], k[2], k[3]), signif(rowMeans(sapply(1:5, function(s) kl(k[1], k[2], k[3], s))), 2), "\n")
