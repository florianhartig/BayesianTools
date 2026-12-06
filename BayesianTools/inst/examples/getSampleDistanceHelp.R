library(mvtnorm)
sigma <- matrix(c(4,2,2,3), ncol=2)
X <- rmvnorm(n = 2500, mean = c(1,2), sigma = sigma)
Y <- rmvnorm(n = 2500, mean = c(5,2), sigma = sigma)

getSampleDistance(X, Y, type = "BH")
getSampleDistance(X, Y, type = "D")
if(requireNamespace("FNN", quietly = TRUE)) getSampleDistance(X, Y, type = "KL")

# For two samples from the same distribution, the distances approach zero
# with increasing sample size
getD <- function(n){
  x1 = matrix(rnorm(n), ncol = 10)
  x2 = matrix(rnorm(n), ncol = 10)
  getSampleDistance(x1, x2, type = "D")
}
n = seq(1000, 30000, 2000)
plot(n, sapply(n, getD), ylim = c(0, 0.3), ylab = "D")
abline(h = 0, col = "red")
