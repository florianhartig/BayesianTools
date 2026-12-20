
x = runif(500,-1,1)
predicted = 0.2 + 0.9 * x
observed = predicted + rnorm(500, sd = 0.5)

GOF(observed = observed, predicted = predicted)

GOF(observed = observed, predicted = predicted, plot = TRUE)
