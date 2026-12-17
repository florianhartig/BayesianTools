## A model with three parameters; the first observation depends on a + b
ll <- function(x) sum(dnorm(c(1, 2, 3), mean = c(x[1] + x[2], x[2], x[3]), sd = 1, log = TRUE))
setup <- createBayesianSetup(ll, lower = c(-10, -10, -10), upper = c(10, 10, 10),
                             best = c(0, 0, 0), names = c("a", "b", "c"))

## Calibrate only a and c; b is fixed at its best value (0)
setupAC <- fixParameters(setup, "b")
out <- runMCMC(setupAC, settings = list(iterations = 3000, message = FALSE))
summary(out)

## Fix b at another value
setupAC2 <- fixParameters(setup, values = c(b = 2))
setupAC2$fixed$expand(c(1, 3)) # full parameter vector: 1 2 3

## Phases: continue with all parameters, starting from posterior draws of the first phase
start <- setupAC$fixed$expand(getSample(out, numSamples = 3))
out2 <- runMCMC(setup, settings = list(iterations = 3000, startValue = start, message = FALSE))

\donttest{
## b follows its prior (uniform on -10..10), unchanged by the data
## ("cut" distribution, see details): one run per prior draw of b, pooled;
## a, which depends on b, is then much more uncertain than in out2
drawsB <- setup$prior$sampler(20)[, 2]
runs <- lapply(drawsB, function(b) runMCMC(fixParameters(setup, "b", b),
                        settings = list(iterations = 3000, message = FALSE)))
cutSample <- do.call(rbind, lapply(runs, getSample))
summary(cutSample)
}
