# Creates the conceptual sampler figures in BayesianTools/man/figures (issue #341).
# Run from the repository root: Rscript Development/Figures/samplerFigures.R
# Base R graphics only; seed below. Last run with R 4.6.2 on Windows (font rendering may differ on other platforms).

set.seed(341)

# 2-d example posterior: correlated normal
mu <- c(0, 0)
Sigma <- matrix(c(1, 0.8, 0.8, 1), 2)

# contour lines of the posterior
posteriorContours <- function(lim = 3.2) {
  g <- seq(-lim, lim, length.out = 101)
  iS <- solve(Sigma)
  z <- outer(g, g, Vectorize(function(a, b) {
    d <- c(a, b) - mu
    exp(-0.5 * sum(d * (iS %*% d)))
  }))
  contour(g, g, z, levels = c(0.05, 0.3, 0.7), drawlabels = FALSE,
          col = "grey60", axes = FALSE, asp = 1, xlim = c(-lim, lim), ylim = c(-lim, lim))
  box(col = "grey80")
}

# ellipse of a normal proposal with covariance S around centre m (radius in sd)
ellipse <- function(m, S, r = 1, ...) {
  a <- seq(0, 2 * pi, length.out = 100)
  e <- t(m + r * t(chol(S)) %*% rbind(cos(a), sin(a)))
  lines(e, ...)
}

colProposal <- "#0072B2"
colAccept <- "#009E73"
colReject <- "#D55E00"

point <- function(x, col = "black", pch = 19, cex = 1.3) points(x[1], x[2], col = col, pch = pch, cex = cex)
step <- function(from, to, col) arrows(from[1], from[2], to[1], to[2], length = 0.08, col = col, lwd = 1.6)

png("BayesianTools/man/figures/samplerMetropolis.png", width = 900, height = 330, res = 110)
par(mfrow = c(1, 3), mar = c(0.5, 0.5, 2.5, 0.5))

x <- c(-1.2, -0.4)

# 1) Metropolis: fixed proposal distribution around the current state
posteriorContours()
title("Metropolis", font.main = 1)
S0 <- diag(0.35, 2)
ellipse(x, S0, 1, col = colProposal, lwd = 1.5)
ellipse(x, S0, 2, col = colProposal, lty = 2)
prop <- c(-0.6, -0.9)
step(x, prop, colAccept)
point(x); point(prop, colAccept)
legend("topleft", c("posterior", "current state", "accepted proposal", "proposal distribution"),
       pch = c(NA, 19, 19, NA), lty = c(1, NA, NA, 1), col = c("grey60", "black", colAccept, colProposal),
       bty = "n", cex = 0.8)

# 2) AM: proposal covariance adapted to the past samples
posteriorContours()
title("AM: adaptive proposal", font.main = 1)
past <- matrix(rnorm(300), ncol = 2) %*% chol(Sigma)
points(past, col = "grey40", pch = 16, cex = 0.35)
S1 <- 2.38^2 / 2 * cov(past) * 0.4
ellipse(x, S1, 1, col = colProposal, lwd = 1.5)
ellipse(x, S1, 2, col = colProposal, lty = 2)
prop <- c(-0.3, 0.4)
step(x, prop, colAccept)
point(x); point(prop, colAccept)
legend("topleft", "past samples", pch = 16, col = "grey40", bty = "n", cex = 0.8)

# 3) DR: after a rejection, a second, smaller proposal
posteriorContours()
title("DR: delayed rejection", font.main = 1)
ellipse(x, S0, 1, col = colProposal, lwd = 1.5)
ellipse(x, S0 * 0.25, 1, col = colProposal, lwd = 1.5, lty = 3)
prop1 <- c(-1.9, 0.6)
prop2 <- c(-0.85, -0.05)
step(x, prop1, colReject); step(x, prop2, colAccept)
point(x); point(prop1, colReject, pch = 4, cex = 1.5); point(prop2, colAccept)
text(prop1[1], prop1[2], "1", pos = 3, cex = 0.9, col = colReject)
text(prop2[1], prop2[2], "2", pos = 1, cex = 0.9, col = colAccept)
legend("topleft", c("1st proposal, rejected", "2nd proposal, smaller"),
       pch = c(4, 19), col = c(colReject, colAccept), bty = "n", cex = 0.8)

dev.off()

##### SMC #####

# 1-d example: prior p0 = N(0, 3), posterior N(2, 0.5); intermediate distributions p0^(1-beta) * posterior^beta
lp0 <- function(x) dnorm(x, 0, 3, log = TRUE)
lpost <- function(x) dnorm(x, 2, 0.5, log = TRUE)
ltarget <- function(x, beta) (1 - beta) * lp0(x) + beta * lpost(x)
xg <- seq(-6, 6, length.out = 400)
betas <- c(0, 0.05, 0.2, 0.5, 1)
colBeta <- colorRampPalette(c("grey70", colProposal))(length(betas))

png("BayesianTools/man/figures/samplerSMC.png", width = 900, height = 330, res = 110)
layout(matrix(1:2, 1), widths = c(1, 1.2))
par(mar = c(1.5, 0.5, 2.5, 0.5), mgp = c(0.3, 0, 0), cex = 0.83)

dens <- sapply(betas, function(b) {d <- exp(ltarget(xg, b)); d / sum(d) / diff(xg[1:2])})
matplot(xg, dens, type = "l", lty = 1, lwd = 1.8, col = colBeta, axes = FALSE,
        xlab = "parameter", ylab = "", main = "")
axis(1, labels = FALSE, tick = FALSE); box(col = "grey80")
title("Intermediate distributions", font.main = 1)
legend("topleft", paste("beta =", betas), lty = 1, lwd = 1.8, col = colBeta, bty = "n", cex = 0.8,
       title = "prior^(1-beta) x posterior^beta")

# one iteration from beta = 0.05 to beta = 0.2
N <- 20
b0 <- 0.05; b1 <- 0.2
# particles distributed according to the beta = 0.05 distribution (normal, exact)
v0 <- 1 / ((1 - b0) / 9 + b0 / 0.25); m0 <- v0 * (b0 * 2 / 0.25)
p <- sort(rnorm(N, m0, sqrt(v0)))
w <- exp((b1 - b0) * (lpost(p) - lp0(p))); w <- w / sum(w)
# systematic resampling
idx <- findInterval((runif(1) + 0:(N - 1)) / N, c(0, cumsum(w)), all.inside = TRUE)
r <- p[idx]
# mutation: Metropolis steps that leave the beta = 0.2 distribution invariant
m <- r
for (k in 1:5) {
  prop <- m + rnorm(N, 0, 0.5)
  acc <- log(runif(N)) < ltarget(prop, b1) - ltarget(m, b1)
  m[acc] <- prop[acc]
}

par(mar = c(1.5, 7.5, 2.5, 0.5))
plot(NA, xlim = range(xg), ylim = c(0.5, 4.5), axes = FALSE, xlab = "parameter", ylab = "")
box(col = "grey80"); axis(1, labels = FALSE, tick = FALSE)
title("One iteration (beta 0.05 -> 0.2)", font.main = 1)
rows <- c(4, 3, 2, 1)
labs <- c("particles", "1. reweight", "2. resample", "3. mutate (MCMC)")
mtext(labs, side = 2, at = rows, las = 1, line = 0.3, cex = 0.8)
points(p, rep(4, N), pch = 19, col = colBeta[2])
points(p, rep(3, N), pch = 19, col = colBeta[3], cex = 0.4 + 6 * sqrt(w))
# resampled particles: duplicates stacked
dup <- ave(r, r, FUN = seq_along)
points(r, 2 + (dup - 1) * 0.15, pch = 19, col = colBeta[3])
points(m, rep(1, N), pch = 19, col = colBeta[3])
segments(r, 1.85, m, 1.15, col = "grey75")
dev.off()

##### Workflow (package page) #####

box2 <- function(x, y, label, w = 1.7, h = 0.55, fill = "grey95", border = "grey50", font = 1) {
  rect(x - w / 2, y - h / 2, x + w / 2, y + h / 2, col = fill, border = border)
  text(x, y, label, cex = 0.8, font = font)
}
arr <- function(x0, y0, x1, y1) arrows(x0, y0, x1, y1, length = 0.07, col = "grey40")

png("BayesianTools/man/figures/workflow.png", width = 900, height = 360, res = 110)
par(mar = c(0, 0, 0, 0))
plot(NA, xlim = c(0, 10), ylim = c(0, 4), axes = FALSE, xlab = "", ylab = "")
fillMain <- "#DCEBF5"
box2(1.25, 3.2, "prior\ncreatePrior(), lower / upper", w = 2.1)
box2(1.25, 1.8, "likelihood\ncreateLikelihood()", w = 2.1)
box2(3.45, 2.5, "createBayesianSetup()", w = 2, fill = fillMain, font = 2)
box2(5.45, 2.5, "runMCMC()\nsampler, settings", fill = fillMain, font = 2)
out <- list(c(3.4, "output and diagnostics\nsummary(), plot(), getSample(),\ngelmanDiagnostics()"),
            c(2.5, "model comparison\nmarginalLikelihood(), DIC(), WAIC()"),
            c(1.6, "predictions\ngetPredictiveIntervals()"))
for (o in out) {
  y <- as.numeric(o[1])
  box2(8.3, y, o[2], w = 3, h = 0.75)
  arr(6.3, 2.5, 6.8, y)
}
arr(2.3, 3.0, 2.45, 2.75); arr(2.3, 2.0, 2.45, 2.25); arr(4.45, 2.5, 4.6, 2.5)
# posterior as new prior
box2(5.45, 0.6, "posterior as new prior\ncreatePriorDensity()", w = 2.4, h = 0.65)
arr(5.45, 2.2, 5.45, 0.95)
segments(c(4.25, 0.05), c(0.6, 0.6), c(0.05, 0.05), c(0.6, 3.2), col = "grey40"); arr(0.05, 3.2, 0.2, 3.2)
# continuing a run
text(5.45, 3.35, "continue: runMCMC(output)", cex = 0.75, col = "grey30")
segments(c(6.1, 6.1), c(2.8, 3.15), c(6.1, 4.8), c(3.15, 3.15), col = "grey40"); arr(4.8, 3.15, 4.8, 2.8)
dev.off()
