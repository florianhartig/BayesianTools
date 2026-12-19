# Creates the conceptual figures of the help pages in BayesianTools/man/figures (issue #341).
# Run from the repository root: Rscript Development/Figures/helpFigures.R
# Base R graphics, plus MASS::mvrnorm and coda::gelman.diag; seed below. Alt texts that quote computed values (psrf in R/diagnosticsGelman.R, ML in R/marginalLikelihood.R) and the vignette captions that quote them (vignettes/BayesianTools.Rmd) must be updated if the figures change. Last run with R 4.6.2 on Windows (font rendering may differ on other platforms).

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

png("BayesianTools/man/figures/samplerMetropolis.png", width = 760, height = 720, res = 110)
par(mfrow = c(2, 2), mar = c(0.5, 0.5, 2.5, 0.5))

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
legend("topleft", c("posterior", "current state", "accepted proposal", "proposal distribution (1 and 2 sd)"),
       pch = c(NA, 19, 19, NA), lty = c(1, NA, NA, 1), col = c("grey60", "black", colAccept, colProposal),
       bty = "n", cex = 1)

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
legend("topleft", "past samples", pch = 16, col = "grey40", bty = "n", cex = 1)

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
       pch = c(4, 19), col = c(colReject, colAccept), bty = "n", cex = 1)

# 4) Metropolis-within-Gibbs: only a subset of the parameters (here one) is changed
posteriorContours()
title("Gibbs: subset of parameters", font.main = 1)
segments(x[1] - 2 * sqrt(S0[1, 1]), x[2], x[1] + 2 * sqrt(S0[1, 1]), x[2], col = colProposal, lwd = 1.5)
prop <- c(-0.5, x[2])
step(x, prop, colAccept)
point(x); point(prop, colAccept)
legend("topleft", "only parameter 1 changes", lty = 1, col = colProposal, bty = "n", cex = 1)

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

box2 <- function(x, y, label, w = NULL, h = 0.55, fill = "grey95", border = "grey50", font = 1) {
  if (is.null(w)) w <- strwidth(label, cex = 0.8, font = font) + 0.25 # box width follows the text
  rect(x - w / 2, y - h / 2, x + w / 2, y + h / 2, col = fill, border = border)
  text(x, y, label, cex = 0.8, font = font)
  invisible(c(x - w / 2, x + w / 2))
}
arr <- function(x0, y0, x1, y1) arrows(x0, y0, x1, y1, length = 0.07, col = "grey40")

png("BayesianTools/man/figures/workflow.png", width = 1100, height = 380, res = 135)
par(mar = c(0, 0, 0, 0))
plot(NA, xlim = c(0, 12.2), ylim = c(0, 4), axes = FALSE, xlab = "", ylab = "")
fillMain <- "#DCEBF5"
wi <- max(strwidth(c("createPrior(),", "createLikelihood()"), cex = 0.8)) + 0.25
xp <- box2(0.15 + wi / 2, 3.2, "prior\ncreatePrior(),\nlower / upper", w = wi, h = 0.85)
box2(0.15 + wi / 2, 1.8, "likelihood\ncreateLikelihood()", w = wi, h = 0.65)
xs <- box2(xp[2] + 0.25 + strwidth("createBayesianSetup()", cex = 0.8, font = 2) / 2 + 0.125, 2.5, "createBayesianSetup()", fill = fillMain, font = 2)
xr <- box2(xs[2] + 0.3 + 0.75, 2.5, "runMCMC()\nsampler,\nsettings", w = 1.5, h = 0.85, fill = fillMain, font = 2)
xc <- box2(xr[2] + 0.3 + 0.95, 2.5, "check\nconvergence\ntracePlot(),\ngelmanDiagnostics()", h = 1.05, fill = fillMain)
cc <- mean(xc)
labs <- c("output\nsummary(), plot(),\ngetSample()", "model comparison\nmarginalLikelihood(),\nDIC(), WAIC()", "predictions\ngetPredictiveIntervals()")
wo <- max(strwidth(labs, cex = 0.8)) + 0.25
xo <- 12.2 - wo / 2 - 0.05
for (i in 1:3) {
  y <- c(3.45, 2.5, 1.55)[i]
  box2(xo, y, labs[i], w = wo, h = 0.85)
  arr(xc[2], 2.5, xo - wo / 2, y)
}
arr(xp[2], 3.0, xs[1], 2.75); arr(xp[2], 1.95, xs[1], 2.25); arr(xs[2], 2.5, xr[1], 2.5); arr(xr[2], 2.5, xc[1], 2.5)
# posterior as new prior
xn <- box2(cc, 0.55, "posterior as new prior\ncreatePriorDensity()", h = 0.65)
arr(cc, 1.975, cc, 0.875)
segments(c(xn[1], 0.02), c(0.55, 0.55), c(0.02, 0.02), c(0.55, 3.2), col = "grey40"); arr(0.02, 3.2, xp[1], 3.2)
# not converged: continue the run
rc <- mean(xr)
text((rc + cc) / 2, 3.72, "not converged: continue with runMCMC(output)", cex = 0.75, col = "grey30")
segments(c(cc, cc), c(3.025, 3.55), c(cc, rc), c(3.55, 3.55), col = "grey40"); arr(rc, 3.55, rc, 2.925)
dev.off()

##### getSample: burn-in and thinning #####

ar1 <- function(n, start, target = 0, phi = 0.97, sd = 0.25) {
  x <- numeric(n); x[1] <- start
  for (i in 2:n) x[i] <- target + phi * (x[i - 1] - target) + rnorm(1, 0, sd)
  x
}
n <- 400
chain <- ar1(n, start = 6)
colKeep <- colProposal

png("BayesianTools/man/figures/getSampleBurnin.png", width = 900, height = 300, res = 110)
par(mfrow = c(1, 2), mar = c(3, 3, 2.5, 0.5), mgp = c(1.8, 0.5, 0), cex = 0.83, tcl = -0.3)
# runMCMC(burnin = 0): autoburnin discards the first half of the recorded rows
chain2 <- ar1(n + 200, start = 6)[-(1:200)]
yl <- range(chain, chain2)
plot(1:n, chain, type = "l", col = "grey60", xlab = "recorded row", ylab = "parameter", main = "", ylim = yl)
title("burnin = 0: start = \"autoburnin\"", font.main = 1)
rect(0, par("usr")[3], n / 2, par("usr")[4], col = adjustcolor("grey80", 0.4), border = NA)
text(n / 4, par("usr")[4] - 0.4, "discarded", cex = 0.85)
keep <- seq(n / 2 + 1, n, by = 10)
points(keep, chain[keep], pch = 19, cex = 0.5, col = colKeep)
legend("topright", "used, with thin = 10", pch = 19, col = colKeep, bty = "n", cex = 0.85)
# runMCMC(burnin = 200): the burn-in is not recorded, getSample() uses all rows
plot(1:n, chain2, type = "l", col = "grey60", xlab = "recorded row", ylab = "parameter", main = "",
     ylim = yl)
title("burnin = 200: \"autoburnin\" uses start = 1", font.main = 1)
keep <- seq(1, n, by = 10)
points(keep, chain2[keep], pch = 19, cex = 0.5, col = colKeep)
dev.off()

##### gelmanDiagnostics: within- and between-chain variance #####

png("BayesianTools/man/figures/gelmanDiagnostics.png", width = 900, height = 300, res = 110)
par(mfrow = c(1, 2), mar = c(3, 3, 2.5, 0.5), mgp = c(1.8, 0.5, 0), cex = 0.83, tcl = -0.3)
cols <- c("#0072B2", "#D55E00", "#009E73")
n <- 600
notMixed <- sapply(c(-2, 0.5, 3), function(m) ar1(n, start = m, target = m, phi = 0.9, sd = 0.3))
mixed <- sapply(c(-3, 0, 3), function(s) ar1(n, start = s, phi = 0.8, sd = 0.6))
psrf <- function(m) {
  l <- coda::mcmc.list(lapply(1:ncol(m), function(j) coda::mcmc(m[, j])))
  coda::gelman.diag(l)$psrf[1, 1]  # autoburnin = TRUE, as in gelmanDiagnostics()
}
matplot(notMixed, type = "l", lty = 1, col = cols, xlab = "iteration", ylab = "parameter", ylim = c(-4, 5))
title(sprintf("not converged: psrf = %.1f", psrf(notMixed)), font.main = 1)
matplot(mixed, type = "l", lty = 1, col = cols, xlab = "iteration", ylab = "parameter", ylim = c(-4, 5))
title(sprintf("converged: psrf = %.2f", psrf(mixed)), font.main = 1)
dev.off()

##### Credible and predictive intervals #####

xs <- seq(0, 10, length.out = 30)
ys <- 1 + 0.5 * xs + rnorm(30, 0, 1)
fit <- lm(ys ~ xs)
pars <- MASS::mvrnorm(5000, coef(fit), vcov(fit))
sdObs <- summary(fit)$sigma
xg <- seq(0, 10, length.out = 100)
pred <- pars %*% rbind(1, xg)
cred <- apply(pred, 2, quantile, c(0.025, 0.975))
predObs <- pred + matrix(rnorm(length(pred), 0, sdObs), nrow(pred))
predI <- apply(predObs, 2, quantile, c(0.025, 0.975))

png("BayesianTools/man/figures/predictiveIntervals.png", width = 600, height = 330, res = 110)
par(mar = c(3, 3, 0.5, 0.5), mgp = c(1.8, 0.5, 0), cex = 0.83, tcl = -0.3)
plot(xs, ys, pch = 19, cex = 0.6, xlab = "x", ylab = "y", type = "n", ylim = range(predI, ys))
polygon(c(xg, rev(xg)), c(predI[1, ], rev(predI[2, ])), col = adjustcolor(colProposal, 0.15), border = NA)
polygon(c(xg, rev(xg)), c(cred[1, ], rev(cred[2, ])), col = adjustcolor(colProposal, 0.45), border = NA)
lines(xg, colMeans(pred), col = colProposal, lwd = 2)
points(xs, ys, pch = 19, cex = 0.6)
legend("topleft", c("observations", "posterior mean prediction", "credible interval (parameter uncertainty)",
                    "predictive interval (+ observation error)"),
       pch = c(19, NA, 15, 15), lty = c(NA, 1, NA, NA), lwd = c(NA, 2, NA, NA), pt.cex = c(0.6, 1, 2, 2),
       col = c("black", colProposal, adjustcolor(colProposal, 0.45), adjustcolor(colProposal, 0.15)), bty = "n", cex = 0.85)
dev.off()

##### Marginal likelihood depends on the prior width #####

xg <- seq(-12, 12, length.out = 2001)
lik <- dnorm(xg, 1, 0.7)            # likelihood as a function of the parameter (scaled)
mlUniform <- function(w) mean(lik[abs(xg) <= w / 2])  # average likelihood over a uniform prior of width w
png("BayesianTools/man/figures/marginalLikelihoodPrior.png", width = 600, height = 330, res = 110)
par(mar = c(3, 3, 0.5, 0.5), mgp = c(1.8, 0.5, 0), cex = 0.83, tcl = -0.3)
plot(xg, lik, type = "l", lwd = 2, col = "black", xlab = "parameter", ylab = "likelihood, prior density", ylim = c(0, 0.62), xlim = c(-11, 11))
yNarrow <- 1 / 6; yWide <- 1 / 20
lines(c(-11, -3, -3, 3, 3, 11), c(0, 0, yNarrow, yNarrow, 0, 0), col = colAccept, lwd = 2)
lines(c(-11, -10, -10, 10, 10, 11), c(0, 0, yWide, yWide, 0, 0), col = colReject, lwd = 2)
legend("topleft", c("likelihood",
                    sprintf("narrow uniform prior: ML = %.2f", mlUniform(6)),
                    sprintf("wide uniform prior: ML = %.2f", mlUniform(20))),
       lty = 1, lwd = 2, col = c("black", colAccept, colReject), bty = "n", cex = 0.85)
dev.off()

##### DE, DEzs, DREAM, DREAMzs #####

colPair <- "#D55E00"
png("BayesianTools/man/figures/samplerDE.png", width = 760, height = 720, res = 110)
par(mfrow = c(2, 2), mar = c(0.5, 0.5, 2.5, 0.5))
pop <- matrix(rnorm(12), ncol = 2) %*% chol(Sigma)
xi <- c(-1.3, -0.6)
a <- c(0.9, 1.3); b <- c(0.1, 0.2)
gam <- 2.38 / sqrt(2 * 2)
pair <- function(a, b) {
  points(rbind(a, b), pch = 19, col = colPair)
  arrows(b[1], b[2], a[1], a[2], length = 0.07, col = colPair, lty = 2)
}
# 1) DE
posteriorContours(); title("DE: difference of two members", font.main = 1)
points(pop, pch = 19, cex = 0.7, col = "grey40")
pair(a, b); prop <- xi + gam * (a - b)
step(xi, prop, colAccept); point(xi); point(prop, colAccept)
legend("topleft", c("population (internal chains)", "two other members", "proposal"),
       pch = 19, col = c("grey40", colPair, colAccept), bty = "n", cex = 1)
# 2) DEzs
posteriorContours(); title("DEzs: members from past states (Z)", font.main = 1)
Z <- matrix(rnorm(160), ncol = 2) %*% chol(Sigma)
points(Z, pch = 16, cex = 0.4, col = "grey60")
a <- c(1.4, 1.0); b <- c(0.5, 0.9)
pair(a, b); prop <- xi + gam * (a - b)
step(xi, prop, colAccept); point(xi); point(prop, colAccept)
legend("topleft", "past states (Z matrix)", pch = 16, col = "grey60", bty = "n", cex = 1)
# 3) snooker update
posteriorContours(); title("Snooker update (DEzs, DREAMzs)", font.main = 1)
points(Z, pch = 16, cex = 0.4, col = "grey60")
z <- c(1.2, 1.4); dz <- (xi - z) / sqrt(sum((xi - z)^2))
abline(a = z[2] - z[1] * dz[2] / dz[1], b = dz[2] / dz[1], col = "grey40", lty = 3)
z1 <- c(0.2, -1.2); z2 <- c(-0.8, 0.3)
proj <- function(p) z + sum((p - z) * dz) * dz
points(rbind(z1, z2), pch = 19, col = colPair)
segments(c(z1[1], z2[1]), c(z1[2], z2[2]), c(proj(z1)[1], proj(z2)[1]), c(proj(z1)[2], proj(z2)[2]), col = colPair, lty = 2)
points(rbind(proj(z1), proj(z2)), pch = 1, col = colPair)
point(z, "grey20", pch = 17)
prop <- xi + 1.7 * sum((z1 - z2) * dz) * dz
step(xi, prop, colAccept); point(xi); point(prop, colAccept)
legend("topleft", c("z (from Z): line x - z", "pair from Z", "pair projected on the line"), pch = c(17, 19, 1), col = c("grey20", colPair, colPair), bty = "n", cex = 1)
# 4) DREAM: subset of the parameters (crossover)
posteriorContours(); title("DREAM: subset of parameters", font.main = 1)
points(pop, pch = 19, cex = 0.7, col = "grey40")
a <- c(0.9, 1.3); b <- c(0.1, 0.2)
pair(a, b); d <- gam * (a - b); prop <- c(xi[1] + d[1], xi[2])
step(xi, prop, colAccept); point(xi); point(prop, colAccept)
legend("topleft", "crossover: only parameter 1 changes", bty = "n", cex = 1)
dev.off()

##### Twalk #####

png("BayesianTools/man/figures/samplerTwalk.png", width = 760, height = 720, res = 110)
par(mfrow = c(2, 2), mar = c(0.5, 0.5, 2.5, 0.5))
x1 <- c(-1.2, -0.7); x2 <- c(0.6, 0.5)
walkers <- function() {
  segments(x1[1], x1[2], x2[1], x2[2], col = "grey70", lty = 3)
  point(x1); point(x2, "grey40", pch = 1, cex = 1.4)
}
# walk: near the line through both walkers (each coordinate is scaled separately), close to the moving walker
posteriorContours(); title("walk", font.main = 1); walkers()
prop <- x1 + (x1 - x2) * 0.3
step(x1, prop, colAccept); point(prop, colAccept)
legend("topleft", c("walker that moves", "other walker", "proposal"), pch = c(19, 1, 19),
       col = c("black", "grey40", colAccept), bty = "n", cex = 1)
# traverse: jump to the other side of the other walker
posteriorContours(); title("traverse", font.main = 1); walkers()
prop <- x2 + 0.8 * (x2 - x1)
step(x1, prop, colAccept); point(prop, colAccept)
# blow: normal around the other walker, scale = distance of the walkers
posteriorContours(); title("blow", font.main = 1); walkers()
s <- max(abs(x2 - x1)); ellipse(x2, diag(s^2, 2), 1, col = colProposal, lwd = 1.5)
prop <- x2 + c(-0.9, 1.1)
step(x1, prop, colAccept); point(prop, colAccept)
# hop: normal around the moving walker, scale = distance / 3
posteriorContours(); title("hop", font.main = 1); walkers()
ellipse(x1, diag((s / 3)^2, 2), 1, col = colProposal, lwd = 1.5)
prop <- x1 + c(0.3, -0.45)
step(x1, prop, colAccept); point(prop, colAccept)
dev.off()

##### Prior densities (exact densities, no random draws) #####

png("BayesianTools/man/figures/priorBeta.png", width = 500, height = 300, res = 110)
par(mar = c(3, 3, 0.5, 0.5), mgp = c(1.8, 0.5, 0), cex = 0.83, tcl = -0.3)
ab <- list(c(1, 1), c(2, 5), c(10, 3))
colsP <- c("grey50", colProposal, colReject)
curve(dbeta(x, 1, 1), 0, 1, n = 400, ylim = c(0, 4), col = colsP[1], lwd = 2, xlab = "parameter (lower = 0, upper = 1)", ylab = "density")
for (i in 2:3) curve(dbeta(x, ab[[i]][1], ab[[i]][2]), 0, 1, n = 400, add = TRUE, col = colsP[i], lwd = 2)
legend("topleft", sapply(ab, function(v) sprintf("a = %g, b = %g", v[1], v[2])), col = colsP, lwd = 2, bty = "n", cex = 0.85)
dev.off()

png("BayesianTools/man/figures/priorTruncatedNormal.png", width = 500, height = 300, res = 110)
par(mar = c(3, 3, 0.5, 0.5), mgp = c(1.8, 0.5, 0), cex = 0.83, tcl = -0.3)
tn <- function(x, m, s, lo, up) ifelse(x >= lo & x <= up, dnorm(x, m, s) / (pnorm(up, m, s) - pnorm(lo, m, s)), 0)
curve(dnorm(x, 0, 1), -3, 3, n = 600, col = "grey60", lty = 2, lwd = 1.5, ylim = c(0, 0.6), xlab = "parameter", ylab = "density")
curve(tn(x, 0, 1, -1, 2), -3, 3, n = 600, add = TRUE, col = colProposal, lwd = 2)
legend("topleft", c("normal, mean = 0, sd = 1", "truncated to lower = -1, upper = 2"), col = c("grey60", colProposal),
       lty = c(2, 1), lwd = c(1.5, 2), bty = "n", cex = 0.85)
dev.off()

##### Parallel options of createBayesianSetup #####

png("BayesianTools/man/figures/parallelOptions.png", width = 900, height = 300, res = 110)
par(mfrow = c(1, 2), mar = c(0, 0, 2, 0))
for (ext in c(FALSE, TRUE)) {
  plot(NA, xlim = c(0, 10), ylim = c(0, 4), axes = FALSE, xlab = "", ylab = "")
  title(if (ext) "parallel = \"external\"" else "parallel = TRUE, \"auto\" or number of cores", font.main = 1, cex.main = 0.95)
  box2(1.6, 2, "population sampler\n(DEzs, DREAMzs\nor SMC) proposes\na matrix, one row\nper parameter\nvector", w = 3.2, h = 2, fill = fillMain)
  if (!ext) {
    for (k in 1:3) {
      y <- 3.3 - (k - 1) * 1.3
      box2(7.4, y, sprintf("cluster worker %d:\nlikelihood(one row)", k), w = 3.6, h = 0.9)
      arr(3.2, 2, 5.55, y)
    }
  } else {
    box2(7.4, 2, "likelihood(matrix)\nyour own code runs\nthe rows in parallel", w = 3.6, h = 1.6)
    arr(3.2, 2, 5.55, 2)
  }
}
dev.off()
