# sed -i -f paper-fix.sed BayesianTools/R/SMC.R  (applies to commit 84980d1, the code of the paper)
# Fix 1: class checks fail on R >= 4.2
s/if(class(initialParticles) == "matrix")/if(is.matrix(initialParticles))/
s/if(class(initialParticles) == "list")/if(is.list(initialParticles))/
s/class(initialParticles\$particles) == "matrix"/is.matrix(initialParticles$particles)/
# Fix 2: mutation targets the tempered distribution prior * L^beta (beta < 1 only: avoids 0 * -Inf = NaN at beta = 1 with bounded priors)
s/^mutate <- function(\(.*\)Z = NULL){/mutate <- function(\1Z = NULL, beta = 1){/
s/jumpProb <- exp(proposalPosteriors - posteriorValues + r_extra)/jumpProb <- exp(if (beta < 1) beta * (proposalPosteriors - posteriorValues) + (1 - beta) * (proposalImportance - importanceValues) + r_extra else proposalPosteriors - posteriorValues + r_extra)/
s/max.pars = max.pars, Z = NULL)$/max.pars = max.pars, Z = NULL, beta = curExp)/
# Fix 3: reindex posteriorValues after the final resampling
s/^  particles = particles\[sel,\]$/  particles = particles[sel,]; posteriorValues <- posteriorValues[sel]/
# Fix 4 (vsemCheck.R, both builds): the debug print for NA acceptances stops the run ("invalid printing digits"),
# and NA acceptances (current and proposed posterior -Inf) would stop the subscripted assignment; treat them as rejections
s/^        print("sum is.na accepted", sum(is.na(accepted)))$/        accepted[is.na(accepted)] <- FALSE/
