# SMC rework: decisions and numbers

Background: PR #212 ("Smc merge") was closed in favour of a rework from master
(branch `smc-rework`). The code used for Speich, Dormann & Hartig (2021,
Ecol. Model. 455:109608) is commit 84980d1 (former branch `SMC`).

## Algorithm changes relative to the paper code

- **Mutation kernel.** The paper code accepted mutation proposals with the
  ratio of the full posterior, not of the intermediate (tempered) distribution
  p0^(1-beta) * posterior^beta. The MCMC step then does not leave the current
  intermediate distribution invariant, so the particles are biased as long as
  beta < 1 (in practice: posteriors too narrow when the prior is informative or
  mutation steps are many). The rework uses
  beta * dPost + (1 - beta) * dImportance for beta < 1 and dPost at beta = 1
  (avoids 0 * -Inf with bounded priors).
- **Resampling:** systematic (default), residual or multinomial. The paper text
  says systematic, but the paper scripts used multinomial.
- **Evidence:** `info$logZ`, sum over iterations of log mean incremental weight
  (assumes a normalized prior / importance density).
- Dropped from the paper code: vector ESJD-based proposal scaling,
  `pars.lower`/`pars.upper`, the extra final resampling step.
- `proposalScale` is relative to the optimal scale: 2.38/sqrt(2d) for DE,
  2.38/sqrt(d) for Metropolis. `ess.limit` is a fraction of N (paper code:
  absolute number).
- `runMCMC` defaults for SMC are taken from `formals(smcSampler)`, so the two
  cannot diverge.

## Does the kernel bug affect the paper's results? (paperCheck.R)

Paper case "multivariate normal" (3-d, correlated, prior U[-5, 5]),
1000 particles, 10 replicates, true marginal sd = 1. old = paper code
(only fix 1 of paper-fix.sed, needed to run on R >= 4.2), fixed = all fixes of
paper-fix.sed: corrected kernel (fix 2) and posterior values re-indexed after
the last resampling (fix 3; the paper code compared the last mutation steps
with the posterior of other particles). The differences below are the joint
effect of fixes 2 and 3, not of the kernel alone. R 4.6.2.

| a / gamma / S | sd old (t) | sd fixed | D old | D fixed | time old -> fixed |
|---|---|---|---|---|---|
| 0.5 / 0.1 / 2 | 1.014 (0.3) | 0.989 | 0.225 | 0.186 | 5 -> 6 s |
| 0.5 / 0.333 / 10 | 0.907 (-15) | 1.008 | 0.069 | 0.026 | 12 -> 23 s |
| 0.75 / 0.5 / 20 | 0.983 (-2.0) | 0.997 | 0.035 | 0.028 | 25 -> 77 s |
| 0.9 / 0.1 / 30 | 0.894 (-5.4) | 0.994 | 0.085 | 0.031 | 55 -> 225 s |
| 0.9 / 0.333 / 10 | 0.951 (-5.7) | 1.007 | 0.045 | 0.030 | 24 -> 71 s |

The paper code underestimates the posterior sd by up to 10 %; the fixed kernel
is unbiased and has smaller D in all settings, but needs more time (more
tempering iterations, because the particles are no longer pulled towards the
posterior during mutation). The paper's qualitative conclusions on settings
(more mutation steps help) hold for the fixed code; absolute run times and
distances in the paper's MVN results differ. VSEM and 3-PGN not rechecked.

## Validation grid and defaults (validateSMC.R, analyzeSMC.R)

Grid: method {DE, Metropolis} x resamplingSteps S {2, 5, 10, 20} x
proposalScale {0.5, 1} x ess.limit {0.5, 0.9}; targets conj2, mvn3, bounded,
bimodal (known posteriors); 2000 particles, 10 replicates, 6 workers, total
1.56 h. No errors.

- All 32 settings essentially unbiased: |t| > 4 in only 5 of 384
  setting x target x statistic cells, maximum 4.6 (Bonferroni threshold ~6);
  largest mean sd bias 1.2 %.
- logZ error at most 0.08 (worst: Metropolis, S = 2).
- Mean D (over targets): 0.0146 (DE_S5_g1_a0.5, 49,500 evaluations, 7 s)
  to 0.0211 (Metropolis_S2_g1_a0.5). DE_S10_g1_a0.5: 0.0177, 87,000
  evaluations, 11 s. DE_S20_g1_a0.5: 0.0151, 162,000. DE_S10_g1_a0.9: 0.0154,
  222,000.
- DE with gamma = 1 at least as good as gamma = 0.5. Differences between
  settings are small relative to noise; cost differs up to 16x.

Proposed defaults: DE, S = 10, proposalScale = 1, ess.limit = 0.5, systematic,
lastMutateSteps = 5. S = 5 suffices on the 2-3-d targets, but the paper found
no convergence with S < 10 for the 51-parameter 3-PGN model, so S = 10 is kept
for robustness in higher dimensions. (Pending maintainer decision.)
