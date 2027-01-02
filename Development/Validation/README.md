# Validation of the samplers

Question: does every `runMCMC` sampler have the right stationary distribution?

| File | Purpose | Run time |
|---|---|---|
| `targets.R` | Targets with known posteriors (1-d normal, correlated 3-d normal, truncated normal, bimodal mixture, conjugate normal model 1-d and 2-d, 6-d iid normal, 2-d with one discrete parameter for the setting discrete of #339, 2-d normal with three parameters fixed by lower == upper, 2-d normal with likelihood -Inf in half of the prior) and a draw extractor that does not use `getSample()` | sourced |
| `samplers-validation.R` | Sampler configurations x targets, independent replicates, summary statistics per replicate | Dec 2026, 12 workers, 10 reps, the 35 configurations of the reference run: 96 min |
| `samplers-analysis.R` | t-tests of the replicate means against the truth; writes `samplers-summary.csv` | seconds |
| `samplers-summary.csv` | Worst statistic per configuration x target of the runs below | |

Design: for each configuration and target 10 replicates (seed `1e4 * case + 100 * target + replicate`); statistics per replicate (mean, sd, CDF at the true 10/50/90 % quantiles, correlation) after discarding the first 30 % of every internal chain; t-test of the replicate mean against the truth. The between-replicate spread includes autocorrelation, so no ESS estimate is needed (per-run ESS of adaptive and population samplers is itself unreliable). About 620 tests: p < 1e-4 (Bonferroni) counts as biased, 1e-4 < p < 0.01 as "check". Iterations: 1e5 (Metropolis family), 1.5e5 (DE family), 2e5 (Twalk), 5e5 with thin = 10, SMC 5000 particles.

Run (install from the repository root, then run from this folder; `<lib>` = library for the version to check):

```
R CMD INSTALL --library=<lib> BayesianTools       # in the repository root
BT_LIB=<lib> Rscript samplers-validation.R 12 10 1 "."   # or in batches, with a regex on the case names
Rscript samplers-analysis.R
```

## Reference result (master 55f045c, 27 Dec 2026, R 4.6.2)

All 35 configurations of master 55f045c (90 configuration x target combinations, 900 runs, 624 tests; `Rscript samplers-validation.R 12 10 1 "."`): no run failed, no test with p < 1e-4. Four results were "check" (1e-4 < p < 0.01; about 6 expected by chance): DE_eps mvn3 x1.F50, DEzs_discreteBlockParallelExt discrete4 x2.p2, DREAM mvn3 cor12, Metropolis (optimize = FALSE) mvn3 x1.F10. `samplers-summary.csv` holds this run and the two below (fixed parameters, likelihood -Inf in half of the prior).

Previous run (master 0039b0d, 9 Dec 2026, 28 configurations, 577 tests): also no test with p < 1e-4. Every configuration that was biased or crashed in the November run below was correct there (fixes: #288 in 32a06a3 and 8eb7c42, #274 and #290 in 0985006, #291 in c3e64d0, SMC in 1f27462); its three "check" results had p = 0.97, 0.36 and 0.97 in 30 further replicates.

## Parameters fixed by lower == upper (27 and 28 Dec 2026, R 4.6.2)

Configurations `_fixed` (DEzs, also with parallel = "external", DREAMzs, DREAM, Twalk, AM, DRAM, and DE with eps = 0.01) on a 2-d normal with three further, fixed parameters: 80 runs, 40 tests, all p > 0.03 (`Rscript samplers-validation.R 2 10 1 "_fixed"`, 16 min). In 0.2.0, DEzs, DREAMzs and Twalk were too wide with fixed parameters, AM and DRAM stopped moving after the first adaptation, and DE with eps > 0 was wrong (see NEWS for 0.2.1).

## Likelihood of -Inf in half of the prior (28 Dec 2026, R 4.6.2)

Configurations `_half` (Metropolis, AM, DR, DRAM, DE, DREAM, Twalk): start values that these samplers draw from the prior where the likelihood is -Inf are drawn again since 0.2.1. 70 runs, none failed, 35 tests, none with p < 1e-4 (`Rscript samplers-validation.R 4 10 1 "_half$"`, 12 min; Twalk: all p > 0.6). DREAM x1.F10 was "check" (p = 0.002, bias -0.0015); 30 further replicates gave p = 0.35 and p > 0.18 for all five statistics. Without the redraw, 17 of the 40 runs of the Metropolis samplers stopped because no sample had a finite posterior (now a warning in runMCMC(), which the script counts as a failed run), and DE had a mean bias of 0.045 in x1.F10.

## Earlier result (master ffa631c, 30 Nov 2026, R 4.6.2)

Bias of x1.sd unless stated, standard error in brackets.

| Configuration | Result | Numbers | Issue, fix |
|---|---|---|---|
| Metropolis (default, optimize = FALSE, gibbsProbabilities) | correct | all p > 0.01 | |
| Metropolis, thin = 10 | biased | normal1 +0.063 (0.002), mvn3 +0.054 (0.002) | #288 |
| AM | correct on 4 targets | bimodal: all runs crash | #288 |
| DR | biased | normal1 +0.037 (0.002), mvn3 x2.sd +0.053 (0.006), conjugate +0.011 (0.001) | #288 |
| DRAM | biased | normal1 +0.037 (0.002), mvn3 +0.026 (0.002), conjugate +0.009 (0.001); bimodal crashes | #288 |
| DE (eps = 0, 0.01) | correct | all p > 0.04 | |
| DEzs (pSnooker 0, 0.1, 0.5) | correct | bimodal sd -0.005 (0.0015, p = 0.008, "check") | |
| DEzs, parallel = "external", pSnooker 0.5 | biased | -0.056 (0.002) | #274, fixed in 0985006 |
| DREAM | correct | all p > 0.05 | |
| DREAMzs (pSnooker 0.1, 0.5) | biased on mvn3 | -0.020 (0.003); pSnooker 0.5: -0.068 (0.001) | #290, fixed in 0985006 |
| Twalk (default) | no significant bias | iid6 +0.020 (0.007, p = 0.015) | #291 (3 % too wide with burn-in removed), fixed in c3e64d0 |
| Twalk, hop only / blow 0.5 | biased | hop only: normal1 sd 2.58 instead of 1 (Issues/291.md); blow 0.5: iid6 +0.10 (0.003) | #291, fixed in c3e64d0 |
| SMC | biased with informative prior | conjugate2 sd 0.270 instead of 0.312 | comment on PR #212; rewritten in PR #315, re-run 7 Dec 2026 on all 6 targets (incl. 1-d): all p > 0.06, 38 s per run |

Found by reading the code, not fixed, no measurable effect: DE and DREAM default `eps = 0` does not meet the ergodicity condition of ter Braak (2006), no bias observed.

## Other exported functions (review of master ffa631c)

Scripts: `Issues/293.R`, `294.R`, `104.R`, `295.R`, `297.R`, `297-followups.R`. Defects are in #104, #292-#298. Checked and correct then:

- Priors: `createUniformPrior`, `createTruncatedNormalPrior` (normalised), `createPriorDensity`; `createBayesianSetup` with names, best, bounds, prior function and `parallel = 2`; `likelihoodAR1`, `likelihoodIidNormal` against the exact AR(1) density.
- `getSample` for `mcmcSampler` (>= 2 parameters), `mcmcSamplerList`, `convertCoda`, `mergeChains`, interleaving of internal chains.
- `marginalLikelihood` "Prior" and "Bridge" (2 parameters) against the closed form; `DIC`, `WAIC` (>= 2 parameters, also against `loo::waic`), `MAP`, `summary.smcSampler`, `getVolume` for single samplers.
- `GOF`, `plotSensitivity`, test densities (Banana normalised, MultiNormal sampler covariance), VSEM C code equal to the R code.
- Plots that ran without error: `tracePlot`, `correlationPlot`, `marginalPlot`, `plotTimeSeries`, `plotDiagnostic` (single sampler).

Defects found then and not reported in an issue (file:line at ffa631c), all fixed in 0.2.0 (see NEWS) except the last cosmetic point (checked 12 Dec 2026): `VSEMcreateLikelihood` always errors (VSEM.R:210 `if (sum == FALSE)` without a `sum` argument) and always draws a plot (VSEM.R:179); `createSmcSamplerList` errors because it checks for class "mcmcSampler" (classSMCSamplerList.R:10; mentioned without code in a comment on PR #212); `print.prior` fails without bounds (classPrior.R:276 `prior$lupper`); `createPrior` errors for a density returning NA (classPrior.R:68); `parallel = 1` requests `detectCores() - 1` workers (classLikelihood.R:43, `1 == T`, code reading only); `getSample.data.frame` ignores `numSamples` (classBayesianOutput.R:115); `getVolume` fails for an `mcmcSamplerList` with `prior = TRUE` (getVolume.R:25); `gelmanDiagnostics` ignores `thin` (diagnosticsGelman.R:32); `convertCoda` objects give an empty `MAP` and a failing `summary`; `marginalLikelihood` "HM" returns -Inf when the log-likelihood is below about -709 (marginalLikelihood.R:108) and "NN" gives an unclear error (line 131); the VSEM help lists the output columns in the wrong order and omits `Av`; the VSEM carbon balance is off by up to 9.2e-6 kg C/m2/day (0.13 % of mean |NEE|; vsem.cpp:38-41). Cosmetic: `getSample.mcmcSamplerList` ignores `reportDiagnostics`, `createPosterior(returnAll)` gives NA instead of -Inf for infeasible matrix rows, the DEzs `numSamples` message ends with "FALSE" (classMcmcSampler.R:84, `call. = FALSE` passed to `message()`), the help of `gelmanDiagnostics()` does not say that `autoburnin = TRUE` drops the first half of each chain, and default parameter names contain a space ("par 1"; still present, changing it would change names users see).

Not checked: SMC with 1 parameter, `parallel = TRUE` with more than 2 cores, content of `plotDiagnostic`.
