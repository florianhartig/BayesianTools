# Correctness review: setup, getSample, evidence/IC, diagnostics, plots, VSEM

Scope: everything except the stationary distributions of the MCMC samplers.
Code reviewed: branch `correctness-review` = master `ffa631c` (BayesianTools 0.1.9), R 4.6.2, coda 0.19-4.1, bridgesampling 1.2-1, loo 2.10.1.
Scripts `01_*.R` to `07_*.R` in this folder (seeds and run times in the headers); logs in `output/` (not committed).
Line numbers refer to `BayesianTools/R/` at `ffa631c`.

## Summary table

| Function | What was checked | Result | Evidence |
|---|---|---|---|
| createUniformPrior | density value, sampler dims (1 and 3 par, n = 1) | correct | 01: density = -log(8) for U(0,1)xU(0,2)xU(0,4); `sampler(1)` is 1 x k |
| createBetaPrior | normalisation on [lower, upper] != [0, 1] | **defect** (wrong results silently) | 01: integral of exp(density) on [0,10] = 10 (should be 1); 03: Chib and Bridge evidence off by +4.57 / +4.61 = 2 log 10 for 2 parameters, "Prior" method correct (-62.49 vs grid truth -62.52). classPrior.R:190-194 has no `- log(range)`; line 188 uses `any(upper > lower)` instead of `all` |
| createTruncatedNormalPrior | normalisation | correct | 01: integral 0.99999 |
| createPrior / print.prior | print without bounds or with only `upper` | **defect** (error, cosmetic) | 01: "non-numeric matrix extent"; classPrior.R:276 typo `prior$lupper`, 277 `ncol()` of a vector |
| prior$checkStart | vector start value outside prior | **defect** (check silently skipped) | 01, 06: `checkStart(c(5,5,5))` gives no warning; Metropolis with `startValue` outside the prior starts at posterior -Inf without warning. classPrior.R:105 replaces any non-matrix input with 1000 prior draws, so for vector start values it tests the prior sampler instead of the start value (this could also explain the unexplained warnings in #189) |
| createPrior catchingPrior | density returning NA | error (minor) | 01: "missing value where TRUE/FALSE needed" (classPrior.R:68) |
| createPriorDensity | 1 and 2 parameters, sampler/density | correct (runs) | 01 |
| createBayesianSetup | names, best, lower/upper, print, prior function + bounds | correct; default names "par 1" contain a space (cosmetic) | 01 |
| createPosterior | vector vs matrix, returnAll, 1 par | correct, except below; `returnAll` gives likelihood `NA` for infeasible rows in matrix input but `-Inf` for vector input (classPosterior.R:31, cosmetic) | 01 |
| createPosterior + parallel = "external" | matrix with exactly one row inside the prior | **defect** (wrong results silently) | 01, 06: rows (0,0) [feasible], (2,0) [outside] give `-Inf -Inf`; with two feasible rows the same point gives -3.224 (correct). classPosterior.R:26 `x[feasible, ]` drops to a vector, which is passed to the matrix-only external likelihood; the error is caught and turned into -Inf |
| createLikelihood (matrix input) | errors / NaN in likelihood | **defect** (inconsistent; error) | 01: vector input: error and NaN caught -> -Inf; matrix input: error propagates ("boom"), NaN returned as NaN. classLikelihood.R:58-96 call `likelihood` directly instead of `catchingLikelihood` |
| createLikelihood (catchDuplicates = TRUE, its default) | matrix with 1 row or all rows identical | **defect** (error) | 01: "could not find function parallelLikelihood" (classLikelihood.R:57-58; `parallelLikelihood` only exists when parallel = TRUE). createBayesianSetup defaults to catchDuplicates = FALSE, so only direct createLikelihood users / catchDuplicates = TRUE are hit |
| createBayesianSetup(parallel = 2) | matrix/vector density, number of workers | correct | 01: 2 workers, values equal serial |
| createBayesianSetup(parallel = 1) | cores used | defect (code reading, not run) - unverified by execution | classLikelihood.R:43 and BayesianSetupGenerateParallel.R:33: `1 == T` is TRUE, so parallel = 1 requests detectCores() - 1 workers |
| likelihoodAR1, likelihoodIidNormal | vs exact MVN AR(1) density; NA handling | correct | 01: -63.16041 vs -63.16041 |
| getSample.mcmcSampler (Metropolis) | start/end/thin/numSamples/parametersOnly/whichParameters/reportDiagnostics | correct for >= 2 parameters | 02 |
| getSample, 1 parameter + thin | dimension | **defect** (dimension loss -> error) | 02: `getSample(m1, thin = 10)` returns a vector; with `whichParameters = 1` "incorrect number of dimensions"; DEzs 1-par `coda = TRUE` gives mcmc objects of vectors without names. classMcmcSampler.R:30 and 76 `out[sel,]` without `drop = FALSE` |
| getSample(coda = TRUE, thin > 1) | coda `mcpar` attribute | **defect** (error in coda functions) | 02, 04: `time()` / `coda::gelman.diag()` fail with "'end' must be a whole number of cycles after 'start'"; mcpar is (start, end of unthinned chain, thin) (codaFunctions.R:53, called from classMcmcSampler.R:43/94). Plots via tracePlot still worked. Related closed #36 |
| getSample.mcmcSampler(thin > 1, numSamples) | numSamples ignored | documented behaviour | 02 |
| getSample default thin | matrix/mcmc methods default "auto" (1/1000 of rows), mcmcSampler default 1, "auto" = 1/5000 there | inconsistent, already open as #57 | code |
| getSample DEzs numSamples | rounding to multiple of chains | correct; message prints trailing "FALSE" (`message(..., call. = FALSE)`, cosmetic) | 02 |
| getSample.mcmcSamplerList | nrow, start, thin, coda | correct; `reportDiagnostics = TRUE` silently ignored (classMcmcSamplerList.R:130-158) | 02 |
| getSample.smcSampler | whichParameters, coda | **defect** (minor): `whichParameters = 1` returns a vector (no `drop = FALSE`, classSmcSampler.R:44; also lines 13, 17, 29, 39); `coda = TRUE` silently returns a matrix | 02 |
| createSmcSamplerList | create a list of two smcSampler objects | **defect** (error, function unusable) | 02: "list objects are not of class mcmcSampler" (classSMCSamplerList.R:10 checks for "mcmcSampler") |
| getSample.data.frame | numSamples | **defect** (minor): numSamples not forwarded (classBayesianOutput.R:115) | 02: 1000 rows instead of 10 |
| getSample.mcmc.list(coda = TRUE, numSamples) | | ignored, known #176 | 02 |
| convertCoda | getSample | correct; MAP returns empty, summary errors ("length of 'dimnames' [2]...") because posterior columns are NA (minor) | 02, 06 |
| mergeChains | 2 chains | correct (1 chain: known #203) | 02 |
| marginalLikelihood "Chib" | vs closed form, flat-ish and informative prior | **defect** (wrong results silently) | 03: weak prior bias +0.005 (se 0.004, n.s.); prior N(0, 0.3^2): bias +0.426 (se 0.005, p < 1e-4), real DEzs runs +0.35 to +0.48. Same code with posterior instead of likelihood in the acceptance ratio: bias -0.002 (se 0.006). marginalLikelihood.R:83 and 91 use the likelihood ratio, Chib & Jeliazkov (2001) use the posterior ratio. Related open #104 (different point there) |
| marginalLikelihood "Prior" | vs closed form | correct | 03: bias +0.005 / -0.005 (se 0.004 / 0.006) |
| marginalLikelihood "Bridge" | vs closed form; 1 parameter | correct for 2 par (bias 0.0004, se 0.0006); **error** for 1 parameter ("no applicable method for 'bridge_sampler' applied to ... 'double'", marginalLikelihood.R:164/171 `chain[, 1:nParams]` drops) | 03 |
| marginalLikelihood "HM" | vs closed form; large data | biased as expected for HM (documented warning); **numerical defect**: returns -Inf when log-likelihood < about -709 | 03: -Inf vs -2840.1 computed on log scale (marginalLikelihood.R:108) |
| marginalLikelihood "NN" / invalid method | message | **defect** (cosmetic error message) | 03: "argument is not interpretable as logical" (marginalLikelihood.R:131 `else if ("NN")`) |
| DIC | vs closed form pD, Dhat, DIC | correct | 04: DIC 100.848 vs 100.839 (bias 0.008, se 0.006), pD 1.980 vs 1.975; 1 par 52.45 vs 52.39 from an MCMC run |
| WAIC (>= 2 parameters) | vs closed form and loo::waic | correct | 04: WAIC2 100.106 vs 100.123 (se 0.022); loo 100.157 on same draws |
| WAIC, 1 parameter | | **defect** (wrong results silently) | 04, 06: WAIC1 = 2581.65 vs closed-form 52.13, WAIC2 = NA; the likelihood is called once with a vector of all 100/1000 resampled values (WAIC.R:62 `x[i, 1:nPars]` drops to a vector). Related open #73 |
| MAP | vs direct which.max; start forwarded; list | correct | 04 |
| gelmanDiagnostics | vs coda; thin; plot | values = `coda::gelman.diag(getSample(coda = TRUE))`; **defect** (minor): `thin` argument is never used (diagnosticsGelman.R:32-33; identical result for thin = 50); not documented that coda's `autoburnin = TRUE` drops the first half (psrf 1.0045 vs 1.0031 without) | 04 |
| summary.mcmcSampler | numbers vs getSample; Gelman line; `...` | quantiles correct; **defect**: for population samplers (DEzs, DREAMzs) the multivariate psrf line is empty (classMcmcSampler.R:151 `chain$setup$numPars` is NULL on an mcmc.list, `ifelse(logical(0), ...)`); **defect**: `summary(x, start = 2000)` uses `start` for quantiles but psf, MAP and DIC from the whole chain (lines 138-139, 191; DIC 101.105 = full chain vs 100.868 with start). Related closed #229 | 04 |
| summary.mcmcSamplerList | numbers, `...` | Gelman line correct; same `...` problem for DIC/MAP/psf/correlations (classMcmcSamplerList.R:32-43) | 04 |
| summary.smcSampler | | correct (summary of getSample) | 04 |
| getVolume | vs det(cov); list with prior = TRUE | correct for single sampler; error for mcmcSamplerList with prior = TRUE ("attempt to apply non-function", getVolume.R:25) | 04 |
| calibrationTest | type I error and power vs Talts rank test | **defect** (wrong results silently) | 05, 07: 0/200 rejections at alpha = 0.05 with correct posterior and 0/200 with an overconfident posterior (sd x 0.5); the rank test the help page describes rejects 4.5% and 82%. SBC.R:56 tests the pooled posterior against the prior draws with `ks.test`, not the ranks |
| tracePlot | Metropolis, DEzs, thin, 1 par, list | runs | 05 |
| correlationPlot | all density options, list | runs | 05 |
| marginalPlot | default, singlePanel, violin, prior matrix, list, 1 par, matrix | runs | 05 |
| marginalPlot(whichParameters = j, prior = TRUE) | which prior is drawn | **defect** (wrong plot silently) | 06: plot for parameter b (prior U(100, 200)) draws the prior of parameter a (range 0.00007-0.99996). plotMarginals.R:23-26, 54 select prior columns `1:ncol(posteriorMat)`. Related closed #230 (`which` variant) |
| plotDiagnostic | single sampler, mcmcSamplerList | runs for single sampler; **error** for mcmcSamplerList ("number of items to replace is not a multiple of replacement length"; plotDiagnostic.R:51 `ncol = len - start` but `start:len` has `len - start + 1` values) | 05 |
| plotSensitivity | values vs posterior density | correct | 05 |
| plotTimeSeries | runs | runs | 05 |
| plotTimeSeriesResults(error = NULL) | what is drawn | **defect** (silent missing content) | 05: plotTimeSeries is called with `predicted = NULL, confidenceBand = NULL`, so only observations are drawn (plotTimeSeries.R:111-113 use `posteriorPredictiveSimulations`, which only exists when `error` is given). Related closed #55 |
| getPredictiveIntervals / getDharmaResiduals | pairing of thinned predictions and error parameters | **defect** (wrong results silently) | 05: rows 1-1000 sd = 0.001, rows 1001-5000 sd = 1: 95% prediction interval width 0.41 (BT) vs 3.88 (correct pairing). mcmcConfidence.R:80 and plotTimeSeries.R:160 use `parMatrix[i,]` instead of the thinned rows. Related closed #38 |
| getPredictiveDistribution | 1-parameter matrix | **error** ("incorrect number of dimensions", mcmcConfidence.R:35 no `drop = FALSE`) | 05 |
| GOF | vs direct computation | correct | 05 |
| testFunctions | MultiNormal, sampler cov, Banana normalisation, Normal, LinearModel, GelmanMeng | correct | 05, 07: Banana integral 1.000; sampler cov max diff 0.0014 |
| VSEM (C vs R) | equality, column order, parameter order | C = R (max diff 0); parameter order matches VSEMgetDefaults; help says columns "NEE, CV, CR and CS" but returned order is NEE, Cv, Cs, CR; `Av` missing from the parameter list in the help (cosmetic) | 05 |
| VSEM equations | carbon balance per day | minor inconsistency: soil input uses the already updated Cv and Cr and NEE the updated Cs (vsem.cpp:38-41), so total C change != -NEE by up to 9.2e-6 kg C/m2/day (0.13% of mean abs NEE); an explicit Euler step closes the balance to 9e-15 | 05 |
| VSEMcreateLikelihood | posterior at reference parameters | **defect** (function unusable) | 05: likelihood always errors "comparison (==) is possible only for atomic and list types" (VSEM.R:210 `if (sum == FALSE)` with no `sum` argument), posterior is -Inf everywhere; also always draws a plot (VSEM.R:179, even with plot = FALSE) |
| codaFunctions combineChains | interleaving of internal chains | correct | 02 |

Not checked: SMC getSample with 1 parameter (SMC refuses univariate problems), `parallel = TRUE` with more than 2 cores, plotDiagnostic plot content.

## Duplicate check (GitHub, all 285 issues, titles and the related issue texts)

None of the defects above is already reported. Related: #104 (Chib, open, different point), #73 (WAIC, open), #36 (thin and coda, closed), #57 (auto thin, open, duplicate of the thin-default row), #229 (summary `...`, closed, for lists), #230 (marginalPlot `which`, closed), #55 (plotTimeSeriesResults error = NULL, closed), #38 (predictive thinning, closed), #189 (start value warnings, closed, not reproduced). #176 and #203 are the known items.
