NOTE: for more news about the package, see https://github.com/florianhartig/BayesianTools/releases


# BayesianTools 0.2.0.9000 (development version, target 0.2.1)

Changed default: burn-in is discarded (#328)

- getSample() and all functions that use it (summary(), DIC(), WAIC(), marginalPlot(), correlationPlot(), gelmanDiagnostics(), marginalLikelihood(), createPriorDensity(), plotTimeSeriesResults() and others) have the new default start = "auto": for output of runMCMC() whose first run had no burn-in (burnin = 0, the default), the first half of each chain (for DE and DREAM samplers: of each internal chain) is discarded. Up to 0.2.0, all rows including the burn-in were used, which distorted results: in the example of #328 (DEzs with default settings, seeds 1 to 5), DIC() gave pD = 9.8 to 23.7 and WAIC() pWAIC2 = 30 to 2790, now 1.9 to 2.1 and 1.3 to 1.6 (exact values for this data set: 2 and 1.47). **Results of scripts that do not set start change; start = 1 gives the old results.** For scripts that set start, runs with burnin > 0, SMC output, objects from convertCoda() and matrix or coda input, the results are unchanged. MAP() keeps start = 1, because burn-in does not distort a maximum. A message shows the first time in a session that rows are discarded. Details: section "Burn-in and iteration labels" in ?getSample.
- runMCMC() stores the burn-in of the first run and the recorded iterations in out$info, also when a run is continued.
- plotTimeSeriesResults(): the default start = 1 changes to "auto" as well.
- tracePlot() and plot() of MCMC output show the whole chain with a dashed line where start = "auto" begins; the density plots show the samples after the line.
- summary() reports the samples per chain together with the rows and iterations used (the line "Iterations per chain" is now "Samples per chain").
- gelmanDiagnostics() keeps the autoburnin of coda::gelman.diag(), which discards the first half of the rows only if the sample does not already start in the second half; after start = "auto" it discards nothing more.

Bugfixes

- marginalLikelihood(method = "Chib"): the acceptance probabilities used the likelihood ratio instead of the posterior ratio (Chib & Jeliazkov 2001), which biased the log marginal likelihood for informative priors and for bounded priors when proposals fell outside the bounds; with flat priors and no proposals outside the bounds, results are unchanged (#104).
- getSample(coda = TRUE), summary() and the plots of coda objects: the time attributes of the coda objects counted rows; they now give the recorded iterations, accounting for burn-in and thinning during sampling (generations for DE and DREAM samplers, iterations per walker for Twalk). If the recorded iterations are not equally spaced, rows are used with a message (#194).
- plotDiagnostic(): the x-axes of the DIC, WAIC and PSRF panels showed non-integer labels (row times number of internal chains) or rows; they now show iterations. The upper confidence limits of the PSRF panel had the colour and line type of other parameters; for one parameter they were missing. With several chains, whichParameters selecting a single parameter failed with "number of items to replace". With burn-in or thinning, the DIC was calculated for end rows beyond the chain. The cumulative quantile panels name their chain (#330).
- plotTimeSeriesResults(): axis titles and panel titles of the residual panels were cut off by the margins, and the x-axis title of the residual vs. predicted panel said "(rank transformed)" twice (#330).
- runMCMC(): continuing a run with a parallel BayesianSetup failed with "invalid connection" in a new R session or after stopParallel(); a new cluster with the same number of cores is now created (#199).
- createBayesianSetup(parallel = "auto") with a likelihood object (createLikelihood()) left parallel as "auto", so DEzs and DREAMzs ran serially.

New features

- correlationPlot(scaleToPrior = TRUE) shows the axes over the prior range of each parameter, to see how much the posterior is narrowed compared with the prior (#214).

Input checks (#329)

- createBetaPrior(), createUniformPrior() and createTruncatedNormalPrior() give an error for invalid parameters (shape parameters not positive, sd not positive, lower not smaller than upper) instead of returning a prior that failed later. This includes createBayesianSetup(lower, upper) with lower == upper for a parameter, where the prior density was NaN everywhere; createPrior() still accepts lower == upper.
- runMCMC(): nrChains that is not a positive whole number gives an error; nrChains = 0 ran one chain.
- runMCMC(): start values given in settings that lie outside the prior give an error instead of a warning; Metropolis then printed an error from Matrix::nearPD and returned a chain stuck at the start value.
- runMCMC() with the MCMC samplers (not SMC): a run in which no recorded sample has a finite posterior (e.g. a likelihood that returns NaN everywhere) ends with an error instead of returning a chain of -Inf.
- Metropolis: gibbsProbabilities with a length different from the number of parameters gives a clear error.
- A likelihood that returns more than one value per parameter vector now gives the clear error also with parallel = TRUE, a number of cores or "external", instead of warnings or a wrong chain.

Console output (#331)

- createBayesianSetup(parallel = n): the message now reads "parallel function execution created with n cores."
- print() of mcmcSampler, mcmcSamplerList, smcSampler and smcSamplerList objects no longer prints the header line with [1] and quotes.
- Metropolis with optimize = TRUE reports the new start values and the covariance with 4 significant digits, covariance rows separated by ";".
- marginalLikelihood(method = "Bridge") no longer prints the iteration lines of bridgesampling::bridge_sampler().
- The error for names of wrong length in createBayesianSetup() uses singular and plural correctly, and the note about missing upper/lower/best is a message instead of print() output.

Other

- The vignette "Practical examples fitting models with Bayesian Tools" (linear regression and linear mixed model) is now part of the package; the pattern vignettes/*.R in .Rbuildignore, a regular expression, had excluded it from the package by mistake.

# BayesianTools 0.2.0

This release fixes several sampler bugs that biased posteriors and rewrites the SMC sampler. Results for the same seed change for Metropolis, AM, DR, DRAM, DREAM, DREAMzs and SMC, for DE and DEzs with burn-in, and for Twalk in longer or continued runs.

Bugfixes

- Twalk: wrong Hastings correction of the hop and blow moves biased the posterior (#291, #67).
- Metropolis, AM, DR, DRAM: with thin > 1, rejected steps repeated the last recorded row instead of the current state; posterior too wide (#288).
- DR, DRAM: wrong delayed-rejection acceptance probability made posteriors about 2-4 % too wide (#288).
- DR, DRAM with gibbsProbabilities or otherDistribution: ran with a wrong acceptance probability; now stop with an error (#288).
- Metropolis, AM, DR, DRAM with one parameter: crashed or used proposal variance 1 (#288).
- Metropolis, DR and continued AM/DRAM runs: burnin >= adaptationNotBefore no longer stops with an error.
- DEzs: posterior too narrow with parallel = TRUE / "external" (#274, #283) and with block plus snooker updates (#283).
- DEzs() called directly with a BayesianSetup created with parallel = <number of cores> evaluated proposals one by one (runMCMC() was not affected).
- DEzs: zUpdateFrequency > 1 could fail with "subscript out of bounds" (#299).
- DE, DEzs: several failures of block updates fixed; user groups are checked (#209).
- DREAMzs: snooker updates made the posterior too narrow.
- DREAM, DREAMzs: crossover adaptation (#205, #235), outlier handling and Z updates (#193) and the length of the adaptation phase fixed.
- DE, DEzs, DREAM, DREAMzs: an integer startValue (e.g. 10L) failed; DE with startValue < 3 now gives a clear error.
- runMCMC(sampler = "SMC") now works for models with one parameter.
- All MCMC samplers except Twalk: with burnin > 0, the start values were kept as the first sample (#289).
- runMCMC(): continuing a run re-applied the burn-in; Metropolis lost an iteration, DE samplers repeated the last row (#306).
- Twalk: continuing a run returned the old samples and re-applied the burn-in (#291).
- DE, DEzs, DREAM, DREAMzs: thinning restarted in continued runs; continued runs now record the rows of one long run (#306).
- Metropolis, AM, DR, DRAM: continued runs reported a wrong acceptance rate.
- runMCMC(): continuing a run failed for an mcmcSamplerList with one sampler (#281) and dropped settings given as NULL (#302).
- runMCMC(): burnin = iterations now stops with an error instead of returning an empty chain.
- createBayesianSetup(), runMCMC(): clear errors when names has the wrong length, settings is not a list, or the likelihood returns more than one value (without parallel evaluation); the messages for a failing or non-finite likelihood show the parameter values in one message.
- runMCMC() no longer resets the global option warn to 0.
- runMCMC(nrChains > 1) with Metropolis, AM, DR, DRAM or Twalk: no longer reports "currentChain not used".
- createSmcSamplerList() failed for smcSampler objects.
- smcSampler(): no endless loop when the density is zero for many initial particles (#63).
- createBetaPrior() and createPrior(lower, upper) without density: prior not normalised; prior densities and marginal likelihoods change (#293).
- createPrior(lower, upper) without sampler: the sampler returned one value, so runMCMC ran in one dimension (#293).
- createPrior(density, lower, upper) without sampler: draws now follow the density (tempered SMC, slow, with a message) instead of being uniform between the bounds (#63).
- checkStart() ignored start vectors (#293).
- Prior constructors recycle arguments of length 1; print() works for priors without bounds.
- createBayesianSetup(parallel = 1) started all cores but one instead of one worker.
- createBayesianSetup(parallel = "auto"): DEzs and DREAMzs evaluated the proposals one by one although a cluster was started; "auto" now works like TRUE.
- createBayesianSetup(): no longer draws from the prior to count parameters; seeded runs with any prior give other random numbers than before (#63).
- parallel = TRUE or a number of cores: a likelihood error on a worker stopped the run; it now gives -Inf with a message (#300).
- Likelihood on a parameter matrix with parallel = TRUE or "external": NA, NaN and +Inf now give -Inf; duplicates are copied faster (#313).
- Posterior density with a parameter matrix: failures with few valid or unique rows fixed.
- Posterior density with returnAll: likelihood of infeasible matrix rows is -Inf instead of NA.
- generateParallelExecuter(parallelOptions = NULL) failed.
- VSEMcreateLikelihood() always failed; with plot = FALSE it no longer draws a plot.
- getSample(): samples with one parameter lost the matrix dimension, breaking WAIC() and marginalLikelihood(method = "Bridge") (#294).
- getSample(coda = TRUE): wrong coda time attributes with thin or numSamples (#294).
- getSample(whichParameters): likelihood and prior columns were dropped with parametersOnly = FALSE (#219).
- getSample(numSamples): ignored for data.frames, coda objects and with thin; too many samples for several chains (#176, #154).
- mergeChains(): failed with "subscript out of bounds" for a list with one chain; it now returns that chain as a matrix (#203).
- getSample(): clear error when burnin and thin leave no recorded sample.
- summary(): start and end were ignored for MAP, DIC, correlations and Gelman-Rubin (#295).
- summary(): rejection rate was far too low for thinned chains; it now ignores thin and is not reported for chains thinned during sampling or before convertCoda().
- summary() failed with one recorded sample per chain; rejection rate, effective sample size and psrf are now NA.
- summary(printCorrelation = FALSE) still printed the correlations of an mcmcSamplerList (#279).
- MAP() and summary() failed or returned empty values for convertCoda() objects without posterior values; the MAP is now NA with a warning.
- MAP(), WAIC() and plotTimeSeriesResults(prior = TRUE) failed for an smcSamplerList.
- MAP(whichParameters) failed; DIC(whichParameters) gave a wrong value and now ignores whichParameters, as the likelihood needs all parameters.
- WAIC() without a point-wise likelihood now stops with a clear error.
- marginalLikelihood(): method "HM" returned -Inf for log-likelihoods below about -709 (and +Inf above about 709); "NN" and invalid methods gave the wrong error.
- getVolume(prior = TRUE) failed for an mcmcSamplerList.
- calibrationTest() did not test calibration; it now ranks each prior draw in its own posterior, so p-values and plots change (#296).
- getPredictiveIntervals(), plotTimeSeriesResults(): wrong prediction intervals after thinning (#298).
- plotTimeSeriesResults(): the residual vs. predicted and residual vs. time panels called DHARMa::plotResiduals() with an outdated argument order and showed almost no points; they now pass the DHARMa object.
- marginalPlot(whichParameters): the prior of the first parameters was drawn instead of the prior of the selected ones (#297).
- marginalPlot(): the default prior = TRUE does not draw the prior if its sampler is the slow SMC fallback of createPrior() and has not run yet, a message is given (#63).
- plotDiagnostic() failed for an mcmcSamplerList and ignored plotWAIC = TRUE; for a single chain PSRF is skipped with a message (#297).
- plotDiagnostic() and gelmanDiagnostics() now refuse SMC output with a clear error instead of failing with an obscure one.
- gelmanDiagnostics(plot = TRUE): failed when gelman.plot() arguments such as bin.width were given.

Major changes

- smcSampler(): rewritten after Speich et al. (2021); posteriors were too narrow; new defaults (DE, 10 steps) change results (#23, #215).
- smcSampler(): iterations and resampling are deprecated; info contains logZ and runtime; rejectionRate and resamplingAcceptance are replaced by acceptance (#152).
- DREAM, DREAMzs: jump rate as in Vrugt et al. (2009), new setting f; gamma is unused and warns (#192).
- DEzs: unused setting eps removed (#223).
- Metropolis, AM, DR, DRAM: without burn-in and thinning, n iterations now give n + 1 rows (start value plus all iterations) (#289).
- Metropolis, AM, DR, DRAM: continued runs count thinning, tempering and adaptation across calls, so they give the rows of one long run (#306).
- runMCMC(): runtime and sessionInfo moved from out$settings to out$info (#152).
- getSample(thin = "auto"): now keeps about 5000 samples for all classes (before about 1000 for matrices and coda objects), changing default plots and diagnostics (#57).
- getSample(): thin is applied before numSamples; the row order of mcmcSamplerList output changes (#154).
- getSample(coda = TRUE): SMC samplers now return coda objects (#294).
- getSample(): start < 1 or start > end now stop with an error; start, end and thin are rounded down.
- gelmanDiagnostics(): thin is now passed to getSample(), changing psrf values for chains with 10000 or more samples.
- summary(): invisibly returns a list with all reported values (unrounded) and the correlations (@ZuolinCheng, #168).
- summary() of SMC output: MCMC-style report and returned list (MAP, quantiles, DIC, logZ) instead of the summary() matrix; no rejection rate or psrf (#127).
- summary(): no Gelman-Rubin diagnostics for a single run of DE, DEzs, DREAM, DREAMzs or Twalk, whose internal chains are not independent (#295).
- createPrior(): a density returning NA or NaN now gives -Inf with a warning instead of an error.
- VSEM(): explicit Euler step so that the carbon balance closes; Cs and NEE change slightly (Cs by at most about 1e-4 of its mean).
- New getSampleDistance() for distances between two samples.
- createMixWithDefaults() removed after deprecation (#48).

Minor changes

- runMCMC(sampler = "Twalk") no longer warns (#67).
- summary(): parameter names of a single run with several chains are no longer shortened to 8 characters; DIC is not printed when NA.
- Help of DE, DEzs, DREAM, DREAMzs, runMCMC: meaning of startValue as population size, minimal population and difference to nrChains (#273).
- Help of Twalk: burnin and thin count the steps of each of the two walkers.
- Help of Metropolis(), DE(), DEzs(), DREAM(), DREAMzs(), Twalk() and smcSampler(): says that the samplers are usually run through runMCMC() and links to it.
- Help pages ?AM, ?DR, ?DRAM, ?M of old unexported samplers removed; runMCMC() with sampler = "AM", "DR" or "DRAM" is unchanged (#320).
- Help and vignettes updated (#259, #275).
- Help pages: corrected descriptions of f and eps in DE(), the return value of DREAM() and DREAMzs(), startValue in Twalk(), the WAIC penalty pWAIC2, the default thin of getSample() and the normalisation in createPrior(); documented the handling of likelihood errors and NA, NaN or +Inf values. Examples of DE, DREAM and DREAMzs now run their own sampler.

# BayesianTools 0.1.9

This is a maintenance release to make BT compatible with new CRAN policies

Bugfixes

- fixes lost braces issue https://github.com/florianhartig/BayesianTools/issues/278 

Minor changes

- Help improvements and clarifications

# BayesianTools 0.1.8

This release was necceessary to make BT compatible with new CRAN policies, in particular a switch to HTML5 for documentation pages

Bugfixes

- fixes HTML validation problems connected to the recent switch to HTML5 for documentation pages in R 4.2 https://github.com/florianhartig/BayesianTools/issues/240. 
- fixes detritus problems under Windows dev, which, after a long search, turned up to be caused by some stray parallel notes https://github.com/florianhartig/BayesianTools/issues/244

Minor changes

- Help improvements and clarifications

# BayesianTools 0.1.7

The release was neccessary because of a change to CRAN, see https://github.com/florianhartig/BayesianTools/issues/191

Bugfixes 

- fixed HTML validation problems due to the recent switch to HTML5 for documentation pages in R 4.2.0, see also https://github.com/florianhartig/BayesianTools/issues/240
- some other small bugfixes

# BayesianTools 0.1.6

New features

- calibrationTest + helper functions to test for  https://github.com/florianhartig/BayesianTools/pull/172

Major changes

- None

Minor changes

- Help improvements and clarifications

Bugfixes 

- Bugfix AR1 likelihood https://github.com/florianhartig/BayesianTools/issues/169
- Bugfix restart MCMC https://github.com/florianhartig/BayesianTools/issues/158
- bugfix for new behavior of class(matrix) in CRAN devel, see https://github.com/florianhartig/BayesianTools/issues/191

# BayesianTools 0.1.5

Changes / improvements

- marginalPlot changed / updated

Minor changes 

- getSample behavior https://github.com/florianhartig/BayesianTools/issues/133
- Create a check of start values / check matrix at the runMCMC level https://github.com/florianhartig/BayesianTools/issues/114

Bugfixes:

- Removed package dependency in unit tests https://github.com/florianhartig/BayesianTools/issues/136
- Bugfix in bridge sampling https://github.com/florianhartig/BayesianTools/issues/121
- Missing -Inf -> - Inf check in DEzs and DREAMzs with parallel = T https://github.com/florianhartig/BayesianTools/issues/113


# BayesianTools 0.1.4

Compatibility

- added NIMBLE support to getSample and plotting functions
- added coda support to plotTimeSeriesResults and plotMarginals

Changes

- IMPORTANT: added a warning when calling runMCMC with the "twalk" sampler. At the moment, using this sampler is discouraged
- marginalPlot can now plot prior and/or posterior, either as histogram or as violin plots
- added bridge sampling to marginalLikelihood
- added shortcuts for AM, DR and DRAM samplers

Bugfixes:

- when calling getSample on mcmcSamplerList, the chains are now merged instead of concatenated 
- formulas in the vignette are now rendered correctly
- fixed a bug in VSEM help

Minor Changes:

- changed the ordering of the summary metrics of summary.mcmcSampler, and summary.mcmcSamplerList
- renamed marginalLikelihood output to "ln.ML"
- added tests for plotTimeSeriesResults, marginalPlot and marginalLikelihood
- added an example with restart to DEzs


# BayesianTools 0.1.3

Compatibility

- created compatibility to new Rcpp standard

Changes

- getSample extended to coda objects, so that all plot functions can also be used on coda objects 
- plotTimeSeriesResults now includes the option to create residual plots from posterior predictive simulations, calling the DHARMa package
- added new utitility functions sampleEquallySpaced and correctThin

Bugfixes

- IMPORTANT: fixed a bug in createPriorDensity - results with createPriorDensity prior to this bugfix may be unrealiable
- getSample now corrects wrong inputs for thin and numSamples instead of throwing an error
- smaller bugfixes in plot functions

# BayesianTools 0.1.2 

Bugfixes

- various smaller improvement / bugfixes in getSample, plot functions / Help (0.1.2)
- warnings / bugfixes associated to burnin arguments (0.1.1.2)
- bugfix in marginal plots (0.1.1.1)

# BayesianTools 0.1.1 

Mostly a bugfix release

Minor changes

- implemented method for estimating posterior volume (0.1.0.1)
- implemented GOF (0.1.0.2)

Bugfixes

- removed erroneously created help files (0.1.0.1)
- dynload change to conform to R 3.4.x requirements (0.1.1)
- smaller bugxfixes and help updates (0.1.1)

# BayesianTools 0.1.0 

- initial release
