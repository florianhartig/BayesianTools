NOTE: for more news about the package, see https://github.com/florianhartig/BayesianTools/releases


# BayesianTools 0.2.0.9000 (development version, target 0.2.1)

Changed default: burn-in is discarded (#328)

- getSample() and all functions that use it (summary(), DIC(), WAIC(), marginalPlot(), correlationPlot(), gelmanDiagnostics(), marginalLikelihood(), createPriorDensity(), plotTimeSeriesResults() and others) have the new default start = "autoburnin": for output of runMCMC() whose first run had no burn-in (burnin = 0, the default), the first half of each chain (for DE and DREAM samplers: of each internal chain) is discarded. Up to 0.2.0, all rows including the burn-in were used, which distorted results: in the example of #328 (DEzs with default settings, seeds 1 to 5), DIC() gave pD = 9.8 to 23.7 and WAIC() pWAIC2 = 30 to 2790, now 1.9 to 2.1 and 1.3 to 1.6 (exact values for this data set: 2 and 1.47). **Results of scripts that do not set start change; start = 1 gives the old results.** For scripts that set start, runs with burnin > 0, SMC output, objects from convertCoda() and matrix or coda input, the results are unchanged. MAP() keeps start = 1, because burn-in does not distort a maximum. A message shows the first time in a session that rows are discarded. Details: section "Burn-in and iteration labels" in ?getSample.
- runMCMC() stores the burn-in of the first run and the recorded iterations in out$info, also when a run is continued.
- plotTimeSeriesResults(): the default start = 1 changes to "autoburnin" as well.
- tracePlot() and plot() of MCMC output show the whole chain with a dashed line where start = "autoburnin" begins; the density plots show the samples after the line.
- summary() reports the samples per chain together with the rows and iterations used (the line "Iterations per chain" is now "Samples per chain").
- gelmanDiagnostics() keeps the autoburnin of coda::gelman.diag(), which discards the first half of the rows only if the sample does not already start in the second half; after start = "autoburnin" it discards nothing more.

Progress bar (#324)

- The MCMC samplers show a progress bar with estimated remaining time, smcSampler() one over the temperature (0 to 1); logs of non-interactive runs (e.g. Rscript) no longer contain carriage returns.

Checkpoint file for long runs (#284)

- runMCMC() has a new argument checkpoint, the name of a file in which the state of the run is saved every 5 minutes (default NULL: no file); list(file = "run1.ckpt", interval = 30) changes the interval. After a crash, runMCMC("run1.ckpt") continues from the last saved iteration, with the same result as an uninterrupted run, for all samplers including SMC.

createPriorDensity(): more flexible density, no tmvtnorm (#88, #340)

- New options transform = TRUE (log / logit scale for bounded parameters, for skewed posteriors near a bound) and method = "mixture" (normal mixture chosen by BIC, for multimodal or curved posteriors with up to about 20 parameters). ?createPriorDensity compares three ways of recursive updating. Bounds with almost no mass of the fitted density gave an endless loop in the sampler; now an error.
- New option method = "flexible" describes the shape of each parameter separately (mixture of up to 5 normals) and the dependence as in "mixture", for skewed, heavy-tailed or multimodal parameters.
- smcSampler(): initialParticles can be the output of an earlier run, which adds new data to that calibration exactly, without a density estimate (the likelihood of the old data is still evaluated internally).
- New option shrink = TRUE shrinks the correlations of the sample towards zero (Schaefer & Strimmer 2005), which gives a better density when the sample is not much larger than the number of parameters, but a worse one for strongly correlated parameters (about 0.9 or more).
- The normalising constant of the truncated normal is calculated once instead of by a random estimate at every density call, so with three or more bounded parameters the density is deterministic and much faster. The package tmvtnorm is no longer needed.

Bugfixes

- DEzs (the default sampler): in rare runs, all internal chains reached the same point and could stay there for the rest of the run, without a warning (in 50000 test runs, 10 ended like this and 3 stayed stuck when continued). While they are at one point, they now try smaller jumps. With a single internal chain (the default is 3), a run can still get stuck. A run that ended stuck is best started anew (#357).
- DEzs: when a chain took over the state of another one, the copy could differ by rounding error, which in rare cases let the snooker update accept a much worse point (23 of 5000 test runs of 3000 iterations, now 1). Copies are now exact. **Results of DEzs with a fixed seed can change** (about 2 % of these short runs changed visibly, longer runs more often) (#357).
- DREAM: two difference pairs of a proposal could share chains and cancel; with the default 4 chains (one or two parameters), 25 % of the proposals did not move. All chains of the pairs are now different, with fewer pairs if there are too few chains. **Results of DREAM with a fixed seed change**; the proposals that did not move did not bias the posterior (#352).
- DREAM and DREAMzs with DEpairs = 1 (not the default) moved all updated parameters by nearly the same amount instead of each by its own difference; seeded results change (#352).
- DREAM: during the adaptation phase, outlier chains are replaced by the best chain. In rare runs, this gave all or nearly all chains the same value of a parameter, which then hardly or never changed again, without a warning (about 1 of 1000 test runs with a half-normal target, 4 chains and 20000 iterations). A replacement is now left out if it would reduce the number of different values of a continuous parameter to fewer than three. **Results of DREAM with a fixed seed change if a replacement is left out** (about 2 % of these test runs).
- DEzs and DREAMzs: continuing a run with a single internal chain and two or more parameters stopped with an error (#359).
- MCMC samplers: settings that must be positive gave unclear errors when they were 0; now a clear error for thin (all samplers), DEpairs, nCR and updateInterval (DREAM and DREAMzs, only whole numbers), zUpdateFrequency (DEzs) and ZupdateFrequency (DREAMzs). Fractions of DEpairs and nCR (e.g. 1.5), which ran before, now also stop.
- Metropolis, AM, DR and DRAM with one parameter and optimize = TRUE: the optimizer could replace a good start value by a much worse one, also with zero posterior density, e.g. if the likelihood is constant outside a narrow region; the start value is now kept in this case. **Results with a fixed seed change only then.**
- summary(): parameters with very small values were shown as 0; values below 0.1 in the parameter table now have 3 significant digits.
- runMCMC() continued all runs of a list from createMcmcSamplerList() with the settings of the first run (e.g. thin); each run now keeps its own settings.
- smcSampler(): parameters fixed by lower == upper were moved by the mutation proposals, so that almost all moves were rejected (with "Metropolis": all) and the posterior was too wide; they now stay fixed.
- Samplers with parameters fixed by lower == upper: DEzs (the default sampler), DREAMzs and Twalk counted the fixed parameters in their acceptance ratio, so the posterior of the other parameters was too wide (DEzs and DREAMzs: about 5 % larger sd with one fixed parameter, about 40 % with one free and five fixed; Twalk also hardly moved), AM and DRAM did not move any more after the first adaptation, and with eps > 0 (eps.add for DEzs; not the default) most proposals of the DE and DREAM samplers were rejected (DE: almost all, with a wrong posterior). Fixed parameters are now left out. This fix does not change runs without fixed parameters.
- createPrior(sampler, lower, upper): draws of the sampler outside the bounds were returned, so the prior sample, and start values taken from it, did not follow the truncated prior; they are now redrawn. **Results change if a draw was outside**, also those of marginalLikelihood(method = "Prior").
- createPriorDensity(): eps was added to the variances as an absolute value, so the prior was too wide for parameters with a very small standard deviation (below about 1e-4). It is now relative to the variance of each parameter (#88). **Results with a fixed seed change** for parameters with a variance below 1 (draws and density only slightly unless the standard deviation is very small), and if standard deviations differ by a factor of 1e5 or more.
- Metropolis, AM, DR, DRAM, DE, DREAM and Twalk: start values drawn from the prior where the likelihood is -Inf could stop the run (Metropolis samplers, Twalk) or leave internal chains stuck there, so that part of the sample was not from the posterior (DE, DREAM, Twalk). They are now drawn again, at most 100 times; start values given in the settings are not changed. **Results with a fixed seed change if such a start value was drawn.**
- getSample(numSamples = ) with several chains (also internal chains) could take most samples from one chain (2 chains of 2000 rows, numSamples = 2000: 1999 from the first); chains of equal length now give equal numbers. **Other rows are selected than before** (not with coda = TRUE), which also changes marginalLikelihood(method = "Bridge") slightly.
- AM and DRAM (and adapt = TRUE) with one parameter: a chain that had not moved in the samples used for the adaptation never moved again; it now recovers. Other seeded runs do not change.
- VSEM() with fewer than 11 parameters returned meaningless values or NA, because parameters behind the end of the vector were read; now an error.
- WAIC(whichParameters) and marginalLikelihood(whichParameters) evaluated the likelihood with only a part of the parameters, which gave wrong values or unclear errors; now an error, because both need all parameters.
- marginalLikelihood() with a parameter fixed by lower == upper returned Inf or -Inf (Chib) or stopped (Bridge); fixed parameters are now left out.
- Metropolis, AM, DR and DRAM sampled regions where the likelihood returned nothing (e.g. a forgotten return value) as if it were high; now an error, as for the other samplers.
- getVolume(prior = TRUE, whichParameters): the prior volume was calculated for all parameters instead of the selected ones.
- summary() showed a wrong rejection rate if a thinned run was continued without thinning; it is now not reported in this case, as for other thinned runs.
- correlationPlot(density = "corellipseCor"): the ellipses did not have the scale and position of the sample.
- likelihoodIidNormal() and likelihoodAR1() recycled predicted and observed values of different lengths; now an error (a single observed value in likelihoodIidNormal(), e.g. 0 for residuals, and a single predicted value in likelihoodAR1() are still accepted).
- WAIC() and plotDiagnostic(plotWAIC = TRUE) gave wrong values for a BayesianSetup with parallel = TRUE or a number of cores (also after fixParameters()) and for a likelihood with a single observation; without a cluster, WAIC() stopped if the likelihood gave an error for a posterior sample (#344).
- WAIC() and other functions that evaluate a parallel likelihood after stopParallel() stopped with "invalid connection" or, if another cluster had been opened since, could be calculated on that cluster with its data; now a clear error.
- createBayesianSetup() ignored the parallel setting of a likelihood object from createLikelihood(): sampling ran serially, or stopped with an error if parallel = TRUE was requested (#285).
- marginalLikelihood(method = "Chib"): the acceptance probabilities used the likelihood ratio instead of the posterior ratio (Chib & Jeliazkov 2001), which biased the log marginal likelihood for informative priors and for bounded priors when proposals fell outside the bounds; with flat priors and no proposals outside the bounds, results are unchanged (#104).
- getSample(coda = TRUE), summary() and the plots of coda objects: the time attributes of the coda objects counted rows; they now give the recorded iterations, accounting for burn-in and thinning during sampling (generations for DE and DREAM samplers, iterations per walker for Twalk). If the recorded iterations are not equally spaced, rows are used with a message (#194).
- plotDiagnostic(): the x-axes of the DIC, WAIC and PSRF panels showed non-integer labels (row times number of internal chains) or rows; they now show iterations. The upper confidence limits of the PSRF panel had the colour and line type of other parameters; for one parameter they were missing. With several chains, whichParameters selecting a single parameter failed with "number of items to replace". With burn-in or thinning, the DIC was calculated for end rows beyond the chain. The cumulative quantile panels name their chain (#330).
- plotTimeSeriesResults(): axis titles and panel titles of the residual panels were cut off by the margins, and the x-axis title of the residual vs. predicted panel said "(rank transformed)" twice (#330).
- runMCMC(): continuing a run with a parallel BayesianSetup failed with "invalid connection" in a new R session or after stopParallel(); a new cluster with the same number of cores is now created (#199).
- createBayesianSetup(parallel = "auto") with a likelihood object (createLikelihood()) left parallel as "auto", so DEzs and DREAMzs ran serially.
- updateProposalGenerator(), used by AM and adaptive SMC, reset method and scalingFactor of the proposal generator to their defaults (#206).
- Metropolis, AM, DR, DRAM with infinite prior bounds (e.g. the default of createPriorDensity()): the start proposal had an infinite standard deviation, so with optimize = FALSE the chain did not move (AM and DRAM until adaptation), and with one parameter the run stopped; one parameter without two finite bounds also printed an optim error (#349).
- Metropolis, AM, DR, DRAM with optimize = TRUE and the posterior mode on a prior bound: the numerical Hessian was evaluated outside the prior, giving a near-zero proposal covariance, so the chain did not move; the start covariance is now kept (#349).
- createBayesianSetup(parallel = "external"): a likelihood that only accepts a matrix failed for single parameter vectors, so DIC() and marginalLikelihood() (default method) returned -Inf, the Metropolis samplers and Twalk stopped, and DE and DREAM chains did not move; a single vector is now passed as a matrix with one row. Likelihoods that handle both cases now use their code for matrices, which can be slower for single vectors, e.g. with an own cluster (#181).
- runMCMC(): a function given as startValue or Z was called twice, once for the check and once for the run, so the values used were not checked. It is now called once per chain. **Results of runs with a fixed seed and a function as startValue or Z change.**
- Smaller bug fixes for priors and settings: a prior from createPrior() without a sampler and without finite bounds can be used if start values are given; createTruncatedNormalPrior() has a finite and accurate density for bounds far above the mean; draws of createBetaPrior() and createPriorDensity(transform = TRUE) no longer lie on or outside a bound by rounding; Twalk() accepts start functions without arguments; clear errors for consoleUpdates = 0, for too few rows in Z and for start values with a wrong number of parameters (the Metropolis samplers could recycle a shorter vector); DREAMzs with exactly DEpairs + 1 rows in Z (not the default) drew the last row of a pair incorrectly.
- Various smaller bug fixes, e.g. Twalk() with partial settings stopped with an error (#350); details in PR #353.
- createPriorDensity(): many draws from the prior are much faster (same density; without bounds also the same draws for a given seed, apart from the change of eps above; **seeded draws with bounds can differ from 0.2.0**), and the warning about a slow sampler is given only once; createTruncatedNormalPrior(): best is finite with infinite bounds (#88).

Discrete parameters (#206, #339)

- Metropolis, AM and smcSampler(mutate.method = "Metropolis") sample discrete parameters with createProposalGenerator(otherDistribution); the help says which samplers support them.
- createProposalGenerator(otherDistribution) with only one parameter outside otherDistributionLocation: every proposal failed unless method = NULL.
- AM and adaptive SMC estimated the proposal covariance also from the otherDistribution parameters, with warnings; now only from the others.
- smcSampler(proposalScale), Metropolis(proposalScaling) also scaled otherDistribution steps, so discrete values left their grid; now only with otherDistributionScaled = TRUE (changes results for continuous otherDistribution).
- DR, DRAM with a proposalGenerator with otherDistribution stop before sampling; before, they stopped during sampling or, with a prior that excludes values between the discrete ones, ran as plain Metropolis.
- Metropolis, AM: optimize = TRUE is skipped with a message for proposals with otherDistribution, instead of moving discrete start values.
- DE, DEzs, DREAM, DREAMzs and smcSampler(mutate.method = "DE") could hardly change discrete parameters, so their marginals could be far from the true ones, without a warning. The new setting discrete samples them correctly, and runMCMC() warns if the prior draws of a parameter are all whole numbers and the setting is missing (#339).

New features

- New fixParameters() fixes some parameters of a BayesianSetup (default: at their best values), to calibrate only the others or in phases (#285).
- correlationPlot(scaleToPrior = TRUE) shows the axes over the prior range of each parameter, to see how much the posterior is narrowed compared with the prior (#214).
- marginalPlot(panels = c(rows, columns)) sets the arrangement of the panels, e.g. c(1, 3) for three parameters in a row instead of a 2 x 2 grid (#333).

Input checks (#329)

- createBetaPrior(), createUniformPrior() and createTruncatedNormalPrior() give an error for invalid parameters (shape parameters not positive, sd not positive, lower not smaller than upper) instead of returning a prior that failed later. This includes createBayesianSetup(lower, upper) with lower == upper for a parameter, where the prior density was NaN everywhere; createPrior() still accepts lower == upper.
- New warnings or clearer errors: DE with fewer internal chains than free parameters + 2, where the sample can be far from the posterior; Metropolis, AM, DR, DRAM, Twalk and smcSampler(mutate.method = "Metropolis") with parameters that look discrete; start values in a wrong format, or identical for all internal chains of DE, DREAM and Twalk; population samplers with internal chains that never left a start value with zero posterior density; continued runs with settings that cannot be changed (nrChains, startValue, proposalGenerator); chains of unequal length in an mcmcSamplerList; DIC() with a negative number of effective parameters; and various smaller checks of priors, likelihoods, settings and plots, with corrected help texts.
- Smaller fixes for special cases: createPrior() with a sampler for several parameters and bounds of length 1 (marginalLikelihood(method = "Bridge") and plotSensitivity() stopped, and without density, the uniform prior was normalised for one parameter only); gelmanDiagnostics() and summary() gave NA for all parameters if one was fixed (now they give the psrf and the multivariate psrf of the free parameters), and plotDiagnostic() showed no PSRF; DIC() of a single sample; correlationPlot(density = "ellipse") with strong negative correlations; marginalPlot(singlePanel = TRUE) with 12 or more parameters; plotTimeSeriesResults() with missing observations or ylim; plotSensitivity() with a posterior of -Inf, or with plotLower, plotUpper or plotBest in the BayesianSetup, which were ignored; likelihoodAR1() with a single observation (was NA); plots of convertCoda() output, its DIC() without likelihood (now NA instead of an error), and convertCoda() with one parameter; calibrationTest() plots; parallel = "external" with one parameter could stop if all proposals were outside the prior.
- runMCMC() reports misspelled names in the setting blockUpdate, and a negative burnin gives an error.
- runMCMC(): nrChains that is not a positive whole number gives an error; nrChains = 0 ran one chain.
- runMCMC(): start values given in settings that lie outside the prior give an error instead of a warning; Metropolis then printed an error from Matrix::nearPD and returned a chain stuck at the start value.
- runMCMC() with the MCMC samplers (not SMC): a run in which no recorded sample has a finite posterior (e.g. a likelihood that returns NaN everywhere, or by chance in a very short run) gives a warning.
- Metropolis: gibbsProbabilities with a length different from the number of parameters gives a clear error.
- A likelihood that returns more than one value per parameter vector now gives the clear error also with parallel = TRUE, a number of cores or "external", instead of warnings or a wrong chain.

Console output (#331)

- runMCMC(): if the likelihood gives an error, or NA, NaN or +Inf, for many parameter values, each different message is shown only once (at most five in total), and their number at the end of the run.
- createBayesianSetup(parallel = n): the message now reads "parallel function execution created with n cores."
- print() of mcmcSampler, mcmcSamplerList, smcSampler and smcSamplerList objects no longer prints the header line with [1] and quotes.
- Metropolis with optimize = TRUE reports the new start values and the covariance with 4 significant digits, covariance rows separated by ";".
- marginalLikelihood(method = "Bridge") no longer prints the iteration lines of bridgesampling::bridge_sampler().
- The error for names of wrong length in createBayesianSetup() uses singular and plural correctly, and the note about missing upper/lower/best is a message instead of print() output.

Other

- The vignette "Practical examples fitting models with Bayesian Tools" (linear regression and linear mixed model) is now part of the package; the pattern vignettes/*.R in .Rbuildignore, a regular expression, had excluded it from the package by mistake.
- Help pages reworked: descriptions say what each function does; figures show the workflow, how the samplers work, burn-in, convergence diagnostics, predictive intervals and the prior dependence of the marginal likelihood; the main example checks convergence, and most pages have an example, a return value, links and references with DOIs (#341).
- Every exported function has an informative title, return value, example and links; the print(), summary() and plot() methods and the test densities each share one help page, and the reference index of the website is grouped by topic; DHARMa (>= 0.3.1) is required (#332).
- Vignettes reworked: the user guide explains each sampler with its settings and compares them on three test posteriors, and explains model comparison with DIC, WAIC and (partial and fractional) Bayes factors, the burn-in defaults and updating with new data; "Practical examples" is now "Worked examples". In ?marginalLikelihood and ?createPriorDensity, the approach with a training sample is now correctly called a partial (not fractional) Bayes factor (#333).
- **Changed:** summary(): the column with the per-parameter Gelman-Rubin diagnostic is called psrf (was psf) (#332, #341).
- Smaller fixes in help examples, test densities with a covariance matrix as sigma, plotTimeSeriesResiduals(), createPriorDensity() (eps is added to the variances only, so parameters that are identical in the sample work) and the vignettes (parallelization advice, note on Gibbs updating) (#341).

# BayesianTools 0.2.0

This release fixes several sampler bugs that biased posteriors and rewrites the SMC sampler. Results for the same seed change for Metropolis, AM, DR, DRAM, DREAM, DREAMzs and SMC, for DE and DEzs with burn-in, and for Twalk in longer or continued runs. Items marked **Changed** change behaviour, defaults or returned objects on purpose; many bug fixes also change results.

## Highlights

- SMC sampler rewritten (Speich et al. 2021); the old one gave too narrow posteriors.
- Posterior-biasing bugs fixed in Twalk, DR/DRAM, thinned Metropolis-type runs, DEzs (parallel, block plus snooker) and DREAMzs (snooker).
- Continued runs of the Metropolis- and DE-type samplers give the rows of one long run.
- getSample(): thin = "auto" keeps about 5000 samples; thin is applied before numSamples.
- Priors from createBetaPrior() and createPrior(lower, upper) without density are now normalised.
- calibrationTest() now actually tests calibration.

## Samplers

- **Changed:** smcSampler() rewritten after Speich et al. (2021); new defaults (DE, 10 steps) (#23, #215). iterations and resampling are deprecated; info contains logZ and runtime; rejectionRate and resamplingAcceptance are replaced by acceptance (#152). No endless loop when the density is zero for many initial particles (#63).
- **Changed:** Metropolis, AM, DR, DRAM: without burn-in and thinning, n iterations give n + 1 rows (start value plus all iterations); all MCMC samplers except Twalk no longer keep the start values as first sample when burnin > 0 (#289).
- Metropolis, AM, DR, DRAM: with thin > 1, rejected steps repeated the last recorded row (posterior too wide); with one parameter, the samplers crashed or used proposal variance 1 (#288).
- DR, DRAM: wrong delayed-rejection acceptance probability made posteriors about 2-4 % too wide; with gibbsProbabilities or otherDistribution they ran with a wrong acceptance probability and now stop with an error (#288).
- Twalk: wrong Hastings correction of the hop and blow moves biased the posterior (#291, #67).
- DEzs: posterior too narrow with parallel = TRUE / "external" (#274, #283) and with block plus snooker updates (#283). DREAMzs: snooker updates made the posterior too narrow.
- DREAM, DREAMzs: crossover adaptation (#205, #235), outlier handling, Z updates (#193) and the length of the adaptation phase fixed.
- **Changed:** DREAM, DREAMzs: jump rate as in Vrugt et al. (2009), new setting f; gamma is unused and warns (#192). DEzs: unused setting eps removed (#223).

## runMCMC() and continued runs

- **Changed:** continued runs of Metropolis, AM, DR, DRAM, DE, DEzs, DREAM and DREAMzs give the rows of one long run (#306): Metropolis, AM, DR and DRAM continue thinning, tempering and adaptation across calls, and the DE samplers no longer restart thinning.
- Continued runs: the burn-in is not re-applied, Metropolis no longer loses an iteration, the DE samplers no longer repeat the last row (#306), and Metropolis, AM, DR and DRAM report the correct acceptance rate. Twalk no longer returns the old samples or re-applies the burn-in (#291).
- **Changed:** runtime and sessionInfo moved from out$settings to out$info (#152).

## Priors, BayesianSetup and parallel evaluation

- createBetaPrior() and createPrior(lower, upper) without density were not normalised; prior densities and marginal likelihoods change. Without sampler, createPrior(lower, upper) sampled one value, so runMCMC ran in one dimension; checkStart() ignored start vectors (#293).
- createPrior(density, lower, upper) without sampler draws from the density (tempered SMC, slow, with a message) instead of uniformly between the bounds; createBayesianSetup() no longer draws from the prior to count parameters, so seeded runs give other random numbers (#63).
- **Changed:** createPrior(): a density returning NA or NaN gives -Inf with a warning instead of an error.
- Likelihood errors on parallel workers give -Inf with a message instead of stopping the run (#300); with parallel = TRUE or "external", NA, NaN and +Inf from a likelihood on a parameter matrix give -Inf and duplicates are copied faster (#313). With returnAll, the likelihood of infeasible matrix rows is -Inf instead of NA.
- createBayesianSetup(parallel = 1) now starts one worker instead of all cores but one; parallel = "auto" works like TRUE (DEzs and DREAMzs evaluated proposals one by one).

## getSample(), summary() and related functions

- **Changed:** getSample(thin = "auto") keeps about 5000 samples for all classes (before about 1000 for matrices and coda objects), changing default plots and diagnostics (#57).
- **Changed:** getSample() applies thin before numSamples, changing the row order for an mcmcSamplerList; numSamples was ignored for data.frames, coda objects and with thin, and returned too many samples for several chains (#154, #176).
- **Changed:** getSample(): start < 1 or start > end give an error; start, end and thin are rounded down; coda = TRUE returns coda objects for SMC and correct time attributes (#294); whichParameters with parametersOnly = FALSE keeps the likelihood and prior columns (#219).
- **Changed:** summary() invisibly returns a list with all values (unrounded) and the correlations (@ZuolinCheng, #168); SMC output gets the MCMC-style report and returned list (MAP, quantiles, DIC, logZ) instead of the summary() matrix, without rejection rate or psrf (#127); start and end are used for MAP, DIC, correlations and Gelman-Rubin, which is no longer computed for a single DE, DEzs, DREAM, DREAMzs or Twalk run (#295).
- summary(): the rejection rate was far too low for thinned chains; it now ignores thin and is not reported for chains thinned during sampling or before convertCoda().
- DIC(whichParameters) gave a wrong value and now ignores whichParameters. marginalLikelihood(method = "HM") returned -Inf for log-likelihoods below about -709 (+Inf above about 709).
- **Changed:** gelmanDiagnostics() passes thin to getSample(), changing psrf for chains with 10000 or more samples.

## Plots and diagnostics

- calibrationTest() now ranks each prior draw in its own posterior, so p-values and plots change (#296).
- getPredictiveIntervals(), plotTimeSeriesResults(): wrong prediction intervals after thinning (#298); the residual panels of plotTimeSeriesResults() showed almost no points.
- marginalPlot(whichParameters) drew the prior of the first parameters instead of the selected ones (#297); the default prior = TRUE does not draw the prior (a message is given) if its sampler is the slow SMC fallback of createPrior() and has not run yet (#63).
- plotDiagnostic() ignored plotWAIC = TRUE and failed for an mcmcSamplerList; for a single chain PSRF is skipped with a message (#297).
- MAP() and summary() failed or returned empty values for convertCoda() objects without posterior values; the MAP is now NA with a warning.

## Other

- **Changed:** VSEM(): explicit Euler step so that the carbon balance closes; Cs and NEE change slightly (Cs by at most about 1e-4 of its mean).
- **Changed:** createMixWithDefaults() removed after deprecation (#48). New getSampleDistance() for distances between two samples.
- Failures fixed in the samplers: DE and DEzs block updates and user groups (#209), DEzs with zUpdateFrequency > 1 (#299), an integer startValue in DE, DEzs, DREAM and DREAMzs, runMCMC(sampler = "SMC") with one parameter, createSmcSamplerList(), runMCMC() continuing an mcmcSamplerList with one sampler (#281) or dropping settings given as NULL (#302).
- Failures fixed in output functions: mergeChains() with one chain (#203), getSample() with one parameter (#294), summary() with one sample per chain or printCorrelation = FALSE (#279), MAP(), WAIC() and plotTimeSeriesResults(prior = TRUE) for an smcSamplerList, getVolume(prior = TRUE) for an mcmcSamplerList, MAP(whichParameters), gelmanDiagnostics(plot = TRUE), generateParallelExecuter(NULL), posterior densities of parameter matrices, VSEMcreateLikelihood() and print() of priors without bounds.
- Clearer errors: createBayesianSetup() and runMCMC() for a wrong names length, settings that is not a list, likelihoods with more than one value, and failing or non-finite likelihoods; runMCMC() for burnin = iterations; getSample() when burnin and thin leave no sample; DE with startValue < 3; WAIC() without point-wise likelihood; marginalLikelihood() with "NN" or an invalid method; plotDiagnostic() and gelmanDiagnostics() for SMC output.
- Smaller fixes: runMCMC() no longer reports "currentChain not used", warns for Twalk (#67) or resets the warn option; Metropolis, DR and continued AM/DRAM runs accept burnin >= adaptationNotBefore; prior constructors recycle length-1 arguments; DEzs() called directly with parallel cores evaluates proposals together; summary() keeps long parameter names and skips DIC when NA; VSEMcreateLikelihood(plot = FALSE) draws no plot.
- Help pages and vignettes updated and corrected (#259, #273, #275, #320): startValue of the DE samplers, burnin and thin of Twalk, links from the samplers to runMCMC(), handling of likelihood errors and NA/NaN/+Inf; help pages of the unexported samplers AM, DR, DRAM and M removed (runMCMC() with sampler = "AM", "DR" or "DRAM" is unchanged).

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
