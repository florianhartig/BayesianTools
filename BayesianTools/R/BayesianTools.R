#' @description General-purpose MCMC and SMC samplers, as well as plots and diagnostic functions for Bayesian statistics, particularly for the calibration of process-based models. The package can also be used for general (non-Bayesian) target functions.
#'
#' @details The two central functions are [createBayesianSetup()], which combines prior and likelihood (or, in general, a target function) into a BayesianSetup, and [runMCMC()], which samples from it with one of the MCMC or SMC samplers. The output (class mcmcSampler / smcSampler for one run, mcmcSamplerList / smcSamplerList for several) is used for diagnostics, summaries, model comparison, predictions, or as the prior of a further calibration.
#'
#' \figure{workflow.png}{Workflow: a prior (createPrior() or lower / upper) and a likelihood (createLikelihood()) are combined by createBayesianSetup(); runMCMC() samples from it. Convergence is checked with tracePlot() and gelmanDiagnostics(); if the run has not converged, runMCMC(output) continues it. The output is used for summaries (summary(), plot(), getSample()), model comparison (marginalLikelihood(), DIC(), WAIC()) and predictions (getPredictiveIntervals()), or turned into the prior of a new calibration with createPriorDensity().}
#'
#' The main functions by task (for all functions, see the index of the help pages):
#' * **Setup:** [createBayesianSetup()], [createLikelihood()], [likelihoodIidNormal()], [likelihoodAR1()], [checkBayesianSetup()], [plotSensitivity()]
#' * **Priors:** [createPrior()], [createUniformPrior()], [createBetaPrior()], [createTruncatedNormalPrior()], [createPriorDensity()]
#' * **Samplers:** [runMCMC()] with [Metropolis()] (also "AM", "DR", "DRAM"), [DE()], [DEzs()], [DREAM()], [DREAMzs()], [Twalk()] or [smcSampler()]
#' * **Sampler settings:** [getPossibleSamplerTypes()], [applySettingsDefault()], [createProposalGenerator()]
#' * **Output and diagnostics:** [summary()][summary.mcmcSampler], [plot()][plot.mcmcSampler], [getSample()], [tracePlot()], [marginalPlot()], [correlationPlot()], [gelmanDiagnostics()], [plotDiagnostic()], [MAP()], [getCredibleIntervals()]
#' * **Combining runs:** [createMcmcSamplerList()], [createSmcSamplerList()], [mergeChains()]
#' * **Model comparison:** [marginalLikelihood()], [DIC()], [WAIC()]
#' * **Predictions and plots:** [getPredictiveIntervals()], [getPredictiveDistribution()], [plotTimeSeriesResults()], [plotTimeSeries()], [GOF()]
#' * **Test densities and VSEM:** [testDensityNormal()], [testDensityBanana()], [testDensityMultiNormal()], [VSEM()]
#'
#' For an introduction, run vignette("BayesianTools", package = "BayesianTools"); for the suggested citation, run citation("BayesianTools").
#'
#' To report bugs or ask for help, post a \href{https://stackoverflow.com/questions/5963269/how-to-make-a-great-r-reproducible-example}{reproducible example} via the BayesianTools \href{https://github.com/florianhartig/BayesianTools/issues}{issue tracker} on GitHub.
#'
#' Acknowledgements: The creation and maintenance of this package profited from funding and collaboration through Cost Action FP 1304 PROFOUND, DFG DO 786/12-1 CONECT, EU FP7 ERA-NET Sumforest REFORCE and Bayklif Project BLIZ.
#'
#' @example /inst/examples/mcmcRun.R
"_PACKAGE"
