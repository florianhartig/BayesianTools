# User-perspective tests

The unit tests (`BayesianTools/tests`) and `ManualTests/` check that functions return what we expect, and `Validation/` checks the stationary distribution of every sampler with long runs. Neither shows whether the package works well for a user: whether the workflow of the vignette runs smoothly with default settings, whether the results (posterior, evidence, DIC, predictive intervals) are right on models where the answer is known, and whether warnings and errors tell the user what to do. The scripts in this folder try the package the way users do. Run them by hand before each release (and after larger changes), look at the output and the plots, and judge the results. They are not part of `R CMD check` or of a GitHub workflow.

## How to run

From the repository root, one script at a time (or in parallel as separate processes):

```r
source("Development/UserTests/01_standardWorkflow.R")
```

The scripts load the package source with `devtools::load_all("BayesianTools")`, or the installed version from the library in the environment variable `BT_LIB`. Plots (PNG) and a log (`*_log.csv`) are written to a temporary folder, or to the folder in `BT_USERTEST_OUT` (`output/` here is ignored by git). Each script uses one core (`02` uses two for a short time) and takes a few minutes.

| Script | User | Content |
|---|---|---|
| `01_standardWorkflow.R` | first-time user following the vignette | linear regression with known posterior and evidence: all samplers with default settings; print, summary and all plots; gelmanDiagnostics, MAP, credible intervals, DIC, WAIC; getSample options; restart and sampler lists; marginalLikelihood (all methods) and SMC logZ; predictive intervals |
| `02_priorsAndSetup.R` | user building a setup | prior constructors (sampler, density), MCMC on a prior alone, createPriorDensity, likelihood helpers, parallel and external evaluation, start values |
| `03_userMistakes.R` | careless user | wrong prior bounds, likelihoods that fail, return vectors, NA or densities, misspelled samplers and settings, invalid start values, wrong use of the output functions |
| `04_modelCalibration.R` | modeller | VSEM calibration with simulated data (recovery of the true parameters, predictive coverage, plotTimeSeriesResults, plotSensitivity), GOF, SMC output and sampler lists, model selection by Bayes factors |

## What to check

Every call is wrapped in `chk()`, which records whether it ran, warnings, messages and errors; `near()` compares an estimate with the known value. The argument `expect` documents the expected outcome:

- `"ok"`: the call should run without error; `show = TRUE` prints its console output for inspection.
- `"error"`: the input is wrong, and BayesianTools should stop with a message that explains the problem. Where a call is wrong but runs (e.g. a likelihood returning NA for some parameters), it has `expect = "ok"`, and the warnings and messages show what the user is told.
- `near()`: the estimate should be within the stated tolerance of the known value. Tolerances allow for Monte Carlo error with default settings; a single miss can be chance, a miss in every run is a problem.

Beyond the expected outcome, check for each call:

- Does it behave as described in the help page and the vignette?
- Are warnings and messages necessary and understandable?
- Do error messages name the actual problem and suggest a solution?
- Are the plots (titles, axis labels, legends) readable and correct?

When the package changes, add a scenario here for each new feature or fixed problem that users can run into.

## Reporting

Summarise the results in a table (call, expected, observed). List problems with a minimal reproducible example and the observed and expected behaviour, split into: bug, confusing message, documentation mismatch, and note whether a problem already existed in the last CRAN version.

## Result (version 0.2.0 as submitted to CRAN, 12 Dec 2026, R 4.6.2)

All samplers with default settings reproduce posterior mean, sd and correlation of the regression; MCMC on a prior alone reproduces the prior; Chib, Bridge, Prior and SMC give the analytic log evidence within 0.5; DIC and WAIC give about 2 effective parameters once the burn-in is removed; the 95% predictive intervals cover about 95%; the VSEM calibration recovers the true parameters; Bayes factors match the analytic value. Remaining "!!" lines are known problems noted for 0.2.1:

- DIC, WAIC, correlationPlot and marginalPlot use the whole chain including the burn-in by default; on this example pD = 5.7 and pWAIC2 = 128 instead of 2, and the plots extend over the prior range.
- `03_userMistakes.R`: a run does not stop if the likelihood is never finite; a start value outside the prior only gives a warning (Metropolis then prints an error from nearPD); createBetaPrior(), createUniformPrior() and createTruncatedNormalPrior() accept invalid values (negative shape, lower = upper, sd = 0); the errors for a likelihood returning a vector, names of wrong length and settings given as a vector do not name the problem; nrChains = 0 runs one chain; the message for a non-finite likelihood is split into one message per parameter value.
- plotDiagnostic: DIC panel with a different x-axis scale; one cumulative-quantile panel per internal chain and parameter, without chain labels.
