# getSample() fixes (#294, #219, #176, #57, #154): design decisions

Base: master 8fa5af8 (rebased onto de0f809 before the PR). Reprexes: the issues; regression tests: `BayesianTools/tests/testthat/test-getSample.R` (every test block except the last fails on 8fa5af8; the last one tests checks added after the review).

## Cause

Each getSample() method (mcmcSampler, mcmcSamplerList, smcSampler, smcSamplerList, matrix, double, integer, data.frame, list, mcmc, mcmc.list) had its own copy of thinning, numSamples, column selection and coda metadata. The copies differed (auto-thinning rule, warnings, `drop = FALSE`, whether numSamples is used), which is the common cause of all five issues.

## Decision 1: one shared implementation

All methods call two internal functions in `R/classBayesianOutput.R`:

- `getSampleChains()` collects the chains of any supported object as a list of matrices (for lists of samplers, the chains of all elements).
- `selectSample()` applies, in this order: start/end (rows of each chain), whichParameters, thin (per chain), numSamples, coda conversion.

Rejected: patching each method separately (the duplicated code is what caused the inconsistencies).

## Decision 2: thin = "auto" keeps about 5000 samples (#57)

`thin = max(floor(n / 5000), 1)`, with n = total number of rows for `coda = FALSE` and rows per chain for `coda = TRUE`.

- Before: matrices and coda objects used `floor(n * 0.001)` (about 1000 rows), BT samplers `floor(n / 5000)` per internal chain (e.g. 15000 rows for DEzs with 3 x 10000). `getSample(getSample(out, thin = "auto"), thin = "auto")` thinned again (30000-row DEzs run: 15000, then 1000 rows).
- Now: 5001 and 5001 rows for the same example; the rule is idempotent because a result with fewer than 10000 rows is not thinned again.
- 5000 follows the existing rule of the samplers and Florian's comment in #57 ("a sample size of 5000 would be a save number").
- The maintainer confirmed this behaviour change (7 Dec 2026).
- Per chain for coda = TRUE so that convergence diagnostics on several chains keep about 5000 samples per chain, as before for BT samplers.

## Decision 3: thin and numSamples (#154, #176)

The sample is thinned first, numSamples are then drawn equally spaced from the thinned sample. "auto" is ignored when numSamples is given, otherwise the default `thin = "auto"` of matrices and coda objects would silently override numSamples (the cause of #176). Before, numSamples was ignored whenever thin was not 1. Rejected: "numSamples overrides thin" (silently drops an explicit user argument).

## Decision 4: numSamples with several chains (#154)

- `coda = FALSE`: chains are thinned, combined (interleaved, as before) and exactly numSamples rows are drawn from the combined matrix. Before, numSamples was divided and rounded up per sampler and again per internal chain (1008 rows for 1000 requested with 3 DEzs samplers).
- `coda = TRUE`: chains must have equal length for coda::mcmc.list, so each chain gets `ceiling(numSamples / nChains)`, with one message if this rounds up. The message before printed "...chains.FALSE" because `call. = FALSE` was passed to message().
- The warning "numSamples is greater than the total number of samples" is given once, for any thin.

## Decision 5: whichParameters (#219)

whichParameters indexes the parameter columns only; with `parametersOnly = FALSE` the Lposterior, Llikelihood and Lprior columns are kept. Names are accepted as well as indices (`out[, whichParameters]` accepted them for matrices before). For matrices and coda objects, all columns count as parameters (unchanged).

## Decision 6: coda metadata (#294)

mcpar = c(t0, t0 + (m - 1) * th, th) with t0 = time of row `start` in the input and th = input thin x thin x step. With coda = TRUE, the m = ceiling(numSamples / nChains) samples per chain are drawn with an integer step, so the time attributes are exact: step = floor((n - 1) / (m - 1)) if the rows left out at the end of the chain are not more than one step; otherwise step = ceiling((n - 1) / (m - 1)) and m = floor((n - 1) / step) + 1 (fewer samples, whole chain covered). A message gives the number if it differs from numSamples.

- First version used the non-integer spacing (n - 1) / (m - 1) of sampleEquallySpaced(). coda functions ran with it, but time() labels were only approximate (834.17 for row 834), coda::window() shifted them because it rounds thin, and autocorr.diag() printed "Lag 19.99".
- Second version used only floor(): for m > n / 2 the step is 1 and the second half of the chain was dropped (2000 rows, numSamples = 1001: rows 1..1001), so diagnostics would see only the early part. Only ceiling() instead gives e.g. 96 instead of 100 samples from 2000 rows. The combined rule keeps the exact number where possible (100 from 2000: step 20, last row 1981) and covers the chain otherwise (1001 from 2000: 1000 samples, step 2).
- Rejected: mcpar c(1, m, 1) (loses the link to the original iterations).
- coda = FALSE keeps sampleEquallySpaced() on the combined sample (exactly numSamples rows, no time attributes needed).

For coda input, start and end are now row indices, as for all other classes. Before, getSample.mcmc used coda::window() in time units but set end = number of rows, which truncated chains whose mcpar start or thin was not 1. end beyond the number of rows is set to the last row with a warning for all classes (master: coda::window() clipped with a warning for coda input with coda = TRUE, all other cases stopped with "subscript out of bounds"). coda = TRUE with chains of different length stops with a clear error instead of building an invalid mcmc.list.

## Decision 7: SMC and coda = TRUE (#294)

SMC samplers return the particles as a coda::mcmc object (smcSamplerList: mcmc.list), since the help promises a coda object for coda = TRUE; the help notes that time-series diagnostics are not meaningful for particles. Rejected: keeping the matrix with a message (inconsistent return type).

## Callers

- `WAIC()` and `bridgesample()` (marginalLikelihood, method "Bridge") get `drop = FALSE`.
- `thinMatrix()` in R/utils.R was unused and is removed.
- `getPredictiveDistribution()` (R/mcmcConfidence.R, `parMatrix[sel,]`) also lacks `drop = FALSE` but belongs to the predictions bundle working on that file; fixed there (PR #310).
- `gelmanDiagnostics(thin = "auto")` declared thin but did not pass it to getSample(), so it always used all samples. The maintainer decided (7 Dec 2026) to pass it on: with "auto", chains with 10000 or more samples are thinned (5000 to 7500 rows per chain, counted after start/end), which changes the psrf and mpsrf values of gelmanDiagnostics() and summary() for long runs (in NEWS). Rejected: leaving the argument without effect, or removing it (API change).
- The plot wrapper in gelmanDiagnostics() passed the unevaluated call (including the function name) to coda::gelman.plot() via do.call(), so named gelman.plot arguments such as bin.width failed; it now passes `...` directly.
- `getSample.smcSampler` read `sampler$posterior`, which only worked by partial matching of `posteriorValues`; it now uses `posteriorValues`.

## Kept as is

- The four sampler methods (mcmcSampler, mcmcSamplerList, smcSampler, smcSamplerList) keep their own one-line bodies instead of being aliases of getSample.mcmcSampler: an alias in another file would depend on the collation order of R/.
- Default thin stays 1 for BT samplers and "auto" for matrices and coda objects (changing defaults is beyond these issues).
- Row order for mcmcSamplerList with coda = FALSE: all internal chains of all samplers are interleaved at once (before: per sampler, then across samplers). Not statistically relevant; listed in NEWS.
