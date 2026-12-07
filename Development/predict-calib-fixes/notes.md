# Design decisions for #298 and #296

Base: master 8fa5af8. Scripts in this folder: `reprex-298.R` (#298), `sbc-check.R` (rejection rates of the fixed `calibrationTest()`). R 4.6.2.

## #298 (pairing of predictions and error parameters)

- Cause: `getPredictiveIntervals()` and `getDharmaResiduals()` thinned `parMatrix` only inside `getPredictiveDistribution()`, but drew the error with `parMatrix[i, ]` of the unthinned matrix.
- Fix: one internal helper `thinParMatrix()` (the existing thinning rule, unchanged), called by both functions before predictions and errors are computed. An already thinned matrix is not thinned again, because it has at most numSamples rows.
- Same theme, fixed here: `getPredictiveDistribution()` failed for a one-row matrix and, when thinning, for a one-column matrix (part of #294, item 1); the help stated the thinning rule wrongly (all rows are used unless there are more than 2 * numSamples rows). `plotTimeSeriesResults()` without an error function plotted `posteriorPredictiveSimulations`, which is `NULL` then, so the band and prediction were missing (#297, item 3; items 1 and 2 of #297 are not touched).
- `getDharmaResiduals()` (internal) now takes the median parameters for `fittedPredictedResponse` from the thinned matrix; the difference to the full matrix was negligible in a check.
- Searched for the same pattern elsewhere (`error(mean`, thinning with `round(seq(...))`): no other occurrences outside these functions. Earlier issue on the same theme: #38 (closed).

## #296 (calibrationTest)

Question: what should a correct simulation-based calibration (SBC) test compute, and does the interface need to change?

Three independently drafted proposals agreed on:
- the rank of each prior draw within its own posterior (Talts et al. 2018, arXiv:1804.06788), additionally randomised (not part of Talts et al.) as u = (r + U (1 + t)) / (L + 1) (r = draws below, t = ties, L = number of draws), which is exactly U(0,1) under calibration for any L and handles ties;
- keeping the signature `calibrationTest(posteriorList, priorDraws, ...)` and an htest-like result with per-parameter p-values;
- documenting that autocorrelated posteriors must be thinned (via `...` to `getSample`).

They differed on the uniformity test (numbers as reported with the proposals from their own simulations; those scripts were not kept and the numbers were not re-run):
- KS on u (two proposals): no tuning; in their simulations the rejection rate was 3.7-7.7 % when calibrated, about 83 % for posterior sd x 0.5, and 20-22 % for sd x 1.5 (N = 50, L = 100).
- Chi-square on binned u (one proposal): more power (95-97 % for sd x 0.5, 47-52 % for sd x 1.5), but needs a bin number; type-I errors went wrong when the bins do not divide L + 1 (22 % in one setting), and it is unreliable for small N.

Decision: KS on the randomised ranks. Reason: valid size without tuning parameters, simplest code, and it keeps the test named in the old help page. Chi-square or other variants (e.g. #248) could be added later as an option.

Check (`sbc-check.R`, seed 1, 200 replicates, N = 50, L = 100): rejection at 5 % was 8.5 % for a calibrated posterior, 82 % for sd x 0.5 and 21 % for sd x 1.5. The 8.5 % (17/200) is above 5 % (exact binomial test p = 0.03), so the size was checked with 2000 replicates of the same calibrated setup (seed 2, same rank formula and KS test without plots): 4.55 % (95 % CI about 3.7-5.6 %), i.e. the size is correct. Before the fix, the issue reported 0 % rejection in both the calibrated and the overconfident case.

Further choices:
- Plots keep the three panels per parameter. The pooled posterior vs. prior histogram stays as a descriptive check (the data-averaged posterior should equal the prior); the rank histogram (20 bins) and the QQ plot now show u, and the legend shows the new KS p-value.
- No ESS-based warning and no new arguments (`test`, `plot`), to keep the change small; thinning is documented instead.
- Result class `c("calibrationTest", "htest")` with a print method, because `print.htest` fails for more than one p-value (already the case on master). New elements: `statistic` (KS D per parameter), `ranks` (N x nPar matrix of u), `data.name`.
- Input checks: `length(posteriorList) == nrow(priorDraws)` and equal number of parameters.
- Not a breaking change of the interface: existing calls work; p-values and plots change (listed in NEWS).
