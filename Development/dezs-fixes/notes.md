# Design notes: DEzs / DREAMzs fixes (#209, #283, #274)

Numbers: `validateDEzsFixes.R`, seed 1, R 4.6.2, devtools 2.5.2, 150 000 iterations with 15 000 burn-in per case. "Before" = master ffa631c, "after" = branch dezs-fixes, merged into master as 0985006 (PR #286).

## #274 and the parallel part of #283: one cause

Question: why does parallel DEzs give a too narrow posterior in all internal chains but the last?

Cause: in the parallel branch, `r_extra = rep(0, Npop)` was executed inside the loop over the chains whenever a chain made a normal DE move. This erased the snooker corrections of all earlier chains in that generation; the last chain was never reset afterwards. With 10 parameters the snooker correction has exponent (10 - 1)/2, so the bias is large. Fix: remove the line (`r_extra` is already set to 0 per generation).

| 10-D N(5, 2), parallel = "external" | sd per internal chain |
|---|---|
| before | 1.741 1.754 2.014 |
| after | 1.998 1.994 2.004 |
| serial (unchanged) | 1.996 2.005 2.000 |

## #283: blocking combined with snooker updates

Question: the snooker correction was computed for the full proposal, but the move was then restricted to the block.

Options:
1. Restrict the snooker move to the block: project on the block coordinates only and use exponent (nBlock - 1)/2. The snooker update of ter Braak and Vrugt (2008) is then applied in the subspace of the block with the other parameters fixed, which keeps detailed balance.
2. Skip snooker updates while blocking is active.

Choice: option 1. It is correct, keeps the meaning of pSnooker for users of blocking, and needs only a few lines (`x_z[-Member] <- 0` before both distance computations). Option 2 would silently change pSnooker. The block is therefore drawn before the proposal (serial: per chain and proposal as before; parallel: once per generation for all chains, as before). Without blocking, results are unchanged bit for bit (same random numbers, exponent (Npar - 1)/2).

| 3-D normal, sd 1, cor(1,3) 0.8, pSnooker = 1, groups c(1,1,2) | sd | cor(1,3) |
|---|---|---|
| before, serial | 1.477 1.226 1.562 | 0.878 |
| before, parallel | 1.521 1.221 1.608 | 0.885 |
| after, serial | 1.015 1.016 1.017 | 0.800 |
| after, parallel | 0.982 0.988 0.980 | 0.793 |
| after, serial, groups c(1,1,3) | 1.002 0.999 1.001 | 0.799 |

## #209: block groups computed during the burn-in

Question: with a burn-in longer than groupStart, only one row is recorded, `pChain[1:counter,,]` drops a dimension and `updateGroups()` fails. Also, k / h had no defaults, so "correlation" and "random" without k or h crashed, and "random" failed whenever k < number of parameters / 2 (sampling without replacement).

Options: (a) `drop = FALSE` only; (b) compute groups after the burn-in; (c) compute correlation groups from the DEzs archive Z.

Choice: `drop = FALSE` in DE and DEzs, and for "correlation" postpone the computation until at least 3 samples after the burn-in are recorded (a correlation from 1 or 2 rows is undefined or always 1). After a burn-in, row 1 of the recorded chain (the start values) is left out of the correlation, because it is not part of the sample and, as an outlier, would put all parameters into one group. "user" and "random" groups need no samples and start at groupStart as before. The check is `iter >= nextGroupUpdate` instead of `==`, where nextGroupUpdate is the next scheduled time (groupStart + n * groupIntervall), so runs that worked before keep the same schedule; groupIntervall = 0 computes the groups once (nextGroupUpdate = Inf). Option (c) was rejected because DE has no archive and it would change the groups of runs that worked before. Defaults: h = 0.5 for "correlation" (complete linkage: all parameters within a group have |cor| >= 0.5), k = 2 for "random". "random" now assigns the remaining parameters with replacement.

Further defects in the same code path, fixed here: user groups with gaps in their numbers (e.g. c(1, 1, 3)) could select an empty group (probability 1/9 with the default pSel, 1/3 with pSel = 1), which with the new block-restricted snooker would have used exponent -1/2; `getBlock()` now draws among the existing group numbers. pGroup without pSel crashed ("too few positive probabilities"); pSel now always defaults to equal weights. "random" ignored pSel and pGroup. "correlation" with a single parameter crashed in `hclust()`.

Changes of results for the same seed (no change in the target distribution): blocked DEzs runs, because the block is now drawn before the proposal; "random" groups, because of sampling with replacement; "correlation" groups after a burn-in, because row 1 is left out. Runs without blocking are unchanged, except parallel DEzs with pSnooker > 0 (the #274 fix).

The help pages now say that groupStart / groupIntervall count generations and that the block is drawn anew for every proposal.

## DREAMzs snooker update (same family)

The snooker reference point z was the same archive point as the first point of the difference vector, so the projected jump was not symmetric. Fix: use the third of the three sampled points as z, as in DEzs.

| 3-D normal, pSnooker = 1 | sd | cor(1,3) |
|---|---|---|
| before | 0.886 0.830 0.891 | 0.824 |
| after | 0.997 1.007 1.000 | 0.801 |

DE has no snooker update; DREAM has neither snooker nor blocks. DREAMzs `r_extra` handling in the parallel branch was already correct.

## Posterior density with one feasible row (same theme as #274, found in a separate code review)

`createPosterior()` passed `x[feasible, ]` to the likelihood; with exactly one row inside the prior this is a vector, which a matrix-only likelihood (parallel = "external") cannot evaluate, so the error handler returned -Inf and a valid proposal was rejected. This affects all population samplers with parallel = "external" whenever exactly one proposal of a generation lies inside the prior. It is not the cause of the #274 example (flat prior, all proposals feasible). Fix: `drop = FALSE`. A second defect in the same path: with catchDuplicates = TRUE, a matrix with fewer than 2 unique rows (e.g. two identical rows) called an undefined function (`parallelLikelihood`) unless parallel = TRUE; the special case is removed and the unique rows are passed with `drop = FALSE`. Because the one-feasible-row case now reaches the serial row-wise evaluation, that evaluation uses the same error handling as a single vector (errors, NaN and NA give -Inf with a message); before, errors in the row-wise evaluation of 2 or more rows stopped the sampler. With parallel = TRUE, a single feasible row is still evaluated serially with this error handling, as before; with 2 or more rows a likelihood error stops the run, as on master. Wrapping the cluster evaluation in the same error handling was tried and rejected: with a wrongly configured cluster (a variable or package missing in parallelOptions) every row silently became -Inf and DEzs stayed at its start values, because worker messages are not shown; and the wrapper closure increased the data sent to the workers per call (about 150 bytes to 19 kB installed, 167 kB under load_all). This is left for a separate issue.

| `posterior$density(rbind(c(0,0), c(2,0)))`, prior [-1, 1]^2 | result |
|---|---|
| before | -Inf -Inf |
| after | -3.224 -Inf |
