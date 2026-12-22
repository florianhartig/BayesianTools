# Pilot run (22 Dec 2026) and consequences for the main run

Pilot: `Rscript run.R 6 pilot` (all shapes, d = 5 and 50, all four sample scenarios, replicate 1; 288 jobs, 648 result
rows), R 4.6.2 on Windows 11, 6 workers at BelowNormal priority; wall time about 6.5 h, 37 CPU hours. The package
code of `createPriorDensity()` is the one merged in 80fa735 (PR #356). Raw results are not committed
(`results/pilot/`).

The pilot ran the first version of the scripts: estimator group cheap (full, shrink, transform, t, factor; now split
into reject = full, shrink and fast = transform, t, factor), the old seed rule and the first flow stopping rule. The
changes since are listed below; the pilot is therefore not exactly reproducible with the current scripts.

## Job durations (s, from `driver.log`; time-outs counted as 3600 s)

| group   | d = 5 median | d = 5 mean | d = 50 median | d = 50 mean | d = 50 max |
|---------|-------------:|-----------:|--------------:|------------:|-----------:|
| cheap   |           25 |         24 |            40 |         403 |       2677 |
| mixture |           37 |         40 |            76 |         161 |       1075 |
| flow    |          112 |        120 |           109 |         110 |        136 |
| vine    |           50 |        270 |          2199 |        2559 |   time-out |

The long cheap and mixture jobs at d = 50 are the bounded targets (`ridge` 2300-2700 s, `bound` 770-830 s per cheap
job). Almost all of this time is drawing 1e5 values from the untransformed fits by rejection (`tSample` of full and
shrink on `ridge`, d = 50, ar1e5: about 1300 s each; for the mixture on `bound`, a separate test run before the pilot
kept only 0.3 % of the proposed draws).

## Failures

18 of 648 rows failed, all vine at d = 50: 17 time-outs (1 h; all with n = 1e4 or 1e5 draws, every shape) and one
kernel margin that could not be fitted (`kde1d`: non-finite log-likelihood; `funnel`, n = 1e4). Vine at d = 50 with n = 1e3 took
27-38 min per job.

## Accuracy (median KL(p || q) over shapes and scenarios, finite test points only; one replicate, indicative only)

Vine gives density 0 at some test points in 41 of its 54 successful fits (up to 4.8 % of the test points, funnel,
d = 50), so its full KL is infinite there; the table shows KL over the finite points only, which flatters vine.

| estimator | d = 5 | d = 50 |
|-----------|------:|-------:|
| full      |  0.48 |   7.52 |
| shrink    |  0.47 |   7.35 |
| transform |  0.37 |   4.62 |
| factor    |  0.37 |   5.19 |
| t         |  0.24 |   1.87 |
| mixture   |  0.06 |   4.65 |
| mixtureT  |  0.05 |   2.35 |
| vine      |  0.07 |   2.29 |
| flow      |  0.19 |  19.39 |

The flow results are poor because of the stopping rule: the validation loss was first checked after 200 steps, and
at n = 1e3 (900 training draws) the flow had overfitted by then; 55 of 72 flows kept that first checked state. At
d = 50 the validation loss was 31-534 for n = 1e3 and -28 to 70 for n >= 1e4.

## Compute estimate for the main run

Rough estimate (mean job durations above, interpolated to d = 20 and extrapolated by hand to d = 100 and 500, none of
which was measured): about 2700 CPU hours for the first design (20 replicates, vine at all d), i.e. about 19 days on
6 cores. Main costs: vine at d >= 50 and the runs at
d = 100 and 500.

## Changes after the pilot (and the review of the scripts)

- Seeds: the old rule (1e6 shape + 1e3 d + rep, plus offsets) let replicates share random number streams; now
  1e8 shape + 1e5 d + 1e3 rep (`config.R`).
- Groups: full and shrink (rejection sampling from the untransformed fit, up to 1300 s for 1e5 draws on `ridge`,
  d = 50) now run in a job of their own, so that a time-out does not remove transform, t and factor.
- A failed estimator now keeps the results of the other estimators of its job (all rows have the same columns).
- True update: 1e6 instead of 1e5 draws of p (the importance sampling ESS was as low as 329 for `bound`, d = 50).
- Flow: validation loss checked at the start (identity flow) and every 20 steps, patience 50 checks.
- Vine: d <= 50 only; at d = 50 fitted on 1e3 evenly thinned draws.
- New column `qNonFinite` (share of draws of q at which q is 0); k-hat is Inf if that happens.
- Runner: processes identified by PID and start time (package ps), so a reused PID is never stopped; a job process
  that dies without a result is retried; runs without the Windows-only parts on other systems.

## Checks planned before the main run

- Check the new flow stopping rule at d = 50 (n = 1e3 and 1e4) and time one job per group at d = 100.
- Number of replicates at d >= 50: decided 22 Dec 2026, 10 (20 below d = 50).

## Move to the Mac Mini (22 Dec 2026)

The main run moves to a Mac Mini (M5 Pro, R 4.6.2, 6 workers, mvtnorm 1.5-0 there and 1.4-2 on the PC; other
versions as on the PC). Checks with `mactest.R`, `mactest-compare.R` and the pilot design (commit 3517726 for the
scripts; the package from 80fa735):

- Same computer: the repro set (15 jobs) with 5 and with 2 workers gives bit-identical results, true updates and
  draws. Files copied back to the PC have the same md5 sums.
- Mac against PC: the draws of the targets and the true updates agree to a relative 1e-11; 13 of 15 jobs agree to
  1e-6 or better. Two jobs on `bound`, d = 5, differ more. flow: KL differs by a relative 1e-4, k-hat by 3 %, the
  update metrics by 1-2 % (probably torch arithmetic; not checked). mixtureT: KL agrees to 1e-15 (the same fitted density), but k-hat
  (0.46 vs 0.33) and the update metrics (up to 30 %) differ, because the 1e5 draws from q differ from the first draw on
  with the same random number state before sampling. This is another realisation from the same q (the mixture weights, the component choice and the normal draws of
  the first component agree to 1e-14; the source of the difference in the other components was not found); it also shows
  that k-hat and the update metrics carry a sizeable Monte Carlo error for some estimators. Results of the two
  computers are not mixed.
- Speed: a job takes about 4 times as long on the PC (PC about half loaded by other work). The pilot design (360 jobs,
  d = 5 and 50, with the new vine and flow rules) took 63 min on 6 workers, 5.3 CPU hours, without time-outs or
  failures; a stop and restart resumed with the remaining jobs.
- Estimate for the main run (10600 jobs) from the pilot times, d = 20 interpolated, d = 100 and 500 scaled with one
  timed job per group (ar1e5): about 150 CPU hours, about 1.1 days on 6 workers; jobs with d = 500 about 20 CPU hours,
  run two at a time first. One job with d = 500 needs about 7 GB.
