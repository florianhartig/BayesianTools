# T-walk fixes (#291, #67)

Question: are the jumps to very low posterior values in #67 caused by the wrong
Hastings correction of the "hop" and "blow" moves (#291), and is the Twalk
unbiased after the fix?

## Fix

- `Gfun()` hop: the proposal sd is `max(|x2 - x|) / 3`, but the density divided
  by 3 again (variance 9 times too small). Now the density of the actual proposal.
- `Gfun()` blow: the squared distance now runs over the selected parameters only
  (the unselected parameters are not drawn).
- Restart: chains are truncated before old and new samples are bound; the
  burn-in of the first run is not applied again (reset in `runMCMC()`).
- The chain matrix is preallocated with the exact number of retained samples;
  if burn-in and thinning leave none, `Twalk()` stops with an error.
- Checked against the proposals in `propFun()` and against the reimplementation
  in CRAN package Rtwalk 2.3.0 (`R/twalk_engine.R`, `log_density_hop`,
  `log_density_blow`), which uses the same densities. The paper (Christen & Fox
  2010, doi:10.1214/10-BA603) could not be opened from this machine, so the
  formulas were not compared with it directly.

## Results (`twalk-validation.R`, R 4.6.2, BayesianTools 0.1.9.9000)

Old = Gfun of master 5d9921e, new = this fix; same seeds. Standard normal
targets, sd averaged over parameters, first 10 % per chain discarded,
mean (standard error over replicates).

| Setting | old sd | new sd |
|---|---|---|
| hop only, 1 par., 1e5 it., 8 reps | 2.580 (0.005) | 0.988 (0.010) |
| Ptrav = Pwalk = 0.25, Pblow = 0.5, 6 par., 2e5 it., 8 reps | 1.109 (0.003) | 0.999 (0.002) |
| default settings, 6 par., 2e5 it., 8 reps | 1.032 (0.003) | 0.999 (0.002) |

The default settings were also biased (sd 3 % too large), contrary to the
remark in #291, which was based on runs without burn-in removal.
Removing burn-in matters here: the start values come from the uniform prior
on [-10, 10] and inflate the sd if kept.

VSEM example of #67 (7 parameters, default settings, 60000 iterations,
first 2000 samples per chain discarded): maximum log posterior -8442 in all runs.

| Seed | old min LP | old fraction < max - 100 | new min LP | new fraction |
|---|---|---|---|---|
| 1 | -9816 | 0.0019 | -8452 | 0 |
| 2 | -9106 | 0.0022 | -8459 | 0 |
| 3 | -10040 | 0.0033 | -8452 | 0 |

Restart (script, no burn-in): 2000 samples before, 4000 after continuing with
2000 iterations. The burn-in part of the restart fix is covered by
`tests/testthat/test-twalk.R`.

## Decision

The jumps of #67 disappear with the corrected densities alone, so the warning
"At the moment using T-walk is discouraged: numeric instability" was removed
from `runMCMC()` (agreed with the maintainer on 1 Dec 2026).
