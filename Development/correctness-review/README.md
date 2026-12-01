# Correctness review of BayesianTools (Nov 2026)

Code under review: master `ffa631c` (BayesianTools 0.1.9), R 4.6.2. Findings and decisions: `NOTES.md` (samplers) and `other-functions/NOTES.md` (all other exported functions).

## Files

| File | Purpose | Run time |
|---|---|---|
| `targets.R` | Test targets with known posteriors (1-d normal, correlated 3-d normal, truncated normal, bimodal mixture, conjugate normal model 1-d and 2-d, 6-d iid normal) and a draw extractor that does not use `getSample()` | sourced |
| `samplers-validation.R` | All `runMCMC` sampler configurations x targets, 10 replicates each, summary statistics per replicate | 3 groups with 5 workers: Metropolis/SMC 32 min, DE 16 min, DREAM/Twalk 27 min |
| `samplers-analysis.R` | t-tests of the replicate means against the truth; writes `samplers-summary.csv` | seconds |
| `samplers-summary.csv` | Worst statistic per sampler x target (committed small result) | |
| `probes.R` | Targeted checks of defects found by reading the code (thinning, burn-in, Z matrix, restart, DREAM partner selection) | 1 min |
| `twalk-patch-check.R` | Checks the cause of the T-walk hop/blow bias by patching `Gfun` | 3 min |
| `twalk-issue67-check.R` | Checks whether the wrong hop/blow densities explain the jumps in #67 (VSEM example) | 1 min |
| `issue-reprexes.R` | Reprexes of all issue drafts with observed output | 3 min |
| `other-functions/` | Scripts `01`-`07` for setup, getSample, marginal likelihood, DIC/WAIC/MAP/summary, plots, VSEM, calibrationTest | see headers |

## Regenerating

Install the code under test into a library and point `BT_LIB` to it, then run from this folder:

```
R CMD INSTALL --library=<lib> BayesianTools
BT_LIB=<lib> Rscript samplers-validation.R 5 10 1 "^(Metropolis|AM|DR$|DRAM|SMC)"
BT_LIB=<lib> Rscript samplers-validation.R 5 10 1 "^(DE)"
BT_LIB=<lib> Rscript samplers-validation.R 5 10 1 "^(DREAM|Twalk)"
Rscript samplers-analysis.R
BT_LIB=<lib> Rscript probes.R
BT_LIB=<lib> Rscript twalk-patch-check.R
BT_LIB=<lib> Rscript issue-reprexes.R
cd other-functions; BT_LIB=<lib> Rscript 01_setup_prior_likelihood.R   # and 02 to 07
```

Create `output/` first if `samplers-validation.R` has not run yet (the other scripts write their logs there only when redirected). Labels I01-I24 in `NOTES.md` are the blocks of `issue-reprexes.R`; P1-P9 are the blocks of `probes.R`.

Seeds are fixed in the scripts (validation: `1e4 * case + 100 * target + replicate`). Raw output (`output/`, `other-functions/output/`) is not committed.
