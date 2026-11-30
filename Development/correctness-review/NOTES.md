# Notes: sampler correctness (review of master ffa631c, 30 Nov 2026)

Question: does every `runMCMC` sampler have exactly the right stationary distribution?

Design (decided at the start): known-posterior targets from `targets.R`; for each sampler configuration and target 10 independent replicates; statistics per replicate (mean, sd, CDF at the true 10/50/90 % quantiles, correlation) after discarding the first 30 % of every internal chain; t-test of the replicate mean against the truth. The between-replicate spread includes autocorrelation, so no ESS estimate is needed. With 471 tests, p < 1e-4 (Bonferroni) counts as a bias; 1e-4 < p < 0.01 is "check". Rejected alternative: per-run MCSE from `coda::effectiveSize`, because ESS estimates of adaptive and population samplers are themselves unreliable. Iterations: 1e5 (Metropolis family), 1.5e5 (DE family), 2e5 (T-walk), 5e5 with thin = 10, SMC 5000 particles.

## Results (`samplers-summary.csv`; full table `output/samplers-analysis-table.csv`)

| Sampler / configuration | Targets | Result | Key numbers (bias of x1.sd unless stated, se in brackets; I01-I09 = blocks of issue-reprexes.R) |
|---|---|---|---|
| Metropolis (default, optimize = TRUE) | 5 | correct | all p > 0.01 |
| Metropolis, optimize = FALSE | 5 | correct | all p > 0.01 |
| Metropolis, gibbsProbabilities | mvn3 | correct | p = 0.24 |
| Metropolis, thin = 10 | normal1, mvn3 | **biased** | +0.063 (0.002), +0.054 (0.002); issue draft I01 |
| AM | 4 of 5 | correct | bimodal: all runs crash (I03) |
| DR | 5 | **biased** | x1.sd: normal1 +0.037 (0.002), conjugate +0.011 (0.001), mvn3 +0.024 (0.003) (x2.sd +0.053 (0.006)), bimodal; trunc p = 6e-4; I02 |
| DRAM | 4 of 5 | **biased** | normal1 +0.037, mvn3 +0.026, conjugate +0.009, trunc F90; bimodal crashes (I03) |
| DE (eps = 0 default), DE with eps = 0.01 | 5 / 2 | correct | all p > 0.04 |
| DEzs (default pSnooker 0.1), pSnooker 0, pSnooker 0.5 | 5 / 2 / 2 | correct | bimodal sd -0.005 (0.0015, p = 0.008, "check", not significant) |
| DEzs, parallel = "external", pSnooker 0.5 | mvn3 | **biased** | -0.056 (0.002); known #274, being fixed there (snooker Jacobian `r_extra` reset for all members) |
| DREAM | 5 | correct | all p > 0.05 |
| DREAMzs (default pSnooker 0.1) | 5 | **biased** on mvn3 | x1.sd -0.020 (0.003), x2.sd -0.037 (0.005); I04 |
| DREAMzs, pSnooker 0.5 / 0 | mvn3, bimodal | **biased** with 0.5 (mvn3 -0.068, t = -49), correct with 0 | I04 |
| Twalk (default) | 6 | correct (no significant bias) | iid6 sd +0.020 (0.007, p = 0.015) |
| Twalk, hop only | normal1, mvn3 | **biased** | normal1 sd 2.58 instead of 1; I06 |
| Twalk, blow 0.5 | iid6 / mvn3 | **biased** with 6 parameters, correct with 3 | +0.10 (0.003); I06 |
| SMC | conjugate2 / mvn3 | **biased** with informative prior (sd 0.270 vs 0.312, t = -21); flat prior mvn3 not significant but very variable between runs (se of sd 0.04) | I05 |

Cause checks: `twalk-patch-check.R` replaces `Gfun` with the correct densities; the bias disappears (hop sd 0.988 (0.011), blow 0.9985 (0.005)). DR, DREAMzs and SMC causes are from reading the code (see the issues; reprexes in issue-reprexes.R).

## Defects found by reading the code (probes.R, issue-reprexes.R)

- Metropolis thin > 1 / first sample after burn-in record stale rows (I01): 55 % of thinned rows repeat although acceptance is 45 %.
- AM/DRAM with one parameter: adapted variance squared and turned into an identity matrix (I03).
- DEzs `zUpdateFrequency > 1` error (I08); Twalk restart keeps only the old samples (I07); population samplers keep the start population as row 1 despite burn-in (I09).

## Findings without a measurable effect (no issue drafted, listed for later)

- DREAM partner selection (`mcmcDREAM.R`): `sample(v, 1)` with `length(v) == 1` samples from `1:v`; with the default population of 4 chains (<= 2 parameters) the second partner set contains the current chain in 8 % of proposals (probes.R P8). DREAM on 1-d targets was nevertheless unbiased.
- DREAM / DREAMzs: `settings$adaptation` is converted with `adaptation * iterations` (total function evaluations) but compared with the generation counter, so pCR adaptation and "outlier removal" run for most or all of the chain; the outlier step overwrites the *recorded* row of the outlier chain with the best chain, not the state. Not detected in the validation. Related: #193.
- DREAMzs: the Z archive is updated when the *recorded-sample* counter is a multiple of `ZupdateFrequency`, so with `thin` or `burnin` the same state is appended repeatedly (220 of 320 Z rows duplicated with thin = 10, P5). Related: #179, #8.
- DREAMzs uses `CR[i]` (column 1) instead of `CR[i, counter_update]`; irrelevant while `pCRupdate = FALSE` (default).
- `sampleMetropolis()` restarts compute `CounterAccept = nrow(chain) * acceptanceRate`, but `acceptanceRate` is accepted / function evaluations; only the reported acceptance rate is affected.
- DE / DREAM default `eps = 0` (no additive noise): theoretical ergodicity condition of ter Braak (2006) not met; no bias observed.
