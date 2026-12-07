# DREAM / DREAMzs / DEzs fixes: design notes

Issues: #193 (burn-in and outliers in DREAMzs), #205 (updateInterval < nCR), #192 (gamma, e, pCRupdate),
#235 (error for some seeds), #223 (unused DEzs eps), #299 (DEzs zUpdateFrequency > 1).
Script for the numbers below: `validateDreamFixes.R` in this folder (header: usage, R and package versions).

## Sources

The implementation was compared with these texts (read in full):

| Short | Reference | Version read |
|---|---|---|
| V09 | Vrugt et al. (2009) IJNSNS 10:273-290, doi:10.1515/IJNSNS.2009.10.3.273 | submitted manuscript, https://www.osti.gov/biblio/960766 (published version not read) |
| V16 | Vrugt (2016) Environ. Model. Softw. 75:273-316, doi:10.1016/j.envsoft.2015.08.013 | published, https://escholarship.org/content/qt6j55p5kh/qt6j55p5kh.pdf |
| TBV08 | ter Braak & Vrugt (2008) Stat. Comput. 18:435-446, doi:10.1007/s11222-008-9104-9 | published, Vrugt's UCI site |

Relevant statements:

- Jump rate gamma = 2.38 / sqrt(2 delta d'), delta = number of pairs, d' = number of updated dimensions
  (V09 Eq. 4; V16 Eq. 23). V16 adds a factor beta0 (default 1). BayesianTools used 2.38 / sqrt(delta d'), i.e. jumps
  sqrt(2) times larger.
- Randomisation: proposal = x + (1_d + e) gamma (sum of differences) + eps, with e ~ U_d(-b, b) per dimension and
  eps ~ N_d(0, b*), b = 0.05, b* = 1e-6 (V09). BayesianTools used a constant factor 1 + e.
- Crossover adaptation (V09): each chain draws CR = m / nCR with probability p_m in every generation;
  Delta_m sums the squared jumps, standardized by the sd of each parameter over the chains, of the chains that used
  CR_m; L_m counts the uses; p_m proportional to Delta_m / L_m; only during burn-in. V16 toolbox default:
  adapt_pCR = 'yes', nCR = 3.
- Outlier chains (V09): Omega = mean log density of the last 50 % of the samples of each chain; chains with
  Omega < Q1 - 2 IQR are "moved to the current best member of X"; only during burn-in. V16 instead moves them to a
  randomly chosen other chain. Neither text says whether the density history is replaced as well (not found).
- Archive Z (TBV08, V16): M0 = 10 d draws from the prior, the current states are appended every K = 10
  generations; no exception for the burn-in is stated.

## Findings in the code (before the fix, branch state after PR #286)

1. DREAMzs used `CR[i]`, i.e. always the first column of the crossover matrix; the start matrix had the same value
   1/nCR for all chains.
2. DREAM and DREAMzs computed Delta from column k of the crossover matrix for crossover value k, instead of the
   column of the current generation. pCR adaptation was therefore unrelated to the jumps, and
   updateInterval < nCR stopped with "subscript out of bounds" (#205).
3. `AdaptpCR()` returned an undefined `pCR` when no chain had moved yet ("object 'pCR' not found", #235), and
   stopped with "missing value where TRUE/FALSE needed" when all chains were at the same point (sd 0).
4. Outlier detection used the recorded samples (`pChain`), which during the burn-in contain only the start values,
   and replaced the *recorded sample* of the outlier chain by that of the best chain, not the chain's state (#193).
   The recorded posterior sample was thus modified, while the outlier chain kept running.
5. DREAMzs added the states to Z when the *recorded-sample counter* was a multiple of ZupdateFrequency: never during
   the burn-in, and `thin` times in a row after it (duplicates in Z). Together with 4, the burn-in changed the
   trajectory of the chains (#193).
6. `adaptation` is documented in iterations but was compared with generations; with the default 0.2, adaptation
   lasted 0.2 * iterations generations, i.e. 60 % of the run for 3 chains (DREAMzs) and the whole run for
   DREAM (>= 4 chains).
7. DREAM: choosing the second chain of a pair with `sample(x, 1)` picks from 1:x when only one candidate is left
   (happens with 4 chains and DEpairs = 2, the default for <= 2 parameters), so the current chain could be used.
8. DEzs allocated floor((n.iter - 1) / zUpdateFrequency) Z updates, but makes floor(n.iter / zUpdateFrequency)
   for zUpdateFrequency > 1 (#299).
9. DEzs `eps` was never used (#223); DREAM/DREAMzs `gamma` was never used (#192).
10. (found in the review) `generateCRvalues()` assigned one value to every crossover category with a zero
    multinomial count (`Start:End` counted backwards), so values with pCR = 0 were still used. Now the values are drawn
    with `sample(..., prob = pCR)`, which has the same distribution (multinomial counts in random order).
11. (found in the review) The jumps were standardized with `(xOld - X)/sdX`, which recycles sdX down the columns, i.e.
    divides by the sd of the wrong parameters (unless there is one parameter). Now `rep(sdX, each = Npop)`;
    parameters with sd 0 contribute 0.

Found in the final review: with the V09 formula, a value whose Delta_m is still 0 at an update gets p_m = 0; as it is
then never drawn again (finding 10), it stays 0 for the rest of the run (pcrCollapse.R: some p_m = 0 at the end in 18 of
40 DREAMzs and 1 of 40 DREAM runs with pCRupdate = TRUE, 3-D normal, 6000 iterations). pCR is therefore adapted only
once every crossover value has produced a jump (all Delta_m > 0); from then on no p_m can become 0. PyDREAM uses the same rule (`np.all(delta_ms != 0)` in
`estimate_crossover_probabilities`, https://github.com/LoLab-MSM/PyDREAM/blob/master/pydream/Dream.py, read 2026-12-01);
the MATLAB toolbox was not checked. Until then pCR stays uniform (as with pCRupdate = FALSE); with nCR = 10 and
updateInterval = 1 this took 72-543 crossover draws in a 3-D test.

Observation, not changed: with 3 chains (DREAMzs default) the rule Omega < Q1 - 2 IQR can never flag
a chain (with type-7 quartiles of 3 values, Q1 - 2 IQR is below the minimum), so outlier replacement only acts with
more chains.

## Decisions

- Outlier chains: state and posterior values of the outlier chain are replaced by those of the best chain (V09),
  and its log-posterior history as well, so that the same chain is not flagged again in the next check.
  The check stays every updateInterval generations during the adaptation phase (V09 checks every generation;
  V16 uses a random chain). The history is kept for all generations, independent of burn-in and thinning, so the
  trajectory no longer depends on the burn-in (#193).
- Z is updated every ZupdateFrequency generations, counted in generations (also during burn-in, as in TBV08).
- Crossover values: drawn from pCR from the first generation; one column per generation; Delta uses that column;
  L_m is counted at every pCR update (before, only when some Delta > 0). pCR is unchanged until every crossover value has produced a jump.
  Non-finite standardized jumps (sd 0) count as 0.
- adaptation is converted to generations, as burnin.
- Jump rate and randomisation follow V09: gamma = f / sqrt(2 DEpairs d'), new setting f = 2.38 (f / 2.38 = beta0 of
  V16), e drawn per updated dimension from U(-e, e). The additive eps keeps its default 0 (V09: 1e-6, V16: 1e-12;
  the archive and the multiplicative term already make the chain ergodic in practice).
- Settings (three independent design proposals were compared; all three proposed f for DREAM and a warning for
  gamma; two of three proposed renaming DEzs eps.mult / eps.add with deprecated aliases): chosen is the smallest
  variant without renames: DEzs keeps eps.mult / eps.add, its unused eps is removed from defaults and help
  (runMCMC reports it as "not used" if given); DREAM / DREAMzs warn if gamma is given. Confirmed by Florian
  (2026-12-01): backward compatibility has priority; harmonising the names across DE / DEzs / DREAM (with deprecated
  aliases) is described in a separate issue and not done for now.
- pCRupdate default for DREAMzs: stays FALSE (V16 toolbox and DREAM use TRUE), because the fixed adaptation gave no
  measurable efficiency gain (see Validation) and backward compatibility has priority.

## Validation

Target: 3-D normal, sd 1, cor(1,3) = 0.8; 150000 iterations, burn-in 45000, seed 1.

"before" = master 0985006 (after PR #286), "after" = this branch. ESS = mean coda::effectiveSize over the parameters,
summed over the internal chains.

| Case | before: sd / acc / ESS | after: sd / acc / ESS |
|---|---|---|
| DREAM (default) | 1.004/1.008/0.997, 0.16, 5717 | 1.009/1.006/1.010, 0.25, 6374 |
| DREAMzs, pCRupdate FALSE (default) | 1.006/0.998/1.010, 0.15, 5574 | 1.002/1.011/1.009, 0.22, 6708 |
| DREAMzs, pCRupdate TRUE | 0.984/1.012/0.980, 0.14, 4960 | 1.006/1.005/1.012, 0.26, 8014 |
| DREAMzs, pSnooker 0.5 | 1.001/1.013/1.001, 0.24, 5978 | 1.007/0.997/1.008, 0.28, 6720 |
| DREAMzs, thin 5 | 0.993/1.005/0.992, 0.55, 5179 | 1.001/1.011/1.011, 0.70, 6732 |
| DEzs, zUpdateFrequency 10 | error (#299) | 1.001/0.999/1.004, 0.32, 9545 |

cor(1,3) is 0.785-0.806 in all cases. #193 (last 100 samples identical with burn-in 0 / 300): DREAM TRUE / TRUE,
DREAMzs FALSE / TRUE. #205, #235, #299: errors before, run after.

pCRupdate default (`pcr20.R`, 20-D normal with sd 0.5-5, 150000 iterations, seeds 1-3, after the fix): ESS
1153 / 1129 / 1140 with FALSE and 1132 / 1136 / 1142 with TRUE; sd ratio 0.96-1.04 in all runs (rerun after the
change to the pCR update below; the 3-D validation above gave identical numbers after that change). In the 3-D case above
TRUE gave a higher ESS (8014 vs 6708, one seed), in 20-D no gain. As the gain is not consistent, the DREAMzs default
stays pCRupdate = FALSE (backward compatibility); DREAM keeps TRUE.

## Same pattern elsewhere (for a later shared helper)

Burn-in / thinning / recording is written separately in each sampler: `lChain` allocation and
`if ((iter > burnin) && (iter %% thin == 0))` in R/mcmcDE.R, R/mcmcDEzs.R, R/mcmcDREAM.R, R/mcmcDREAMzs.R,
R/mcmcMetropolis.R and R/mcmcTwalk.R; the Z update by generation in DEzs and DREAMzs; the combination of chains on
restart in DE, DEzs, DREAM and DREAMzs. The fixes here are local and do not prevent a shared helper.

Restart of DREAMzs via an mcmcSamplerList vs. directly (#302), checked on the fixed
code: with the same seed, the continued draws differ, but the settings passed to DREAMzs() and the restarted state
(X, Z, pCR, earlier samples) are identical; only the random number stream at the entry of DREAMzs() differs,
because the outer runMCMC() call for the list consumes random numbers before it restarts each element (where
exactly was not located; not in applySettingsDefault()). So this is a different RNG stream, not a restart error.
