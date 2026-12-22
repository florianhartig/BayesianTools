# Density estimators for turning a posterior sample into a prior: study plan (#88)

Status: approved 22 Dec 2026; updated after the pilot (`pilot.md`). Builds on the first scaling study in `../88.md`
(section 2). Implemented so far: the synthetic targets with the scenarios iid1e3, iid1e4, ar1e5 and ar1e5thin
(`run.R`); VSEM, posteriordb and the mcmc scenario are not implemented yet.

## 1. Question

Which density estimator is best in practice for an MCMC or SMC posterior sample, for the posteriors that actually
occur in model calibration? The estimate q is used as a prior (`createPriorDensity()`), mainly for

- recursive updating: p(θ | y1, y2) ∝ L(y2 | θ) q(θ), with q ≈ p(θ | y1) (Hooten et al. 2021, doi:10.1080/00031305.2019.1665584);
- partial / intrinsic Bayes factors, where a training part of the data turns the prior into q (Berger & Pericchi 1996, JASA 91:109-122,
  doi:10.1080/01621459.1996.10476668; O'Hagan 1995, JRSS B 57:99-138, doi:10.1111/j.2517-6161.1995.tb02017.x).

Sub-questions: (a) how the ranking changes with the number of parameters d (5 to 100, a few up to 500); (b) whether
flexible estimators profit from 1e5 autocorrelated MCMC draws (ESS about 1e3) compared with 1e3 independent draws;
(c) which errors matter for the two uses (tails missed by q bias an update more than a slightly wrong centre);
(d) cost (fit and evaluation time, failures).

Prior art: nonparametric estimators converge at n^(-4/(4+d)) at best (Stone 1980, doi:10.1214/aos/1176345206). The
only systematic comparison for sequential updating found (Thijssen & Wessels, arXiv:1712.04200)
compares KDE, Gaussian mixtures, vine copulas and Gaussian processes. Normalizing flows have been used as learned
priors from earlier posteriors (Roch & Shen, arXiv:2509.14911). KDE bandwidths chosen as for independent data
undersmooth for MCMC samples (Kim et al., arXiv:1607.08274).

## 2. Candidate estimators

All take the sample and the prior bounds and return a normalised log density and a sampler.

| id | estimator | source |
|--|--|--|
| full | multivariate normal, sample covariance (`shrink = FALSE`) | as in BT 0.2.0 |
| shrink | normal with correlations shrunk to zero (default of PR #356) | Schäfer & Strimmer 2005, doi:10.2202/1544-6115.1175 |
| transform | shrink after log / logit of bounded parameters (`transform = TRUE`) | PR #356 |
| mixture | Gaussian mixture, EM, K = 1..5 by BIC, only K with n / K >= 10 d (so equal to `shrink` at n = 1e3, d >= 100) (`method = "mixture"`) | PR #356 |
| mixtureT | mixture with `transform = TRUE` | PR #356 |
| t | multivariate t, ECME with estimated df, shrunk scale matrix, transform for bounded parameters | Liu & Rubin 1995, Statistica Sinica 5:19-39; Peel & McLachlan 2000, doi:10.1023/A:1008981510081 |
| factor | normal with low-rank-plus-diagonal covariance (factor analysis, rank by BIC), transform | Ghahramani & Hinton 1996, The EM algorithm for mixtures of factor analyzers, tech. rep. CRG-TR-96-1, Univ. of Toronto; McNicholas & Murphy 2008, doi:10.1007/s11222-008-9056-0 |
| vine | vine copula (rvinecopulib, pair-copula families selected from all available, kernel margins), on the transformed scale; d <= 50, at d = 50 fitted on 1e3 evenly thinned draws | Nagler & Czado 2016, doi:10.1016/j.jmva.2016.07.003 |
| flow | RealNVP normalizing flow (torch for R), on standardised transformed scale, early stopping on a block hold-out | Dinh et al. arXiv:1605.08803; Papamakarios et al. 2021, arXiv:1912.02762 |

Not repeated (see `../88.md`): KDE (never better than the mixture, failing box mass for d >= 200) and the Gaussian
copula with marginal KDEs (worse than `full` for Gaussian targets, -Inf near bounds at d >= 50, slow; it was strong
for skewed or bimodal margins at d <= 20, which the vine copula covers here). The factor model as mixture component
(listed in `../88.md`) is left out: `factor` and `mixture` show separately whether each structure helps. mclust (Scrucca et al. 2016,
doi:10.32614/RJ-2016-021) would duplicate `mixture` (same VVV model) and is too slow at n = 1e5; dropped.
Masked autoregressive / spline flows need Python (CRAN mafR wraps zuko) and are left out; RealNVP in R torch is the
flow representative.

Tuning settings (flow architecture and stopping rule, maximal factor rank, df range of t): `estimators.R`. Timings
from the pilot run: `pilot.md`.

## 3. Test posteriors

Synthetic (normalised log density known, exact independent draws), with d = 5, 20, 50, 100 unless stated; a random
instance (correlations, scales, means) per replicate:

1. **gauss**: correlated normal, scales 1e-2 to 1e2, wide bounds (baseline; also d = 500).
2. **banana**: pairwise curved dependence (Haario et al. 2001, doi:10.2307/3318737; form as in `../88-scaling.R`, with
   heterogeneous scales).
3. **funnel**: hierarchical funnel, log scale v ~ N(0, 3²) and d - 1 group effects ~ N(0, e^v) (Neal 2003,
   doi:10.1214/aos/1056562461); a milder version with sd(v) = 1 as in weakly informed random-effect models.
4. **bound**: bounded, skewed margins with mass at a bound (Gaussian copula with Gamma(1.2) margins, lower bound 0),
   and a mixed version where 20 % of the parameters are variance-like (half-normal near 0) and the rest normal
   (also d = 500).
5. **ridge**: weak identifiability as in process models: positive parameters in pairs identified only through their
   product (a curved ridge on the original scale, straight in log space); with odd d the last parameter is log-normal.
6. **multimodal**: two modes of a correlated normal, shifted jointly along a random direction (Mahalanobis distance
   6) by the sign of one extra latent coordinate (d = 5, 20, 50).
7. **heavy**: multivariate t with 5 df.

Realistic:

8. **VSEM**: calibration of the VSEM process model in BayesianTools to simulated NEE data (up to 11 model parameters plus the
   error sd, uniform prior bounds, some parameters at bounds), and a multi-site version with site-specific
   parameters (d about 50). Reference posteriors from long DEzs runs (Gelman-Rubin < 1.01, ESS >= 2e4); data split by
   years into y1 and y2 for the update metric. Log density unnormalised.
9. **posteriordb** (Magnusson et al. 2025, arXiv:2407.04967; repository BSD-3-Clause, data licences checked per
   dataset): 10-15 of the 57 posteriors with reference draws (10 000 draws, ESS about 1e4 each), chosen after
   checking their dimensions to cover d = 5 to about 100, hierarchical, GP and ODE models. Only draws are used (read
   from the zipped JSON, no Stan needed); metric: held-out log score (below).

## 4. Sample scenarios

| id | draws | dependence | purpose |
|--|--|--|--|
| iid1e3 | 1e3 | independent | small clean sample |
| iid1e4 | 1e4 | independent | what more information gives |
| ar1e5 | 1e5 | AR(1) in the latent Gaussian space of the synthetic targets, ρ = 0.9802, ESS = 1e3 per latent coordinate | typical MCMC output |
| ar1e5thin | ar1e5 thinned by 100 | weakly dependent, ESS about 760 | is thinning harmful (cf. Link & Eaton 2012, doi:10.1111/j.2041-210X.2011.00131.x)? |
| mcmc | DEzs output (`runMCMC()` default) until ESS >= 1e3 | real sampler dependence | VSEM and gauss / banana / funnel at d <= 20 |

All synthetic targets are transformations of Gaussian latent variables, so the AR(1) chain is exactly stationary
with known ESS. For **multimodal**, the mode is the sign of a latent coordinate, which changes about every 16 draws at
ρ = 0.9802: ar1e5 therefore does not represent a chain that rarely switches modes.
posteriordb: n = 1e3 and 5e3 independent draws only (the reference has 1e4 draws, half held out).

## 5. Metrics

1. **KL(p || q)** in nats on 2e4 independent draws of p (synthetic). For VSEM and posteriordb, where p is
   unnormalised or unknown: held-out log score −E_p[log q], reported as difference to `shrink` (= KL difference).
   KL is infinite when q is 0 at a test point; summaries report the share of such fits and KL over the finite points
   (`klFinite`) separately, never a median that hides infinite values.
2. **Tail coverage**: Pareto k-hat of the weights p / q for 1e4 draws from q (Vehtari et al. 2024, arXiv:1507.02646);
   k > 0.7 means q misses tails of p, which makes q dangerous as a prior and as an importance proposal.
3. **Recursive update error**: a second likelihood L2 (synthetic: Gaussian observations of random linear
   combinations, two strengths: moderate, k = min(d, 5) observations that shrink the sd by about 2 in the observed
   directions; strong, k = 1 observation that shrinks it by about 10; VSEM: later years). True stage-2 posterior by
   importance sampling from 1e6 draws of p, approximate one from 1e5 draws of q.
   Reported: error of log ∫ L2 p vs log ∫ L2 q (= error of the log partial Bayes factor), and the root mean square and
   largest errors of stage-2 posterior means (in units of the true sd) and of the log ratio of the sds.
4. **Cost**: fit time, time per 1000 density evaluations, time for 1e5 draws, failures (error, non-finite density, time-out
   of 1 h per job, 4 h for flows; limits in `config.R`).

## 6. Replicates

20 replicates per configuration for d <= 20, 10 for d >= 50 (`nRep`, `nRepLarge` in `config.R`; compute time, decided 22 Dec 2026) (new target instance, new sample, new seed); seed rule in `config.R`. Summaries: median and interquartile range over replicates, paired differences to `shrink`.

## 7. Compute estimate

The first estimate (450-750 thread hours) is superseded by the pilot: see `pilot.md`. The main run moves to a
separate simulation machine.

Software: rvinecopulib (CRAN), torch 0.17.0 with libtorch, posterior, ps and callr; posteriordb data read as JSON with jsonlite.

## 8. Files

`Development/Issues/88-study/`: this plan, `pilot.md`, `config.R`, `targets.R`, `estimators.R`, `run.R` (resumable
runner, one R process per job), `mactest.R` and `mactest-compare.R` (checks before moving to another computer), later `summarise.R`; raw results in `results/` (gitignored, README with how to
regenerate); `summary.csv` (committed, read by the report). Report as a pkgdown article
`vignettes/articles/density-estimators.Rmd` (excluded from the package build), reading only `summary.csv`.

## 9. Report outline (short paper)

1. Introduction: posterior as prior (recursive updating, partial Bayes factors), why the density estimate matters,
   curse of dimensionality.
2. Methods: estimators, test posteriors, scenarios, metrics, implementation.
3. Results: (i) KL by shape and d; (ii) correlated vs independent samples; (iii) update and Bayes factor errors,
   tail coverage; (iv) realistic posteriors (VSEM, posteriordb); (v) cost.
4. Discussion: recommendations for practice and for the defaults of `createPriorDensity()` (changes in a later PR),
   limitations (choice of targets, one flow architecture).
5. Reproducibility: scripts, seeds, versions.

pkgdown: new navbar menu for comparison reports. Working name "Reports", to be confirmed when the report is written.
