# Prior fixes (#293 and createPrior sampler length)

Base: master 8fa5af8. All reprexes below were run on master with `pkgload::load_all()` (R 4.6.2).

## Problems found on master

| Call | Result on master | Expected |
|---|---|---|
| `createBetaPrior(2, 3, 0, 10)`, integral of `exp(density)` | 10 | 1 |
| `createUniformPrior(c(0,0,0), c(1,1,1))$checkStart(c(5,5,5))` | no warning | warning |
| `createPrior(dens, lower = rep(-5,3), upper = rep(5,3))$sampler()` | 1 value | 3 values |
| `createBayesianSetup(ll, prior = dens, lower = rep(-5,3), upper = rep(5,3))$numPars` | 1 | 3 |
| `createBetaPrior(c(2,2,2), 3)$sampler()` | 1 value | 3 values |
| `createUniformPrior(0, c(1,2,3))$sampler()` | 1 value | 3 values |
| `createPrior(lower = 0, upper = 10)$density(3)` | 0 | -log(10) |
| `print(createPrior(sampler = function() rnorm(3)))` | error "non-numeric matrix extent" | table |

Checked and fine: `createUniformPrior` and `createTruncatedNormalPrior` densities are normalised (`dunif`, `msm::dtnorm`); `createPriorDensity` uses `tmvtnorm::dtmvnorm` with truncation and its sampler returns a vector for n = 1. User densities passed to `createPrior` are not renormalised by design (documented in `@note`).

## Decisions

- **Recycling of length-1 arguments.** All constructors now determine the number of parameters with one helper, `getPriorLength()`: arguments of length 1 are recycled, other mismatching lengths stop with an error. Before, the number of parameters was taken from one argument only (`lower` for uniform and beta, `mean` for truncated normal), so `createBetaPrior(a = c(2,2,2), b = 3)` silently gave a one-parameter prior. Bounds are stored recycled. Rejected: error for every length mismatch (breaks the common scalar-bound usage).
- **createPrior without density** uses the normalised uniform density `-sum(log(upper - lower))` when all bounds are finite and `upper > lower`; otherwise 0 as before (infinite or degenerate bounds would give -Inf / Inf). Same reason as the beta fix: marginal likelihoods.
- **checkStart with a vector.** A numeric vector whose length equals the number of parameters (from the sampler) is checked as a one-row matrix. Other non-matrix values (NULL, a number of chains) still check 1000 draws of the prior sampler; this is intended, because the samplers then draw their start values from the prior, and the existing test in `test-startValues.R` relies on it.
  - For a one-parameter model a scalar `startValue` is ambiguous (DE family: number of chains; Metropolis: start value). With the vector check alone, `DE` with `startValue = 3` chains and a prior on [0, 1] gave a false warning (found in the technical review). Fixed in `runMCMC()` (`R/mcmcRun.R`, the `checkStart` call): for DE, DEzs, DREAM and DREAMzs a numeric scalar is passed as NULL, i.e. the prior sampler is checked as before. The same ambiguity exists for `Z` (matrix or number of rows); since a Z vector is not a valid input, `checkStart(z = TRUE)` never converts a vector, so `mcmcRun.R` needs no change for Z.
- **Uniform sampler only for finite bounds.** With infinite bounds `runif()` returned NaN (also on master); now no sampler is built, so the usual "sampling function not provided" error appears when one is needed. `createUniformPrior()` (and thus `createBayesianSetup(lower, upper)` without a prior) no longer has its own sampler but uses the one built by `createPrior()`, and stops with an error for infinite bounds (its density would be -Inf everywhere, so the "no sampler" message would mislead). `createPrior()` with infinite bounds keeps working without a sampler, since a user density with explicit start values is a valid use.
- **Integer number of chains / Z rows in the DE family.** The samplers tested `class(x)[1] == "numeric"`, so `10L` matched none of the branches. Replaced by `is.numeric(x) && !is.matrix(x)` (same inputs as before plus integers, 1-D arrays and numeric objects with an extra S3 class; same chains for the same seed for 4 and 4L).
- Bounds are recycled to each other's length; with a user sampler and scalar bounds they stay of length 1 (unchanged from master), so `info$priorLower` then has one entry.
