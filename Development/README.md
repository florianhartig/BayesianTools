# Development

Scripts for developing and checking BayesianTools. Nothing here is part of the package.

| Folder | Content | Maintained |
|---|---|---|
| `Validation/` | All `runMCMC` samplers against targets with known posteriors, reference result, checked functions; run before a release | yes |
| `Revdep/` | Reverse dependency check against the CRAN version; run before a release | yes |
| `UserTests/` | Package used the way users do (vignette workflow on models with known results, priors and setup, user mistakes, VSEM calibration); output and plots judged by eye before a release | yes |
| `ManualTests/` | Tests run by hand before a release (Rmd output judged by eye; long testthat files not run on CI) | yes |
| `Issues/` | Scripts and decision notes for single issues, named by issue number | no (state in each header) |
| `Examples/` | Worked application examples | no |
| `Figures/` | `figures.R` creates the figures in `BayesianTools/man/figures` | yes |

The steps of a CRAN release are listed in `RELEASE.md`; `samplerComparison.R` makes the stored table of the sampler comparison in the user guide. The SMC paper is in `Publications/` at the repository root.

## Adding files

- A reprex belongs in the issue text. A script is committed only if it is more than the reprex (validation, simulation, check of a cause), as `Issues/<issue>.R`; further files for the same issue get the number as prefix (`Issues/192-pcr20.R`). A script serving several issues is named after the main one and lists all in its header.
- A design decision that is not obvious from the code (based on simulations, numerical checks or analysis of the old behaviour) goes into the issue as a comment or into `Issues/<issue>.md`. It records what the PR description does not: the question, the options considered and why they were rejected, the key numbers and the old behaviour they fix, and the reason for the choice. It does not repeat the list of changes. Cite only commits on master (after a squash merge the merge commit).
- A fix that changes a stationary distribution adds a case to `Validation/samplers-validation.R`.
- Every new script starts with a header: issue, purpose, how to run it (working directory, `devtools::load_all()` or the library in `BT_LIB`), seed, R and package version (master commit). Older scripts in `Issues/` say where this is not recorded; the old files in `Examples/` have no header.
- Generated output (`output/`, rendered `.html`/`.md`, logs) is not committed; each folder has a `.gitignore`.
