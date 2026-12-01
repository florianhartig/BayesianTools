# DEzs / DREAMzs sampler fixes (#209, #283, #274)

- `validateDEzsFixes.R`: checks the fixed samplers against exact posteriors (crash test for #209, 3-D normal with blocking and snooker updates for #283, 10-D normal with parallel = "external" for #274, 3-D normal with snooker updates for DREAMzs). Seed, R and package versions are in the script header.
- `notes.md`: question, options, key numbers and reasons for the design decisions.
- `output/` (not committed): `results-<label>.rds` written by the script. Regenerate with `Rscript Development/dezs-fixes/validateDEzsFixes.R <label>` from the repository root, with the commit to be tested checked out (about 10 minutes).
