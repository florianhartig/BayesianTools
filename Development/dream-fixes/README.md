# dream-fixes

Design notes (`notes.md`), validation script (`validateDreamFixes.R`) and the comparison of pCRupdate FALSE / TRUE
in 20 dimensions (`pcr20.R`) and the count of runs in which a crossover probability ends at 0
(`pcrCollapse.R`) for the DREAM / DREAMzs / DEzs fixes
(#193, #205, #192, #235, #223, #299).

`output/` (not committed) holds `results-<label>.rds` written by the script. Regenerate from the repository root
with `Rscript Development/dream-fixes/validateDreamFixes.R <label>` after checking out the commit to test; the
header of the script names the R and package versions used for the numbers in `notes.md`.
