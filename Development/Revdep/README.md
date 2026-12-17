# Reverse dependency check

`revdep-check.R` runs `R CMD check` of every CRAN package that depends on BayesianTools, once with the CRAN version and once with the version in this working copy, and lists the results side by side. Run it before a CRAN release from the repository root:

```
Rscript Development/Revdep/revdep-check.R 3
```

The argument is the number of checks run at the same time. A run with 9 packages and 3 parallel checks took about an hour and a half on Windows (Dec 2026).

`output/` is not committed. It holds the libraries (`lib-deps`, `lib-cran`, `lib-dev`), the source tarballs of the reverse dependencies (`src`), the check folders (`checks/cran/<pkg>`, `checks/dev/<pkg>`) and `results.csv`, where `changed = TRUE` marks a different check status. The status compares only the counts of errors, warnings and notes, so also compare the `00check.log` files of both versions. The result of each release check is summarised in `BayesianTools/cran-comments.md`.
