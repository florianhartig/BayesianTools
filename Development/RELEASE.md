# Release checklist

Steps for a CRAN release of BayesianTools, on a branch `release-<version>` with one PR to master. The CRAN submission is made from this branch; the PR is merged after CRAN has accepted the package. Folders are in `Development/`; `DESCRIPTION`, `NEWS.md`, `cran-comments.md` and `_pkgdown.yml` are in `BayesianTools/`.

## Before the submission

1. **Version and NEWS:** Version and Date in `DESCRIPTION`; the development section of `NEWS.md` becomes the release entry; `cran-comments.md` gets an entry for the version. Read the new NEWS section as a whole and condense it from the user's view: merge related entries, put the most important user-visible changes first and group the rest by kind. Only changed defaults or results, new features and bugs that gave wrong results get their own entry; smaller fixes are summarised in one line per group with their issue numbers (e.g. "Various smaller bug fixes in plots and outputs (#194, #199, #330)").
2. **Behaviour:** run `Validation/` (all samplers against known posteriors), `UserTests/` (package used as users do) and `ManualTests/`; compare with the results recorded there. Deviations are fixed or recorded in the README of the folder and as issues for the next version.
3. **Documentation, for all exported functions, not only the changed ones:**
   - every NEWS item is described correctly in the help pages, examples, vignettes and README; no page describes the old behaviour;
   - every help page has an informative title, `\value`, an example and a `@seealso` or `@family` link;
   - the sampler comparison in the user guide, which is not run when the vignette is built, is updated with `Rscript Development/samplerComparison.R`, and its text agrees with the new table;
   - the vignettes are read in full (source), not only rendered;
   - roxygen output is regenerated with the current roxygen2 (`devtools::document()`), and `tools::checkRd` gives no problems.
4. **pkgdown:** `pkgdown::check_pkgdown()` (every exported topic in `_pkgdown.yml`), and a local `pkgdown::build_site()` into a temporary folder without errors; look at the reference index, the sampler pages, the vignettes and the NEWS page.
5. **Checks:** `R CMD build` and `R CMD check --as-cran` of the tarball (0 errors, 0 warnings, notes explained in `cran-comments.md`); also with `_R_CHECK_DEPENDS_ONLY_=true`; `urlchecker::url_check()`; win-builder release, devel and oldrelease; GitHub Actions on all platforms.
6. **Reverse dependencies:** `Revdep/` with the CRAN and the new version; result in `cran-comments.md`.
7. Every change after these checks (also documentation) means rebuilding the tarball and repeating step 5 locally.
8. Submit the tarball at https://cran.r-project.org/submit.html with the text from `cran-comments.md`.

## After CRAN acceptance

1. Merge the release PR into master.
2. Tag `v<version>` on the merge commit and create the GitHub release with the NEWS entry.
3. On master: version `<version>.9000` and a new development section in `NEWS.md`.
4. pkgdown: publishing the GitHub release (step 2) rebuilds the site; check that the run succeeded and the site shows the new version and its NEWS.
5. Move open issues of the release milestone to the next milestone.
