# Reverse dependency check of BayesianTools before a CRAN release
#
# Purpose: run R CMD check of every CRAN package that depends on BayesianTools
#   (Depends, Imports, LinkingTo, Suggests) twice, once with the CRAN version of
#   BayesianTools and once with the version in this working copy, and list the
#   check results that differ.
# Run: from the repository root, Rscript Development/Revdep/revdep-check.R [nCores]
#   (nCores = number of checks run at the same time, default 2).
#   Output goes to Development/Revdep/output/ (not committed): libraries, tarballs,
#   check folders and results.csv.
# First used for 0.2.0 (Dec 2026, R 4.6.2, Windows 11, CRAN binaries of the day).

args <- commandArgs(trailingOnly = TRUE)
nCores <- if (length(args)) as.integer(args[1]) else 2
options(repos = c(CRAN = "https://cloud.r-project.org"))
Sys.setenv("_R_CHECK_FORCE_SUGGESTS_" = "false")

out <- normalizePath("Development/Revdep/output", mustWork = FALSE)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
libDeps <- file.path(out, "lib-deps")   # dependencies of the reverse dependencies
libCran <- file.path(out, "lib-cran")   # BayesianTools from CRAN
libDev <- file.path(out, "lib-dev")     # BayesianTools from this working copy
src <- file.path(out, "src")
for (d in c(libDeps, libCran, libDev, src)) dir.create(d, showWarnings = FALSE)

db <- available.packages()
revdeps <- tools::package_dependencies("BayesianTools", db = db, reverse = TRUE,
                                       which = "all")[[1]]
cat("Reverse dependencies:", revdeps, "\n")

# dependencies of the reverse dependencies, including their Suggests
deps <- unique(unlist(tools::package_dependencies(revdeps, db = db,
  which = c("Depends", "Imports", "LinkingTo", "Suggests"))))
deps <- unique(c(deps, unlist(tools::package_dependencies(deps, db = db, recursive = TRUE))))
deps <- setdiff(deps, c("BayesianTools", rownames(installed.packages(priority = "base"))))
.libPaths(c(libDeps, .libPaths()))
missing <- setdiff(intersect(deps, rownames(db)), rownames(installed.packages()))
if (length(missing)) install.packages(missing, lib = libDeps)

# BayesianTools from CRAN and from this working copy
if (!dir.exists(file.path(libCran, "BayesianTools"))) install.packages("BayesianTools", lib = libCran)
system2(file.path(R.home("bin"), "R"),
        c("CMD", "INSTALL", "--no-test-load", paste0("--library=", shQuote(libDev)), "BayesianTools"))

# source tarballs of the reverse dependencies
tarballs <- download.packages(revdeps, destdir = src, type = "source")

checkOne <- function(i) {
  job <- jobs[i, ]
  dir <- file.path(out, "checks", job$version, job$pkg)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  libs <- paste(c(if (job$version == "cran") libCran else libDev, libDeps, .libPaths()),
                collapse = .Platform$path.sep)
  Sys.setenv(R_LIBS = libs) # system2(env = ) does not set variables on Windows
  system2(file.path(R.home("bin"), "R"),
          c("CMD", "check", "--no-manual", "--no-build-vignettes", paste0("--output=", shQuote(dir)),
            shQuote(job$tarball)),
          stdout = file.path(dir, "check.log"), stderr = TRUE)
  log <- file.path(dir, paste0(job$pkg, ".Rcheck"), "00check.log")
  status <- if (file.exists(log)) tail(readLines(log, warn = FALSE), 1) else "no 00check.log"
  data.frame(pkg = job$pkg, version = job$version, status = status)
}

unlink(file.path(out, "checks"), recursive = TRUE)
jobs <- expand.grid(pkg = revdeps, version = c("cran", "dev"), stringsAsFactors = FALSE)
jobs$tarball <- tarballs[match(jobs$pkg, tarballs[, 1]), 2]
cl <- parallel::makeCluster(nCores)
parallel::clusterExport(cl, c("jobs", "out", "libCran", "libDev", "libDeps"))
res <- do.call(rbind, parallel::parLapplyLB(cl, seq_len(nrow(jobs)), checkOne))
parallel::stopCluster(cl)

wide <- reshape(res, idvar = "pkg", timevar = "version", direction = "wide")
wide$changed <- wide$status.cran != wide$status.dev
write.csv(wide, file.path(out, "results.csv"), row.names = FALSE)
print(wide)
cat("\nBayesianTools versions: CRAN", format(packageVersion("BayesianTools", lib.loc = libCran)),
    "/ dev", format(packageVersion("BayesianTools", lib.loc = libDev)), "\n")
