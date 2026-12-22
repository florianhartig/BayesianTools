# Issue #88 study: compares the output folders of mactest.R (repro set). Usage: Rscript mactest-compare.R <dirA> <dirB>
# Prints, per file, whether all non-timing values are identical, and otherwise the largest relative difference per column.
args <- commandArgs(TRUE); a <- args[1]; b <- args[2]
timeCols <- c("tFit", "tEval1000", "tSample", "tJob")
relDiff <- function(x, y) if(!identical(is.na(x), is.na(y))) Inf else if(is.numeric(x)) max(c(0, abs(x - y) / pmax(abs(x), abs(y), 1e-12)), na.rm = TRUE) else as.numeric(!identical(x, y))
for(f in setdiff(list.files(a, "\\.rds$"), "draws.rds")){
  if(!file.exists(file.path(b, f))){ cat(sprintf("%-40s missing in %s\n", f, b)); next }
  x <- readRDS(file.path(a, f)); y <- readRDS(file.path(b, f))
  keep <- setdiff(names(x), timeCols)
  if(identical(x[keep], y[keep])){ cat(sprintf("%-40s identical\n", f)); next }
  dif <- vapply(keep, function(k) relDiff(x[[k]], y[[k]]), 0); dif <- dif[dif > 0]
  cat(sprintf("%-40s differs: %s\n", f, paste(sprintf("%s %.1e", names(dif), dif), collapse = ", ")))
  for(e in unique(x$estimator)){ i <- x$estimator == e
    cat(sprintf("    %-10s kl %s vs %s | khat %s vs %s | strong_rmsMean %s vs %s\n", e, signif(x$kl[i], 6), signif(y$kl[i], 6),
                signif(x$khat[i], 4), signif(y$khat[i], 4), signif(x$strong_rmsMean[i], 4), signif(y$strong_rmsMean[i], 4))) }
}
for(f in list.files(file.path(a, "truth"))){ x <- readRDS(file.path(a, "truth", f)); y <- readRDS(file.path(b, "truth", f))
  cat(sprintf("truth %-30s %s\n", f, if(identical(x, y)) "identical" else sprintf("max rel. diff %.1e", relDiff(unlist(x), unlist(y))))) }
x <- readRDS(file.path(a, "draws.rds")); y <- readRDS(file.path(b, "draws.rds"))
for(n in names(x)) cat(sprintf("draws %-12s %s\n", n, if(identical(x[[n]], y[[n]])) "identical" else sprintf("max rel. diff %.1e", relDiff(unlist(x[[n]]), unlist(y[[n]])))))
