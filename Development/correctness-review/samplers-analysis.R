# Analysis of samplers-validation.R output (BayesianTools correctness review).
# For every case x target x statistic: mean over replicates, bias, its
# standard error (between-replicate sd / sqrt(reps)), t statistic and
# two-sided p-value (t-test, df = reps - 1). With about 500 tests, a
# Bonferroni level of 0.05 / 500 = 1e-4 is used to call a bias "significant".
# Usage: Rscript samplers-analysis.R   (reads output/samplers-validation-*-scale1-*.rds)

files <- list.files("output", "samplers-validation-.*-scale1-.*\\.rds$", full.names = TRUE)
res <- do.call(rbind, lapply(files, function(f) readRDS(f)$results))
err <- unique(res[!is.na(res$error), c("case", "target", "error")])
if (nrow(err)) { cat("Errors:\n"); print(err) }
res <- res[is.na(res$error), ]

key <- interaction(res$case, res$target, res$stat, drop = TRUE, sep = "|")
tab <- do.call(rbind, lapply(split(res, key), function(d) {
  n <- nrow(d); m <- mean(d$value); se <- sd(d$value) / sqrt(n)
  t <- (m - d$truth[1]) / se
  data.frame(case = d$case[1], target = d$target[1], stat = d$stat[1], reps = n,
             truth = d$truth[1], mean = m, bias = m - d$truth[1], se = se, t = t,
             p = 2 * pt(-abs(t), n - 1), draws = round(mean(d$nDraws)), time = mean(d$time))
}))
tab$signif <- tab$p < 1e-4
tab <- tab[order(tab$case, tab$target, tab$stat), ]
rownames(tab) <- NULL

cat("\nNumber of tests:", nrow(tab), " significant (p < 1e-4):", sum(tab$signif), "\n")
cat("\nSignificant deviations:\n")
print(format(tab[tab$signif, c("case", "target", "stat", "truth", "mean", "bias", "se", "t", "p")], digits = 3),
      row.names = FALSE)

# per case x target: worst |t|
worst <- do.call(rbind, lapply(split(tab, interaction(tab$case, tab$target, drop = TRUE)), function(d)
  d[which.max(abs(d$t)), c("case", "target", "stat", "bias", "se", "t", "p")]))
worst$verdict <- ifelse(worst$p < 1e-4, "BIASED", ifelse(worst$p < 1e-2, "check", "ok"))
cat("\nWorst statistic per case x target:\n")
print(format(worst[order(worst$case, worst$target), ], digits = 3), row.names = FALSE)

write.csv(tab, "output/samplers-analysis-table.csv", row.names = FALSE)
write.csv(worst, "samplers-summary.csv", row.names = FALSE)   # small derived result, committed
