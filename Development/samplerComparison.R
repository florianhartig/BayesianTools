# Runs the sampler comparison of the user guide (chunks comparison-posteriors and comparison in
# BayesianTools/vignettes/BayesianTools.Rmd) and stores the table that the vignette shows. The vignette does
# not run the comparison itself, because it takes too long (1-2 minutes, on a busy computer much longer). Run before each release, from
# the repository root: Rscript Development/samplerComparison.R (package from the library in BT_LIB, or
# devtools::load_all()). Afterwards, check the text of the section against the new table.
# Seed: set in the chunk. Last run: R 4.6.2 on Windows, BayesianTools 0.2.0.9000 (master 205ad39).

if (Sys.getenv("BT_LIB") != "") library(BayesianTools, lib.loc = Sys.getenv("BT_LIB")) else
  devtools::load_all("BayesianTools", quiet = TRUE)

rmd <- readLines("BayesianTools/vignettes/BayesianTools.Rmd", encoding = "UTF-8")
for (label in c("comparison-posteriors", "comparison")) {
  start <- grep(paste0("^```\\{r ", label, ","), rmd)
  end <- start + which(rmd[-(1:start)] == "```")[1]
  code <- rmd[(start + 1):(end - 1)]
  eval(parse(text = code[!grepl("^<<", code)])) # without the reference to the first chunk
}

print(compare)
write.csv(compare, "BayesianTools/vignettes/samplerComparison.csv")
