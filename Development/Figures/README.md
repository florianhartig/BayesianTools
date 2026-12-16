# Figures for the help pages

The PNG files in `BayesianTools/man/figures` are made by the scripts in this folder; they are included in the help pages with `\figure{file}{alt text}` (see #341). helpFigures.R also contains the code for samplerDE.png, samplerTwalk.png, priorBeta.png, priorTruncatedNormal.png and parallelOptions.png; the script writes these to `Development/Figures/pending/` (ignored by git); they move to `man/figures` together with the help pages that use them, after the work on #339 and #285. Do not edit the PNG files by hand; change the script and run it again from the repository root:

```
Rscript Development/Figures/helpFigures.R   # all other PNGs
Rscript Development/Figures/figures.R          # plotSensitivity-*.png
```

- `helpFigures.R` uses base R graphics (plus MASS and coda) and a fixed seed (`set.seed(341)`), last run with R 4.6.2 on Windows (font rendering may differ on other platforms).
- `figures.R` loads the package with devtools and has no seed; the plotSensitivity figures show the shape of the plot only.
- PNG is used because it works in the HTML help, the PDF manual and on the pkgdown site (SVG fails in the PDF manual). Keep each figure below about 30 KB.
- Every `\figure` needs an alt text that describes the figure, because the text help shows only the alt text. Alt texts that quote computed values (psrf, marginal likelihood) must be updated when the figures are regenerated. Use no double quotes in alt texts (they break the HTML help).
