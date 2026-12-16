# Figures for the help pages

The PNG files in `BayesianTools/man/figures` are made by the scripts in this folder; most are included in the help pages with `\figure{file}{alt text}` (see #341; the density PNGs are not used yet). Do not edit the PNG files by hand; change the script and run it again from the repository root:

```
Rscript Development/Figures/samplerFigures.R   # workflow.png, samplerMetropolis.png, samplerSMC.png
Rscript Development/Figures/figures.R          # plotSensitivity-*.png and the density PNGs
```

- `samplerFigures.R` uses base R graphics only and a fixed seed (`set.seed(341)`), last run with R 4.6.2 on Windows (font rendering may differ on other platforms).
- `figures.R` loads the package with devtools and has no seed; the plotSensitivity figures show the shape of the plot only.
- PNG is used because it works in the HTML help, the PDF manual and on the pkgdown site (SVG fails in the PDF manual). Keep each figure below about 30 KB.
- Every `\figure` needs an alt text that describes the figure, because the text help shows only the alt text.
