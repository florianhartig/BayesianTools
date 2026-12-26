# Figures for the help pages

The figures in `BayesianTools/man/figures` are made by the scripts in this folder; the PNG files are included in the help pages with `\figure{file}{alt text}` (see #341). Do not edit them by hand; change the script and run it again from the repository root:

```
Rscript Development/Figures/helpFigures.R   # all other PNGs
Rscript Development/Figures/figures.R          # plotSensitivity-*.png
Rscript Development/Figures/logo.R             # logo.svg and the favicons of the website
```

- `helpFigures.R` uses base R graphics (plus MASS and coda) and a fixed seed (`set.seed(341)`), last run with R 4.6.2 on Windows (font rendering may differ on other platforms).
- `figures.R` loads the package with devtools and has no seed; the plotSensitivity figures show the shape of the plot only.
- `logo.R` makes the package logo and the favicons in `BayesianTools/pkgdown/favicon`; it needs the packages systemfonts, textshaping and rsvg and downloads the font Caveat (SIL Open Font License 1.1). If the logo changes, commit all files that it writes. Do not use `pkgdown::build_favicons()`: it sends the logo to an external service.
- PNG is used for the figures of the help pages because it works in the HTML help, the PDF manual and on the pkgdown site (SVG fails in the PDF manual). Keep each figure below about 30 KB.
- Every `\figure` needs an alt text that describes the figure, because the text help shows only the alt text. Alt texts and vignette captions that quote computed values (psrf, marginal likelihood) must be updated when the figures are regenerated. Use no double quotes in alt texts (they break the HTML help).
