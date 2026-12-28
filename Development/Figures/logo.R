# Creates the package logo (BayesianTools/man/figures/logo.svg) and the favicons of the
# pkgdown site (BayesianTools/pkgdown/favicon). Run from the repository root:
#   Rscript Development/Figures/logo.R
# Needs systemfonts, textshaping and rsvg. Last run with R 4.6.2 on Windows.
#
# Motif: top: contour map of a bimodal posterior, with a Metropolis chain that walks to the higher mode
#   (MCMC); below: marginal density of the same posterior and, behind it, of the posterior to the
#   power of 0.4 and 0.15 (flatter, similar to the intermediate steps of an SMC sampler).
# Shape: Stickers Standard (https://terinjokes.github.io/StickerConstructorSpec/): regular
#   hexagon, vertex at the top, largest diagonal 5.08 cm; one unit below is 0.1 mm.
# Font: Caveat Bold (The Caveat Project Authors, SIL Open Font License 1.1). It is downloaded
#   when the script runs and converted to paths, so that the logo does not need the font.

fontURL <- "https://fonts.gstatic.com/s/caveat/v23/WnznHAc5bAfYB2QRah7pcpNvOx-pjRV6SII.ttf"
logoFile <- "BayesianTools/man/figures/logo.svg"
faviconDir <- "BayesianTools/pkgdown/favicon"

background <- "#F7F4EC"; border <- "#7FA79B"; ink <- "#3F5866"; white <- "#FFFDF6"; sand <- "#F4E3C0"
tints <- c("#E3EADB", "#CBDDCB", "#B0CDBB", "#D8D3A2", "#EBC88A", "#DE9A72")   # map, low to high density
warmTints <- c(sand, "#F1D9AC", "#EDCD98", "#EBC88A", "#E5B27F", "#DE9A72")     # posterior, low to high density

## SVG elements --------------------------------------------------------------

element <- function(tag, ...) {
  a <- list(...)
  paste0("<", tag, paste0(" ", gsub("_", "-", names(a)), '="', a, '"', collapse = ""), "/>")
}
points2path <- function(x, y, close = TRUE)
  paste0("M", paste(sprintf("%.1f %.1f", x, y), collapse = "L"), if (close) "Z")
circles <- function(x, y, r, fill)
  mapply(function(x, y) element("circle", cx = round(x, 1), cy = round(y, 1), r = r, fill = fill), x, y)

R <- 254                                       # radius of the hexagon
W <- R * sqrt(3) / 2                           # half width, x of the centre
hexagon <- function(r, ...) {
  a <- pi / 180 * (seq(0, 300, 60) - 90)
  element("path", d = points2path(W + r * cos(a), R + r * sin(a)), ...)
}

# motif clipped to the hexagon, border drawn on top of it; width: 2 * R gives a square image
writeSVG <- function(file, motif, borderWidth, width = 2 * W) writeLines(c(
  sprintf('<svg xmlns="http://www.w3.org/2000/svg" viewBox="%.1f 0 %.1f %.1f">', W - width / 2, width, 2 * R),
  paste0('<clipPath id="hex">', hexagon(R - 2), "</clipPath>"),
  '<g clip-path="url(#hex)">', hexagon(R, fill = background), motif, "</g>",
  hexagon(R - borderWidth / sqrt(3), fill = "none", stroke = border, stroke_width = borderWidth),
  "</svg>"), file)

# text as one path, centred at x and scaled to the given width
textPath <- function(text, font, x, y, width, fill) {
  shape <- function(size) textshaping::shape_text(text, path = font, size = size, res = 72)$shape
  textWidth <- function(s) max(s$x_offset + s$advance)
  size <- 50 * width / textWidth(shape(50))
  s <- shape(size)
  d <- lapply(seq_len(nrow(s)), function(i) {
    g <- systemfonts::glyph_outline(s$index[i], path = font, size = size, tolerance = 0.3)
    vapply(split(g, g$contour), function(p)
      points2path(x - textWidth(s) / 2 + s$x_offset[i] + p$x, y - p$y), "")
  })
  element("path", d = paste(unlist(d), collapse = ""), fill = fill)
}

## Posterior and chain -------------------------------------------------------

posterior <- function(x, y)
  0.55 * dnorm(x, -0.75, 0.8) * dnorm(y, 0.35, 0.6) +
  0.45 * dnorm(x, 1.15, 0.5) * dnorm(y, 0.75 + 0.5 * (x - 1.15), 0.42)
mapScale <- 0.77
px <- function(x) W + mapScale * (72 * x - 15)
py <- function(y) 188 - mapScale * 72 * y

gx <- seq(-4, 4, length.out = 80)
gy <- seq(-3, 4, length.out = 80)
z <- outer(gx, gy, posterior)
contourMap <- function(levels, col) unlist(lapply(seq_along(levels), function(i)
  lapply(contourLines(gx, gy, z, levels = levels[i] * max(z)), function(l)
    element("path", d = points2path(px(l$x), py(l$y)), fill = col[i], stroke = white, stroke_width = 3))))

# marginal density of x for the posterior to the power of beta
mx <- seq(-4.8, 4.8, length.out = 111)
zWide <- outer(mx, seq(-7, 8, length.out = 400), posterior)
marginal <- function(beta) {
  p <- rowSums(zWide^beta)
  p / sum(p * diff(mx)[1])
}
# marginal density p as area (down to the bottom of the hexagon) and line, on the baseline y = base
area <- function(p, base, fill)
  element("path", d = points2path(px(c(mx[1], mx, max(mx))), c(2 * R, base - 236 * p, 2 * R)), fill = fill)
profile <- function(p, base, stroke, width)
  element("path", d = points2path(px(mx), base - 236 * p, close = FALSE), fill = "none", stroke = stroke, stroke_width = width)
# the three densities; the posterior in front is coloured by height and stands on sand
profiles <- function(base, width) {
  p <- marginal(1)
  steps <- seq(max(p), 0, length.out = 7)[-7]
  c(area(marginal(0.15), base - 43, "#CADBE3"), profile(marginal(0.15), base - 43, ink, 0.7 * width),
    area(marginal(0.4), base - 23, "#8FB2C2"), profile(marginal(0.4), base - 23, ink, 0.7 * width),
    mapply(function(h, col) area(pmin(p, h), base, col), steps, rev(warmTints)),
    profile(p, base, ink, width))
}

set.seed(131311)                               # chosen by eye: a clear path to the higher mode
chain <- matrix(c(-1.8, 1.3), 1)               # accepted states only
while (nrow(chain) < 6) {
  current <- chain[nrow(chain), ]
  proposal <- current + rnorm(2, 0, 0.7)
  if (runif(1) < posterior(proposal[1], proposal[2]) / posterior(current[1], current[2]))
    chain <- rbind(chain, proposal)
}
x <- px(chain[, 1])
y <- py(chain[, 2])

## Logo ----------------------------------------------------------------------

font <- tempfile(fileext = ".ttf")
download.file(fontURL, font, mode = "wb", quiet = TRUE)

writeSVG(logoFile, borderWidth = 14, motif = c(
  contourMap(c(0.03, 0.09, 0.17, 0.36, 0.6, 0.84), tints),
  element("path", d = points2path(x, y, close = FALSE), fill = "none", stroke = ink, stroke_width = 6.6,
          stroke_linecap = "round", stroke_dasharray = "0.1 12.4"),
  circles(x, y, 9.2, ink),
  circles(x[6], y[6], 17.2, white), circles(x[6], y[6], 14.1, ink), circles(x[6], y[6], 5.8, white),
  profiles(base = 353, width = 6),
  textPath("BayesianTools", font, W + 3, 405, 300, ink)))

## Favicons: only the densities; file names as expected by pkgdown -----

dir.create(faviconDir, recursive = TRUE, showWarnings = FALSE)
favicon <- function(name) file.path(faviconDir, name)
writeSVG(favicon("favicon.svg"), borderWidth = 26, width = 2 * R, motif = c(
  sprintf('<g transform="translate(%.1f %.1f) scale(1.45 2.16) translate(-230 -309)">', W, R),
  profiles(base = 350, width = 9), "</g>"))
rsvg::rsvg_png(favicon("favicon.svg"), favicon("favicon-96x96.png"), height = 96)
rsvg::rsvg_png(favicon("favicon.svg"), favicon("apple-touch-icon.png"), height = 180)

# an ICO file is a 22 byte header followed by a PNG
png <- rsvg::rsvg_png(favicon("favicon.svg"), height = 48)
con <- file(favicon("favicon.ico"), "wb")
writeBin(c(0L, 1L, 1L), con, size = 2, endian = "little")
writeBin(as.raw(c(png[20], png[24], 0, 0)), con)                # width and height of the PNG
writeBin(c(1L, 32L), con, size = 2, endian = "little")
writeBin(c(length(png), 22L), con, size = 4, endian = "little")
writeBin(png, con)
close(con)

writeLines('{"name": "BayesianTools", "icons": [{"src": "favicon-96x96.png", "sizes": "96x96", "type": "image/png"}]}',
           favicon("site.webmanifest"))
