# Helper for the user-perspective tests, see README.md
# Run the scenario scripts from the repository root; they source this file.

if(nzchar(Sys.getenv("BT_LIB"))) library(BayesianTools, lib.loc = Sys.getenv("BT_LIB")) else
  suppressMessages(devtools::load_all("BayesianTools", quiet = TRUE))

# output folder for plots and logs, default: a temporary folder
OUT = Sys.getenv("BT_USERTEST_OUT", file.path(tempdir(), "BTUserTests"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LOG = data.frame()

addLog <- function(label, expect, ok, value = "", w = character(), m = character(), err = NA, out = character()){
  LOG <<- rbind(LOG, data.frame(label = label, expect = expect, ok = ok, value = value,
                                warnings = paste(unique(w), collapse = " || "),
                                messages = paste(unique(m), collapse = " || "),
                                error = err, outputLines = length(out)))
  cat(sprintf("[%s] %s (expect: %s)%s%s%s%s\n", if(isTRUE(ok)) "OK " else "!! ", label, expect,
              if(nzchar(value)) paste0(" ", value) else "",
              if(length(w)) paste0("\n   W: ", paste(unique(w), collapse = " || ")) else "",
              if(length(m)) paste0("\n   M: ", paste(unique(m), collapse = " || ")) else "",
              if(!is.na(err)) paste0("\n   E: ", err) else ""))
}

# runs one call and records whether it ran, warnings, messages, errors and console output;
# expect = "ok" (runs without error) or "error" (should stop with a message that explains the problem);
# png = file name stem to save the plot (one file per page); show = TRUE prints the console output of the call
chk <- function(label, expr, expect = "ok", png = NULL, show = FALSE){
  w = character(); m = character(); err = NA
  if(!is.null(png)) grDevices::png(file.path(OUT, paste0(png, "_%02d.png")), width = 1000, height = 800)  # one file per page
  out = utils::capture.output(res <- withCallingHandlers(
    tryCatch(expr, error = function(e) {err <<- conditionMessage(e); NULL}),
    warning = function(cw) {w <<- c(w, conditionMessage(cw)); invokeRestart("muffleWarning")},
    message = function(cm) {m <<- c(m, trimws(conditionMessage(cm))); invokeRestart("muffleMessage")}))
  if(!is.null(png)) grDevices::dev.off()
  addLog(label, expect, ok = if(expect == "error") !is.na(err) else is.na(err), w = w, m = m, err = err, out = out)
  if(show && length(out)) cat(paste0("   | ", out), sep = "\n")
  invisible(res)
}

# compares estimates with known values; tol is absolute, or relative to scale if given
near <- function(label, est, truth, tol, scale = 1){
  est = as.numeric(est); truth = as.numeric(truth)
  dev = abs(est - truth) / scale
  addLog(label, paste0("|est - truth|", if(!identical(scale, 1)) " / scale" else "", " < ", tol),
         ok = all(is.finite(dev)) && all(dev < tol),
         value = paste0("est = ", paste(signif(est, 3), collapse = ", "), "; truth = ", paste(signif(truth, 3), collapse = ", ")))
}

# draws after discarding the first fraction of every chain (counted in recorded rows)
draws <- function(out, burn = 0.3){
  n = nrow(getSample(out, coda = TRUE)[[1]])
  getSample(out, start = max(1, ceiling(burn * n)))
}

saveLog <- function(name){
  utils::write.csv(LOG, file.path(OUT, paste0(name, "_log.csv")), row.names = FALSE)
  cat("\n", sum(!LOG$ok), "of", nrow(LOG), "checks not as expected. Log and plots in", OUT, "\n")
}
