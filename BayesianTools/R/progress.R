# Progress bar of the samplers (#324). Returns a function(done, logp, step) that prints a bar,
# percentage, iterations, elapsed and remaining time and the (median) log posterior. For SMC (step given),
# done is the temperature (tempering exponent, total = 1); the line shows it with the tempering step and no
# remaining time, as the number of steps is not known in advance.
# The chain ("chain i/n") is shown only while runMCMC() runs several chains, which it records in progressChain.
# In an interactive console, the line is redrawn with \r, and the bar is shortened to fit the console width;
# otherwise (Rscript, knitr, R CMD check) a complete line is printed once 10 s have passed at most every 10 %
# (for SMC at each tempering step), and always at the end.
progressChain <- new.env()

progressBar <- function(sampler, total, live = interactive() && !isTRUE(getOption("knitr.in.progress"))){
  label <- if(is.null(progressChain$chain)) sampler else paste0(sampler, " chain ", progressChain$chain[1], "/", progressChain$chain[2])
  start <- proc.time()[[3]]
  lastStep <- 0
  width <- 20
  function(done, logp, step = NULL){
    frac <- min(done / total, 1)
    elapsed <- proc.time()[[3]] - start
    decile <- floor(10 * frac)
    if(!live && done < total && ((is.null(step) && decile <= lastStep) || elapsed < 10)) return(invisible())
    lastStep <<- decile
    count <- if(!is.null(step)) paste0("temperature ", if(done < 1) floor(100 * done) / 100 else 1, ", step ", step) else paste0(round(100 * frac), "% ", paste(format(c(done, total), scientific = FALSE, trim = TRUE), collapse = "/"))
    left <- if(is.null(step) && done < total && frac >= 0.02 && elapsed >= 2) paste0(", ~", formatTime(elapsed * (1 - frac) / frac), " left") else ""
    rest <- paste0(count, " | ", formatTime(elapsed), left, " | logp ", signif(stats::median(logp), 4))
    if(live) width <<- min(width, getOption("width") - 6 - nchar(label) - nchar(rest)) # shorten the bar, not the numbers; it only shrinks during a run
    bar <- if(width >= 5) paste0(" [", strrep("=", round(width * frac)), strrep(" ", width - round(width * frac)), "]") else ""
    line <- paste0(label, bar, " ", rest)
    if(live) cat("\r", formatC(substr(line, 1, getOption("width") - 2), width = -(getOption("width") - 2)), if(done >= total) "\n", sep = "")
    else cat(line, "\n", sep = "")
    flush.console()
  }
}

formatTime <- function(s){
  s <- round(s)
  if(s < 60) paste0(s, "s")
  else if(s < 3600) sprintf("%dm%02ds", s %/% 60, s %% 60)
  else sprintf("%dh%02dm", s %/% 3600, (s %% 3600) %/% 60)
}
