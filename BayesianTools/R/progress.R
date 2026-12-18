# Progress bar of the samplers (#324). Returns a function(done, logp, step) that prints a bar,
# percentage, iterations, elapsed and remaining time and the (median) log posterior. For SMC (step given),
# done is the tempering exponent (total = 1); the line shows it with the tempering step and no remaining time,
# as the number of steps is not known in advance.
# In an interactive console, the line is redrawn with \r; otherwise (Rscript, knitr, R CMD check)
# a complete line is printed at each 10 % step once 10 s have passed, and always at the end.
progressBar <- function(sampler, chain, total, live = interactive() && !isTRUE(getOption("knitr.in.progress"))){
  label <- paste(c(sampler, if(!is.null(chain)) c("chain", chain)), collapse = " ")
  start <- proc.time()[[3]]
  lastStep <- 0
  function(done, logp, step = NULL){
    frac <- min(done / total, 1)
    elapsed <- proc.time()[[3]] - start
    decile <- floor(10 * frac)
    if(!live && done < total && (decile <= lastStep || elapsed < 10)) return(invisible())
    lastStep <<- decile
    bar <- paste0("[", strrep("=", round(20 * frac)), strrep(" ", 20 - round(20 * frac)), "]")
    count <- if(!is.null(step)) paste0("temperature ", if(done < 1) floor(100 * done) / 100 else 1, ", step ", step) else paste0(round(100 * frac), "% ", done, "/", total)
    left <- if(is.null(step) && done < total && frac >= 0.02 && elapsed >= 2) paste0(", ~", formatTime(elapsed * (1 - frac) / frac), " left") else ""
    line <- paste0(label, " ", bar, " ", count, " | ", formatTime(elapsed), left, " | logp ", signif(stats::median(logp), 4))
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
