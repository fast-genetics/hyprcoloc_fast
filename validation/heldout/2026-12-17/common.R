observe <- function(seed,fn) {
  set.seed(seed)
  warnings <- messages <- character()
  err <- NULL
  value <- NULL
  lines <- capture.output(
    value <- tryCatch(withCallingHandlers(fn(),
      warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart("muffleWarning")},
      message=function(w){messages <<- c(messages,conditionMessage(w));invokeRestart("muffleMessage")}),
      error=function(e){err <<- conditionMessage(e);NULL}))
  list(status=as.integer(!is.null(err)),error=err,warnings=warnings,messages=messages,
       lines=lines,value=value,rng=.Random.seed)
}
