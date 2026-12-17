suppressPackageStartupMessages(library(hyprcoloc))
source("common.R")
source("compare.R")
label <- commandArgs(TRUE)[1]
ids <- read.delim("work/calls",header=FALSE)[[1]]
getcase <- function(k,id) readRDS(file.path("work",k,id))
gold <- list.files("../../../tests/golden",pattern="^betas.tsv$",recursive=TRUE,full.names=TRUE)
stopifnot(length(gold)>0)
known <- lapply(gold,function(p) unname(as.matrix(read.delim(p,check.names=FALSE)[-1])))
has <- function(x) any(vapply(known,function(y) same(unname(x$effect.est),y),TRUE))
rates <- numeric()
errors <- overlap <- changes <- character()
for(id in ids) {
  q <- getcase("in",id)
  if(if(q$op %in% c("batch","long")) any(vapply(q$args,has,TRUE)) else has(q$args)) overlap <- c(overlap,id)
  a <- getcase(paste0(label,"/exact"),id)
  b <- getcase(paste0(label,"/default"),id)
  if(same(a,b)) next
  if(q$op=="r") {
    if(a$status!=b$status) {
      stopifnot(a$status==1L)
      errors <- c(errors,a$error)
      next
    }
    stopifnot(same(a$value$results,b$value$results))
    a$rng <- b$rng <- NULL
    if(same(a,b)) next
    x <- unlist(a$value$snpscores)
    y <- unlist(b$value$snpscores)
    a$value$snpscores <- b$value$snpscores <- NULL
    stopifnot(same(a,b))
  } else if(id %in% c("cred1","cred2")) {
    x <- a$snpscores[[2]]
    y <- b$snpscores[[2]]
    a$snpscores <- b$snpscores <- NULL
    stopifnot(same(a,b))
  } else {
    stopifnot(id=="cred4")
    next
  }
  stopifnot(length(x)==length(y),same(names(x),names(y)))
  rates <- c(rates,abs(x-y)/pmax(abs(x),abs(y),.Machine$double.xmin))
  changes <- c(changes,id)
}
print(length(known))
print(overlap)
print(table(errors))
print(c(calls=length(changes),max=max(rates),above=sum(rates>1e-9)))
z <- do.call(hyprcoloc,getcase("in","cred4")$args)
print(z$results)
print(try(cred.sets(z,.99)))
