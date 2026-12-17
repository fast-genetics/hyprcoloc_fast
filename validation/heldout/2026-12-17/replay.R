argv <- commandArgs(TRUE)
stopifnot(length(argv)>=3)
program <- normalizePath(argv[1],mustWork=TRUE)
source(argv[2])
label <- argv[3]
source("common.R")
source("compare.R")
source("cli.R")
ids <- read.delim("work/calls",header=FALSE)[[1]]
stopifnot(identical(ids,sub("^# ([^ ]+) .*","\\1",grep("^# ",readLines("manifest.sha256"),value=TRUE))))
# An actual one-byte mutation of a stored answer must fail comparison.
control <- readBin("work/ref/public","raw",n=file.size("work/ref/public"))
tmp <- control
at <- grepRaw("None",tmp,fixed=TRUE)[1]
tmp[at] <- charToRaw("X")
stopifnot(sum(tmp!=control)==1L)
cat("Negative control:",report(unserialize(control),unserialize(tmp)),"\n")
stopifnot(report(unserialize(control),unserialize(tmp))!="OK")
for(mode in c("exact","default")) {
  dir <- file.path("work",label,mode)
  stopifnot(dir.create(dir,recursive=TRUE))
  for(id in ids) {
    q <- readRDS(file.path("work/in",id))
    ref <- readRDS(file.path("work/ref",id))
    if(q$op=="r") {
      got <- observe(q$seed,function() do.call(hyprcoloc_fast,c(q$args,list(exact=mode=="exact",program=program))))
    } else {
      pair <- cliRun(id,q,ref,mode,dir)
      ref <- pair$ref
      got <- pair$got
    }
    saveRDS(got,file.path(dir,id),compress=FALSE,version=2)
    delta <- function(folder) report(readRDS(file.path("work",folder,id)),got)
    cat(id,mode,report(ref,got),
        if(mode=="exact") "-" else delta(file.path(label,"exact")),
        if(length(argv)>3) delta(file.path(argv[4],mode)) else "-",
        sep="\t",file=paste0(label,".tsv"),append=TRUE)
    cat("\n",file=paste0(label,".tsv"),append=TRUE)
  }
}
