suppressPackageStartupMessages(library(hyprcoloc))
source("design.R")
dir.create("work/in",showWarnings=FALSE)
dir.create("work/ref",showWarnings=FALSE)
options(device=function(...) pdf(NULL))
source("common.R")
source("files.R")
original <- function(q) {
  a <- q$args
  if(q$op %in% c("cut","swapped")) return(list(status=2L))
  if(q$op %in% c("batch","long")) {
    return(observe(q$seed,function() lapply(a,function(z) do.call(hyprcoloc,z)$results)))
  }
  observe(q$seed,function(){
    if(q$op=="grid") return(do.call(sensitivity.plot,c(a,list(similarity.matrix=TRUE)))[[2]])
    value <- do.call(hyprcoloc,a)
    if(q$op=="cred") return(list(value=value,sets=cred.sets(value,q$level)))
    value
  })
}
for(id in c("public","mix0004","cred1","grid","mix0032","badBinary")) {
  left <- original(calls[[id]])
  right <- original(calls[[id]])
  stopifnot(identical(serialize(left,NULL,version=2),serialize(right,NULL,version=2)))
}
cat("Repeated cases agree\n")
run <- function(id) {
  q <- calls[[id]]
  if(q$op!="r") files(id,q)
  saveRDS(q,paste0("work/in/",id),version=2,compress=FALSE)
  ans <- original(q)
  saveRDS(ans,paste0("work/ref/",id),version=2,compress=FALSE)
  ans$status
}
print(system.time(status <- parallel::mclapply(names(calls),run,mc.cores=2,mc.set.seed=FALSE)))
stopifnot(all(lengths(status)==1),all(unlist(status) %in% 0:2))
print(table(unlist(status)))
writeLines(vapply(names(calls),function(id){
 q <- calls[[id]]
 paste(id,q$op,q$seed,paste0("work/in/",id),paste0("work/ref/",id),sep="\t")
},""),"work/calls")
