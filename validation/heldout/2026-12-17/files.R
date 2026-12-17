# Materialize CLI files before hashing. No invocation of the port here.
files <- function(id,q) {
  dir <- file.path("work","cli",id)
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  tab <- function(x,file) write.table(x,file=file.path(dir,file),quote=FALSE,row.names=FALSE,sep="\t")
  wide <- function(a,p="") {
    tab(data.frame(snp=a$snp.id,a$effect.est),paste0(p,"b"))
    s <- data.frame(snp=a$snp.id,a$effect.se)
    if(q$op=="swapped") s <- s[nrow(s):1,]
    tab(s,paste0(p,"s"))
  }
  a <- q$args
  args <- c(if(q$op=="grid") "sensitivity" else "run","--betas","b","--ses","s","--out","out")
  if(q$op %in% c("batch","long")) {
    args <- c("batch",if(q$op=="long") "--long" else "--regions","list","--threads","2","--out","out")
    if(q$op=="long") {
      tab(do.call(rbind,lapply(names(a),function(k){
        z <- a[[k]]
        data.frame(region=k,snp=z$snp.id,trait=rep(z$trait.names,each=length(z$snp.id)),
                   beta=as.vector(z$effect.est),se=as.vector(z$effect.se))
      })),"list")
    } else {
      for(k in names(a)) wide(a[[k]],k)
      tab(data.frame(region=names(a),betas=paste0(names(a),"b"),ses=paste0(names(a),"s")),"list")
    }
  } else {
    wide(a)
    if(q$op=="cut") writeLines(c(readLines(file.path(dir,"b"))[1:4],"damaged\t1"),file.path(dir,"b"))
    if(q$op=="cred") args <- c(args,"--snpscores","--cred-sets",q$level)
    if(isTRUE(a$equal.thresholds)) args <- c(args,"--equal-thresholds")
    if(!is.null(a$bb.selection)) args <- c(args,"--bb-selection",a$bb.selection)
  }
  writeLines(args,file.path(dir,"args"))
}
