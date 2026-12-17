# Compare every CLI table cell in order, parsing numbers as doubles. CLI
# representation of non-numeric columns is text (including integer IDs).
textTable <- function(x) {
  z <- lapply(as.data.frame(x,stringsAsFactors=FALSE),function(v){
    if(is.numeric(v)) as.double(v) else as.character(v)
  })
  unname(z)
}
cliRun <- function(id,q,ref,mode,dir) {
  out <- file.path(dir,paste0(id,".files"))
  dir.create(out)
  inputs <- file.path("work","cli",id)
  stopifnot(all(file.copy(list.files(inputs,full.names=TRUE),out)))
  old <- setwd(out)
  on.exit(setwd(old))
  args <- c(readLines("args"),if(mode=="exact") "--exact")
  rc <- system2(program,args,stdout="stdout",stderr="stderr")
  got <- list(status=rc)
  expected <- list(status=ref$status)
  if(q$op %in% c("cut","swapped")) return(list(ref=expected,got=got))
  expected$stderr <- c(ref$lines,ref$messages,if(length(ref$warnings)) paste0("Warning: ",ref$warnings),
                       if(!is.null(ref$error)) paste0("Error: ",ref$error))
  expected$stderr <- unlist(strsplit(expected$stderr,"\n",fixed=TRUE))
  if(!length(expected$stderr)) expected$stderr <- NULL
  got$stderr <- readLines("stderr")
  if(!length(got$stderr)) got$stderr <- NULL
  got$stdout <- if(file.size("stdout")) readLines("stdout")
  if(!is.null(got$stdout)) expected["stdout"] <- list(NULL)
  tables <- list()
  if(ref$status==0) {
    v <- ref$value
    if(q$op=="grid") {
      tables$similarity <- data.frame(trait=rownames(v),v)
    } else if(q$op %in% c("batch","long")) {
      tables$batch <- do.call(rbind,lapply(names(v),function(k){
        x <- q$args[[k]]
        data.frame(region=k,n_traits=ncol(x$effect.est),n_variants=nrow(x$effect.est),v[[k]])
      }))
    } else if(q$op=="cred") {
      tables$results <- v$value$results
      if(length(v$value$snpscores)) {
        tables$snpscores <- data.frame(snp=q$args$snp.id,do.call(cbind,v$value$snpscores))
      }
      tables$credsets <- do.call(rbind,lapply(seq_along(v$sets),function(k) {
        w <- v$sets[[k]]
        if(length(w)) data.frame(set=k,variant=names(w),score=unname(w))
      }))
    } else tables$results <- v$results
  }
  for(k in names(tables)) expected[[k]] <- textTable(tables[[k]])
  for(f in list.files(pattern="^out")) {
    k <- if(f=="out") "batch" else sub("^out\\.(.*)\\.tsv$","\\1",f)
    lines <- readLines(f)
    values <- strsplit(lines[-1],"\t",fixed=TRUE)
    fields <- strsplit(lines[1],"\t",fixed=TRUE)[[1]]
    if(any(lengths(values)!=length(fields))) got$ragged <- f
    if(k %in% c("results","batch") && !is.null(tables[[k]])) {
      expected[[paste0(k,"Header")]] <- names(tables[[k]])
      got[[paste0(k,"Header")]] <- fields
    }
    got[[k]] <- lapply(seq_along(fields),function(i){
      z <- vapply(values,function(row)row[i],"")
      z[z=="NA"] <- NA_character_
      if(length(expected[[k]])>=i && is.double(expected[[k]][[i]])) as.numeric(z) else z
    })
  }
  list(ref=expected,got=got)
}
