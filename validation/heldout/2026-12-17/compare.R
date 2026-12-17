# Distinguish one-bit numeric changes, +/-0 and NaN payloads.
same <- function(a,b) identical(a,b,num.eq=FALSE,single.NA=FALSE)
show1 <- function(x) {
  if(is.double(x)) return(sprintf("%a",x))
  encodeString(as.character(x),quote='"')
}
diff1 <- function(a,b,path="") {
  if(same(a,b)) return("")
  if(typeof(a)!=typeof(b)) return(paste(path,"type",typeof(a),typeof(b)))
  if(length(a)!=length(b)) return(paste(path,"length",length(a),length(b)))
  if(!same(attributes(a),attributes(b))) return(diff1(attributes(a),attributes(b),paste0(path,"@")))
  for(i in seq_along(a)) if(!same(a[[i]],b[[i]])) {
    p <- paste0(path,"/",if(!is.null(names(a))) paste0(i,".",names(a)[i]) else i)
    if(is.list(a)) return(diff1(a[[i]],b[[i]],p))
    return(paste(p,show1(a[[i]]),show1(b[[i]])))
  }
  paste(path,"representation")
}
report <- function(x,y) {
  if(same(x,y)) return("OK")
  keys <- union(names(x),names(y))
  if(setequal(names(x),names(y)) && all(vapply(keys,function(k)same(x[[k]],y[[k]]),TRUE))) return("OK")
  paste(vapply(keys[!vapply(keys,function(k)same(x[[k]],y[[k]]),TRUE)],
               function(k)diff1(x[[k]],y[[k]],k),""),collapse=" | ")
}
