set.seed(841139)
panel <- function(b,s) list(effect.est=b,effect.se=s,trait.names=colnames(b),snp.id=rownames(b))
a <- read.table("work/telomere_length.txt",header=TRUE)
d <- read.table("work/cardiogram.txt",header=TRUE)
d <- d[match(a$SNP,d$SNP),]
stopifnot(all(a$SNP==d$SNP),all((a$effect_allele==d$effect_allele & a$other_allele==d$other_allele) |
                                 (a$effect_allele==d$other_allele & a$other_allele==d$effect_allele)))
pub <- panel(cbind(length=a$beta,cardiac=d$beta*ifelse(a$effect_allele==d$effect_allele,1,-1)),
             cbind(a$se,d$se))
pub$snp.id <- a$SNP
sim <- lapply(1:6,function(i) read.delim(sprintf("work/reef.trait%d.sumstats.tsv",i)))
reef <- panel(sapply(sim,"[[","beta"),sapply(sim,"[[","standard_error"))
reef$trait.names <- paste0("Reef",1:6)
reef$snp.id <- sim[[1]]$rsid
ar <- function(n,r) r^abs(outer(seq_len(n),seq_len(n),"-"))
make <- function(n,m,kind) {
  s <- matrix(runif(n*m,.016,.093),n,m)
  z <- matrix(rnorm(n*m),n,m)
  if(kind!="null") {
    peak <- switch(kind,split=rep(c(2,n-1),length.out=m),isolated=c(rep(2,m-1),n),rep(2,m))
    z[cbind(peak,seq_len(m))] <- sample(c(-1,1),m,TRUE)*runif(m,6.2,9.4)
    if(kind=="near") z[3,] <- z[2,]+rnorm(m,0,.08)
  }
  dimnames(s) <- list(paste0("rs",seq_len(n)+73400),paste0("F",seq_len(m)))
  panel(s*z,s)
}
base <- make(17,5,"isolated")
joint <- make(24,4,"near")
pair <- make(12,2,"shared")
calls <- list()
add <- function(id,x,op="r",...) {
  stopifnot(is.null(calls[[id]]))
  calls[[id]] <<- list(op=op,seed=as.integer(79000+length(calls)),args=x,...)
}
add("defaults",base[1:2])
add("public",c(pub,list(binary.outcomes=c(0,1),snpscores=TRUE)))
add("simulated",c(reef,list(snpscores=TRUE)))
add("backwards",within(reef,{
  effect.est <- effect.est[113:1,6:1]
  effect.se <- effect.se[113:1,6:1]
  trait.names <- rev(trait.names)
  snp.id <- rev(snp.id)
}))
add("opposite",within(reef,{effect.est[12:31,] <- -effect.est[12:31,]}))
singles <- list(binary.outcomes=c(1,1,0,0,1),trait.subset=c(4,2,5),trait.subset=c("F5","F1","F3"),
                ld.matrix=ar(17,.58),trait.cor=ar(5,-.13),sample.overlap=ar(5,.82),
                bb.alg=FALSE,bb.selection="align",bb.selection="reg.only",reg.steps=2,
                reg.thresh=.76,align.thresh=.94,prior.1=.00073,prior.c=.14,prior.12=.000002,
                sensitivity=TRUE,sense.1=0,sense.2=3,uniform.priors=TRUE,ind.traits=TRUE,snpscores=TRUE)
for(i in sample(seq_along(singles))) add(paste0("one",i,"_",names(singles)[i]),c(base,singles[i]))
add("naB",within(base,effect.est[3,2] <- NA_real_))
add("naS",within(base,effect.se[7,1] <- NA_real_))
add("zero",within(base,effect.se[2,5] <- 0))
add("badCorr",c(base,list(trait.cor=diag(c(1,1,NA,1,1)))))
add("badBinary",c(base,list(binary.outcomes=c(0,1,2,1,0))))
add("duplicate",within(base,trait.names[2] <- trait.names[3]))
add("duplicateID",within(joint,snp.id[3] <- snp.id[2]))
add("threshold",c(base,list(align.thresh=.45)))
add("badSense",c(base,list(sense.1=2,sense.2=1)))
add("huge",within(joint,effect.est[7,] <- 52*effect.se[7,]))
add("empty",make(29,5,"null"))
add("integerIDs",within(base,{trait.names <- 5:1;snp.id <- 101:117}))
add("numericNames",within(base,{trait.names <- as.character(15:11);snp.id <- as.character(201:217)}))
add("strings",within(joint,{trait.names <- c("T alpha","X+Y","Risk-3","T_4")}))
add("tied",within(joint,{effect.est[3,] <- effect.est[2,];effect.se[3,] <- effect.se[2,];snpscores <- TRUE}))
pick <- function(v) v[sample.int(length(v),1)]
for(i in seq_len(2447)) {
  n <- sample(8:42,1)
  m <- sample(3:8,1)
  x <- make(n,m,pick(c("null","shared","split","near","isolated")))
  opts <- list(bb.selection=pick(c("regional","align","reg.only")),bb.alg=pick(c(TRUE,FALSE)),
               reg.steps=sample(1:2,1),prior.1=10^runif(1,-6,-2),prior.c=runif(1,.001,.11),
               prior.12=10^runif(1,-8,-4),reg.thresh=runif(1,.61,.98),align.thresh=runif(1,.63,.97),
               uniform.priors=TRUE,trait.subset=sample.int(m,sample(2:m,1)),sensitivity=TRUE,
               sense.1=1,sense.2=pick(2:m),ind.traits=TRUE,binary.outcomes=sample(0:1,m,TRUE))
  x <- c(x,opts[sample(seq_along(opts),sample(2:8,1))])
  if(i%%3!=0) x$snpscores <- TRUE
  if(i%%2==0) x$trait.cor <- ar(m,runif(1,-.4,.6))
  if(i%%4==0) x$ld.matrix <- ar(n,runif(1,.1,.8))
  if(i%%5==0) x$sample.overlap <- ar(m,.8)
  add(sprintf("mix%04d",i),x)
}
# CLI inputs are dyadic so decimal file transport is lossless.
cli <- function(x) {
  for(k in c("effect.est","effect.se")) x[[k]] <- round(x[[k]]*4096)/4096
  x
}
for(i in 1:4) {
  x <- cli(list(joint,base,pair,make(13,4,"null"))[[i]])
  add(paste0("cred",i),c(x,list(snpscores=TRUE)),"cred",level=c(.9,.95,.8,.99)[i])
}
add("grid",cli(base),"grid")
add("equal",c(cli(joint),list(equal.thresholds=TRUE)),"grid")
add("batch",list(bay=cli(joint),cape=cli(pair)),"batch")
add("long",list(bay=cli(joint),cape=cli(pair)),"long")
add("cut",cli(joint),"cut")
add("swapped",cli(base),"swapped")
add("zeroFile",cli(calls$zero$args),"run")
add("warnFile",c(cli(base),list(bb.selection="reg.only")),"run")
