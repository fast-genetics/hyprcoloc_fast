# The call from R: hyprcoloc() against hyprcoloc_fast() (r/hyprcoloc_fast.R, which writes the
# matrices, runs the program and reads the result) in one R session, on regions of scale_gen.R.
#   Rscript bench_call.R PROGRAM WRAPPER.R OUT.tsv PREFIX...
# OUT.tsv: per region the CPU seconds (of R and of the program it starts) and the wall seconds of
# each, and whether the two values are identical() with exact = TRUE.
suppressMessages({library(hyprcoloc); library(data.table)})
a <- commandArgs(TRUE); options(hyprcoloc_fast.program = a[1]); source(a[2]); out <- a[3]
cpu <- function(t) sum(t[c("user.self", "sys.self", "user.child", "sys.child")], na.rm = TRUE)
rows <- list()
for (pre in a[-(1:3)]) {
  b <- fread(paste0(pre, ".betas.tsv"), sep = "\t"); s <- fread(paste0(pre, ".ses.tsv"), sep = "\t")
  B <- unname(as.matrix(b[, -1])); S <- unname(as.matrix(s[, -1])); tn <- names(b)[-1]; snp <- b[[1]]
  args <- list(B, S, trait.names = tn, snp.id = snp)
  if (file.exists(paste0(pre, ".cor.tsv"))) args$trait.cor <- unname(as.matrix(fread(paste0(pre, ".cor.tsv"), sep = "\t")))
  set.seed(1); t0 <- system.time(r0 <- do.call(hyprcoloc, args))
  set.seed(1); t1 <- system.time(r1 <- do.call(hyprcoloc_fast, c(args, list(exact = TRUE))))
  t2 <- system.time(r2 <- do.call(hyprcoloc_fast, args))
  rows[[pre]] <- data.frame(region = basename(pre), variants = nrow(B), traits = ncol(B), correlated = !is.null(args$trait.cor),
    hyprcoloc_cpu_s = cpu(t0), hyprcoloc_wall_s = t0[["elapsed"]], exact_cpu_s = cpu(t1), exact_wall_s = t1[["elapsed"]], default_cpu_s = cpu(t2), default_wall_s = t2[["elapsed"]],
    exact_identical = identical(r0, r1), default_same_table = isTRUE(all.equal(r0$results, r2$results)))
}
fwrite(rbindlist(rows), out, sep = "\t")
