# One call of the original on a region written by scale_gen.R, as a whole run: read the tables,
# call hyprcoloc(), write the result.
#   Rscript scale_orig.R PREFIX OUT.tsv [cor] [ld]
suppressMessages({library(hyprcoloc); library(data.table)})
a <- commandArgs(TRUE); pre <- a[1]
b <- fread(paste0(pre, ".betas.tsv"), sep = "\t"); s <- fread(paste0(pre, ".ses.tsv"), sep = "\t")
args <- list(unname(as.matrix(b[, -1])), unname(as.matrix(s[, -1])), trait.names = names(b)[-1], snp.id = b[[1]])
if ("cor" %in% a) args$trait.cor <- unname(as.matrix(fread(paste0(pre, ".cor.tsv"), sep = "\t")))
if ("ld" %in% a) args$ld.matrix <- unname(as.matrix(fread(paste0(pre, ".ld.tsv"), sep = "\t")))
set.seed(1)
res <- do.call(hyprcoloc, args)
d <- res$results; for (n in names(d)) if (is.double(d[[n]])) d[[n]] <- ifelse(is.na(d[[n]]), "NA", sprintf("%a", d[[n]]))
fwrite(d, a[2], sep = "\t", quote = FALSE, na = "NA")
