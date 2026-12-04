# The public campaign as someone does it in R with the original: read the prepared tables with
# data.table, make the matrices of each region, call hyprcoloc(), and write every result with
# all of its bits. One R session for all regions.
#   Rscript stock_pipeline.R long   TABLE.tsv.gz OUT.tsv [TRAITCOR.tsv] [extra]
#   Rscript stock_pipeline.R files  REGIONS.tsv  OUT.tsv TRAITCOR.tsv [extra]
# long:  a table region, snp, trait, beta, se; a region is run on the variants that all of its
#        traits have, traits and variants in the order of their first row.
# files: a list region, betas, ses, ld (paths relative to the list); set.seed(1) before each call.
# extra: `steps2` (reg.steps = 2), `nobb` (bb.alg = FALSE), `scores` (snpscores = TRUE: the scores
#        of the variants go to OUT.snpscores.tsv).
# OUT.tsv: region, n_traits, n_variants and the columns of the result; a number in C's
# hexadecimal notation. A region the original stops on has one row with its error.
suppressMessages({library(hyprcoloc); library(data.table)})
a <- commandArgs(TRUE); mode <- a[1]; inp <- a[2]; out <- a[3]
tc_file <- if (length(a) > 3 && !a[4] %in% c("steps2", "nobb", "scores")) a[4] else NULL
extra <- intersect(a, c("steps2", "nobb", "scores"))
TC <- if (!is.null(tc_file)) { x <- as.matrix(fread(tc_file, sep = "\t", header = TRUE)); rownames(x) <- colnames(x); x } else NULL
hex <- function(x) ifelse(is.na(x) & !is.nan(x), "NA", sprintf("%a", x))
cols <- if ("nobb" %in% extra) c("traits", "posterior_prob", "regional_prob", "candidate_snp", "posterior_explained_by_snp") else
  c("iteration", "traits", "posterior_prob", "regional_prob", "candidate_snp", "posterior_explained_by_snp", "dropped_trait")
con <- file(out, "w"); writeLines(paste(c("region", "n_traits", "n_variants", cols), collapse = "\t"), con)
sc <- if ("scores" %in% extra) { f <- file(sub("\\.tsv$", ".snpscores.tsv", out), "w"); writeLines("region\titeration\tsnp\tscore", f); f } else NULL
one <- function(region, B, S, snp, traits, ld = NULL) {
  args <- list(B, S, trait.names = traits, snp.id = snp)
  if (!is.null(TC)) args$trait.cor <- unname(TC[traits, traits])
  if (!is.null(ld)) args$ld.matrix <- ld
  if ("steps2" %in% extra) args$reg.steps <- 2
  if ("nobb" %in% extra) args$bb.alg <- FALSE
  if ("scores" %in% extra) args$snpscores <- TRUE
  res <- tryCatch(suppressWarnings(do.call(hyprcoloc, args)), error = function(e) conditionMessage(e))
  if (is.character(res)) { writeLines(paste(region, length(traits), length(snp), paste("Error:", gsub("\n", " ", res)), sep = "\t"), con); return(invisible()) }
  d <- res$results
  txt <- lapply(cols, function(n) { v <- d[[n]]; if (is.null(v)) rep("NA", nrow(d)) else if (is.double(v)) hex(v) else ifelse(is.na(v), "NA", as.character(v)) })
  if (nrow(d)) writeLines(paste(region, length(traits), length(snp), do.call(paste, c(txt, sep = "\t")), sep = "\t"), con)
  if (!is.null(sc) && !is.null(res$snpscores)) {
    s <- res$snpscores
    if (is.list(s)) { for (k in seq_along(s)) if (!is.null(s[[k]])) writeLines(paste(region, k, snp, hex(s[[k]]), sep = "\t"), sc) }
    else writeLines(paste(region, "NA", snp, hex(s), sep = "\t"), sc)
  }
}
if (mode == "long") {
  d <- fread(inp, sep = "\t", header = TRUE, colClasses = list(character = c("region", "snp", "trait")), showProgress = FALSE)
  d <- d[!is.na(beta) & !is.na(se)]
  regions <- unique(d$region)
  idx <- split(seq_len(nrow(d)), factor(d$region, levels = regions))
  for (r in regions) {
    x <- d[idx[[r]]]
    traits <- unique(x$trait); snp <- unique(x$snp)
    B <- matrix(NA_real_, length(snp), length(traits)); S <- B
    ij <- cbind(match(x$snp, snp), match(x$trait, traits))
    B[ij] <- x$beta; S[ij] <- x$se
    ok <- stats::complete.cases(B) & stats::complete.cases(S)
    B <- B[ok, , drop = FALSE]; S <- S[ok, , drop = FALSE]; snp <- snp[ok]
    if (length(traits) < 2 || length(snp) < 2) next
    one(r, B, S, snp, traits)
  }
} else {
  L <- fread(inp, sep = "\t", header = TRUE); dir <- dirname(inp)
  rd <- function(f) fread(file.path(dir, f), sep = "\t", header = TRUE, showProgress = FALSE)
  for (i in seq_len(nrow(L))) {
    b <- rd(L$betas[i]); s <- rd(L$ses[i])
    traits <- names(b)[-1]
    ld <- if (!is.null(L$ld) && !is.na(L$ld[i]) && nzchar(L$ld[i])) unname(as.matrix(rd(L$ld[i]))) else NULL
    set.seed(1)
    one(L$region[i], unname(as.matrix(b[, -1])), unname(as.matrix(s[, -1])), b[[1]], traits, ld)
  }
}
close(con); if (!is.null(sc)) close(sc)
