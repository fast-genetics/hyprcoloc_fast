# A synthetic region for the scaling benchmark: Q variants, m traits. Independent traits: the
# first half of the traits in two clusters with a shared causal variant each, the others
# without one. Correlated traits: all in one cluster.
#   Rscript scale_gen.R Q M KIND PREFIX      KIND: ind (independent traits), cor (traits correlated by 0.3)
# Writes PREFIX.betas.tsv, PREFIX.ses.tsv, PREFIX.ld.tsv and, for cor, PREFIX.cor.tsv.
a <- commandArgs(TRUE); Q <- as.integer(a[1]); m <- as.integer(a[2]); kind <- a[3]; pre <- a[4]
set.seed(1000 * m + Q)
maf <- runif(Q, 0.02, 0.5); N <- round(runif(m, 3000, 60000))
# LD in blocks of 50 variants, 0.9 between neighbours inside a block
blk <- (seq_len(Q) - 1) %/% 50
ld <- 0.9^abs(outer(seq_len(Q), seq_len(Q), "-")) * outer(blk, blk, "==")
tc <- if (kind == "cor") { x <- matrix(0.3, m, m); diag(x) <- 1; x } else NULL
E <- matrix(rnorm(Q * m), Q, m); if (!is.null(tc)) E <- E %*% chol(tc)
Z <- E
for (b in unique(blk)) { i <- which(blk == b); Z[i, ] <- t(chol(ld[i, i] + diag(1e-10, length(i)))) %*% E[i, ] }
h <- max(2, m %/% 2); cl <- list(seq_len(h %/% 2 + h %% 2), (h %/% 2 + h %% 2 + 1):h); cl <- cl[vapply(cl, function(x) length(x) > 1 && max(x) <= m && x[1] <= x[length(x)], TRUE)]
# correlated traits: all share one causal variant, so that the search goes through the
# alignment of every pair of variants, which is where the time of that path is
if (kind == "cor") cl <- list(seq_len(m))
for (x in cl) { s <- sample.int(Q, 1); for (k in x) Z[, k] <- Z[, k] + 8 * ld[, s] }
se <- sapply(seq_len(m), function(k) 1 / sqrt(2 * N[k] * maf * (1 - maf)))
wr <- function(x, f, names) { d <- as.data.frame(x); colnames(d) <- names; data.table::fwrite(d, f, sep = "\t", quote = FALSE) }
tn <- paste0("T", seq_len(m)); snp <- paste0("rs", seq_len(Q))
wr(cbind(snp = snp, as.data.frame(signif(Z * se, 6))), paste0(pre, ".betas.tsv"), c("snp", tn))
wr(cbind(snp = snp, as.data.frame(signif(se, 6))), paste0(pre, ".ses.tsv"), c("snp", tn))
wr(signif(ld, 6), paste0(pre, ".ld.tsv"), snp)
if (!is.null(tc)) wr(signif(tc, 6), paste0(pre, ".cor.tsv"), tn)
