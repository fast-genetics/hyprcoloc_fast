# Example

`betas.tsv` and `ses.tsv` are the data set that the R package hyprcoloc ships
(`hyprcoloc::test.betas`, `hyprcoloc::test.ses`: 1,062 variants, 10 simulated traits), written
with six significant digits. The calls below are those of the package's vignette, and
`expected/` holds what they write: with `--exact`, what hyprcoloc 0.0.2 returns on these
tables.

```bash
cd examples
# the three clusters of the vignette: T1 to T5, T6 to T8, T9 and T10
hyprcoloc_fast run --betas betas.tsv --ses ses.tsv --exact --snpscores --cred-sets 0.95 --out out/default
# two binary traits
hyprcoloc_fast run --betas betas.tsv --ses ses.tsv --exact --binary T1,T2 --out out/binary
# two of the traits
hyprcoloc_fast run --betas betas.tsv --ses ses.tsv --exact --traits T1,T2 --out out/subset
# the similarity matrix of sensitivity.plot()
hyprcoloc_fast sensitivity --betas betas.tsv --ses ses.tsv --exact --out out/sens
diff -r out expected && echo "as expected"
```

`mkdir out` first. Without `--exact` the tables of results, the similarity matrix and the
variants of the credible sets are the same here; the scores of the variants differ from the
original's in their last digits (by less than 1e-12 of their value), because the default mode
computes the sums over variants another way. None of these calls meets a correction of the
default mode: every row of the result is a cluster, which the original's `cred.sets()` handles.

The same from R:

```r
source("../r/hyprcoloc_fast.R")
b <- as.matrix(read.delim("betas.tsv", row.names = 1)); s <- as.matrix(read.delim("ses.tsv", row.names = 1))
res <- hyprcoloc_fast(b, s, trait.names = colnames(b), snp.id = rownames(b), exact = TRUE)
res$results
```
