# Notes on hyprcoloc 0.0.2

What was learned about the original while porting it: what a result rests on, its errors (each
corrected in the default mode and reproduced by `--exact`), and behaviour that looks odd and is
reproduced in both modes. Line numbers are those of `R/hyprcoloc.R` at commit `0348bbd`.

## What can run

`hyprcoloc()` sets `n.cvs <- 1`, `test.2 <- F`, `sentinel <- 0`, `epsilon <- 0`,
`window.size <- dim(effect.est)[1]`, `cor.adj.priors <- F` and `branch.jump <- F` itself; they
are not arguments. So the code for two causal variants (`regional2`, `align12`, `align2`,
`align.ABF.2`), the window around a sentinel variant and the random perturbation of the prior
(`runif`) cannot run: about half of the source. hyprcoloc_fast holds the half that can.

Three paths are left, and each rests on something else:

| Path | When | Where the numbers are computed |
|---|---|---|
| "rapid" | the traits are treated as independent (no `trait.cor`, or `ind.traits = TRUE`) and `reg.steps = 1`: the defaults | R: `log`, `exp`, `rowSums`, `colSums` (long double), `which.max` |
| independent, other steps | independent traits and `reg.steps` not 1, or `sensitivity = TRUE` | `regional1ind` in C++ (Eigen: a product and a dot product per variant, Eigen's vector `exp`), sums over sets of traits in 120-bit numbers (Rmpfr); the alignment still by `rapid.align` in R |
| correlated | `trait.cor` has a non-zero entry below the diagonal and `ind.traits` is not set | `regional1` and `align1` in C++ (Eigen: two Cholesky factorisations, two triangular solves and four matrix products per variant, and per ordered pair of variants in the alignment), sums in 120-bit numbers, and `sample()` for the order in which traits are left out |

## What a result rests on

* **Eigen 3.3.9, compiled without `-march`.** RcppEigen compiles with R's flags, which on
  x86-64 means SSE2 and no fused multiply-add. A sum of a contiguous vector is then taken in
  two running pairs (`v.sum()`, `a.dot(b)`), a sum over a row of a matrix one coefficient
  after the other, `x.array().exp()` is Eigen's own exponential (Cephes) for the pairs and
  the C library's for a last odd coefficient, a product of two matrices is computed one way
  below a total size of 20 and another above, and the kernel behind the Cholesky
  factorisation treats the coefficients before and after a 16-byte boundary differently from
  those between. All of this is in `fast_core`'s `fast_eigen::v339`, checked against Eigen
  itself.
* **RcppEigen 0.3.3.9.4.** hyprcoloc 0.0.2 does not compile with RcppEigen 0.3.4.0.0 or newer
  (Eigen 3.4): `src/align2.cpp` indexes matrices with doubles
  ([jrs95/hyprcoloc#35](https://github.com/jrs95/hyprcoloc/issues/35)). The original is
  therefore pinned with the last RcppEigen that has Eigen 3.3
  (`container/original/hyprcoloc_original.def`).
* **More than 120 correlated traits: no single answer.** Eigen cuts the triangular solve
  with a matrix into blocks of rows whose size it takes from the first-level cache of the
  processor it runs on (120 rows with 32 KB, 184 with 48 KB), and the sums are split at the
  blocks. Up to 120 traits every x86-64 processor gives the same bits; above, two machines
  can differ in the last digits. `--exact` stops there with a message. The default mode
  solves in one block.
* **120-bit numbers.** The Bayes factors are summed as `mpfr(x, 120)` because `exp()` of
  their logarithms leaves the range of a double. MPFR rounds every operation correctly, so
  the result of each is one number; `fast_mpfr` computes it and is checked against Rmpfr.
  Rmpfr hands a double that is a whole number to MPFR as an integer.
* **R's generator.** `align.ABF.1` takes the traits in the order `sample(c(1:m))`. The order
  decides how a 120-bit sum is rounded, and which of two equal sums is kept: the comparison
  is strict, so the first equal maximum in the sampled order stays. That is not confined to
  the last bits: where two traits tie, the seed can change the cluster itself. Three traits,
  v1 = (0.14, 0.10, 0.12) and v2 = (0.10, 0.14, 0.12), every SE 0.021, every trait
  correlation 0.003, LD 0.1: `--exact --seed 1` gives T2, T3 with candidate v2, `--exact
  --seed 5` T1, T3 with v1, and the default mode (which draws no order) T2, T3 with v2 for
  any seed. The call also consumes random numbers, and R's generator is left in another
  state.
* **`round(x, 4)`** of R 4.0.0 and later for the three probabilities of the result.
* **A p-value stored as 0:** the package reads no p-value. It takes effects and standard
  errors, and Z is their quotient. A column of p-values in a table changes nothing (tested).

## What is reported to hyprcoloc's maintainers

Checked on 14 December 2026: the head of jrs95/hyprcoloc is `0348bbd` (8 April 2024), the
commit pinned here, so every line quoted below is the current code. The 32 issues of the
repository were read by title; none names an error of this page (the one about RcppEigen,
#35, is cited above and is not an error of a result).

| Error | Mark |
|---|---|
| `sensitivity = TRUE` stops unless the traits are correlated | reported: <https://github.com/jrs95/hyprcoloc/issues/36> |
| `cred.sets()` | reported: <https://github.com/jrs95/hyprcoloc/issues/37> |
| A trait left alone stops the call | not reported: a stop |
| One trait, or one variant | not reported: a stop on degenerate input |

The rule is in the port-tool skill (`references/UPSTREAM_REPORT.md`). Both reports were filed
on 15 December 2026, from a maintainer's account, after the maintainer approved each.
`cred.sets()` also stops when no trait is in a cluster (the result then has no scores); the
report names this too.

## Errors, corrected in the default mode

### `sensitivity = TRUE` stops unless the traits are correlated

With independent traits and `reg.steps = 1` the list of pairs of variants `snps.clc` is never
made (line 1171: only `if (rapid == F)`), and the sensitivity branch passes it on (line 1342):
`Error: object 'snps.clc' not found`. The defaults of `hyprcoloc()` are exactly this case.

**Default mode:** the two regional probabilities are computed as the branch computes them
when it runs (`regional.ABF` with `sense.1` and `sense.2` steps).

**Upstream:** reported: <https://github.com/jrs95/hyprcoloc/issues/36> (15 December 2026).
A documented argument that stops on every call with the default
settings of the other arguments (rule 2). No issue of jrs95/hyprcoloc names it (checked 14
December 2026); the lines are unchanged at the head of the default branch.

### Independent traits with another number of regional steps: a trait left alone stops the call

For independent traits the alignment is `rapid.align`, which returns a list without `NaNs`.
When the alignment step leaves fewer than two traits, lines 1267 and 1286 add
`reg.res$NaNs + align.res$NaNs`, which has length zero:
`Error: replacement has 0 rows, data has 1`. It needs `reg.steps` other than 1 (or a call that
is not "rapid" for another reason) and a cluster that the alignment dissolves.

**Default mode:** the count of the regional step alone, as on the other paths.

**Upstream:** not reported: a stop on some inputs, with R's message; no wrong number is
returned, and `sensitivity` stops earlier on the same path in most calls that reach it.

### `cred.sets()` stops unless every row is a cluster, and when nothing is trimmed

`cred.sets(res)` walks over the rows of the result whose `traits` is not NA (line 155). A
row of a dropped trait has `traits = "None"`, which is not NA, and there are no scores for
it: `Error: subscript out of bounds` (or `invalid argument to unary operator` when a later
cluster exists). In the bundled key the function stops on 30 of 38 calls. Where it runs:

* line 164 removes the scores below `(1 - value) / n` with `snp.scores[-tmp.rmv]`; when no
  score is below, `tmp.rmv` is empty and R's `x[-integer(0)]` is empty, so every score is
  dropped and the next line stops (`'x' must be an array of at least two dimensions`);
* for a result without branch and bound the scores are one vector, and `res[[2]][[i]]` takes
  its first number as "the scores".

**Default mode:** one set per cluster, from that cluster's scores: the shortest head of the
scores in decreasing order whose sum reaches `value` (all of them if it does not). Rows
without a cluster have no set. Without branch and bound there is one set, from the vector.

**Upstream:** reported: <https://github.com/jrs95/hyprcoloc/issues/37> (15 December 2026).
Without branch and bound the function returns one number as the
credible set, without a stop or a warning (rule 1); with it the function stops in most calls
(30 of the 38 of the key). One report holds both. No issue of jrs95/hyprcoloc names it
(checked 14 December 2026).

### One trait, or one variant

R drops a matrix with one row or one column to a vector, and the first use of its
dimensions stops the call with `argument is of length zero`, `argument of length 0` or
`incorrect number of dimensions`, depending on the path.

**Default mode:** the call still stops, with a message that says what is missing.

**Upstream:** not reported: a stop on input that has nothing to colocalise.

## Odd, reproduced in both modes

* **`trait.subset` must be an integer vector or names.** `trait.subset = c(1, 2)` is a
  double vector in R and stops with `trait.subset must be character or intger valued`;
  `c(1L, 2L)` works. Names need `trait.names` to be given.
* **A character `trait.subset` is matched without regard to case, and the traits keep the
  order of `trait.names`**, not of the subset.
* **The warning about `bb.selection = "reg.only"`** compares the option before it is put in
  lower case: `"Reg.only"` runs the same and does not warn.
* **`posterior_explained_by_snp` is computed from rounded input only on the "rapid" path.**
  Elsewhere it is `exp()` of a difference of two logarithms.
* **The regional probability of a dropped trait** is reported as it was when the trait was
  dropped, to four decimals, and can read `0` or `1e-04`.
* **`ind.traits` is FALSE by default but independent traits are detected** from `trait.cor`:
  a matrix whose entries below the diagonal are all zero turns it on.
* **`sensitivity.plot()` treats the traits as independent** (`ind.traits = TRUE` by default
  there), whatever `trait.cor` holds, unless told otherwise.
* **`ld.matrix`, `trait.cor` and `sample.overlap` are taken by position.** The R code indexes them
  with the integers of the traits and variants (`samp.reduc()`: `trait.cor[trts, trts]`,
  `ld.matrix[row.col, row.col]`) and never reads their `dimnames`. A matrix whose names are in
  another order than the effects therefore gives another result without a word. The text
  files of this tool carry names, so since 0.1.2 they are checked (`read_square` in `src/cli.rs`):
  the default mode puts a matrix with the same names in another order in the order of the
  effects, with a `Note:`; `--exact` stops; names that are not the traits' or variants' stop the
  default mode. Names that only number the rows (1..n, 0..n-1, V1..Vn, X1..Xn, the defaults of R and
  pandas) are placeholders and are read by position in both modes. Results of inputs that were in order do not change.
* **Printed, not warned:** the note of a sensitivity run and "Results include NAs" are
  written with `print()`.

## Speed-ups of the default mode that leave the original's path

Each computes the same quantity by other operations, so last digits differ; each is a field
of `Changes` in `src/hypr.rs` that `--exact` turns off. On the public campaign the table of
results (clusters, probabilities rounded to four digits as the original reports them,
candidate variants, dropped traits) was the same in all 8,772 regions that both modes ran
(rerun with v0.1.4), and so were the scores of the variants (v0.1.3: within 2e-12 of their
value; docs/VALIDATION.md). In a benchmark of 464 further regions (400 European, 64 African
ancestry) v0.1.4's default mode wrote the exact mode's files byte for byte; v0.1.3's differed
in two of them, from the reading of the tables (see "What reading the tables rests on").

* **Independent traits: the sums over variants** (`rapid_fast`). At every step of the search
  the original takes, for every trait of the current set, two sums over the variants of
  `exp()` of a difference. The default mode computes `exp()` of each variant's sum once per
  step and multiplies it with a factor per variant and trait that is computed once per
  region; the sums over traits of a step are those of the step before less the trait that
  was dropped.

  **Since v0.1.4 (independent traits) the faster sums only steer the search, and only where
  they clear a coarse margin.** What the program writes, from the code that writes it:

  | Output | Decided by |
  |---|---|
  | `traits`, `iteration`, `dropped_trait`, the number of rows | the search: `which.max` of the regional sums and of the alignment sums (the trait dropped), each probability against its threshold (`reg.thresh`, `align.thresh`) |
  | `posterior_prob`, `regional_prob` (rounded to four digits) | the probabilities of the row's traits |
  | `candidate_snp`, `posterior_explained_by_snp` (rounded) | `which.max` over the variants of the row sums, and the score of that variant |
  | `--snpscores`, `--cred-sets` | the scores of the variants; a credible set orders them and cuts their cumulative sum at the level |
  | a stop (for example `missing value where TRUE/FALSE needed`) | a probability that is missing (`NaN`) where a threshold is compared, from an overflow or a `0 * Inf` |

  Everything in the last four rows is made again, for each row, with the original's
  arithmetic from the traits of the row's last calls, so the faster sums never reach a
  reported number, a candidate, a score or a credible set (the credible sets are made from
  those scores by the corrected rule of `cred.sets()` described above, which differs from
  the original by design). The search keeps a fast call's
  decisions only where (`keep_fast` in `src/hypr.rs`) the trait `which.max` names is ahead of
  every other by a relative 1e-6, the probability is further than a relative 1e-6 from its
  threshold, and the range guards hold: the priors of the call are finite and between 1e-300
  and 1e300; the term added to the denominator after `sum.exp.chi` is finite and below 1e300,
  and the probability and `sum.exp.chi` are finite; for the regional call the argument of
  `exp(-sum.labf[clc.max] - log(prior.all))` is below 700; every regional or alignment sum
  of a trait is finite, not negative and at most 1e300 (a sum may be zero or tiny), the
  largest of them (the one `which.max` names) is at least 1e-300, and the largest factor of
  each trait is finite and at most 1e300; the worst-case rounding of the row sums is below
  1e-8; there are at most a million variants; and, where some `exp(chi)` underflowed, q times
  the smallest normal double times the largest factor of any trait is below 1e-9 of the
  total of the sums. Other quantities are not range-checked (a probability may be as small
  as 1e-302, for example); they reach no decision that the margin does not cover, and what is
  reported is made again in any case. Otherwise the call is made again with the original's arithmetic throughout,
  row sums in long double included. The margin is deliberately coarse: on the public
  campaign, with a draft that still reported the fast scores, the largest relative difference
  between a fast and an original score was 1.8e-12,
  and the guards keep even the worst-case bound (a few times 1e-8) far below 1e-6. With two
  traits or fewer the original's arithmetic is always used (their two alignment sums are
  equal but for rounding), and so are the paths without branch and bound (one call per
  region) and the regional calls with more than one regional step. On the public campaign
  (`HYPRCOLOC_FAST_STATS=1`, which counts the search calls that tried the faster sums and
  those of them that were rejected; the recomputation of every row's reported values is not
  counted) 395 of 667,286 fast calls (0.06 %) were made again, and 4 of
  12,397 on 64 regions of African ancestry; 6,083 of 13,499,230 (0.05 %) on the 400 European
  benchmark regions.

  In v0.1.4's drafts six small constructed cases (`tests/ties.rs`) gave another table, score
  or stop than the exact mode: the row sums of two traits (double against extended
  precision), the regional sums of two traits, the alignment sums of three, a posterior of
  two regional steps at a rounding boundary, a credible set decided by a score at its
  cut-off, and an alignment sum at the overflow boundary where the original stops.

  **Correlated traits are not covered.** Their shortcuts (`align_fast` and `order` below) are
  not checked against the original's arithmetic, and can change clusters and candidates. For
  example, the third constructed case of `tests/ties.rs` with a trait correlation of 0.003
  between every pair of traits, no LD matrix and `--seed 1`: the default mode reports the
  cluster T2, T3 with candidate v3, `--exact` (and the default with `align_fast` turned off)
  T1, T3 with candidate v1. The campaign's correlated sets agreed, but that is an empirical
  result, not a guarantee.
* **The candidate variant among equals.** Two variants in perfect LD with the same statistics
  have the same sum in the original, and `which.max` names the first. Where the largest sum
  of the default mode has another within 1e-9 of it, the sums of those variants are taken as
  the original takes them, so that the same variant is named (23 regions of the campaign's
  `pairs` set named another one before this was added).
* **Correlated traits without an LD matrix** (`align_fast`). `align1` computes, for every
  ordered pair of variants (i, j), the exponent of a Bayes factor in which all traits but one
  are taken at variant i and the remaining trait at variant j. Without LD between the
  variants the remaining trait is independent of the others in the pair's matrix, and the
  exponent is a term of i plus a term of j. The default mode computes the two lists and the
  sum over the pairs from them (for each i, the sum over the other variants j as the sum
  over all j less the term of i, and for the variant with the largest term directly; a
  product of the two full sums less the diagonal loses every digit when one variant is the
  strongest for all traits). The exact mode uses the same structure and keeps the bits: see
  the README, "How it is fast".
* **Correlated traits with an LD matrix** (`pair_fast`). The exponent of a pair is
  `-0.5 log(det(S + W S W) / det(S)) + 0.5 (z S^-1 z' - z (S + W S W)^-1 z')`, where S is the
  traits' correlation matrix with, in the row and column of the remaining trait, its
  correlations times the LD of the two variants. (The original's matrix
  `0.5 (S + W S W)^-1 (W S W) S^-1` is `0.5 (S^-1 - (S + W S W)^-1)`.) Only that last row
  changes with j, so the Cholesky factors of the leading blocks are made once per variant i,
  and the last row of each factor, the two determinants and the two quadratic forms follow
  from a few dot products per variant and a handful of operations per pair. The original
  factorises two matrices and multiplies four per pair. If a matrix is not positive definite
  or a number is not finite, the original's route is taken for that call.
* **The order of the traits in the alignment** is 1, 2, ..., not drawn (`order`): the result
  does not depend on a seed. In all 1,600 correlated regions of the campaign the table of
  results was that of the exact mode with seed 1.

## What reading the tables rests on

hyprcoloc takes matrices; a pipeline in R reads them, usually with `data.table::fread`.
`fread` does not always return the double nearest to a decimal number (0.111061 becomes
`0x1.c6e7e62dc6e2ap-4`, its neighbour), and its versions differ in which numbers (1.14.10
and 1.18.6.1 do not agree on every number of the campaign's tables). hyprcoloc_fast reads a
number as data.table 1.18.6.1 does in its conversion of regular decimal numbers (the version
pinned in `container/original/`; other text, such as `NA`, `Inf` or hexadecimal numbers, is
read by the program's own reader), in both modes, so that it starts from the bits such a pipeline starts from. From R, `hyprcoloc_fast()`
passes the matrices in binary, and no matrix entry is read from text.

Up to v0.1.3 only `--exact` read numbers so, and the default mode took the nearest double.
That reaches more than the last digits of scores: when two traits are left and the alignment
step does not put them in one cluster, the trait that is dropped is the one with the larger
of two alignment sums that are mathematically equal, and the last bit of an input can decide
which is larger. In a benchmark of 400 regions of public GWAS and eQTL summary statistics (v0.1.3), two
regions (99 and 86 traits) had a step without a cluster whose dropped trait differed between the
modes; the remaining steps then grouped the traits differently (in one of the two regions, two
of the exact mode's eight clusters were not found). At the deciding step of the first region
the exact mode's two sums were equal to the last bit (1067.3847963875357 for both, and
`which.max` takes the first), while the default mode's differed by one part in 2e15; in the
second it was the other way round (1344.6917923822646 against 1344.6917923822643 in the exact
mode, equal in the default mode). The default mode's other changes were not the cause: given
the numbers as fread reads them, v0.1.3's default mode wrote the exact mode's table in
both regions, byte for byte. `tests/ties.rs` holds 41 variants of two traits of the first
region (public eQTL Catalogue data, renamed) on which v0.1.3's two modes drop different traits.
