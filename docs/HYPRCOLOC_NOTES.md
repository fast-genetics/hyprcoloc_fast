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
  decides which of two equal sums is kept and how a 120-bit sum is rounded, so it can only
  move a result in its last bits, far below the four decimals that are reported; but the
  call consumes random numbers, and R's generator is left in another state.
* **`round(x, 4)`** of R 4.0.0 and later for the three probabilities of the result.
* **A p-value stored as 0:** the package reads no p-value. It takes effects and standard
  errors, and Z is their quotient. A column of p-values in a table changes nothing (tested).

## Errors, corrected in the default mode

### `sensitivity = TRUE` stops unless the traits are correlated

With independent traits and `reg.steps = 1` the list of pairs of variants `snps.clc` is never
made (line 1161: only `if (rapid == F)`), and the sensitivity branch passes it on (line 1343):
`Error: object 'snps.clc' not found`. The defaults of `hyprcoloc()` are exactly this case.

**Default mode:** the two regional probabilities are computed as the branch computes them
when it runs (`regional.ABF` with `sense.1` and `sense.2` steps).

### Independent traits with another number of regional steps: a trait left alone stops the call

For independent traits the alignment is `rapid.align`, which returns a list without `NaNs`.
When the alignment step leaves fewer than two traits, line 1263 adds
`reg.res$NaNs + align.res$NaNs`, which has length zero:
`Error: replacement has 0 rows, data has 1`. It needs `reg.steps` other than 1 (or a call that
is not "rapid" for another reason) and a cluster that the alignment dissolves.

**Default mode:** the count of the regional step alone, as on the other paths.

### `cred.sets()` stops unless every row is a cluster, and when nothing is trimmed

`cred.sets(res)` walks over the rows of the result whose `traits` is not NA (line 155). A
row of a dropped trait has `traits = "None"`, which is not NA, and there are no scores for
it: `Error: subscript out of bounds` (or `invalid argument to unary operator` when a later
cluster exists). In the bundled key the function stops on 30 of 38 calls. Where it runs:

* line 162 removes the scores below `(1 - value) / n` with `snp.scores[-tmp.rmv]`; when no
  score is below, `tmp.rmv` is empty and R's `x[-integer(0)]` is empty, so every score is
  dropped and the next line stops (`'x' must be an array of at least two dimensions`);
* for a result without branch and bound the scores are one vector, and `res[[2]][[i]]` takes
  its first number as "the scores".

**Default mode:** one set per cluster, from that cluster's scores: the shortest head of the
scores in decreasing order whose sum reaches `value` (all of them if it does not). Rows
without a cluster have no set. Without branch and bound there is one set, from the vector.

### One trait, or one variant

R drops a matrix with one row or one column to a vector, and the first use of its
dimensions stops the call with `argument is of length zero`, `argument of length 0` or
`incorrect number of dimensions`, depending on the path.

**Default mode:** the call still stops, with a message that says what is missing.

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
* **Printed, not warned:** the note of a sensitivity run and "Results include NAs" are
  written with `print()`.

## Speed-ups of the default mode that leave the original's path

* **The alignment sum of correlated traits without an LD matrix.** `align1` computes, for
  every ordered pair of variants (i, j), the exponent of a Bayes factor in which all traits
  but one are taken at variant i and the remaining trait at variant j. Without LD between
  the variants (`ld.matrix` not given) the remaining trait is independent of the others in
  that matrix, and the exponent is a term of i plus a term of j. The default mode computes
  the two lists and the sum over pairs from them: as many Cholesky factorisations as there
  are variants, where the original makes as many as there are pairs. Same sum, other last
  digits; on the bundled key and the public campaign no reported number changed.
* **The order of the traits in the alignment** is 1, 2, ..., not drawn: the result does not
  depend on a seed.
