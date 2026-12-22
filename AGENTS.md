# hyprcoloc_fast (notes for people, scripts and AI agents)

hyprcoloc_fast computes what the R package hyprcoloc 0.0.2 computes (colocalisation of many
traits in a region from summary statistics: which traits share a causal variant) and gives the
same numbers. Part 1 is how to use it, part 2 how to work on this repository.

# Part 1: using the tool

## What of the original is here, and what is not

hyprcoloc_fast covers nearly all of the R package hyprcoloc 0.0.2.

| Here | As |
|---|---|
| `hyprcoloc()` with every argument | `run`, `batch`, `hyprcoloc_fast()` in R |
| `cred.sets()` | `--cred-sets` |
| The matrix that `sensitivity.plot()` draws | `sensitivity` |

| Not here | Why |
|---|---|
| The picture of `sensitivity.plot()` | presentation; its matrix is written |
| Code for two causal variants | hyprcoloc 0.0.2 cannot reach it |

To have a part added, look first whether it is listed here, then propose it in an issue of
[fast-genetics/skills](https://github.com/fast-genetics/skills/issues) that names this tool: a part
of hyprcoloc is added to this tool, not made as a new one. The method is the
[`extend-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/extend-tool/SKILL.md).

## When to use it, and when hyprcoloc is fine

* **Many regions** (a table of regions, variants and traits): use `hyprcoloc_fast batch`.
  On public data: 5 to 75 times less CPU time than `fread` and `hyprcoloc()` in R.
* **One region with many traits** (tens to hundreds): `hyprcoloc_fast run`, or
  `hyprcoloc_fast()` from R. With 100 traits and 1,000 variants: 0.09 s against 1.3 s in R;
  with 800 traits, 5 s against 5 minutes.
* **Correlated traits** (`trait.cor` given): the original makes two matrix factorisations for
  every pair of variants and every trait; without an LD matrix the default mode makes them
  per variant, and with an LD matrix it makes one per variant and a few operations per pair:
  15 to 75 times less CPU time. `--exact` with an LD matrix gains little (1.4 to 1.7 times).
* **One small region with a few independent traits in an R session:** hyprcoloc itself takes
  milliseconds; calling the program from R is not faster there.
* **The original no longer installs** with a current RcppEigen (0.3.4.0.0 or newer); this is
  one file.
* Not here: the picture of `sensitivity.plot()` (its matrix is: `sensitivity`).

## Get it

```bash
curl -L -o hyprcoloc_fast https://github.com/fast-genetics/hyprcoloc_fast/releases/latest/download/hyprcoloc_fast-x86_64-linux
chmod +x hyprcoloc_fast && ./hyprcoloc_fast selftest     # Linux x86-64, glibc 2.17 or newer, nothing else needed
```

Other platforms (Linux arm64, macOS on Apple silicon, Windows x86-64): no binary is released.
Build from source, which needs a Rust toolchain, and run `selftest`:

```bash
git clone https://github.com/fast-genetics/hyprcoloc_fast && cd hyprcoloc_fast
cargo build --release && target/release/hyprcoloc_fast selftest
```

Containers: `ghcr.io/fast-genetics/hyprcoloc_fast:X.Y.Z` and
`hyprcoloc_fast-X.Y.Z-x86_64.sif` on the release page.

## The two modes

* **Default:** hyprcoloc's method, with its errors corrected (`sensitivity` runs for
  independent traits, `cred.sets` works when some traits are in no cluster, a trait left alone
  no longer stops a call) and two sums computed another way, which is where most of the speed
  comes from. For independent traits the table of results and the scores are the original's,
  and the credible sets are made from those scores subject to the documented corrections of
  `cred.sets()` (the faster sums only steer the search, inside a wide margin); for
  correlated traits the shortcuts can change clusters and candidates, and agreement is
  measured on the campaign, not guaranteed. No seed is needed. Numbers in text tables are read as `data.table::fread`
  reads them, in both modes (see "Rules for a change").
* **`--exact`:** what hyprcoloc 0.0.2 returns in R, bit for bit, its errors included. Use it
  to reproduce an existing analysis. With correlated traits give `--seed N` (the original
  draws the order of the traits with `sample()`); more than 120 correlated traits are refused
  (the original's own last digits depend on the processor there).

## `run`: one region

```bash
hyprcoloc_fast run --betas betas.tsv --ses ses.tsv --out region1
hyprcoloc_fast run --betas betas.tsv --ses ses.tsv --trait-cor cor.tsv --ld ld.tsv --snpscores --cred-sets 0.95 --out region1
```

* `betas.tsv`, `ses.tsv` (tab-separated, with a header): one row per variant, the first
  column its name, then one column per trait. Same variants in the same order in both, no
  missing value, no standard error of 0. Effects must be of the same allele in every trait
  (it matters when traits are correlated).
* Output: `PREFIX.results.tsv`, the data frame of `hyprcoloc()`: one row per step of the
  branch and bound search, with `traits` (a cluster of colocalised traits, or `None`),
  `posterior_prob`, `regional_prob`, `candidate_snp`, `posterior_explained_by_snp` and
  `dropped_trait`. Without `--out` it goes to standard output.
* Options and the arguments of `hyprcoloc()` they stand for:

  | Option | Argument |
  |---|---|
  | `--binary T1,T3` (or one 0 or 1 per trait) | `binary.outcomes` |
  | `--traits T1,T2`; `--trait-numbers 1,2` | `trait.subset` (names; integers) |
  | `--ld LD.tsv` (header naming the variants, one row per variant) | `ld.matrix` |
  | `--trait-cor C.tsv`, `--sample-overlap O.tsv` (header naming the traits) | `trait.cor`, `sample.overlap` |
  | `--no-bb` | `bb.alg = FALSE` |
  | `--bb-selection regional`, `align`, `reg.only` | `bb.selection` |
  | `--reg-steps N`, `--reg-thresh X`, `--align-thresh X` | `reg.steps`, `reg.thresh`, `align.thresh` |
  | `--prior-1 X`, `--prior-c X`, `--prior-12 X` | `prior.1`, `prior.c`, `prior.12` |
  | `--uniform-priors`, `--ind-traits` | `uniform.priors`, `ind.traits` |
  | `--sensitivity`, `--sense-1 N`, `--sense-2 M` | `sensitivity`, `sense.1`, `sense.2` |
  | `--snpscores` (also `PREFIX.snpscores.tsv`: a column per cluster) | `snpscores = TRUE` |
  | `--cred-sets 0.95` (also `PREFIX.credsets.tsv`: set, variant, score) | `cred.sets(res, 0.95)` |
  | `--seed N` | `set.seed(N)` before the call |
  | `--number-traits`, `--number-variants` | `trait.names`, `snp.id` not given |

* **Matrices are read by position, and their names are checked.** `hyprcoloc()` takes `ld.matrix`,
  `trait.cor` and `sample.overlap` by position and ignores any names they carry. Here the names
  in the header (and in a first column of row names, if there is one) are checked against the
  variants (`--ld`) or the traits (`--trait-cor`, `--sample-overlap`) of the two tables, in
  `run`, `sensitivity` and `batch --regions`. The same names in another order: the default mode
  puts the matrix in the order of the tables by name and prints a `Note:` line on standard
  error; `--exact` stops (it reads by position, like the original). Names that are not
  the traits' or variants': the default mode stops with an error naming the file; `--exact`
  reads by position. A matrix without names (the binary file the R function writes), one whose names only number
  the rows and columns (all 1..n, or 0..n-1, or V1..Vn, or X1..Xn: R's and pandas' defaults;
  read by position in both modes, no Note) and
  `--number-traits` / `--number-variants` are not checked. `batch --long` takes its trait
  matrices by name, the same way.
* Traits are treated as independent unless `--trait-cor` has a non-zero entry off the
  diagonal. With correlated traits and `--ld`, the cost grows with the square of the number of
  variants: keep regions to a few hundred variants.

## `sensitivity`: the matrix of `sensitivity.plot()`

```bash
hyprcoloc_fast sensitivity --betas betas.tsv --ses ses.tsv --out region1
hyprcoloc_fast sensitivity --betas betas.tsv --ses ses.tsv --reg-thresh 0.6,0.8 --align-thresh 0.6,0.8 --prior-c 0.02,0.005 --out region1
```

`PREFIX.similarity.tsv`: for every pair of traits, the share of the grid of thresholds and
priors in which the two are in one cluster. `--equal-thresholds` as in the original. As in
`sensitivity.plot()`, the traits are treated as independent unless `--traits-not-independent`.

## `batch`: many regions

```bash
hyprcoloc_fast batch --long regions.tsv.gz --out results.tsv --threads 8
hyprcoloc_fast batch --regions list.tsv --out results.tsv --trait-cor cor.tsv --threads 8
```

* `--long`: one table (plain or gzip) with the columns `region`, `snp`, `trait`, `beta`, `se`,
  the rows of a region together. The traits of a region are those with rows; its variants are
  those that every one of its traits has; both in the order of their first row. A region
  with fewer than two traits or `--min-variants` (2) variants is left out and named on
  standard error.
* `--regions`: a list with the columns `region`, `betas`, `ses` and optionally `ld` (paths,
  relative to the list), for regions with their own tables and LD matrices.
* The options of `run` hold for every region. `--trait-cor` and `--sample-overlap` name the
  traits in their header. With `--long`, each region takes its traits from them; with
  `--regions` each matrix is checked against the traits of the region's tables, and put in
  their order by name (see "Matrices are read by position" above); `--binary` takes names.
* Output: the rows of all regions, with the columns `region`, `n_traits`, `n_variants` in
  front. `--snpscores` adds `OUT.snpscores.tsv` (region, iteration, snp, score). A region the
  original stops on is reported on standard error (`REGION: Error: ...`), has no rows, and
  the run goes on. The output does not depend on `--threads`.

## From R

`source("r/hyprcoloc_fast.R")` gives `hyprcoloc_fast()`, which takes the arguments of
`hyprcoloc()` (and `exact`, `program`), calls the program and returns what `hyprcoloc()`
returns: with `exact = TRUE` the value is `identical()`, the warnings and printed lines are
the same, and R's random number generator is left as the original leaves it. The program is
found on the PATH or in `options(hyprcoloc_fast.program = ...)`. The matrices go to the program in binary, so no
number is read from text. One call costs a process start (about 10 ms): for a region with
20 independent traits `hyprcoloc()` itself is as fast.

## Exit status, warnings, errors

* 0: done. What hyprcoloc prints, and its warnings (`Warning: ...`), are on standard error.
* 1: hyprcoloc would have stopped; its message is printed as `Error: ...`. In `batch`: at
  least one region stopped.
* 2: the command line or a file is wrong.

## Do not

* Do not give effects of different alleles in different traits.
* Do not expect a p-value column to be read: no command reads a p-value, the method takes
  effects and standard errors. A table with p-values stored as 0 is no problem for that
  reason (`tests/pvalue.rs`).
* Do not give the standard errors as variances, or z scores as effects without standard
  errors of 1.
* Do not compare default-mode scores of variants with R bit for bit; use `--exact` for that.
* Do not use `--exact` to find out whether a result is right when the original stops: it
  stops the same way. The default mode has the corrections.

# Part 2: improving this repository

## Build and test

```bash
./build.sh                      # cargo build --release, then selftest
cargo test --release            # the bundled answer key (tests/golden): 773 calls, every bit; the two modes compared; the plain path
```

No R is needed for the tests. The key is rebuilt, inside the container of the original
(`container/original/hyprcoloc_original.def`), with
`Rscript validation/golden/make_golden.R tests/golden`; nothing in `tests/golden` is edited
by hand.

## Which file holds what

| File | Holds |
|---|---|
| `src/hypr.rs` | `hyprcoloc()`: the checks, the branch and bound loops, `regional.ABF`, `align.ABF.1`, the "rapid" functions, the C++ routines `regional1ind`, `regional1`, `align1`; `Changes`, the switches of the default mode |
| `src/cred.rs` | `cred.sets()` (the original's and the corrected one) and the matrix of `sensitivity.plot()` |
| `src/rr.rs` | pieces of R: comparisons with a missing value, the probabilities as a double or a 120-bit number |
| `src/mat.rs` | a matrix of doubles |
| `src/cli.rs`, `src/main.rs` | the commands, the readers and writers, the two batch modes |
| `src/key.rs` | one call of the answer key run with the port, for the tests and for `selftest` |
| `src/selftest.rs` | `selftest`: cases of the key compiled into the program |
| `r/hyprcoloc_fast.R` | the function for R |
| `tests/golden.rs`, `tests/modes.rs`, `tests/plain.rs` | the key in exact mode; the default mode against the exact mode, every difference named; the correlated cases on the plain path |
| `tests/ties.rs` | near-ties that the default mode must decide as the exact mode does: two traits read from text, two traits' row and regional sums, three traits' alignment sums, a posterior of two regional steps at a rounding boundary, a credible set at its cut-off, an alignment sum at the overflow boundary (all independent traits) |
| `validation/golden/` | the scripts that make the key |
| `validation/public/` | the public campaign: download, preparation, the pipeline of the original in R, the comparison |
| `validation/bench/`, `validation/sampled.py` | the benchmarks; running a command with CPU time and memory sampled |
| `examples/` | the package's data set with the calls of its vignette and what they write |
| `container/` | the images of the tool; `container/original/` the recipe of the original |
| `docs/` | VALIDATION, BENCHMARKS, HYPRCOLOC_NOTES (what a result rests on, the errors of the original); `releases/vX.Y.Z.md` the notes of each version |

The numerical routines are in [fast_core](https://github.com/fast-genetics/fast_core):
`fast_eigen::v339` (Eigen 3.3.9's kernels in its order), `fast_mpfr` (120-bit numbers as Rmpfr
gives them), `fast_libm`, `fast_rlib`, `fast_rstats`, `fast_base`.

## Rules for a change

* **A change to a code path that affects results comes with the validation rerun:** `cargo
  test --release`, and for `src/hypr.rs` and `src/cred.rs` the public campaign in exact mode
  (`docs/VALIDATION.md`, "Running it"). The exact mode must stay identical; do not loosen a
  comparison.
* **Raising the tag of a shared crate** (`fast_core`) is not a change to a code path that affects
  results: a released routine there never changes a bit, and that repository's CI holds it
  to that. It comes with the bundled key (`cargo test --release`), which CI runs on the pull request, and
  with nothing more; the public campaign is for changes to the code of this repository.
  The pull request is opened by the crate's release, and says whether a routine used here
  was rewritten: then see [CONTRIBUTING.md, "Raising a pin"](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md#raising-a-pin).
* **Speed-ups that keep the result** go into both modes. Check them against the plain path
  (`HYPRCOLOC_FAST_PLAIN=1`, and `tests/plain.rs`).
* **A correction or a change that leaves hyprcoloc's path of operations** goes into the
  default mode only, as a field of `Changes` that `--exact` turns off (and
  `HYPRCOLOC_FAST_OFF=name` turns off alone), with its line in `tests/modes.rs`, its count in
  `docs/VALIDATION.md` and its paragraph in `docs/HYPRCOLOC_NOTES.md` and in the README's
  folded section. Every error written down in `docs/HYPRCOLOC_NOTES.md`, corrected or
  not, gets its **Upstream:** line there (report it to hyprcoloc's maintainers or not, and
  why), by the rule of the `port-tool` skill, step 7; no agent files a report on its own. A speed-up that changes a cluster, a variant or another discrete result is
  not accepted. With independent traits the default mode's faster sums decide only the
  search (the trait dropped, a probability against its threshold), and only where they clear
  the coarse margin of `keep_fast` in `src/hypr.rs`; otherwise the call is made again with
  the original's arithmetic, row sums included. Everything a row reports is made again with
  the original's arithmetic, and so is every call with two independent traits (`docs/HYPRCOLOC_NOTES.md`
  lists the outputs and what decides each). A new shortcut on that path must go through
  `keep_fast` or leave the reported values alone. The correlated-trait shortcuts carry no such
  check. Both modes read the numbers of a table as
  data.table 1.18.6.1 converts regular decimal numbers (`number()` in `src/cli.rs`), so that
  the original's arithmetic starts from the same bits (`tests/ties.rs`).
* **Never call `f64::exp`, `ln`, `powf` or another function of the system's maths library in
  code that produces results.** Use fast_core's; a function that is missing there is added
  there, with its own answer key.
* **No code that only one architecture can run.** There is none here: the packets of Eigen
  are written out as pairs of doubles in fast_core. Check the other targets before pushing:
  `cargo check --release --tests --target aarch64-apple-darwin` (and
  `x86_64-pc-windows-msvc`, `aarch64-unknown-linux-gnu`), after `rustup target add`. That is
  weaker than running the tests there, and it is all that is available: no workflow of this
  repository runs on those platforms. fast_core's CI runs every routine on all four.
* **Adding a bundled case:** add it to `validation/golden/make_golden.R`, rebuild the key in
  the container, run `python3 validation/golden/check_inputs.py tests/golden`, commit both.
  Only synthetic or public data.
* **CI minutes:** no budget; count them at a release with `ci_minutes.sh` of the port-tool
  skill and report the number. `ci.yml` runs on Linux x86-64 once per pull request and on
  main. `release.yml` builds and tests the Linux x86-64 binary and the Apptainer image when a
  new version reaches main; started by hand it does the same and publishes nothing. No
  workflow here runs on macOS, Windows or Linux arm64. Both files are the templates of the
  port-tool skill.
* **Releasing.** A release is made by merging a pull request: raise `version` in
  `Cargo.toml` (and in the `hyprcoloc_fast` entry of `Cargo.lock`) and write
  `docs/releases/vX.Y.Z.md` (what changed, and any result that changes) in it. When it is
  merged, `release.yml` builds and tests the binary, builds the Apptainer image and runs
  `selftest` in it, tags the merge commit, publishes the release and pushes the Docker
  image. Nobody makes a tag or an image by hand.
* Contributions: [CONTRIBUTING.md](CONTRIBUTING.md).

## What must never be written here

This repository is public, with its whole history: every
commit of every branch, commit messages, branch names, release files, container images, CI
logs, and the text of issues, pull requests and their comments. A session that has worked on
a cluster or with private data knows things that must not arrive here. Before every commit,
push, issue, pull request and comment, read what you are about to write and look for:

* **Restricted data and what is derived from it:** genotypes, per-variant statistics, LD
  matrices, per-locus or per-sample results. Aggregate counts and timings of a private run
  may be reported, marked as private, if its data access agreement allows it; if you do not
  know that it does, ask.
* **What identifies an unpublished analysis:** the names of its cohorts, datasets, traits or
  studies, its dates, its design, the names of its pipeline stages, its file layout. Write
  "a private production run", not what it was.
* **Where the work ran:** the names of clusters, partitions, queues, accounts and projects,
  host names, user names, home and scratch paths, job logs and job ids.
* **Credentials:** tokens, keys, passwords, and the contents of environment variables.
* **Links into private places:** private documents, internal chats, private repositories.

Test data and examples are synthetic or public and downloadable, never a piece of private
data cut small. Validation scripts that are committed run on public data only; a script
written for a private run stays out of the repository.

If you are not sure whether something may be said, do not write it: describe it in general
terms and ask the person who directs the work. If you find that something of this kind is
already in the repository, in an issue or in a pull request, say so to that person at once,
without repeating it in a new public text, and do not rewrite history on your own.

## Contributing, and where the work is tracked

The organisation's rules are written in one place and hold here:
[CONTRIBUTING.md of fast-genetics/skills](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md).
Read it before starting work: where issues are filed and how work is tracked, who merges a
pull request (the rule differs for members of the organisation and for contributors from
outside), and the bar a tool must meet. The method for making a tool is the
[`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md).
