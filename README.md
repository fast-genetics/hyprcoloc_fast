<h1 align="center">hyprcoloc_fast</h1>

<p align="center"><b>Which of many traits share a causal variant in a region: multi-trait colocalisation from summary statistics.<br>On the public campaign, exact mode matched every result row and default mode used 28× less CPU time.</b></p>

<p align="center">
  <a href="https://github.com/fast-genetics/hyprcoloc_fast/releases/latest"><img alt="release" src="https://img.shields.io/github/v/release/fast-genetics/hyprcoloc_fast?color=2a78d6"></a>
  <a href="LICENSE"><img alt="license" src="https://img.shields.io/badge/license-GPL--3.0-2a78d6"></a>
  <a href="#install"><img alt="platform" src="https://img.shields.io/badge/platform-Linux%20x86--64%20binary%20%7C%20others%20from%20source-59636e"></a>
  <a href="docs/VALIDATION.md"><img alt="validated" src="https://img.shields.io/badge/validated-37%2C838%20rows%20identical-1baf7a"></a>
</p>

| 28× | 0 of 37,838 | 1 file |
|:---:|:---:|:---:|
| less CPU time on 8,988 regions of public data, from the tables to the clusters | rows of results differ from hyprcoloc 0.0.2 in R | no dependencies; Linux binary, other systems from source |

hyprcoloc_fast is the R package [hyprcoloc](https://github.com/jrs95/hyprcoloc) rewritten in
Rust: the same method (Foley and colleagues, 2021), the same arguments, and with `--exact`
the same numbers down to the last bit, because every operation the result depends on is
made in the original's order. It reads tables, runs many regions in one command on all
cores, and can be called from R with the arguments of `hyprcoloc()`. For one small region
with a few traits inside an R session, hyprcoloc itself takes milliseconds and is fine.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/speedup-dark.svg">
  <img alt="CPU time of a pipeline in R with hyprcoloc 0.0.2 against hyprcoloc_fast on four sets of regions of the public campaign: one region with many traits, 1,295 s against 28 s; many regions with a few traits, 48 s against 7 s; correlated traits without an LD matrix, 505 s against 7 s; with the LD matrix, 499 s against 32 s" src="docs/img/speedup-light.svg" width="760">
</picture>

<sub>Each pair of bars is one set of regions of the public campaign, run from the tables to the written results on one thread: grey, `data.table::fread` and `hyprcoloc()` in one R session; blue, one `hyprcoloc_fast batch` command in its default mode. Times are CPU seconds on a 4-core virtual machine. With `--exact` the gain is smaller: 4.1× over the campaign ([docs/BENCHMARKS.md](docs/BENCHMARKS.md)).</sub>

## Install

```bash
curl -L -o hyprcoloc_fast https://github.com/fast-genetics/hyprcoloc_fast/releases/latest/download/hyprcoloc_fast-x86_64-linux
chmod +x hyprcoloc_fast && ./hyprcoloc_fast selftest
```

One file, nothing else to install: Linux on Intel or AMD, glibc 2.17 or newer, the reference
platform used for the comparisons with hyprcoloc 0.0.2. On other systems build it from
source, which needs a Rust toolchain and a minute:

```bash
git clone https://github.com/fast-genetics/hyprcoloc_fast && cd hyprcoloc_fast
cargo build --release && target/release/hyprcoloc_fast selftest
```

| System | Results |
|---|---|
| Linux, arm64 | compiles (`cargo check --release --tests`); never run |
| macOS on Apple silicon | compiles (`cargo check --release --tests`); never run |
| Windows, x86-64 | compiles (`cargo check --release --tests`); never run |

`selftest` runs 21 calls of the answer key on your machine and compares every bit, so it
settles the question for your build. Why identical results are expected, and what has and
has not been tested, is in [docs/VALIDATION.md](docs/VALIDATION.md#platforms). Containers:
`docker run ghcr.io/fast-genetics/hyprcoloc_fast:latest` (or
`apptainer pull docker://ghcr.io/fast-genetics/hyprcoloc_fast:latest`), or the Apptainer image
of the release, `hyprcoloc_fast-X.Y.Z-x86_64.sif`.

## Quick start

```bash
# one region: a table of effects and one of standard errors, a row per variant, a column per trait
hyprcoloc_fast run --betas betas.tsv --ses ses.tsv --out region1

# many regions: one table with the columns region, snp, trait, beta, se
hyprcoloc_fast batch --long regions.tsv.gz --out results.tsv --threads 8
```

The output is the data frame of `hyprcoloc()`: one row per step of the search, with the
cluster of traits that colocalise, its posterior probability, the regional probability, the
candidate variant and the share of the posterior it explains. [`examples/`](examples) holds
the data set of the package with the calls of its vignette and what they write. From R:

```r
source("r/hyprcoloc_fast.R")                       # the arguments of hyprcoloc(), plus exact and program
res <- hyprcoloc_fast(betas, ses, trait.names = traits, snp.id = rsid)
```

By default hyprcoloc_fast runs with the corrections listed under
[Errors of hyprcoloc that are fixed here](#errors-that-are-fixed). `--exact` gives
hyprcoloc's results exactly, errors included, for reproducing an existing analysis.

## Is it really the same?

| What was compared with hyprcoloc 0.0.2 in R 4.3.3 | How much | Different |
|---|---:|---:|
| Bundled answer key: calls of `hyprcoloc()`, `cred.sets()` and the matrix of `sensitivity.plot()`, with their warnings and errors | 773 calls | **0** |
| Many regions with 5 to 7 traits (GWAS and eQTL): rows of results | 9,845 rows of 2,396 regions | **0** |
| One region with many traits (7 to 303): rows of results | 12,390 rows of 200 regions | **0** |
| Four correlated GWAS, without and with the LD matrix: rows of results | 4,320 rows of 1,600 regions | **0** |
| Other settings (`reg.steps = 2`, `bb.alg = FALSE`): rows of results, and the 216 regions the original stops on | 11,283 rows of 4,792 regions | **0** |
| Scores of the variants (`snpscores = TRUE`), every bit | 2,339,428 scores | **0** |
| R interface in v0.1.3, including values, errors, warnings, printed lines and RNG state | 2,488 [held-out calls](docs/VALIDATION.md#held-out-review) | **0** |

The exact comparisons ran on [Linux x86-64](docs/VALIDATION.md#platforms).
The bundled and held-out checks use synthetic and public data. The public
campaign used the GWAS Catalog, eQTL Catalogue and 1000 Genomes.
The default mode gave the same table of results as the exact mode in all 8,772 regions that
both ran, and the same scores of the variants (v0.1.3: within 2e-12). Its tables of results
were also the same in a benchmark of 400 more regions of public GWAS and eQTL data and 64
regions of African ancestry, from v0.1.4 on (the scores of the variants were not compared
there). Before v0.1.4, two of the 400 regions differed: the two modes read the numbers of a
table differently, and the last digit of an input decided which trait was left out at one
step. For independent traits the default mode now reports every number, candidate and score
with hyprcoloc's own arithmetic (the credible sets are made from those scores, subject to the
corrections of `cred.sets()` below), and lets its faster sums steer the search
only where they clear a wide margin (docs/HYPRCOLOC_NOTES.md). For correlated traits its
shortcuts are not checked that way and can change clusters and candidates; the agreement on
the campaign's correlated sets is measured, not guaranteed.

With correlated traits the original draws the order of the traits with `sample()`. The
exact mode is identical for the same seed (`--seed N` for `set.seed(N)`), and leaves R's
generator in the same state when called from R. The default mode draws nothing: it takes the
traits in their order, and its output does not depend on a seed or on the number of threads.
In all 1,600 correlated regions of the campaign its table was that of the exact mode with
seed 1.

<a name="errors-that-are-fixed"></a>
<details>
<summary><b>Errors of hyprcoloc that are fixed here</b></summary>

**`sensitivity = TRUE` stops for independent traits.** With the defaults of `hyprcoloc()`
and `sensitivity = TRUE` the original stops with `object 'snps.clc' not found`: the branch
uses a list that is only made for correlated traits. hyprcoloc_fast computes the two
regional probabilities as the branch does when it runs. On the bundled key: 12 calls.

**A trait left alone stops the call.** With independent traits and `reg.steps` other than 1,
a search that ends with one trait stops with `replacement has 0 rows, data has 1`.
hyprcoloc_fast finishes the table as the default path does. On the public campaign with
`reg.steps = 2`: 216 of 2,396 regions, which the default mode runs.

**`cred.sets()` stops unless every row of the result is a cluster,** and when no variant
has to be trimmed, and on a result made with `bb.alg = FALSE`. hyprcoloc_fast returns the
sets of the rows that are clusters. On the bundled key: 33 calls stop in the original; in 4
more the corrected rule gives another set (a set that reaches the level exactly).

**One trait or one variant** stop with messages about matrix subscripts. hyprcoloc_fast says
what is missing. 6 calls of the key.

**Speed-ups of the default mode that leave the original's path of operations.** Sums over
variants and pairs of variants are computed from factors made once per variant instead of
once per step or per pair, and the order of the traits is fixed instead of drawn. They
changed no row of results on the campaign. For independent traits the reported numbers and
scores are made with the original's arithmetic since v0.1.4; for correlated traits the
shortcuts are not checked and can change a cluster (docs/HYPRCOLOC_NOTES.md).

`--exact` turns all of this off. Long form: [docs/HYPRCOLOC_NOTES.md](docs/HYPRCOLOC_NOTES.md).

</details>

<details>
<summary><b>Commands and options</b></summary>

| Command | Does |
|---|---|
| `run` | one region from two tables (and optionally an LD matrix and the traits' correlations) |
| `batch --long TABLE` | many regions from one table with the columns region, snp, trait, beta, se |
| `batch --regions LIST` | many regions with their own tables and LD matrices |
| `sensitivity` | the similarity matrix of `sensitivity.plot()` over a grid of thresholds and priors |
| `selftest`, `version` | check the build; print the version |

Every argument of `hyprcoloc()` has an option: `--binary`, `--traits`, `--ld`, `--trait-cor`,
`--sample-overlap`, `--no-bb`, `--bb-selection`, `--reg-steps`, `--reg-thresh`,
`--align-thresh`, `--prior-1`, `--prior-c`, `--prior-12`, `--uniform-priors`, `--ind-traits`,
`--sensitivity`, `--sense-1`, `--sense-2`, `--snpscores`; `--cred-sets LEVEL` for
`cred.sets()`; `--seed`, `--exact`, `--threads`. The table of which stands for which, the
input and output formats and the exit statuses are in [AGENTS.md](AGENTS.md).

Not here: the picture of `sensitivity.plot()` (its matrix is written; draw it with any
heat-map function), and the parts of the package's source that no setting of `hyprcoloc()`
can reach (two causal variants per trait).

</details>

<details>
<summary><b>How it was validated</b></summary>

In an [independent held-out review](docs/VALIDATION.md#held-out-review), v0.1.2 matched 2,496 of 2,500 exact checks on the first run, and v0.1.3 matched 2,497 after the R fix, with three explained differences in command-line output.

The original was pinned in a container (hyprcoloc 0.0.2 at commit `0348bbd`, R 4.3.3 with
the reference BLAS, RcppEigen 0.3.3.9.4, Rmpfr 0.9-5; recipe in `container/original/`). A
bundled key of 773 calls on 70 regions covers every argument, every stop and the
edge cases; `cargo test` and CI compare it without R. The public campaign then ran the
original as a pipeline in R and hyprcoloc_fast `--exact` on 800 GWAS loci of four lipid and
heart traits with GTEx eQTL of three tissues, as four sets of regions and under three
settings, and compared every row and every score bit for bit. Repeat it with the commands
in [docs/VALIDATION.md](docs/VALIDATION.md#running-it).

Odd but intended in the original, and reproduced in both modes: the probabilities are
rounded to four digits; a region with nothing to report has rows with `None`; and the
candidate variant of two variants with equal statistics is the first.

</details>

<details>
<summary><b>Time and memory as the problem grows</b></summary>

CPU seconds of a whole run for one region, one thread (the original's include 1.8 s for
starting R). Full tables, wall time and memory: [docs/BENCHMARKS.md](docs/BENCHMARKS.md).

| One region | hyprcoloc 0.0.2 in R | `--exact` | default |
|---|---:|---:|---:|
| 100 independent traits, 1,000 variants | 3.2 | 0.54 | 0.09 |
| 400 independent traits, 1,000 variants | 46 | 9.6 | 0.76 |
| 800 independent traits, 1,000 variants | 311 | 70 | 4.7 |
| 20 independent traits, 10,000 variants | 3.3 | 0.13 | 0.07 |
| 5 correlated traits, 800 variants, no LD matrix | 17 | 0.59 | 0.04 |
| 5 correlated traits, 3,200 variants, no LD matrix | 255 | 11 | 0.16 |
| 5 correlated traits, 1,600 variants, with the LD matrix | 21 | 15 | 0.55 |
| 16 correlated traits, 200 variants, no LD matrix | 108 | 2.9 | 1.3 |
| 24 correlated traits, 200 variants, no LD matrix | 543 | 17 | 10 |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/bench_traits_time-dark.svg">
  <img alt="CPU time of one region by number of independent traits, 5 to 800: hyprcoloc in R from 1.8 s to 311 s, hyprcoloc_fast --exact to 70 s, hyprcoloc_fast to 4.7 s" src="docs/img/bench_traits_time-light.svg" width="760">
</picture>

* **Where the gain is worth having:** tables of many regions (always); one region from about
  100 traits; correlated traits (always, in the default mode).
* **Where hyprcoloc is as good:** one region with a few independent traits inside an R
  session (0.05 s for 20 traits).
* **The hard cases:** the largest region of the campaign with correlated traits and LD
  (3,916 variants, 15 million pairs of variants) takes the default mode 7 CPU seconds and
  `--exact` 103; the region with the most traits (303) is in the first set of the chart at
  the top of this page.
* **Memory:** the pipeline in R held 1.8 to 2.7 GB on the campaign's tables; `batch` 10 to
  360 MB.

</details>

<details>
<summary><b>How it is fast, and where the default mode can differ</b></summary>

* **Both modes: no R interpreter in the loops.** The default path of the original is R code
  that makes several vectors of the region's length for every trait at every step.
* **Both modes: what does not change between steps is computed once** (the log Bayes
  factors of every variant and trait, their column maxima and sums), and R's long-double sums
  run in tight loops.
* **Exact mode, correlated traits without LD:** the trait that is left out of a pair's
  matrix has zeros in its row and column, so every intermediate number of the original
  belongs to one of the pair's two variants. The exponent of a pair is put together from the
  two with the original's last operations: the same bits from one factorisation per variant
  instead of one per pair.
* **Default mode:** the sums of independent traits from factors made once per region; pairs
  of variants in LD from one factorisation per variant and a few operations per pair
  ([docs/HYPRCOLOC_NOTES.md](docs/HYPRCOLOC_NOTES.md)). For independent traits the reported
  values are the original's; for correlated traits these shortcuts can change a cluster.
* **`batch`** reads one table for all regions and runs them on all cores.
* **Where the gain is small:** `--exact` with correlated traits and an LD matrix is 1.4 to
  1.7 times faster than the original, because every pair of variants then needs the
  original's own factorisations in the original's order; they are made in buffers that are
  set up once per variant. The default mode is faster there, but for correlated traits its
  shortcuts and its fixed order of the traits can change a cluster or a candidate, not only
  the last bit (docs/HYPRCOLOC_NOTES.md); use `--exact` where that matters.

</details>

<details>
<summary><b>Limitations</b></summary>

* **Platforms:** a binary for Linux x86-64 only; elsewhere build from source. Nothing has
  been run on Linux arm64, macOS or Windows.
* **Input:** tab-separated tables with a header (gzip accepted by `batch --long`), no
  missing values; effects of the same allele in every trait. Reading and aligning GWAS files
  is up to you. The LD, trait correlation and sample overlap matrices are read by position, as
  `hyprcoloc()` reads them; their names are checked against the variants and traits of the tables:
  in another order, the default mode puts the matrix in order by name and prints a `Note:`,
  `--exact` stops; other names stop the default mode; names that only number the rows (1..n, 0..n-1, V1..Vn, X1..Xn) are read by position (v0.1.2; before it the names were
  ignored).
* **Memory:** a region's matrices, and with correlated traits a number per pair of variants
  (15 million for a region of 3,900 variants: 360 MB with the LD matrix).
* **Correlated traits with an LD matrix** cost time with the square of the number of
  variants, in the original and here.
* **More than 120 correlated traits:** `--exact` refuses, because the original's own last
  digits then depend on the processor; the default mode runs.
* **Out of scope:** the plot of `sensitivity.plot()`; code for two causal variants, which
  hyprcoloc 0.0.2 cannot reach.

</details>

## Upstream and licence

| | |
|---|---|
| Original | [hyprcoloc](https://github.com/jrs95/hyprcoloc) 0.0.2 (commit `0348bbd`), by Christopher Foley and James Staley |
| Licence of the original | GPL-3 |
| What was ported | `src/hypr.rs` follows `R/hyprcoloc.R` and the C++ routines `src/regional1ind.cpp`, `src/regional1.cpp` and `src/align1.cpp`, operation for operation; `src/cred.rs` follows `cred.sets` and the matrix of `sensitivity.plot`. Nothing was written from the paper alone |
| Other code followed | [fast_core](https://github.com/fast-genetics/fast_core) 0.14.0 for what the results rest on: Eigen 3.3.9's sums, products, Cholesky factorisation and triangular solve (MPL-2.0), the results of MPFR 4.2.1 through Rmpfr, glibc 2.39's `exp` and `log`, R 4.3.3's long-double sums, `round()` and `sample()`, data.table's reading of numbers (notices in [THIRD_PARTY.md](THIRD_PARTY.md)) |
| Licence of hyprcoloc_fast | GPL-3.0-or-later |

## More

- [AGENTS.md](AGENTS.md): every command and option, compact, for people, scripts and AI agents, and how to work on this repository
- [docs/VALIDATION.md](docs/VALIDATION.md): how it was tested, and how to repeat it
- [docs/BENCHMARKS.md](docs/BENCHMARKS.md): every timing, with CPU time, wall time and peak memory
- [docs/HYPRCOLOC_NOTES.md](docs/HYPRCOLOC_NOTES.md): the errors of hyprcoloc, what a result rests on, and the speed-ups of the default mode
- [CONTRIBUTING.md](CONTRIBUTING.md): how to report a result that differs from the original, and how to contribute

Written by Claude (Anthropic's AI model) under the direction of nickhir.

## How to cite

HyPrColoc is the work of Christopher Foley, James Staley and colleagues. Please cite their
paper:

* Foley CN, Staley JR, Breen PG, Sun BB, Kirk PDW, Burgess S, Howson JMM (2021). [A fast and
  efficient colocalization algorithm for identifying shared genetic risk factors across
  multiple traits](https://doi.org/10.1038/s41467-020-20885-8). *Nature Communications* 12:764.

A sentence to copy if you have used hyprcoloc_fast:

**With `--exact`:**

> Multi-trait colocalisation was performed with HyPrColoc ([Foley et al., 2021](https://doi.org/10.1038/s41467-020-20885-8)) using hyprcoloc_fast v0.1.4, a reimplementation of hyprcoloc 0.0.2 that, run with `--exact` as here, reproduces its results exactly.

**Without `--exact` (the default mode):**

> Multi-trait colocalisation was performed with HyPrColoc ([Foley et al., 2021](https://doi.org/10.1038/s41467-020-20885-8)) using hyprcoloc_fast v0.1.4, a reimplementation of hyprcoloc 0.0.2 that, in the default mode used here, gives the results of hyprcoloc apart from four documented corrections, some sums computed in another order, and correlated traits taken in their given order instead of a random one.
