# Validation of hyprcoloc_fast

hyprcoloc_fast is compared with hyprcoloc 0.0.2 using a bundled answer key that
`cargo test` and CI check without R, an independent [held-out review](#held-out-review) and a public campaign on GWAS and eQTL summary
statistics that anyone can download. The comparisons are of the exact mode (`--exact`); the
default mode is then compared with the exact mode.

## Results

| What was compared with hyprcoloc 0.0.2 | How much | Different |
|---|---:|---:|
| Bundled key: calls of `hyprcoloc()`, `cred.sets()` and the matrix of `sensitivity.plot()` on 70 regions: value, warnings, printed lines, errors | 773 calls | **0** |
| Public campaign, many regions with a few traits (`pairs`): rows of the results | 9,845 rows of 2,396 regions | **0** |
| Public campaign, one region with many traits (`many200`, 7 to 303 traits): rows of the results | 12,390 rows of 200 regions | **0** |
| Public campaign, four correlated GWAS without an LD matrix (`corlong`) | 2,214 rows of 800 regions | **0** |
| Public campaign, four correlated GWAS with the LD matrix of 1000 Genomes (`cor`) | 2,106 rows of 800 regions | **0** |
| Public campaign, `pairs` with `reg.steps = 2`: rows, and the regions the original stops on with their message | 8,887 rows of 2,180 regions, 216 errors | **0** |
| Public campaign, `pairs` with `bb.alg = FALSE` | 2,396 rows of 2,396 regions | **0** |
| Scores of the variants (`snpscores = TRUE`) in the first four sets, every bit | 2,339,428 scores | **0** |
| R interface in v0.1.3, including values, errors, warnings, printed lines and RNG state | 2,488 [held-out calls](#held-out-review) | **0** |

In the public campaign, 37,838 rows of results from 8,988 calls on public data, every text the same and every
number the same 64 bits, and the same error message in each of the 216 calls the original
stops on. The counts are in [`results/campaign_compare.txt`](results/campaign_compare.txt).

**The default mode** gave the same table of results as the exact mode in every one of the
8,772 calls that both modes ran (rerun with v0.1.4), and ran the 216 that the original stops on. The scores of
the variants were the same bits (v0.1.3: within 2e-12 of their value). See "The two modes compared".

## The original

| | |
|---|---|
| Package | hyprcoloc 0.0.2, [jrs95/hyprcoloc](https://github.com/jrs95/hyprcoloc) at commit `0348bbdd977be731d82e4efda115a9bed63cd44f` |
| R | 4.3.3 (Ubuntu 24.04), reference BLAS and LAPACK 3.12.0 |
| RcppEigen | 0.3.3.9.4 (Eigen 3.3.9). hyprcoloc does not compile with RcppEigen 0.3.4.0.0 or newer (Eigen 3.4) |
| Rmpfr, MPFR | 0.9-5, 4.2.1 |
| Matrix, Rcpp | 1.6-5, 1.0.12 |
| data.table | 1.18.6.1 (the reader of the validation pipelines; hyprcoloc does not use it) |
| Compiler | g++ 13.3, `-O2`, SSE2 (the flags of `R CMD config`) |
| Recipe | [`container/original/hyprcoloc_original.def`](../container/original/hyprcoloc_original.def); the image is not published, build it from the recipe |

The image sets `R_LIBS_USER` to a directory that does not exist. Apptainer mounts the home
directory of whoever runs an image, and R inside it would otherwise load packages from
there before its own. (That happened during this work: an earlier build of the image had no
data.table and R.utils, and R took them from the host. The recipe now installs both, and the
answer key and the `pairs` set of the campaign were made again with the corrected image:
the same files, byte for byte.)

## What is compared

* **The table of results** (`res$results`): every column of every row. A text must be the
  same text; a number must be the same double. The original rounds the probabilities to
  four digits (`round(x, 4)`) before it returns them; that rounding is R's algorithm and is
  ported with it, so the comparison is of what the user sees, with all of its bits.
* **The scores of the variants** (`snpscores = TRUE`), which are not rounded: every bit.
* **`cred.sets()`** and **the similarity matrix of `sensitivity.plot()`**: every bit.
* **Warnings, printed lines and errors:** the same text, in the same order.
* **The state of R's random number generator after the call** (correlated traits draw the
  order of the traits with `sample()`), in the comparison from R.
* No output has a tolerance in exact mode. For the default mode: the table of results must
  be the same; a score may differ by 1e-9 of its value (observed since v0.1.4: no difference;
  before: 2e-12).

## Platforms

Linux x86-64 is the reference platform, and everything here was run there. A release holds
the binary for it and an Apptainer image; on Linux arm64, macOS on Apple silicon and Windows
x86-64 hyprcoloc_fast is built from source. What is known about those platforms:

* hyprcoloc_fast takes nothing from the machine. `exp` and `log` are fast_core's copies of
  glibc's; Eigen's sums and products are written out in the order of its SSE2 packets as
  plain double arithmetic (`fast_eigen`); R's long-double sums and the 120-bit numbers of
  Rmpfr are integer arithmetic (`fast_base`, `fast_mpfr`); `sample()` is `fast_rlib`'s.
  Cargo.lock pins fast_core 0.14.0. Tests of the shared routines on other
  platforms support portability. The evidence for the complete tool here
  covers Linux x86-64 only.
* The tool has no vector, assembly or platform-specific code of its own, so there is no
  portable path to test beside a fast one. One exception to "nothing from the machine": the
  long-double row sums of the independent-traits path run on the x87 unit on x86-64 (not on
  Windows) and in integer arithmetic elsewhere (`fast_base::ld`), two routes that fast_core tests against
  each other.
* **No version of hyprcoloc_fast has been run on Linux arm64, macOS or Windows.** No workflow
  of this repository runs there (fast-genetics/skills, issue 26). For 0.1.0 and 0.1.1,
  `cargo check --release --tests` passed for `aarch64-unknown-linux-gnu`,
  `aarch64-apple-darwin` and `x86_64-pc-windows-msvc`, from Linux x86-64. That finds code
  that does not compile there and says nothing about the numbers.
* `selftest` (21 calls, every bit) and `cargo test --release` (the whole key) check a build
  on the machine where it is made. Run one of them after building from source.
* More than 120 correlated traits: the original itself gives other last digits on
  processors with another first-level cache (Eigen cuts its triangular solve into blocks by
  the cache size: 120 rows with 32 KB, 184 with 48 KB). `--exact` refuses such a call; the
  default mode solves in one block.

## The bundled answer key

`tests/golden/`: 70 regions with 773 calls, made inside the container by
`validation/golden/make_golden.R`. For each call the key holds what R returned (`dput` with
every bit), the warnings, the printed lines and the error.

| Part | Regions | What it covers |
|---|---:|---|
| `rapid` | 13 | independent traits, the default settings: few and many traits and variants, no, one or several clusters, every `bb.selection`, priors, thresholds, binary traits, subsets |
| `ind` | 4 | independent traits with `reg.steps` of 2 and more (the Rmpfr sums) |
| `cor` | 12 | correlated traits with and without an LD matrix, `sample.overlap`, seeds |
| `opts` | 4 | `uniform.priors`, `ind.traits`, `bb.alg = FALSE`, `snpscores`, `trait.subset` by name and number |
| `err`, `edge` | 26 | every stop of the input checks; missing values; one trait, one variant, two; identical traits; standard errors of 0; huge and tiny effects; duplicate variant names |
| `cred` | 5 | `cred.sets()` at six levels, where it works and where it stops |
| `sens` | 4 | `sensitivity = TRUE` and the matrix of `sensitivity.plot()` |
| `pkg` | 2 | the data set and the calls of the package's vignette |

`cargo test --release` runs every call in exact mode (`tests/golden.rs`), the correlated
ones again on the plain path, where every product of the original is made as a full matrix
product (`tests/plain.rs`), and both modes against each other (`tests/modes.rs`).
`tests/align.rs` checks the two shortcuts of the default mode for correlated traits against
the original's route on cases built to break them, and `tests/pvalue.rs` that a column of
p-values (stored as 0, or below the smallest double) changes nothing: hyprcoloc reads no
p-value.

## The public campaign

**Data** (all public, fetched by `validation/public/01_download.sh`): four GWAS from the
GWAS Catalog, harmonised, GRCh38: LDL cholesterol, triglycerides and total cholesterol
(Graham 2021: GCST90239658, GCST90239664, GCST90239676) and coronary artery disease (Aragam
2022, GCST90132314); gene-expression eQTL summary statistics of GTEx v8 for three tissues
(adipose, liver, blood) from the eQTL Catalogue; for LD, the European samples of 1000
Genomes phase 3. The loci are the 800 GWAS loci of the coloc_fast campaign
(`validation/public/loci.tsv`).

**Sets** (`validation/public/02_prepare.py`):

| Set | Regions | Traits per region | Variants per region | Input |
|---|---:|---|---|---|
| `pairs` | 2,396 (three genes per locus) | 5 to 7: the four GWAS and one gene in up to three tissues | 18 to 6,065, median 740 | one long table, 13.9 million rows |
| `many200` | 200 (the first 200 loci) | 7 to 303, median 92: the four GWAS and every gene and tissue of the region | 71 to 5,839, median 722 | one long table, 13.2 million rows |
| `corlong` | 800 | the four GWAS, with their correlation matrix | 40 to 3,916, median 359 | one long table, 1.2 million rows |
| `cor` | 800 | the same, with the LD matrix of each region | the same | three files per region, 1.4 GB |

The correlation of the four GWAS (`trait.cor`) is that of their Z scores over the variants
of chromosome 22 where every |Z| is below 1.96: between 0.01 and 0.82.

**The original** is a pipeline in R as people write it
([`stock_pipeline.R`](../validation/public/stock_pipeline.R)): read the table with
`data.table::fread`, make the two matrices of each region, call `hyprcoloc()`, write every
result with all of its bits; `set.seed(1)` before each call with correlated traits.
**hyprcoloc_fast** is one `batch` command with `--exact --seed 1 --hex`.

**Settings:** the defaults on every set (with `snpscores = TRUE`); on `pairs` also
`reg.steps = 2` and `bb.alg = FALSE`.

**Result:** the table at the top. With `reg.steps = 2` the original stops on 216 of the
2,396 regions with `replacement has 0 rows, data has 1` (an error of the original, see
[HYPRCOLOC_NOTES.md](HYPRCOLOC_NOTES.md)); hyprcoloc_fast `--exact` stops on the same 216
with the same message.

**What the campaign found during the work,** and what was done:

* 1,448 scores of single variants (of 2.3 million) differed in their last digits, and no row
  of results. The cause was the reader, not the method: the exact mode read numbers as
  data.table 1.14.10 does and the pipeline ran data.table 1.18.6.1, which rounds a few
  decimal numbers to the other neighbour. The exact mode now follows 1.18.6.1, which is
  pinned in the recipe.
* The default mode's sum for correlated traits without LD lost every digit where one
  variant was the strongest for all traits, and reported other clusters in some of the 800
  `corlong` regions. Corrected, with a test built on that case (`tests/align.rs`).
* The default mode named another candidate variant in 28 rows of results where two variants were
  equal but for rounding. It now takes the original's route among such variants.
* **After the campaign (v0.1.3, a benchmark of 400 further regions of public GWAS and eQTL
  summary statistics):** in two regions (99 and 86 traits) the default mode dropped another
  trait than the exact mode at a step without a cluster, and the later steps differed. Two
  traits were left there, and their two alignment sums are equal but for rounding; the last
  bit of an input decided which was larger, and the default mode read the inputs as the
  nearest doubles, the exact mode as fread does. Both modes now read as fread does (v0.1.4).
  The two regions were rerun: the default mode now writes the exact mode's files there, byte
  for byte, and `tests/ties.rs` holds 41 variants of two of their traits. The whole campaign
  was rerun with v0.1.4 (the tables above). On the benchmark's 400 regions (one command,
  one thread, result tables without scores) v0.1.4's default mode wrote the same file as
  v0.1.3's `--exact`, byte for byte, and on its 64 regions of African ancestry v0.1.3 and v0.1.4 wrote one and the same
  file in both modes.

## The two modes compared

`validation/public/compare_modes.py`, region by region, default mode against exact mode
(the lines are in [`results/campaign_compare.txt`](results/campaign_compare.txt)):

| Set | Regions | Same table of results | The original stops, the default mode runs | Other |
|---|---:|---:|---:|---:|
| `pairs` | 2,396 | 2,396 | 0 | 0 |
| `many200` | 200 | 200 | 0 | 0 |
| `corlong` | 800 | 800 | 0 | 0 |
| `cor` | 800 | 800 | 0 | 0 |
| `pairs`, `reg.steps = 2` | 2,396 | 2,180 | 216 | 0 |
| `pairs`, `bb.alg = FALSE` | 2,396 | 2,396 | 0 | 0 |

"Same table" is every text and every number of every row, bit for bit: the probabilities
are rounded to four digits by the method, and no difference of the default mode reached a
fourth digit, a cluster, a candidate variant or a dropped trait.

| Scores of the variants | Scores | Not the same bits | Beyond 1e-9 of their value | Largest relative difference |
|---|---:|---:|---:|---:|
| `pairs` | 1,851,546 | 0 | 0 | 0 |
| `many200` | 333,422 | 0 | 0 | 0 |
| `corlong` | 60,804 | 0 | 0 | 0 |
| `cor` | 93,656 | 0 | 0 | 0 |

These counts are of v0.1.4, in which both modes read numbers as data.table 1.18.6.1 does and,
for independent traits, the default mode makes every reported number, candidate and score
with the original's arithmetic (docs/HYPRCOLOC_NOTES.md). The correlated sets agree here
because the campaign found no case where their shortcuts mattered; that is measured, not
guaranteed (a constructed counterexample is in docs/HYPRCOLOC_NOTES.md)
(rerun on 22 December 2026, [`results/campaign_compare_v0.1.4.txt`](results/campaign_compare_v0.1.4.txt);
the output of `--exact` was the same file as in the campaign for every set, results and
scores). Up to v0.1.3 the default mode read the nearest double; then 1,213,299, 253,206, 258
and 203 scores differed in a bit (largest relative difference 1.8e-12, 1.8e-12, 1.4e-12 and
1.4e-12), and the tables of results were the same as now; a draft of v0.1.4 that still
reported the fast scores of independent traits had 417,389 and 124,548 (largest 1.8e-12).

How often the default mode's faster sums were set aside (`HYPRCOLOC_FAST_STATS=1`): of
667,286 calls of the search with three traits or more, 395 (0.06 %) were made again with the
original's arithmetic (`many200` 109 of 642,356; `pairs` 143 of 23,034; `pairs`,
`reg.steps = 2`, 143 of 1,896; the correlated sets and `bb.alg = FALSE` make none).

The default mode gives the same output on one thread and on four (the files were compared).

On the bundled key (`tests/modes.rs`): of 773 calls, 715 identical (v0.1.3: 678, and 36
with numbers that differed in their last digits); 54 where the original stops
and the default mode does not or stops with a clearer message (`sensitivity = TRUE`: 12;
`cred.sets()` on a result with a row that is not a cluster or with nothing to trim: 33; a
trait left alone: 3; one trait or one variant: 6); 4 where `cred.sets()` follows the
corrected rule. None unexplained.

## Held-out review

On 17 December 2026, camwolford directed this review for
[fast-genetics/skills#111](https://github.com/fast-genetics/skills/issues/111).
Claude Fable 5.2 in Claude Code wrote the port. GPT-6 in Codex made the
independent set, recorded the verdict and ran the replay. Separate agents
implemented the fixes. The [set and replay commands](../validation/heldout/2026-12-17/)
include the manifest, reference conditions, binary digests and both per-call logs.

**First run.** The published v0.1.2 Linux binary and R wrapper at `86a86ca`
matched 2,496 of 2,500 exact checks. The manifest was
[locked before running the port](https://github.com/fast-genetics/skills/issues/111#issuecomment-7813849625).
No effect matrix repeated any of the 70 bundled panels, so overlap was zero
of 773 development calls. The 2,488 R calls cover defaults, individual
arguments, seeded combinations, correlated traits, missing and duplicate
values, ordering, extreme effects, errors and RNG state. Public telomere
and coronary disease markers across loci exercise the interface only.
Other cases use six simulated traits and synthetic regions. Ten CLI calls
compare against R, including both batch layouts, credible sets and
sensitivity matrices. Two damaged or misordered file checks use exit 2.

| Frozen comparison | v0.1.2 | v0.1.3 candidate |
|---|---:|---:|
| Exact matches against reference | 2,496 | 2,497 |
| Default matches against reference | 1,390 | 1,391 |
| Default matches against exact | 1,393 | 1,393 |

* **badSense.** With sensitivity off, the wrapper omitted the bounds 2
  and 1. The original rejected them. The patch forwards both bounds.
  This was the only call that changed on replay, in both modes.
* **cred4.** The original returns three rows with `None` and drops F2,
  F4 and F3 before `cred.sets` fails. The comparison captured the error
  only. The CLI writes this intermediate table and then exits 1 with
  the same error. A separate R check reproduced both steps.
* **batch and long.** The two CLI layouts each printed a summary on
  standard error for two regions and zero failures. All table cells
  matched. These three output differences remain in both exact counts.

Across both releases, 378 default calls changed only the RNG state relative
to exact. In 262 calls only variant scores changed, by at most 6.97 × 10⁻¹⁴
relative. The remaining 467 differences are documented corrections for
sensitivity (461), a lone trait (5) and credible sets (1). No result table
changed between modes where both succeeded.

**Additional findings.** The wrapper now distinguishes missing identifiers
from literal names such as `"NA"` and `"Inf"` and checks missing arguments in
the original order. On 30 focused cases generated by the pinned original,
the old wrapper passed 7 exact and 9 default checks. The fix passed all 30 in
each mode. The old 17-call summary lacked a complete reproducible check, so
the table above now cites the replay. The dependency version and platform
scope above also replace an outdated pin and an untested four-platform claim.

The original Python validators accepted truncated score files, missing
evidence and unexpected errors. A shifted column under `--no-bb` could
also hide a posterior change. Six test groups now check these cases.
The Rust test previously passed all nine groups against an empty directory.
It now checks group sizes and rejects that directory. Regenerating the
actual bundled key with the pinned original reproduced every file. The
review found no evidence of data loss in the historical campaign. The
15 GB campaign was not repeated because neither `src/hypr.rs` nor
`src/cred.rs` changed. A separate run of the campaign scripts on two
synthetic regions matched two result rows and 36 scores in exact mode.

From the repository root, run the focused checks alongside the suite below.
Use the original image for the R checks.

```bash
python3 tests/test_validators.py
python3 validation/golden/check_inputs.py tests/golden
apptainer exec original.sif Rscript tests/r_bridge.R target/release/hyprcoloc_fast
apptainer exec original.sif Rscript tests/r_bridge.R --generate | cmp - tests/r_bridge.dput
```

## Running it

```bash
cargo test --release                                   # the bundled key, both modes, the plain path
target/release/hyprcoloc_fast selftest                 # 21 calls of the key, compiled in

# the public campaign (about 15 GB of downloads; tabix, python3 with numpy, apptainer)
apptainer build hyprcoloc_original.sif container/original/hyprcoloc_original.def
validation/public/01_download.sh DATA
python3 validation/public/02_prepare.py DATA OUT       # for `cor`: PANEL=prefix of the 1000 Genomes PLINK files
apptainer exec hyprcoloc_original.sif Rscript validation/public/stock_pipeline.R long OUT/pairs.tsv.gz pairs.orig.tsv scores
hyprcoloc_fast batch --long OUT/pairs.tsv.gz --out pairs.exact.tsv --exact --hex --snpscores 2> pairs.log
python3 validation/public/compare.py pairs.orig.tsv pairs.exact.tsv pairs.log
python3 validation/public/compare.py pairs.orig.snpscores.tsv pairs.exact.snpscores.tsv
hyprcoloc_fast batch --long OUT/pairs.tsv.gz --out pairs.default.tsv --hex --snpscores
python3 validation/public/compare_modes.py pairs.exact.tsv pairs.default.tsv pairs.log
```

The other sets take the same commands with `--trait-cor OUT/traitcor.tsv --seed 1` (and
`batch --regions OUT/cor.regions.tsv` with `stock_pipeline.R files` for `cor`).
