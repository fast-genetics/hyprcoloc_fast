# Benchmarks: hyprcoloc 0.0.2 in R against hyprcoloc_fast

Every number here was measured on public or synthetic data and can be repeated with the
scripts of `validation/public/` and `validation/bench/`. The tables are made by
`validation/bench/collect_runs.py`; the files are in [`docs/results/`](results).

## How it was measured

* **What.** For every run: CPU time (user plus system, of the process and of everything it
  starts), wall time and peak memory, taken with `/usr/bin/time` through
  `validation/sampled.py`. One thread unless stated.
* **CPU time is what is compared.** Ratios and charts are in CPU time; wall time and peak
  memory stand beside it. The tables sit on a network share, so wall time includes waiting
  for it.
* **A whole run is compared with a whole run.** hyprcoloc has no reader, so the original is
  a pipeline in R as people write it: `data.table::fread`, the matrices of each region,
  `hyprcoloc()`, the results written
  ([`stock_pipeline.R`](../validation/public/stock_pipeline.R)), in one R session for all
  regions of a set; against one `hyprcoloc_fast batch` command. For the scaling series a
  whole run is one region: an R session that reads two or three tables and calls
  `hyprcoloc()` once ([`scale_orig.R`](../validation/bench/scale_orig.R)), against
  `hyprcoloc_fast run`. Starting R and loading the packages is 1.8 CPU seconds of each of
  those runs. The call from inside one R session, without that start, is measured apart
  (below).
* **The original.** hyprcoloc 0.0.2 in R 4.3.3 with RcppEigen 0.3.3.9.4 and data.table
  1.18.6.1 (one thread), in the container of `container/original/`.
* **hyprcoloc_fast.** Version 0.1.1 for the exact mode with an LD matrix (`cor` and the
  series with the LD matrix), version 0.1.0 for every other run; the two versions give the
  same output. Exact mode (`--exact`) and default mode.
* **Machine.** A virtual machine with 4 cores of an Intel Xeon Platinum 8358 (2.6 GHz) and
  15.6 GB of memory, Linux 5.15.
* **Where the data were.** On a network share (CIFS).
* **Runs at once.** One timed run at a time. During parts of the campaign other work
  (compilations, short test runs) used other cores; that changes CPU time little, and may
  have lengthened some wall times. The scaling series ran alone.
* **Same result.** In every timed run hyprcoloc_fast `--exact` gave the rows of the original,
  every one identical, and the default mode the same table
  ([VALIDATION.md](VALIDATION.md)).

## When the gain is worth having

* **Many regions in tables: always.** The default mode needs 5 to 75 times less CPU time
  than the pipeline in R, 28 times less over the whole campaign (46 minutes against 100
  seconds), and 5 to 180 times less memory.
* **One region with many traits:** from about 100 traits. With 100 independent traits and
  1,000 variants a call takes R 1.3 seconds and the default mode 0.09; with 800 traits, 5
  minutes against 5 seconds. With 20 traits one call of `hyprcoloc()` takes R 0.05 seconds,
  and nothing is gained for a single region.
* **Correlated traits:** always. The original's time grows with the square of the number
  of variants (4 minutes for 3,200 variants and 5 traits without an LD matrix); the default
  mode's does not without LD (0.2 seconds), and with LD it is 15 to 50 times below the
  original's.
* **`--exact`** gains less: 4.1 times over the campaign. It is 4 times faster for many
  independent traits, 17 to 30 times for correlated traits without LD, and 1.4 to 1.7 times
  for correlated traits with an LD matrix: every pair of variants then needs the original's
  two factorisations and four products in the original's order, and the gain is only that
  they are made without allocating a matrix per step. (Version 0.1.0 needed 1.2 times the
  original's CPU time there.)
* **Threads.** `batch` runs regions side by side, and the correlated paths of one region use
  all cores: the wall time of the 800 regions with LD goes from 80 to 35 seconds on four
  cores, of which the rest is reading 1.4 GB of LD matrices as text. CPU time does not
  change. The original uses one core.
* **Where the time of the default mode goes** on tables: for `pairs`, mostly reading (14
  million rows, 1.5 GB of text to decompress and parse). Since v0.1.4 the default mode reads
  numbers as data.table's fread does, as `--exact` always has; for independent traits its
  faster sums only steer the search, inside a wide margin, and every reported number, every
  call with two independent traits and every call outside the margin use the original's arithmetic
  (docs/HYPRCOLOC_NOTES.md; 0.05 % of calls fell back on the 400 regions below). Measured in
  one cloud container, one thread, CPU seconds, v0.1.3 against v0.1.4: 400 European
  benchmark regions 1,064 against 1,123 (5.6 %); 64 African ancestry regions 1.68 against
  2.28 (median of three, 36 %; few traits, so reading, the two-trait calls and the reported
  values dominate). The tables
  of this page were measured with earlier versions.
* **Other ports.** None was measured, and this page claims nothing about other tools.

## Totals: the public campaign

800 GWAS loci of four traits with GTEx eQTL of three tissues, as four sets of regions
(described in [VALIDATION.md](VALIDATION.md#the-public-campaign)) and, for `pairs`, two more
settings. CPU seconds; wall seconds and peak memory in MB in brackets.

| Set | Regions | hyprcoloc 0.0.2 in R | hyprcoloc_fast `--exact` | hyprcoloc_fast | Gain, default mode | Gain, `--exact` |
|---|---:|---:|---:|---:|---:|---:|
| `pairs`: 5 to 7 traits | 2,396 | 47.6 (50.4; 2,187) | 9.8 (10.2; 26) | 7.2 (7.6; 28) | 6.6× | 4.8× |
| `many200`: 7 to 303 traits | 200 | 1,295 (1,303; 2,719) | 320 (321; 252) | 28.1 (28.3; 276) | 46.1× | 4.0× |
| `corlong`: 4 correlated GWAS, no LD | 800 | 505 (507; 1,765) | 29.0 (30.0; 256) | 6.7 (6.8; 10) | 75.5× | 17.4× |
| `cor`: 4 correlated GWAS with LD | 800 | 499 (570; 1,753) | 296 (351; 479) | 32.3 (79.8; 358) | 15.4× | 1.7× |
| `pairs`, `reg.steps = 2` | 2,396 | 410 (412; 2,476) | 20.5 (20.7; 23) | 19.7 (19.9; 24) | 20.8× | 20.0× |
| `pairs`, `bb.alg = FALSE` | 2,396 | 30.3 (31.9; 2,711) | 7.1 (7.2; 21) | 5.7 (5.9; 22) | 5.3× | 4.3× |
| **All** | 8,988 | **2,786** | **683** | **100** | **27.9×** | **4.1×** |

On four threads (default mode; wall seconds): `pairs` 6.5 (one thread: 7.6), `many200` 16.9 (one thread: 28.3), `corlong` 2.3 (one thread: 6.8), `cor` 35.3 (one thread: 79.8).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/speedup-dark.svg">
  <img alt="CPU time of the pipeline in R against hyprcoloc_fast on the four sets of the campaign" src="img/speedup-light.svg" width="760">
</picture>

## The hard cases

* **The largest region with correlated traits and LD:** 3,916 variants, four GWAS, 15
  million pairs of variants. hyprcoloc_fast: 7 CPU seconds in the default mode, 103 with
  `--exact`; it is one of the 800 regions of `cor`, in which the original was not timed
  alone.
* **The region with the most traits:** 303 traits (four GWAS and every gene of three
  tissues around a locus), in `many200`. The synthetic series below goes to 800.
* **`reg.steps = 2`,** the setting under which the original sums in 120-bit numbers: 410
  CPU seconds against 20 on `pairs`, where the original also stops on 216 regions.

## One region, by size

Synthetic regions (`validation/bench/scale_gen.R`): for independent traits, half of the
traits in two clusters; for correlated traits (pairwise correlation 0.3), all in one
cluster, so that the search goes through the alignment of every pair of variants. CPU
seconds of a whole run on one thread; the original's include 1.8 seconds for starting R.
A run under 0.01 s is given as 0.00. In every run `--exact` gave the original's table and
the default mode the same table.

**Independent traits, 1,000 variants**

| Traits | hyprcoloc 0.0.2 in R | hyprcoloc_fast `--exact` | hyprcoloc_fast | Peak memory, MB (R; exact; default) |
|---:|---:|---:|---:|---|
| 5 | 1.82 | 0.00 | 0.00 | 210; 3; 3 |
| 10 | 1.81 | 0.00 | 0.00 | 216; 4; 4 |
| 20 | 1.87 | 0.00 | 0.00 | 229; 4; 5 |
| 50 | 2.09 | 0.06 | 0.01 | 231; 7; 8 |
| 100 | 3.22 | 0.54 | 0.09 | 246; 12; 13 |
| 200 | 8.04 | 1.34 | 0.17 | 269; 22; 24 |
| 400 | 45.96 | 9.58 | 0.76 | 318; 42; 50 |
| 800 | 310.55 | 70.10 | 4.73 | 441; 93; 103 |

**20 independent traits**

| Variants | hyprcoloc 0.0.2 in R | hyprcoloc_fast `--exact` | hyprcoloc_fast | Peak memory, MB (R; exact; default) |
|---:|---:|---:|---:|---|
| 250 | 1.82 | 0.00 | 0.00 | 206; 3; 3 |
| 500 | 1.83 | 0.00 | 0.00 | 217; 4; 4 |
| 1,000 | 1.83 | 0.01 | 0.00 | 229; 4; 5 |
| 2,000 | 2.06 | 0.02 | 0.01 | 267; 6; 7 |
| 5,000 | 2.39 | 0.06 | 0.03 | 556; 14; 15 |
| 10,000 | 3.27 | 0.13 | 0.07 | 1,591; 24; 26 |

**5 correlated traits, no LD matrix**

| Variants | hyprcoloc 0.0.2 in R | hyprcoloc_fast `--exact` | hyprcoloc_fast | Peak memory, MB (R; exact; default) |
|---:|---:|---:|---:|---|
| 50 | 2.02 | 0.00 | 0.00 | 198; 3; 3 |
| 100 | 2.18 | 0.02 | 0.01 | 198; 3; 3 |
| 200 | 2.85 | 0.05 | 0.01 | 201; 4; 3 |
| 400 | 5.70 | 0.15 | 0.02 | 213; 7; 3 |
| 800 | 17.02 | 0.59 | 0.04 | 269; 19; 3 |
| 1,600 | 64.26 | 2.14 | 0.08 | 478; 68; 4 |
| 3,200 | 254.87 | 10.86 | 0.16 | 1,289; 225; 5 |

**5 correlated traits with the LD matrix**

| Variants | hyprcoloc 0.0.2 in R | hyprcoloc_fast `--exact` | hyprcoloc_fast | Peak memory, MB (R; exact; default) |
|---:|---:|---:|---:|---|
| 50 | 1.85 | 0.01 | 0.00 | 200; 3; 3 |
| 100 | 1.89 | 0.05 | 0.00 | 200; 3; 3 |
| 200 | 2.15 | 0.23 | 0.00 | 202; 4; 4 |
| 400 | 3.00 | 0.92 | 0.03 | 214; 10; 6 |
| 800 | 8.94 | 5.55 | 0.17 | 275; 29; 18 |
| 1,600 | 20.67 | 14.74 | 0.55 | 496; 101; 63 |
| 3,200 | not run | 93.09 | 4.34 | -; 407; 240 |

**Correlated traits, 200 variants, no LD matrix**

| Traits | hyprcoloc 0.0.2 in R | hyprcoloc_fast `--exact` | hyprcoloc_fast | Peak memory, MB (R; exact; default) |
|---:|---:|---:|---:|---|
| 3 | 1.97 | 0.00 | 0.00 | 202; 4; 3 |
| 5 | 2.89 | 0.05 | 0.02 | 201; 4; 3 |
| 8 | 8.83 | 0.26 | 0.08 | 202; 4; 3 |
| 12 | 39.43 | 1.11 | 0.46 | 204; 4; 3 |
| 16 | 108.15 | 2.92 | 1.33 | 207; 4; 3 |
| 24 | 543.41 | 17.38 | 10.39 | 257; 5; 4 |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/bench_traits_time-dark.svg">
  <img alt="CPU time of one region by number of independent traits" src="img/bench_traits_time-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/bench_cor_time-dark.svg">
  <img alt="CPU time of one region of 5 correlated traits without an LD matrix, by number of variants" src="img/bench_cor_time-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/bench_corld_time-dark.svg">
  <img alt="CPU time of one region of 5 correlated traits with the LD matrix, by number of variants" src="img/bench_corld_time-light.svg" width="760">
</picture>

The charts of the other series and of peak memory are in [`img/`](img)
(`bench_<series>_time` and `bench_<series>_memory`, light and dark).

The original with 3,200 variants, 5 correlated traits and the LD matrix was not run; from
its growth between 800 and 1,600 variants it would take about 80 CPU seconds (an estimate),
against 93 for `--exact`: for the largest regions the two are about level.

## The call from R

`hyprcoloc()` against `hyprcoloc_fast()` of `r/hyprcoloc_fast.R` in one R session
(`validation/bench/bench_call.R`): the function writes the matrices in binary, runs the
program and reads the result, so its time includes starting a process. CPU seconds of R and
of the program it starts. With `exact = TRUE` the value was `identical()` to the original's
in every call.

| Region | `hyprcoloc()` | `hyprcoloc_fast(exact = TRUE)` | `hyprcoloc_fast()` |
|---|---:|---:|---:|
| 1,000 variants, 20 independent traits | 0.05 | 0.09 | 0.01 |
| 1,000 variants, 100 independent traits | 1.29 | 0.52 | 0.09 |
| 5,000 variants, 100 independent traits | 5.09 | 1.86 | 0.28 |
| 200 variants, 5 correlated traits | 1.13 | 0.16 | 0.03 |
| 800 variants, 5 correlated traits | 15.14 | 0.58 | 0.06 |

For 20 traits the original is the faster one with `exact = TRUE` (a process has to start);
from about 100 traits, and for correlated traits, the call through the program wins.
