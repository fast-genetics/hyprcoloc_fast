# Third-party work this tool is built on

hyprcoloc_fast is distributed under the GNU General Public License, version 3 or (at your
option) any later version (see `LICENSE`). It follows the code of the original operation for
operation. This file lists, per source file, what was followed.

## hyprcoloc 0.0.2 (GPL-3, Christopher Foley and James Staley)

https://github.com/jrs95/hyprcoloc, commit `0348bbd` (8 April 2024). The method: Foley CN,
Staley JR, Breen PG, Sun BB, Kirk PDW, Burgess S, Howson JMM. A fast and efficient
colocalization algorithm for identifying shared genetic risk factors across multiple traits.
Nature Communications 12, 764 (2021).

* `src/hypr.rs`: `R/hyprcoloc.R` (`hyprcoloc`, `prior`, `samp.reduc`, `rapid.reg`,
  `rapid.align`, `rapid.hyprcoloc`, `regional.ABF`, `align.ABF.1`) and the C++ routines
  `src/regional1ind.cpp`, `src/regional1.cpp`, `src/align1.cpp`.
* `src/cred.rs`: `cred.sets` and the part of `sensitivity.plot` that computes its matrix.
* `r/hyprcoloc_fast.R`: the argument list of `hyprcoloc()`.
* `tests/golden/pkg_*`: the data set that the package ships (`test.betas`, `test.ses`,
  `test.corr`, `test.ld`), written with six significant digits.

## What comes through fast_core

The numerical routines are those of [fast_core](https://github.com/fast-genetics/fast_core)
(GPL-3.0-or-later), whose `THIRD_PARTY.md` holds the notices of what it follows:

* `fast_eigen`: Eigen 3.3.9 (MPL-2.0, Benoît Jacob, Gaël Guennebaud and the Eigen
  contributors): reductions, the vector exponential (the exponential of the Cephes Math
  Library, Stephen L. Moshier), dense products, the Cholesky factorisation, the triangular
  solve. The original calls them through RcppEigen 0.3.3.9.4 (GPL-2 or later, Douglas Bates,
  Dirk Eddelbuettel, Romain Francois and Yixuan Qiu).
* `fast_mpfr`: the results of MPFR 4.2.1 (LGPL-3.0-or-later) as Rmpfr 0.9-5 (GPL-2 or later,
  Martin Maechler) returns them; no code of either is followed.
* `fast_libm`: `exp` and `log` of the GNU C Library 2.39 (LGPL-2.1-or-later; the files followed
  carry Copyright (C) 2018-2024 Free Software Foundation, Inc. and, for `exp` and `log`, are
  derived from the Arm Optimized Routines, MIT, Copyright (c) Arm Limited).
* `fast_rlib`, `fast_rstats`, `fast_base`: R 4.3.3 (GPL-2 or later, the R Core Team and
  contributors): the Mersenne Twister and `sample()`, `round()`, sums in long double,
  `which.max`; and `fread`'s reading of numbers of data.table 1.18.6.1 (MPL-2.0, Matt Dowle,
  Arun Srinivasan and contributors).

## Rust crates

`rayon` (MIT or Apache-2.0), `flate2` (MIT or Apache-2.0) and, through fast_core, `num-bigint`,
`num-integer`, `num-traits` (MIT or Apache-2.0).
