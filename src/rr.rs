// SPDX-License-Identifier: GPL-3.0-or-later
// Part of hyprcoloc_fast (https://github.com/fast-genetics/hyprcoloc_fast). See LICENSE and THIRD_PARTY.md.
//! Pieces of R that the original leans on: comparisons with a missing value, the numbers of the
//! regional and alignment probabilities (a double on one path, a 120-bit number on the other),
//! `round(x, digits)`, `toString()` of numbers.
use fast_mpfr::Mpfr;
use std::cmp::Ordering;

pub const PREC: u32 = 120;
/// What R says when `if` or `while` is given NA.
pub const NA_COND: &str = "missing value where TRUE/FALSE needed";
/// What R says when `if` or `while` is given a condition of length zero.
pub const EMPTY_COND: &str = "argument is of length zero";

pub type L = Option<bool>;
pub fn or(a: L, b: L) -> L { match (a, b) { (Some(true), _) | (_, Some(true)) => Some(true), (Some(false), Some(false)) => Some(false), _ => None } }
pub fn and(a: L, b: L) -> L { match (a, b) { (Some(false), _) | (_, Some(false)) => Some(false), (Some(true), Some(true)) => Some(true), _ => None } }
pub fn need(c: L) -> Result<bool, String> { c.ok_or_else(|| NA_COND.to_string()) }
fn cmp(a: f64, b: f64) -> Option<Ordering> { a.partial_cmp(&b) }

/// A probability as the original holds it.
#[derive(Clone, Copy, Debug)]
pub enum Num { D(f64), M(Mpfr) }
impl Num {
    fn ord(&self, t: f64) -> Option<Ordering> { match self { Num::D(x) => cmp(*x, t), Num::M(x) => x.cmp_f64(t) } }
    pub fn le(&self, t: f64) -> L { self.ord(t).map(|o| o != Ordering::Greater) }
    pub fn lt(&self, t: f64) -> L { self.ord(t).map(|o| o == Ordering::Less) }
    pub fn ge(&self, t: f64) -> L { self.ord(t).map(|o| o != Ordering::Less) }
    pub fn gt(&self, t: f64) -> L { self.ord(t).map(|o| o == Ordering::Greater) }
    /// `asNumeric(x)`.
    pub fn f64(&self) -> f64 { match self { Num::D(x) => *x, Num::M(x) => x.to_f64() } }
    /// `asNumeric(x * d)` for a double `d`.
    pub fn times_f64(&self, d: f64) -> f64 { match self { Num::D(x) => x * d, Num::M(x) => x.mul_f64(d).to_f64() } }
}
pub fn mp(x: f64) -> Mpfr { Mpfr::from_f64(x, PREC) }
/// `exp(mpfr(x, 120))`.
pub fn mexp(x: f64) -> Mpfr { mp(x).exp() }

/// `round(x, digits)` of R 4.0.0 and later.
pub fn round(x: f64, dig: i32) -> f64 { fast_rlib::nmath::fround(x, dig as f64) }

/// `toString()` of a whole number held as a double, and of other doubles as R prints them
/// with 15 significant digits.
pub fn num_string(x: f64) -> String {
    if x == x.trunc() && x.abs() < 1e15 { format!("{}", x as i64) } else { fast_rstats::text::as_character(x) }
}
