// SPDX-License-Identifier: GPL-3.0-or-later
// Part of hyprcoloc_fast (https://github.com/fast-genetics/hyprcoloc_fast). See LICENSE and THIRD_PARTY.md.
//! `hyprcoloc()` of the R package hyprcoloc 0.0.2 (R/hyprcoloc.R and src/*.cpp), statement for
//! statement where a statement decides a number or an error. Only the code for one causal
//! variant can run in the original (`n.cvs`, `test.2`, `window.size`, `sentinel`, `epsilon`,
//! `branch.jump` and `cor.adj.priors` are fixed inside the function), and only that is here.
use crate::mat::Mat;
use crate::rr::{self, and, mexp, mp, need, or, Num, L, PREC};
use fast_base::value::{Frame, Outcome, Value, NA_REAL};
use fast_eigen::v339 as eig;
use fast_libm::{exp, log};
use fast_mpfr::Mpfr;
use fast_rlib::rng::Rng;
use fast_rstats::stats::summary as rs;

/// `trait.subset`: missing (all traits, an integer vector in R), names, integers, or numbers
/// that are not integers in R (`c(1, 2)`), which the original refuses.
#[derive(Clone, Debug, PartialEq)]
pub enum Subset { All, Names(Vec<String>), Ints(Vec<i64>), Doubles }

#[derive(Clone, Debug)]
pub struct Input {
    pub est: Mat,
    pub se: Mat,
    /// `trait.names`; None is the default, the numbers 1 to m.
    pub names: Option<Vec<String>>,
    /// `snp.id`; None is the default, the numbers 1 to Q.
    pub snp: Option<Vec<String>>,
    pub binary: Option<Vec<f64>>,
    pub subset: Subset,
    pub ld: Option<Mat>,
    pub cor: Option<Mat>,
    pub overlap: Option<Mat>,
}
#[derive(Clone, Debug)]
pub struct Opts {
    /// The original operation for operation, its errors included; off, the corrections and the
    /// speed-ups that leave the original's path of operations apply.
    pub exact: bool,
    pub bb_alg: bool,
    pub bb_selection: String,
    pub reg_steps: f64,
    /// None is `"default"`.
    pub reg_thresh: Option<f64>,
    pub align_thresh: Option<f64>,
    pub prior_1: f64,
    pub prior_c: f64,
    pub prior_12: Option<f64>,
    pub sensitivity: bool,
    pub sense_1: f64,
    pub sense_2: f64,
    pub uniform: bool,
    pub ind_traits: bool,
    pub snpscores: bool,
}
impl Default for Opts {
    fn default() -> Opts {
        Opts { exact: false, bb_alg: true, bb_selection: "regional".into(), reg_steps: 1.0, reg_thresh: None, align_thresh: None, prior_1: 1e-4, prior_c: 0.02, prior_12: None,
               sensitivity: false, sense_1: 1.0, sense_2: 2.0, uniform: false, ind_traits: false, snpscores: false }
    }
}

type R<T> = Result<T, String>;

/// The changes of the default mode, each with its own switch. `--exact` turns all of them off;
/// the environment variable HYPRCOLOC_FAST_OFF takes a list of names to turn off singly (for
/// the tests that look at one change at a time).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Changes {
    /// `sensitivity = TRUE` with independent traits and one regional step computes the two
    /// probabilities; the original stops (`object 'snps.clc' not found`).
    pub sens: bool,
    /// Independent traits with another number of regional steps: a trait left alone by the
    /// alignment step no longer stops the call (`replacement has 0 rows, data has 1`).
    pub nans: bool,
    /// `cred.sets()`: rows without a cluster are passed over, scores of which none falls below
    /// the cut-off are kept, and the scores of a call without branch and bound give one set.
    pub cred: bool,
    /// Correlated traits are left out of the alignment in their order, not in an order drawn
    /// with `sample()`: no seed is needed and the result does not depend on one.
    pub order: bool,
    /// Correlated traits without LD between variants: the alignment sum over pairs of variants
    /// is computed from one term per variant (a logical speed-up: the same sum, other last digits).
    pub align_fast: bool,
    /// More than 120 correlated traits: the triangular solve as one block (the original's
    /// result depends on the processor there).
    pub big_solve: bool,
    /// One trait or one variant: a message that says so.
    pub messages: bool,
    /// Independent traits: the two sums over variants that each trait needs at every step are
    /// taken as `sum(exp(chi) * c)` with a factor `c` per variant and trait that is computed
    /// once, where the original takes `exp()` of every term at every step (a logical speed-up:
    /// the same sums, other last digits).
    pub rapid_fast: bool,
    /// Correlated traits with an LD matrix: the exponent of a pair of variants from the
    /// factorisation of the traits of the first variant, made once per variant, and a few
    /// operations per pair, where the original factorises two matrices for every pair (a
    /// logical speed-up: the same quantity, other last digits).
    pub pair_fast: bool,
}
impl Changes {
    pub fn of(exact: bool) -> Changes {
        if exact { return Changes { sens: false, nans: false, cred: false, order: false, align_fast: false, big_solve: false, messages: false, rapid_fast: false, pair_fast: false }; }
        let off = std::env::var("HYPRCOLOC_FAST_OFF").unwrap_or_default();
        let on = |n: &str| !off.split(',').any(|x| x == n);
        Changes { sens: on("sens"), nans: on("nans"), cred: on("cred"), order: on("order"), align_fast: on("align_fast"), big_solve: on("big_solve"), messages: on("messages"), rapid_fast: on("rapid_fast"), pair_fast: on("pair_fast") }
    }
}

/// `prior(p.1, gamma, k)`.
fn prior(p1: f64, gamma: f64, k: usize) -> f64 {
    if k == 1 { return p1; }
    // i <- c(2:k), which counts down when k is below 2
    let is: Vec<f64> = if k >= 2 { (2..=k).map(|i| i as f64).collect() } else { (k..=2).rev().map(|i| i as f64).collect() };
    let g: Vec<f64> = is.iter().map(|i| 1.0 - fast_rlib::nmath::r_pow(gamma, i - 1.0)).collect();
    p1 * rs::prod(&g, false)
}

/// What `samp.reduc` hands on for a set of traits (the window is always the whole region).
struct Reduced { trts: Vec<usize>, z: Mat, w: Mat, zsq: Option<Mat>, wsq: Option<Mat>, cor: Mat, overlap: Mat }
struct Work { z: Mat, w: Mat, zsq: Option<Mat>, wsq: Option<Mat>, ld: Option<Mat>, cor: Mat, overlap: Mat, rapid: Option<RapidCache> }
/// What the "rapid" functions compute that does not depend on which traits are in: the log
/// Bayes factors `0.5 * (log(Wsq) + Zsq * (1 - Wsq))`, and per trait their maximum, the
/// exponentials `exp(labf - max)` and the sum of those.
struct RapidCache { labf: Mat, col_max: Vec<f64>, std: Mat, cs: Vec<f64>, fast: Option<RapidFast> }
/// The factors of the default mode's sums: `exp(-labf)` for the regional sum of a trait and
/// `exp(max - labf) * (colsum - exp(labf - max))` for its alignment sum; `ok` where both are
/// finite for every variant of the trait (elsewhere the original's route is taken). `absmax`,
/// `vmax`, `gmax`: per trait, the largest `|labf|`, `v` and `g`, for the error bound of a call
/// (`Bound`). `last`: the traits of the last call, its sums over traits per variant, and a bound
/// on how far those sums are from the original's.
struct RapidFast { v: Mat, g: Mat, ok: Vec<bool>, absmax: Vec<f64>, vmax: Vec<f64>, gmax: Vec<f64>, last: std::cell::RefCell<Option<(Vec<usize>, Vec<f64>, f64)>> }
/// A sum of products in eight running sums: the order is fixed, so the result does not
/// depend on the machine or on the number of threads.
fn dot8(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len().min(y.len());
    let mut acc = [0.0f64; 8];
    let chunks = n / 8;
    for c in 0..chunks { let (a, b) = (&x[c * 8..c * 8 + 8], &y[c * 8..c * 8 + 8]); for l in 0..8 { acc[l] += a[l] * b[l]; } }
    let mut s = ((acc[0] + acc[1]) + (acc[2] + acc[3])) + ((acc[4] + acc[5]) + (acc[6] + acc[7]));
    for i in chunks * 8..n { s += x[i] * y[i]; }
    s
}
impl RapidCache {
    fn with_fast(mut self) -> RapidCache {
        let (q, m) = (self.labf.r, self.labf.c);
        let v = Mat::new(q, m, self.labf.d.iter().map(|&l| exp(-l)).collect());
        let g = Mat::new(q, m, (0..q * m).map(|k| exp(self.col_max[k / q] - self.labf.d[k]) * (self.cs[k / q] - self.std.d[k])).collect());
        let ok = (0..m).map(|k| v.col(k).iter().chain(g.col(k)).all(|x| x.is_finite())).collect();
        let cmax = |x: &Mat, k: usize, f: fn(f64) -> f64| x.col(k).iter().fold(0.0f64, |a, &y| a.max(f(y)));
        let absmax = (0..m).map(|k| cmax(&self.labf, k, f64::abs)).collect();
        let vmax = (0..m).map(|k| cmax(&v, k, |y| y)).collect();
        let gmax = (0..m).map(|k| cmax(&g, k, |y| y)).collect();
        self.fast = Some(RapidFast { v, g, ok, absmax, vmax, gmax, last: std::cell::RefCell::new(None) });
        self
    }
    fn new(zsq: &Mat, wsq: &Mat) -> RapidCache {
        let labf = labf(zsq, wsq);
        let (q, m) = (labf.r, labf.c);
        // colMax: max() of a column is NA or NaN if the column holds one
        let col_max: Vec<f64> = (0..m).map(|k| rs::max(labf.col(k), false).value).collect();
        let std = Mat::new(q, m, (0..q * m).map(|k| exp(labf.d[k] - col_max[k / q])).collect());
        let cs: Vec<f64> = (0..m).map(|k| fast_base::ld::sum(std.col(k)).to_f64()).collect();
        RapidCache { labf, col_max, std, cs, fast: None }
    }
}
impl Work {
    /// `samp.reduc(Z, W, ld.matrix, trait.cor, sample.overlap, trts, ...)`; `trts` from 1.
    fn reduce(&self, trts: &[usize]) -> Reduced {
        let c: Vec<usize> = trts.iter().map(|t| t - 1).collect();
        Reduced { trts: trts.to_vec(), z: self.z.cols(&c), w: self.w.cols(&c), zsq: self.zsq.as_ref().map(|m| m.cols(&c)), wsq: self.wsq.as_ref().map(|m| m.cols(&c)), cor: self.cor.sub(&c), overlap: self.overlap.sub(&c) }
    }
}

/// The log Bayes factors of the "rapid" functions: `0.5 * (log(Wsq) + Zsq * (1 - Wsq))`.
fn labf(zsq: &Mat, wsq: &Mat) -> Mat {
    Mat::new(zsq.r, zsq.c, zsq.d.iter().zip(&wsq.d).map(|(&z, &w)| 0.5 * (log(w) + z * (1.0 - w))).collect())
}
/// `bound`: the relative error bound of `reg_prob` against the original's arithmetic (0 where
/// the original's arithmetic was used).
struct Rapid { reg_prob: f64, clc_max: usize, rm_trt: usize, scores: Vec<f64>, bound: f64 }
/// The part that `rapid.reg`, `rapid.align` and `rapid.hyprcoloc` share, for the traits `cols`
/// (columns of the cache, from 0).
/// `fast`: the default mode's factors, or None for the original's arithmetic throughout. `err`:
/// a bound on how far `sum_labf` is from the original's row sums; `ok`: false where the
/// candidate variant could not be certified (see `rapid_base`).
struct RapidBase<'a> { c: &'a RapidCache, fast: Option<&'a RapidFast>, cols: &'a [usize], sum_labf: Vec<f64>, clc_max: usize, chi: Vec<f64>, exp_chi: Vec<f64>, sum_exp_chi: f64, err: f64, ok: bool, underflow: bool }
const EPS: f64 = f64::EPSILON;
/// `rowSums` and what follows from it, for the traits `cols`: with `fast`, the default mode's
/// sums (where the cache has them); without, the original's arithmetic for every variant.
fn rapid_base<'a>(c: &'a RapidCache, cols: &'a [usize], fast: bool) -> R<RapidBase<'a>> {
    let fast = if fast { c.fast.as_ref() } else { None };
    let q = c.labf.r;
    // rowSums: each row summed over its columns in order, in long double
    let exact_row = |i: usize| -> f64 { let row: Vec<f64> = cols.iter().map(|&k| c.labf.d[k * q + i]).collect(); fast_base::ld::sum(&row).to_f64() };
    // S bounds |labf| summed over the traits of any variant: every error below is a multiple of it
    let s_of = |f: &RapidFast, t: &[usize]| t.iter().map(|&k| f.absmax[k]).sum::<f64>();
    let mut err = 0.0f64;
    let mut sum_labf: Vec<f64> = if let Some(f) = fast {
        // the default mode: the sums of the last call less the column of the trait that was
        // taken out, where the traits are those of the last call but one; a fresh sum otherwise
        let mut last = f.last.borrow_mut();
        let removed = last.as_ref().and_then(|(lc, _, _)| if lc.len() == cols.len() + 1 { let out: Vec<usize> = lc.iter().copied().filter(|k| !cols.contains(k)).collect(); if out.len() == 1 && lc.iter().filter(|k| **k != out[0]).eq(cols.iter()) { Some(out[0]) } else { None } } else { None });
        let (sums, e) = match removed {
            // one subtraction per variant: at most half an ulp of a sum below the last one's S
            Some(r) => { let (lc, s, e0) = last.as_ref().unwrap(); let col = c.labf.col(r); (s.iter().zip(col).map(|(a, b)| a - b).collect::<Vec<f64>>(), e0 + EPS * s_of(f, lc)) }
            // a sum of m doubles in order: within (m - 1) eps S of the exact sum
            None => { let mut s = vec![0.0; q]; for &k in cols { for (a, b) in s.iter_mut().zip(c.labf.col(k)) { *a += b; } } (s, cols.len() as f64 * EPS * s_of(f, cols)) }
        };
        *last = Some((cols.to_vec(), sums.clone(), e));
        // and the original's own sum (long double, then rounded) is within eps S of the exact one
        err = e + EPS * s_of(f, cols);
        sums
    } else {
        (0..q).map(exact_row).collect()
    };
    let mut ok = true;
    // The default mode: the variant with the largest sum is the candidate that is reported.
    // Where another variant's sum is equal to it but for rounding (two variants in perfect LD
    // with the same statistics), the sums of those variants are taken as the original takes
    // them, so that the same one of them is named.
    // This is certain only if no variant outside that margin can be the largest in the
    // original's sums, that is if the margin exceeds twice the bound on the sums.
    if fast.is_some() {
        if let Some(top) = sum_labf.iter().copied().filter(|x| !x.is_nan()).fold(None, |m: Option<f64>, x| Some(m.map_or(x, |y| y.max(x)))) {
            let tol = 1e-9 * (top.abs() + 1.0);
            let near: Vec<usize> = (0..q).filter(|&i| sum_labf[i] >= top - tol).collect();
            if near.len() > 1 { for &i in &near { sum_labf[i] = exact_row(i); } }
            if !(4.0 * err < tol) || !top.is_finite() { ok = false; }
        } else { ok = false; }
    }
    // which.max(): no value where every sum is missing; the original then stops further on
    let clc_max = rs::which_max(&sum_labf).ok_or_else(|| "dims [product ".to_string() + &(q * cols.len()).to_string() + "] do not match the length of object [0]")?;
    let top = sum_labf[clc_max];
    let chi: Vec<f64> = sum_labf.iter().map(|s| s - top).collect();
    let exp_chi: Vec<f64> = chi.iter().map(|&c| exp(c)).collect();
    let sum_exp_chi = rs::sum(&exp_chi, false);
    let underflow = fast.is_some() && exp_chi.iter().any(|&e| e < f64::MIN_POSITIVE);
    Ok(RapidBase { c, fast, cols, sum_labf, clc_max, chi, exp_chi, sum_exp_chi, err, ok, underflow })
}
/// How far a quantity of the default mode's sums can be from the original's, relative to its
/// value: from the error of the sums over traits (`err`, carried into `chi`, `exp(chi)`, their
/// sum and `exp(-sum.labf[clc.max])`), the rounding of the sums over variants (q + m terms)
/// and of a few operations, the terms whose `exp(chi)` underflowed (absolute, added by the
/// caller), all doubled for safety.
fn base_bound(b: &RapidBase) -> f64 {
    let (q, m) = (b.c.labf.r as f64, b.cols.len() as f64);
    let s: f64 = b.fast.map(|f| b.cols.iter().map(|&k| f.absmax[k]).sum()).unwrap_or(0.0);
    let d = 2.0 * b.err + 4.0 * EPS * s;
    2.0 * 3.0 * (d + (q + m + 64.0) * EPS)
}
/// The absolute error of sum_i exp(chi_i) f_ik where exp(chi_i) is below the smallest normal
/// double (its relative error is then unbounded): at most q times that, times the largest f.
fn underflow_abs(b: &RapidBase, fmax: f64) -> f64 {
    if b.underflow { 2.0 * b.c.labf.r as f64 * f64::MIN_POSITIVE * fmax } else { 0.0 }
}
/// Whether the largest of `v` is certainly the largest in the original's arithmetic too (it is
/// ahead of the next by more than both bounds; every value finite and the largest normal).
fn top_certified(v: &[f64], rel: f64, abs: &[f64]) -> bool {
    if v.is_empty() || v.iter().any(|x| !x.is_finite()) { return false; }
    let i = rs::which_max(v).unwrap();
    if v[i] < 1e-290 { return false; }
    v.iter().enumerate().all(|(j, &x)| j == i || v[i] - x > 4.0 * (rel * (v[i] + x) + abs[i] + abs[j]))
}
/// Whether `x` is certainly on the same side of `t` in the original's arithmetic.
fn side_certified(x: f64, t: f64, rel: f64) -> bool { x.is_finite() && (x - t).abs() > 4.0 * rel * x.abs().max(t.abs()) }
/// Whether `round(x, 4)` is certainly the same in the original's arithmetic: x is not within
/// the bound (and a relative 1e-9 more) of a boundary between two results.
fn round4_certified(x: f64, rel: f64) -> bool {
    if !x.is_finite() { return false; }
    let y = x.abs() * 1e4;
    (y - y.floor() - 0.5).abs() > 4.0 * rel * y + 1e-9 * y + 1e-12
}
fn unif(o: &Opts) -> f64 { if o.uniform { 1.0 } else { 0.0 } }
/// `sum.exp.chi / (exp(-sum.labf[clc.max] - log(prior.all)) + sum.exp.chi + (prior.sub / prior.all) * sum(sum.labf.subset))`
/// with `sum.labf.subset <- colSums(exp(chi - labf))`; also the trait that `which.max` of it names.
fn regional_of(b: &RapidBase, p1: f64, p2: f64, o: &Opts) -> (f64, Option<usize>, Vec<f64>) {
    let (q, m) = (b.c.labf.r, b.cols.len());
    let iu = unif(o);
    let p1m = p1 / q as f64;
    let prior_all = iu * p1m + (1.0 - iu) * prior(p1, p2, m);
    let prior_sub = iu * p1m + (1.0 - iu) * prior(p1, p2, m.wrapping_sub(1));
    let one = |k: usize| -> f64 {
        if let Some(f) = b.fast.filter(|f| f.ok[k]) { return dot8(&b.exp_chi, f.v.col(k)); }
        let col = b.c.labf.col(k);
        let e: Vec<f64> = (0..q).map(|i| exp(b.chi[i] - col[i])).collect();
        fast_base::ld::sum(&e).to_f64()
    };
    let sub: Vec<f64> = b.cols.iter().map(|&k| one(k)).collect();
    let rm = rs::which_max(&sub);
    let reg = b.sum_exp_chi / (exp(-b.sum_labf[b.clc_max] - log(prior_all)) + b.sum_exp_chi + (prior_sub / prior_all) * rs::sum(&sub, false));
    (reg, rm, sub)
}
/// `sum.exp.chi / (sum.exp.chi + cnst * (prior.align / prior.all) * sum(sum.tmp))` and `which.max(sum.tmp)`.
fn align_of(b: &RapidBase, p1: f64, p2: f64, o: &Opts) -> (f64, Option<usize>, Vec<f64>) {
    let (q, m) = (b.c.labf.r, b.cols.len());
    let iu = unif(o);
    let p1m = p1 / q as f64;
    let mut pm1 = p1 / (m as f64 * q as f64 * (q as f64 - 1.0));
    let cnst = if m == 2 { pm1 *= 2.0; 0.25 } else { 1.0 };
    let prior_all = iu * p1m + (1.0 - iu) * prior(p1, p2, m);
    let prior_align = iu * pm1 + (1.0 - iu) * p1 * prior(p1, p2, m.wrapping_sub(1));
    let sum_tmp: Vec<f64> = b.cols.iter().map(|&k| {
        if let Some(f) = b.fast.filter(|f| f.ok[k]) { return dot8(&b.exp_chi, f.g.col(k)); }
        let (col, std, mx, cs) = (b.c.labf.col(k), b.c.std.col(k), b.c.col_max[k], b.c.cs[k]);
        let e: Vec<f64> = (0..q).map(|i| exp((b.chi[i] - col[i]) + mx) * (cs - std[i])).collect();
        fast_base::ld::sum(&e).to_f64()
    }).collect();
    let rm = rs::which_max(&sum_tmp);
    (b.sum_exp_chi / (b.sum_exp_chi + cnst * (prior_align / prior_all) * rs::sum(&sum_tmp, false)), rm, sum_tmp)
}
// The default mode's sums decide which trait is dropped (the largest regional or alignment
// sum), whether a set is a cluster (the probabilities against their thresholds) and what is
// reported (the probabilities rounded to four digits). A call keeps the default mode's results
// only where every one of these is certified by the error bound of `base_bound`; otherwise,
// and always with two traits or fewer (where the sums of the two traits are equal but for their
// rounding), the whole call is made again with the original's arithmetic, row sums included,
// and gives what the exact mode gives.
/// `thresh`: the threshold the probability is compared with; `exact` asks for the original's
/// arithmetic.
fn rapid_reg(c: &RapidCache, cols: &[usize], p1: f64, p2: f64, o: &Opts, thresh: f64, exact: bool) -> R<Rapid> {
    let go = |fast: bool| -> R<(Rapid, bool)> {
        let b = rapid_base(c, cols, fast)?;
        let (reg, rm, sub) = regional_of(&b, p1, p2, o);
        let scores: Vec<f64> = b.exp_chi.iter().map(|e| e / b.sum_exp_chi).collect();
        let rel = if b.fast.is_some() { base_bound(&b) } else { 0.0 };
        let certified = b.fast.is_none() || (b.ok && cols.len() > 2 && {
            let f = b.fast.unwrap();
            let abs: Vec<f64> = cols.iter().map(|&k| underflow_abs(&b, f.vmax[k])).collect();
            let rel_reg = rel + abs.iter().sum::<f64>() / rs::sum(&sub, false).max(f64::MIN_POSITIVE);
            top_certified(&sub, rel, &abs) && side_certified(reg, thresh, rel_reg) && round4_certified(reg, rel_reg) && round4_certified(scores[b.clc_max], rel)
        });
        let rel_out = if b.fast.is_some() { rel + 1e-9 } else { 0.0 };
        Ok((Rapid { reg_prob: reg, clc_max: b.clc_max, rm_trt: rm.map(|r| r + 1).unwrap_or(0), scores, bound: rel_out }, certified))
    };
    if exact || c.fast.is_none() || cols.len() <= 2 { return Ok(go(false)?.0); }
    let (r, certified) = go(true)?;
    if certified { Ok(r) } else { Ok(go(false)?.0) }
}
/// The alignment probability, the trait `which.max` names (from 1, 0 for none), and the
/// relative error bound of the probability (0 where the original's arithmetic was used).
/// `thresh` and `exact` as for `rapid_reg`.
fn rapid_align(c: &RapidCache, cols: &[usize], p1: f64, p2: f64, o: &Opts, thresh: f64, exact: bool) -> R<(f64, usize, f64)> {
    let go = |fast: bool| -> R<(f64, usize, f64, bool)> {
        let b = rapid_base(c, cols, fast)?;
        let (a, rm, tmp) = align_of(&b, p1, p2, o);
        let rel = if b.fast.is_some() { base_bound(&b) } else { 0.0 };
        let certified = b.fast.is_none() || (b.ok && cols.len() > 2 && {
            let f = b.fast.unwrap();
            let abs: Vec<f64> = cols.iter().map(|&k| underflow_abs(&b, f.gmax[k])).collect();
            let rel_a = rel + abs.iter().sum::<f64>() / rs::sum(&tmp, false).max(f64::MIN_POSITIVE);
            top_certified(&tmp, rel, &abs) && side_certified(a, thresh, rel_a) && round4_certified(a, rel_a)
        });
        Ok((a, rm.map(|r| r + 1).unwrap_or(0), if b.fast.is_some() { rel + 1e-9 } else { 0.0 }, certified))
    };
    if exact || c.fast.is_none() || cols.len() <= 2 { let r = go(false)?; return Ok((r.0, r.1, r.2)); }
    let r = go(true)?;
    if r.3 { Ok((r.0, r.1, r.2)) } else { let r = go(false)?; Ok((r.0, r.1, r.2)) }
}

/// What the C++ routines `regional1ind` and `regional1` return: the largest exponent, the sum
/// of exp(exponent - largest), the variant of the largest (from 1), and the scores of the
/// variants when all traits are in.
pub struct Regional1 { pub max: f64, pub sum: f64, pub at: f64, pub scores: Option<Vec<f64>> }
fn regional_tail(out: &[f64], all: bool) -> Regional1 {
    let (max, at) = eig::max_coeff_index(out);
    let shifted: Vec<f64> = out.iter().map(|x| x - max * 1.0).collect();
    let mut e = vec![0.0; out.len()];
    eig::exp_assign(&shifted, &mut e);
    let sum = eig::sum(&e);
    Regional1 { max, sum, at: (at + 1) as f64, scores: if all { Some(e.iter().map(|x| x / sum).collect()) } else { None } }
}
/// `regional1ind(Zsq, Wsq, trt.clc)`; `trt` holds trait numbers from 1.
pub fn regional1ind(zsq: &Mat, wsq: &Mat, trt: &[usize]) -> Regional1 {
    let (q, k) = (zsq.r, trt.len());
    let mut out = vec![0.0; q];
    let (mut tz, mut tw) = (vec![0.0; k], vec![0.0; k]);
    for i in 0..q {
        for (a, &t) in trt.iter().enumerate() { tz[a] = zsq.at(i, t - 1); tw[a] = 1.0 - wsq.at(i, t - 1); }
        let p = eig::prod_seq(k, |a| wsq.at(i, trt[a] - 1));
        out[i] = 0.5 * log(p) + 0.5 * eig::dot(&tz, &tw);
    }
    regional_tail(&out, k == zsq.c)
}

/// A row of the data frame that `regional.ABF` returns.
#[derive(Clone, Debug, Default)]
struct RegRes { log_sum_full: f64, log_sum_all: f64, log_max_snp_full: f64, traits: Option<String>, snps: Option<String>, nans: f64, reg_only_trts: Option<String> }
/// `combn(m, k)`: the subsets of 1..m of size k, in R's order.
fn combn(m: usize, k: usize) -> Vec<Vec<usize>> {
    let mut out = Vec::new();
    if k > m { return out; }
    let mut c: Vec<usize> = (1..=k).collect();
    loop {
        out.push(c.clone());
        let mut i = k;
        while i > 0 && c[i - 1] == m - k + i { i -= 1; }
        if i == 0 { break; }
        c[i - 1] += 1;
        for j in i..k { c[j] = c[j - 1] + 1; }
    }
    out
}
fn join(v: &[usize]) -> String { v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(", ") }

/// `regional.ABF(...)` for one causal variant (`flag = 0`, `test.2 = 0`).
fn regional_abf(red: &Reduced, reg_thresh: f64, p1: f64, p2: f64, reg_steps: f64, o: &Opts, ind: bool) -> R<(RegRes, Vec<f64>)> {
    let (m, q) = (red.z.c, red.z.r);
    let cor = Mat::new(m, m, red.cor.d.iter().zip(&red.overlap.d).map(|(a, b)| a * b).collect());
    let reg_steps = if reg_steps > m as f64 { m as f64 } else { reg_steps };
    let iu = unif(o);
    let p1m = p1 / q as f64;
    let zero = Mpfr::zero(false, PREC);
    let (mut sum_max, mut sum_all, mut mx_k) = (zero, zero, zero);
    let (mut sum_full, mut max_abf, mut sum_abf) = (zero, zero, zero);
    let mut res = RegRes::default();
    let mut scores: Vec<f64> = Vec::new();
    let mut nas = 0.0;
    let mut reg_prob = Num::D(1.0);
    let mut i = m as i64;
    let mut count = 0.0;
    while need(and(reg_prob.gt(reg_thresh), Some(i > 0)))? {
        let level = i as usize;
        let sets = combn(m, level);
        count += sets.len() as f64;
        let prior1 = iu * p1m + (1.0 - iu) * prior(p1, p2, level);
        for set in &sets {
            let out = if ind { regional1ind(red.zsq.as_ref().unwrap(), red.wsq.as_ref().unwrap(), set) } else { crate::hypr::regional1(&red.z, &red.w, set, &cor, Changes::of(o.exact).big_solve)? };
            max_abf = mexp(out.max).mul_f64(prior1);
            sum_abf = max_abf.mul_f64(out.sum);
            if level != m {
                if need(mx_k.lt(&sum_abf))? { mx_k = sum_abf; res.reg_only_trts = Some(join(set)); }
            } else if let Some(s) = out.scores { scores = s; }
            if !sum_abf.is_nan() {
                sum_all = sum_all.add(&sum_abf);
                if need(sum_max.lt(&sum_abf))? { sum_max = sum_abf; res.traits = Some(join(set)); res.snps = Some(rr::num_string(out.at)); }
            } else { nas += 1.0; }
        }
        if level == m {
            sum_full = sum_all;
            res.log_sum_full = sum_abf.log().to_f64();
            res.log_max_snp_full = max_abf.log().to_f64();
        }
        reg_prob = Num::M(sum_full.div(&sum_all));
        i -= 1;
        if reg_steps != 0.0 && i as f64 == m as f64 - reg_steps - 1.0 { i = 0; }
    }
    // if (jmp == 1 | sum.ABF.full.1 / mx.ABF.k >= (1 / min(9, m)) * count): only its NA matters here
    need(or(Some(false), Num::M(sum_full.div(&mx_k)).ge((1.0 / (m.min(9) as f64)) * count)))?;
    res.log_sum_all = sum_all.log().to_f64();
    res.nans = nas;
    let _ = sum_max;
    Ok((res, scores))
}

/// The plain path: every product of the original as a full matrix product (set by the
/// environment variable HYPRCOLOC_FAST_PLAIN, for the tests).
fn plain() -> bool { static P: std::sync::OnceLock<bool> = std::sync::OnceLock::new(); *P.get_or_init(|| std::env::var("HYPRCOLOC_FAST_PLAIN").is_ok()) }
/// `Wdiag * sigZ * Wdiag`. The products with a diagonal matrix add zeros to one product, so
/// the coefficient is `(w[a] * sig[a, b]) * w[b]` when every number is finite.
fn adj_matrix(sig: &eig::Mat, w: &[f64]) -> eig::Mat {
    let n = sig.r;
    if plain() || w.iter().any(|x| !x.is_finite()) || sig.d.iter().any(|x| !x.is_finite()) {
        let mut wd = eig::Mat::zeros(n, n);
        for i in 0..n { wd.set(i, i, w[i]); }
        return eig::mat_mul(&eig::mat_mul(&wd, sig), &wd);
    }
    let mut adj = eig::Mat::zeros(n, n);
    for b in 0..n { for a in 0..n { adj.d[b * n + a] = (w[a] * sig.d[b * n + a]) * w[b]; } }
    adj
}
/// The exponent of the Bayes factor of one row of Z and W under the correlation `sig` of the
/// estimates, as `regional1` and `align1` compute it; `zl` is `sigZ.llt().matrixL().solve(I)`.
fn bf_exponent(sig: &eig::Mat, zl: &eig::Mat, zltzl: &eig::Mat, z: &[f64], w: &[f64], big: bool) -> R<f64> {
    let n = sig.r;
    let (zal, siginv) = bf_parts(sig, zltzl, w, big)?;
    Ok(-log(eig::prod_seq(n, |i| zl.at(i, i)) / eig::prod_seq(n, |i| zal.at(i, i))) + eig::row_quad(z, &siginv))
}
/// The buffers of `factor` and `bf_exponent` for matrices of `d` rows (fewer than 32), and the
/// two as one function on fast_core's kernels that write into buffers.
struct PairWork { d: usize, sig: Vec<f64>, l: Vec<f64>, zl: Vec<f64>, zltzl: Vec<f64>, adj: Vec<f64>, sum: Vec<f64>, zal: Vec<f64>, t1: Vec<f64>, c: Vec<f64>, siginv: Vec<f64>, scratch: Vec<f64> }
impl PairWork {
    fn new(d: usize, sig: &[f64]) -> PairWork {
        let z = || vec![0.0; d * d];
        PairWork { d, sig: sig.to_vec(), l: z(), zl: z(), zltzl: z(), adj: z(), sum: z(), zal: z(), t1: z(), c: z(), siginv: z(), scratch: z() }
    }
    /// The exponent of `bf_exponent` for the matrix in `sig` (every number of it, and of `w`, finite).
    fn exponent(&mut self, z: &[f64], w: &[f64]) -> f64 {
        let d = self.d;
        let identity = |m: &mut [f64]| { for x in m.iter_mut() { *x = 0.0; } for i in 0..d { m[i * d + i] = 1.0; } };
        // factor(): sigZ.llt().matrixL().solve(I) and its ZL.transpose() * ZL
        self.l.copy_from_slice(&self.sig);
        eig::llt_in_place(&mut self.l, d, &mut self.scratch);
        identity(&mut self.zl);
        eig::solve_lower_in_place(&self.l, d, &mut self.zl, d);
        eig::tmat_mul_into(&self.zl, d, d, &self.zl, d, &mut self.zltzl);
        // bf_parts()
        for b in 0..d { for a in 0..d { self.adj[b * d + a] = (w[a] * self.sig[b * d + a]) * w[b]; } }
        for k in 0..d * d { self.sum[k] = self.sig[k] + self.adj[k]; }
        eig::llt_in_place(&mut self.sum, d, &mut self.scratch);
        identity(&mut self.zal);
        eig::solve_lower_in_place(&self.sum, d, &mut self.zal, d);
        eig::tmat_mul_into(&self.zal, d, d, &self.zal, d, &mut self.t1);
        eig::scaled_mat_mul_into(0.5, &self.t1, d, d, &self.adj, d, true, &mut self.c);
        eig::mat_mul_into(&self.c, d, d, &self.zltzl, d, &mut self.siginv);
        let (zl, zal) = (&self.zl, &self.zal);
        -log(eig::prod_seq(d, |i| zl[i * d + i]) / eig::prod_seq(d, |i| zal[i * d + i])) + eig::row_quad_of(z, &self.siginv)
    }
}
/// The two matrices of `bf_exponent` that depend on W: the inverse of the factor of
/// `sigZ + Wdiag * sigZ * Wdiag`, and the matrix of the quadratic form.
fn bf_parts(sig: &eig::Mat, zltzl: &eig::Mat, w: &[f64], big: bool) -> R<(eig::Mat, eig::Mat)> {
    let n = sig.r;
    let adj = adj_matrix(sig, w);
    let sum = eig::Mat::new(n, n, sig.d.iter().zip(&adj.d).map(|(a, b)| a + b).collect());
    let zal = solve_identity(&eig::llt(&sum)?.0, big)?;
    let c = eig::scaled_mat_mul(0.5, &eig::tmat_mul(&zal, &zal), &adj, true);
    let siginv = eig::mat_mul(&c, zltzl);
    Ok((zal, siginv))
}
/// `L.solve(I)`; above the size at which Eigen's blocks follow the processor, only if `big`.
fn solve_identity(l: &eig::Mat, big: bool) -> R<eig::Mat> {
    let id = eig::Mat::identity(l.r);
    if l.r > eig::SOLVE_MAX {
        if big { return Ok(eig::solve_lower_one_block(l, &id)); }
        return Err(format!("{} correlated traits: above {} the last digits of the original depend on the cache size of the processor it runs on (Eigen's triangular solve is cut into blocks by it), so --exact has no single answer to reproduce; without --exact the solve is made in one block", l.r, eig::SOLVE_MAX));
    }
    eig::solve_lower(l, &id)
}
/// `sigZ.llt().matrixL().solve(I)` and its `ZL.transpose() * ZL`.
fn factor(sig: &eig::Mat, big: bool) -> R<(eig::Mat, eig::Mat)> {
    let zl = solve_identity(&eig::llt(sig)?.0, big)?;
    let t = eig::tmat_mul(&zl, &zl);
    Ok((zl, t))
}
/// `regional1(Z, W, trt.clc, trait.cor, epsilon = 0)`: every trait is in the matrices, and a
/// trait that is not in `trt` has W = 0.
pub fn regional1(z: &Mat, w: &Mat, trt: &[usize], cor: &Mat, big: bool) -> R<Regional1> {
    use rayon::prelude::*;
    let (q, m) = (z.r, z.c);
    let sig = eig::Mat::new(m, m, cor.d.iter().map(|x| x + 0.0).collect());
    let (zl, zltzl) = factor(&sig, big)?;
    let inn: Vec<bool> = (0..m).map(|t| trt.contains(&(t + 1))).collect();
    let out: Vec<f64> = (0..q).into_par_iter().map(|i| {
        let zr: Vec<f64> = (0..m).map(|t| z.at(i, t)).collect();
        let wr: Vec<f64> = (0..m).map(|t| if inn[t] { w.at(i, t) } else { 0.0 * w.at(i, t) }).collect();
        bf_exponent(&sig, &zl, &zltzl, &zr, &wr, big)
    }).collect::<R<Vec<f64>>>()?;
    Ok(regional_tail(&out, trt.len() == m))
}
/// `align1(Z, W, 1, trt.clc, trt.no.clc, trait.cor, ld.matrix, epsilon = 0)`: for every ordered
/// pair of variants, the traits of `co` at the first and the trait `no` at the second. Returns
/// the largest exponent and the sum of exp(exponent - largest).
pub fn align1(z: &Mat, w: &Mat, co: &[usize], no: usize, cor: &Mat, ld: Option<&Mat>, ch: &Changes) -> R<(f64, f64)> {
    use rayon::prelude::*;
    let q = z.r;
    let d = co.len() + 1;
    let big = ch.big_solve;
    if ch.align_fast && q >= 2 && ld.map(|l| (0..q).all(|j| (0..q).all(|i| i == j || l.at(i, j) == 0.0))).unwrap_or(true) {
        return align1_no_ld(z, w, co, no, cor, big);
    }
    if ch.pair_fast { if let Some(l) = ld { if let Some(r) = align1_ld_fast(z, w, co, no, cor, l) { return Ok(r); } } }
    let idx: Vec<usize> = co.iter().map(|t| t - 1).chain(std::iter::once(no - 1)).collect();
    let mut sig0 = eig::Mat::zeros(d, d);
    for a in 0..d { for b in 0..d { sig0.set(a, b, cor.at(idx[a], idx[b]) + 0.0); } }
    let tet: Vec<f64> = (0..d).map(|b| sig0.at(d - 1, b)).collect();
    // the correlation matrix of a pair: the last row and column are the LD of the two variants
    // times the last row of the traits' matrix, with 1 on the diagonal
    let sig_of = |rho: f64| -> eig::Mat { let mut s = sig0.clone(); for b in 0..d { let v = if b == d - 1 { 1.0 } else { rho * tet[b] }; s.set(d - 1, b, v); s.set(b, d - 1, v); } s };
    // without an LD matrix every pair has the same matrix: its factor is computed once
    let fixed = match ld { None => { let s = sig_of(0.0); let f = factor(&s, big)?; Some((s, f.0, f.1)) } Some(_) => None };
    // Without an LD matrix the trait that is left out has zeros in its row and column of the
    // pair's matrix. Every product and sum of the original then adds exact zeros between the
    // other traits and that one, so each of its intermediate numbers belongs either to the
    // first variant (the other traits) or to the second (the trait left out), and the exponent
    // of a pair is put together from the two as the original's last operations do: the same
    // bits, from one factorisation per variant instead of one per pair. Not on the plain path,
    // and not where a number is not finite (a zero times it is then not a zero).
    let finite = |m: &Mat| idx.iter().all(|&t| m.col(t).iter().all(|x| x.is_finite()));
    if let (Some((s, zl, t)), false, true) = (&fixed, plain(), finite(z) && finite(w) && s_finite(cor)) {
        let pzl = eig::prod_seq(d, |a| zl.at(a, a));
        let first: Vec<(f64, f64)> = (0..q).into_par_iter().map(|i| {
            let (mut zr, mut wr) = (vec![0.0; d], vec![0.0; d]);
            for (a, &c) in idx[..d - 1].iter().enumerate() { zr[a] = z.at(i, c); wr[a] = w.at(i, c); }
            let (zal, siginv) = bf_parts(s, t, &wr, big)?;
            Ok((eig::prod_seq(d - 1, |a| zal.at(a, a)), eig::row_quad(&zr, &siginv)))
        }).collect::<R<Vec<(f64, f64)>>>()?;
        let second: Vec<(f64, f64)> = (0..q).into_par_iter().map(|j| {
            let mut wr = vec![0.0; d];
            wr[d - 1] = w.at(j, no - 1);
            let (zal, siginv) = bf_parts(s, t, &wr, big)?;
            let zj = z.at(j, no - 1);
            Ok((zal.at(d - 1, d - 1), (0.0 + 1.0 * (siginv.at(d - 1, d - 1) * zj)) * zj))
        }).collect::<R<Vec<(f64, f64)>>>()?;
        if first.iter().chain(&second).all(|(a, b)| a.is_finite() && b.is_finite()) {
            let rows: Vec<Vec<f64>> = (0..q).into_par_iter().map(|i| (0..q).filter(|&j| j != i).map(|j| -log(pzl / (first[i].0 * second[j].0)) + (first[i].1 + second[j].1)).collect()).collect();
            let out: Vec<f64> = rows.into_iter().flatten().collect();
            if out.is_empty() { return Err("you are using an empty matrix".into()); }
            let max = eig::max_coeff(&out);
            let shifted: Vec<f64> = out.iter().map(|x| x - max * 1.0).collect();
            return Ok((max, eig::exp_sum(&shifted)));
        }
    }
    // With an LD matrix every pair has its own matrix. Its exponent is computed with the same
    // kernels writing into buffers that are made once per variant (`PairWork`): the same
    // operations and bits without the allocations of a matrix per step. Not on the plain path,
    // for 32 traits or more (the factorisation is then blocked), or where a number is not finite.
    let in_buffers = fixed.is_none() && !plain() && d < 32 && sig0.d.iter().all(|x| x.is_finite());
    let rows: Vec<Vec<f64>> = (0..q).into_par_iter().map(|i| {
        let (mut zr, mut wr) = (vec![0.0; d], vec![0.0; d]);
        for (a, &t) in idx[..d - 1].iter().enumerate() { zr[a] = z.at(i, t); wr[a] = w.at(i, t); }
        let mut out = Vec::with_capacity(q.saturating_sub(1));
        let mut work = if in_buffers { Some(PairWork::new(d, &sig0.d)) } else { None };
        for j1 in 0..q {
            if j1 == i { continue; }
            zr[d - 1] = z.at(j1, no - 1); wr[d - 1] = w.at(j1, no - 1);
            if let (Some(pw), Some(l)) = (work.as_mut(), ld) {
                let rho = l.at(i, j1);
                if rho.is_finite() && wr.iter().all(|x| x.is_finite()) {
                    for b in 0..d { let v = if b == d - 1 { 1.0 } else { rho * tet[b] }; pw.sig[b * d + d - 1] = v; pw.sig[(d - 1) * d + b] = v; }
                    out.push(pw.exponent(&zr, &wr));
                    continue;
                }
            }
            out.push(match (&fixed, ld) {
                (Some((s, zl, t)), _) => bf_exponent(s, zl, t, &zr, &wr, big)?,
                (None, Some(l)) => { let s = sig_of(l.at(i, j1)); let (zl, t) = factor(&s, big)?; bf_exponent(&s, &zl, &t, &zr, &wr, big)? }
                (None, None) => unreachable!(),
            });
        }
        Ok(out)
    }).collect::<R<Vec<Vec<f64>>>>()?;
    let out: Vec<f64> = rows.into_iter().flatten().collect();
    if out.is_empty() { return Err("you are using an empty matrix".into()); }
    let max = eig::max_coeff(&out);
    let shifted: Vec<f64> = out.iter().map(|x| x - max * 1.0).collect();
    Ok((max, eig::exp_sum(&shifted)))
}

fn s_finite(m: &Mat) -> bool { m.d.iter().all(|x| x.is_finite()) }
/// The lower Cholesky factor of a symmetric matrix of `n` rows (row after row), in place;
/// `None` unless every pivot is positive and finite.
fn chol_rows(a: &mut [f64], n: usize) -> Option<()> {
    for i in 0..n {
        for j in 0..=i {
            let mut x = a[i * n + j];
            for t in 0..j { x -= a[i * n + t] * a[j * n + t]; }
            if i == j { if !(x > 0.0 && x.is_finite()) { return None; } a[i * n + i] = x.sqrt(); } else { a[i * n + j] = x / a[j * n + j]; }
        }
    }
    Some(())
}
/// `L^-1 b` for the factor of `chol_rows`.
fn fwd_rows(l: &[f64], n: usize, b: &[f64]) -> Vec<f64> {
    let mut y = vec![0.0; n];
    for i in 0..n { let mut x = b[i]; for t in 0..i { x -= l[i * n + t] * y[t]; } y[i] = x / l[i * n + i]; }
    y
}
/// `align1` with an LD matrix, in the default mode. The exponent of a pair is
/// `-0.5 * log(det(S + W S W) / det(S)) + 0.5 * (z S^-1 z' - z (S + W S W)^-1 z')` (the
/// original's `0.5 (S + W S W)^-1 (W S W) S^-1` is `0.5 (S^-1 - (S + W S W)^-1)`), where S is
/// the correlation of the traits with, for the trait left out, the LD of the two variants
/// times its correlations. Only the last row of S and of `S + W S W` changes with the second
/// variant, so the factors of the leading blocks are made once per first variant and the last
/// row of each factor follows from them. `None` where a matrix is not positive definite or a
/// number is not finite: the original's route is then taken.
fn align1_ld_fast(z: &Mat, w: &Mat, co: &[usize], no: usize, cor: &Mat, ld: &Mat) -> Option<(f64, f64)> {
    use rayon::prelude::*;
    let (q, k) = (z.r, co.len());
    if k == 0 || q < 2 { return None; }
    let idx: Vec<usize> = co.iter().map(|t| t - 1).collect();
    let dotv = |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).map(|(x, y)| x * y).sum() };
    let mut s0 = vec![0.0; k * k];
    for a in 0..k { for b in 0..k { s0[a * k + b] = cor.at(idx[a], idx[b]); } }
    let t: Vec<f64> = idx.iter().map(|&b| cor.at(no - 1, b)).collect();
    let mut l0 = s0.clone();
    chol_rows(&mut l0, k)?;
    let u = fwd_rows(&l0, k, &t);
    let uu = dotv(&u, &u);
    let log0: f64 = (0..k).map(|a| log(l0[a * k + a])).sum();
    let rows: Option<Vec<Vec<f64>>> = (0..q).into_par_iter().map(|i| {
        let zc: Vec<f64> = idx.iter().map(|&c| z.at(i, c)).collect();
        let wc: Vec<f64> = idx.iter().map(|&c| w.at(i, c)).collect();
        let y = fwd_rows(&l0, k, &zc);
        let (n2s0, uy) = (dotv(&y, &y), dotv(&u, &y));
        let mut lm = vec![0.0; k * k];
        for a in 0..k { for b in 0..k { lm[a * k + b] = s0[a * k + b] * (1.0 + wc[a] * wc[b]); } }
        chol_rows(&mut lm, k)?;
        let logd: f64 = (0..k).map(|a| log(lm[a * k + a])).sum::<f64>() - log0;
        let tw: Vec<f64> = t.iter().zip(&wc).map(|(a, b)| a * b).collect();
        let (pv, qv, ym) = (fwd_rows(&lm, k, &t), fwd_rows(&lm, k, &tw), fwd_rows(&lm, k, &zc));
        let (pp, pq, qq, pym, qym, n2m0) = (dotv(&pv, &pv), dotv(&pv, &qv), dotv(&qv, &qv), dotv(&pv, &ym), dotv(&qv, &ym), dotv(&ym, &ym));
        let base = 0.5 * (n2s0 - n2m0) - logd;
        let mut out = Vec::with_capacity(q - 1);
        for j in 0..q {
            if j == i { continue; }
            let (rho, zj, wj) = (ld.at(i, j), z.at(j, no - 1), w.at(j, no - 1));
            let r2 = rho * rho;
            let ls2 = 1.0 - r2 * uu;
            let lm2 = 1.0 + wj * wj - r2 * (pp + 2.0 * wj * pq + wj * wj * qq);
            if !(ls2 > 0.0 && lm2 > 0.0) { return None; }
            let (rs, rm) = (zj - rho * uy, zj - rho * (pym + wj * qym));
            let e = base - 0.5 * log(lm2 / ls2) + 0.5 * (rs * rs / ls2 - rm * rm / lm2);
            if !e.is_finite() { return None; }
            out.push(e);
        }
        Some(out)
    }).collect();
    let rows = rows?;
    let max = rows.iter().flatten().fold(f64::NEG_INFINITY, |a, &b| a.max(b));
    let sums: Vec<f64> = rows.par_iter().map(|r| r.iter().map(|x| exp(x - max)).sum::<f64>()).collect();
    Some((max, sums.iter().sum()))
}

/// `align1` when the two variants of a pair are not in LD (no LD matrix was given): the trait
/// that is left out is then independent of the others in the pair's matrix, and the exponent of
/// a pair is a term of the first variant (the other traits there) plus a term of the second (the
/// trait left out there). The largest exponent and the sum over the ordered pairs of two
/// different variants follow from the two lists of terms.
fn align1_no_ld(z: &Mat, w: &Mat, co: &[usize], no: usize, cor: &Mat, big: bool) -> R<(f64, f64)> {
    use rayon::prelude::*;
    let q = z.r;
    let k = co.len();
    let idx: Vec<usize> = co.iter().map(|t| t - 1).collect();
    let mut sig = eig::Mat::zeros(k, k);
    for a in 0..k { for b in 0..k { sig.set(a, b, cor.at(idx[a], idx[b]) + 0.0); } }
    let (zl, zltzl) = factor(&sig, big)?;
    let a: Vec<f64> = (0..q).into_par_iter().map(|i| {
        let zr: Vec<f64> = idx.iter().map(|&t| z.at(i, t)).collect();
        let wr: Vec<f64> = idx.iter().map(|&t| w.at(i, t)).collect();
        bf_exponent(&sig, &zl, &zltzl, &zr, &wr, big)
    }).collect::<R<Vec<f64>>>()?;
    let b: Vec<f64> = (0..q).map(|j| { let (zj, wj) = (z.at(j, no - 1), w.at(j, no - 1)); let w2 = wj * wj; -0.5 * log(1.0 + w2) + 0.5 * zj * zj * (w2 / (1.0 + w2)) }).collect();
    if a.iter().chain(&b).any(|x| x.is_nan()) { return Ok((f64::NAN, f64::NAN)); }
    // the two largest of each list: the largest sum over two different variants
    let top2 = |v: &[f64]| -> (usize, f64, f64) { let mut i1 = 0; for (i, &x) in v.iter().enumerate() { if x > v[i1] { i1 = i; } } let second = v.iter().enumerate().filter(|(i, _)| *i != i1).map(|(_, &x)| x).fold(f64::NEG_INFINITY, f64::max); (i1, v[i1], second) };
    let ((ia, a1, a2), (ib, b1, b2)) = (top2(&a), top2(&b));
    let max = if ia != ib { a1 + b1 } else { (a1 + b2).max(a2 + b1) };
    // sum over i != j of exp(a_i + b_j - max) = sum_i exp(a_i + log(sum over j != i of exp(b_j)) - max).
    // The inner sum is the sum over all j less the term of i; for the variant with the largest
    // b that difference would lose every digit, so its sum is taken directly, from the second
    // largest. (The product of the two full sums less the diagonal cancels the same way when
    // one variant is the largest of both lists.)
    let _ = a2;
    let eb: f64 = b.iter().map(|x| exp(x - b1)).sum();
    let lb_without_top = b2 + log(b.iter().enumerate().filter(|(j, _)| *j != ib).map(|(_, x)| exp(x - b2)).sum::<f64>());
    let sum: f64 = (0..q).map(|i| { let inner = if i == ib { lb_without_top } else { b1 + log(eb - exp(b[i] - b1)) }; exp(a[i] + inner - max) }).sum();
    Ok((max, sum))
}

struct AlignRes { log_sum: f64, trait_no_clc: Option<String>, nans: f64 }
/// `align.ABF.1(...)`: only called for traits that are not independent.
fn align_abf_1(red: &Reduced, ld: Option<&Mat>, p1: f64, p2: f64, o: &Opts, rng: &mut Option<Rng>) -> R<AlignRes> {
    let (m, q) = (red.z.c, red.z.r);
    let cor = Mat::new(m, m, red.cor.d.iter().zip(&red.overlap.d).map(|(a, b)| a * b).collect());
    let iu = unif(o);
    let mut pm1 = p1 / (m as f64 * q as f64 * (q as f64 - 1.0));
    if m == 2 { pm1 *= 2.0; }
    let prior_algn = iu * pm1 + (1.0 - iu) * p1 * prior(p1, p2, m - 1);
    let zero = Mpfr::zero(false, PREC);
    let (mut overall, mut sum) = (zero, zero);
    let mut res = AlignRes { log_sum: 0.0, trait_no_clc: None, nans: 0.0 };
    let ch = Changes::of(o.exact);
    // trt.combn <- sample(c(1:m)), drawn whatever m is
    let order: Vec<usize> = if ch.order { (1..=m).collect() } else {
        let Some(r) = rng.as_mut() else { return Err("with --exact the order of correlated traits is drawn with R's sample(), as in the original: give --seed".into()) };
        r.sample(&(1..=m).map(|k| k as f64).collect::<Vec<_>>(), None, false)?.iter().map(|&x| x as usize).collect()
    };
    let all: Vec<usize> = (1..=m).collect();
    if m > 2 {
        for &no in &order {
            let co: Vec<usize> = all.iter().copied().filter(|&t| t != no).collect();
            let (mx, sm) = align1(&red.z, &red.w, &co, no, &cor, ld, &ch)?;
            let tmp = mexp(mx).mul_f64(prior_algn).mul_f64(sm);
            if !tmp.is_nan() {
                sum = sum.add(&tmp);
                if need(overall.lt(&tmp))? { overall = tmp; res.trait_no_clc = Some(rr::num_string(no as f64)); }
            } else { res.nans += 1.0; }
        }
    } else {
        let (mx, sm) = align1(&red.z, &red.w, &[2], 1, &cor, ld, &ch)?;
        let tmp = mexp(mx).mul_f64(prior_algn).mul_f64(sm);
        if !tmp.is_nan() { sum = sum.add(&tmp).div_f64(2.0); res.trait_no_clc = Some("1".into()); } else { res.nans += 1.0; }
    }
    res.log_sum = sum.log().to_f64();
    Ok(res)
}

fn dbl(v: Vec<f64>) -> Value { Value::dbl(v) }
fn chr(v: Vec<Option<String>>) -> Value { Value::Str(v, None) }
/// A column that was never given a value: logical NA in R, written like any other NA.
fn na_col(n: usize) -> Value { Value::Lgl(vec![None; n], None) }
fn col_dbl(v: &[Option<f64>]) -> Value { if v.iter().all(|x| x.is_none()) { na_col(v.len()) } else { dbl(v.iter().map(|x| x.unwrap_or(NA_REAL)).collect()) } }
fn col_chr(v: &[Option<String>]) -> Value { if v.iter().all(|x| x.is_none()) { na_col(v.len()) } else { chr(v.to_vec()) } }
fn round4(v: &mut [Option<f64>]) { for x in v.iter_mut().flatten() { *x = rr::round(*x, 4); } }

/// One row of the branch-and-bound result.
#[derive(Clone, Debug, Default)]
struct Row { iteration: Option<f64>, traits: Option<String>, post: Option<f64>, reg: Option<f64>, snp: Option<String>, explained: Option<f64>, dropped: Option<String>, nans: Option<f64> }

/// `hyprcoloc(effect.est, effect.se, ...)`. `rng` is R's generator after `set.seed()`: the
/// original calls `sample()` when traits are correlated.
pub fn hyprcoloc(inp: &Input, o: &Opts, rng: &mut Option<Rng>) -> Outcome {
    let mut warnings = Vec::new();
    let value = run(inp, o, rng, &mut warnings);
    Outcome { warnings, value }
}

fn has_na(m: &Mat) -> bool { m.d.iter().any(|x| x.is_nan()) }

fn run(inp: &Input, o: &Opts, rng: &mut Option<Rng>, warn: &mut Vec<String>) -> R<Value> {
    let (q0, m0) = (inp.est.r, inp.est.c);
    if has_na(&inp.est) { return Err("there are missing values in effect.est".into()); }
    if has_na(&inp.se) { return Err("there are missing values in effect.se".into()); }
    if inp.se.d.iter().any(|&x| x == 0.0) { return Err("there are zero values in effect.se".into()); }
    let binary: Vec<f64> = inp.binary.clone().unwrap_or_else(|| vec![0.0; m0]);
    if binary.iter().any(|x| x.is_nan()) { return Err("there are missing values in binary.outcomes".into()); }
    if binary.iter().any(|&x| x != 0.0 && x != 1.0) { return Err("there are missing values in binary.outcomes".into()); }
    if let Some(l) = &inp.ld { if has_na(l) { return Err("there are missing values in ld.matrix".into()); } }
    if let Some(c) = &inp.cor { if has_na(c) { return Err("there are missing values in trait.cor".into()); } }
    if let Some(c) = &inp.overlap { if has_na(c) { return Err("there are missing values in sample.overlap".into()); } }
    let p1 = o.prior_1;
    let prior_c = match o.prior_12 { Some(p12) => p12 / (p1 + p12), None => o.prior_c };
    let p2 = 1.0 - prior_c;
    let mut reg_tol = 0.699;
    let mut bb_alg = o.bb_alg;
    let (mut reg_thresh, mut align_thresh) = (o.reg_thresh, o.align_thresh);
    if !o.uniform && (reg_thresh.is_none() || align_thresh.is_none()) {
        if reg_thresh.is_none() { reg_thresh = Some(0.5); reg_tol = 0.499; }
        if align_thresh.is_none() { align_thresh = Some(0.5); }
    } else if o.uniform && (reg_thresh.is_none() || align_thresh.is_none()) {
        if reg_thresh.is_none() { reg_thresh = Some(0.7); }
        if align_thresh.is_none() { align_thresh = Some(0.7); }
    }
    let (reg_thresh, align_thresh) = (reg_thresh.unwrap(), align_thresh.unwrap());
    if need(rr::Num::D(reg_tol).ge(reg_thresh))? { reg_tol = reg_thresh - 0.001; }
    let low = |t: f64| or(Num::D(reg_thresh).lt(t), Num::D(align_thresh).lt(t));
    if need(and(Some(bb_alg && !o.uniform), low(0.5)))? { return Err("Do not run branch and bound algorithm with reg.thresh or align.thresh < 0.5 when using non-uniform priors".into()); }
    if need(and(Some(bb_alg && o.uniform), low(0.6)))? { return Err("Do not run branch and bound algorithm with reg.thresh or align.thresh < 0.6 when using uniform priors".into()); }
    if o.sensitivity {
        bb_alg = false;
        warn.push("PRINT [1] \"Performing a regional probability sensitivity assessment: posterior probability of co-localisation will not be computed\"".into());
    }
    let whole_to = |x: f64, m: usize| x == x.trunc() && x >= 0.0 && x <= m as f64;
    if !whole_to(o.reg_steps, m0) { return Err("reg.steps parameter must be an integer between 0 and number of traits m".into()); }
    if !whole_to(o.sense_1, m0) || !whole_to(o.sense_2, m0) { return Err("Sensitivity parameters must be intergers between 0 and number of traits m".into()); }
    if need(Num::D(o.sense_1).ge(o.sense_2))? { return Err("Sensitivity parameter sense.2 must be greater than sensitivity parameter sense.1".into()); }
    if o.bb_selection == "reg.only" && need(Num::D(reg_thresh).lt(0.9))? {
        warn.push("Posterior evaluation and the BB algorithm are based on values of the regional statistic only.\n Consider setting a larger value for the regional threshold, e.g. > 0.9, to avoid difficulties in interpreting any regional association signals.".into());
    }
    // the traits of the analysis, from 1, and their names
    let all_names: Vec<String> = inp.names.clone().unwrap_or_else(|| (1..=m0).map(|i| i.to_string()).collect());
    let traits0: Vec<usize> = match (&inp.subset, &inp.names) {
        (Subset::Names(want), Some(names)) => { let w: Vec<String> = want.iter().map(|s| s.to_lowercase()).collect(); (1..=m0).filter(|&k| w.contains(&names[k - 1].to_lowercase())).collect() }
        (Subset::All, _) => (1..=m0).collect(),
        (Subset::Ints(v), _) => {
            if v.iter().any(|&k| k < 1 || k as usize > m0) { return Err("subscript out of bounds".into()); }
            v.iter().map(|&k| k as usize).collect()
        }
        _ => return Err("trait.subset must be character or intger valued".into()),
    };
    let trait_names: Vec<String> = traits0.iter().map(|&k| all_names[k - 1].clone()).collect();
    // Z and the ratio W of the prior standard deviation to the standard error
    let z = Mat::new(q0, m0, inp.est.d.iter().zip(&inp.se.d).map(|(b, s)| b / s).collect());
    let w = Mat::new(q0, m0, (0..q0 * m0).map(|k| if binary[k / q0] == 1.0 { 0.2 / inp.se.d[k] } else { 0.15 / inp.se.d[k] }).collect());
    let cor0 = inp.cor.clone().unwrap_or_else(|| Mat::identity(m0));
    let overlap0 = inp.overlap.clone().unwrap_or_else(|| Mat::filled(m0, m0, 1.0));
    let lower_zero = (0..m0).all(|j| (j + 1..m0).all(|i| cor0.at(i, j) == 0.0));
    let (ind, zsq, wsq, rapid) = if lower_zero || o.ind_traits {
        (true, Some(z.map(|x| x * x)), Some(w.map(|x| 1.0 / (1.0 + x * x))), o.reg_steps == 1.0)
    } else { (false, None, None, false) };
    // samp.reduc: the columns of the chosen traits. With one trait or one variant R drops the
    // matrix to a vector, and the original stops at the first use of its dimensions.
    let c0: Vec<usize> = traits0.iter().map(|k| k - 1).collect();
    let nt = traits0.len();
    let ch = Changes::of(o.exact);
    if nt == 1 || (q0 == 1 && nt != 0) {
        if ch.messages { return Err(if nt == 1 { "one trait: colocalisation needs at least two traits" } else { "one variant: colocalisation needs at least two variants" }.into()); }
        return Err(if !rapid { "argument of length 0" } else if bb_alg { rr::EMPTY_COND } else { "incorrect number of dimensions" }.into());
    }
    let mut work = Work { z: z.cols(&c0), w: w.cols(&c0), zsq: zsq.map(|x| x.cols(&c0)), wsq: wsq.map(|x| x.cols(&c0)), ld: inp.ld.clone(), cor: cor0.sub(&c0), overlap: overlap0.sub(&c0), rapid: None };
    if ind { let c = RapidCache::new(work.zsq.as_ref().unwrap(), work.wsq.as_ref().unwrap()); work.rapid = Some(if ch.rapid_fast { c.with_fast() } else { c }); }
    let work = work;
    let zero_based = |t: &[usize]| t.iter().map(|k| k - 1).collect::<Vec<usize>>();
    let (m, q) = (nt, q0);
    let snp_id = |k: usize| -> String { match &inp.snp { Some(v) => v[k - 1].clone(), None => k.to_string() } };
    let bb_selection = o.bb_selection.to_lowercase();
    let names_of = |t: &[usize]| t.iter().map(|&k| trait_names[k - 1].clone()).collect::<Vec<_>>().join(", ");
    let mut snp_scores: Vec<Option<Vec<f64>>> = Vec::new();        // a list in R; a vector when bb.alg is off
    let mut scores_vec: Option<Vec<f64>> = None;
    let mut frame = Frame::new();
    let mut nans_nonzero = 0usize;

    if bb_alg {
        let mut rows: Vec<Row> = Vec::new();
        let mut traits: Vec<usize> = (1..=m).collect();
        let mut i = m;
        let (mut reg_prob, mut align_prob) = (Num::D(0.0), 0.0f64);
        // what the last calls returned: R keeps them from one pass of the loops to the next
        let mut reg_res: Option<RegRes> = None;
        let mut reg_scores: Vec<f64> = Vec::new();
        let mut rap: Option<Rapid> = None;
        let mut align_nans: Option<f64> = None;      // align.res$NaNs; None while align.res is the list of rapid.align
        let mut align_seen = false;
        let mut reg_full = Mpfr::zero(false, PREC);
        let mut last_cols: Vec<usize> = Vec::new();
        let mut align_bound = 0.0f64;   // the error bound of align_prob (0: the original's arithmetic)
        while i > 1 {
            let mut trts = traits.clone();
            let mut reg_only = 0;
            while need(or(reg_prob.le(reg_thresh), Num::D(align_prob).le(align_thresh)))? {
                reg_prob = Num::D(0.0); reg_only = 0;
                // samp.reduc: the matrices of the traits, needed off the "rapid" path only
                let mut red = if rapid { None } else { Some(work.reduce(&trts)) };
                if bb_selection == "align" {
                    if !rapid {
                        let red = red.as_ref().unwrap();
                        let (r, s) = regional_abf(red, reg_thresh, p1, p2, o.reg_steps, o, ind)?;
                        reg_full = mexp(r.log_sum_full);
                        reg_prob = Num::M(reg_full.div(&mexp(r.log_sum_all).add_f64(1.0)));
                        reg_res = Some(r); reg_scores = s;
                    } else {
                        last_cols = zero_based(&trts);
                        let r = rapid_reg(work.rapid.as_ref().unwrap(), &last_cols, p1, p2, o, reg_thresh, false)?;
                        reg_prob = Num::D(r.reg_prob); rap = Some(r);
                    }
                } else {
                    while need(reg_prob.le(reg_thresh))? {
                        if !rapid {
                            red = Some(work.reduce(&trts));
                            let (r, s) = regional_abf(red.as_ref().unwrap(), reg_thresh, p1, p2, o.reg_steps, o, ind)?;
                            let pick = |s: &Option<String>| -> R<Vec<usize>> { match s { Some(t) => Ok(t.split(", ").map(|x| x.parse::<usize>().unwrap()).collect()), None => Err("non-character argument".into()) } };
                            let tmp = pick(&r.traits)?;
                            reg_full = mexp(r.log_sum_full);
                            reg_prob = Num::M(reg_full.div(&mexp(r.log_sum_all).add_f64(1.0)));
                            let le = reg_prob.le(reg_thresh);
                            let same = trts.len() == tmp.len();
                            if need(and(le, Some(trts.len() > tmp.len())))? { trts = tmp.iter().map(|&k| trts[k - 1]).collect(); }
                            else if need(and(and(le, Some(same)), reg_prob.lt(reg_tol)))? { let only = pick(&r.reg_only_trts)?; trts = only.iter().map(|&k| trts[k - 1]).collect(); }
                            else if need(and(and(le, Some(same)), reg_prob.ge(reg_tol)))? { reg_res = Some(r); reg_scores = s; break; }
                            else if !same { reg_prob = Num::D(0.0); trts = tmp.iter().map(|&k| trts[k - 1]).collect(); }
                            reg_res = Some(r); reg_scores = s;
                        } else {
                            // the traits of this call: tmp.vars of the original
                            last_cols = zero_based(&trts);
                            let r = rapid_reg(work.rapid.as_ref().unwrap(), &last_cols, p1, p2, o, reg_thresh, false)?;
                            reg_prob = Num::D(r.reg_prob);
                            if need(reg_prob.le(reg_thresh))? { if r.rm_trt >= 1 { trts.remove(r.rm_trt - 1); } }
                            rap = Some(r);
                        }
                        if trts.len() <= 1 { reg_only = 1; break; }
                    }
                }
                if trts.len() <= 1 { break; }
                if bb_selection != "reg.only" {
                    if !ind {
                        let a = align_abf_1(red.as_ref().unwrap(), work.ld.as_ref(), p1, p2, o, rng)?;
                        align_prob = reg_full.div(&reg_full.add(&mexp(a.log_sum))).to_f64();
                        if need(or(Num::D(align_prob).le(align_thresh), reg_prob.le(reg_thresh)))? {
                            let d: usize = a.trait_no_clc.as_ref().ok_or("non-character argument")?.parse().unwrap();
                            trts.remove(d - 1);
                        }
                        align_nans = Some(a.nans); align_seen = true;
                    } else {
                        // the alignment is of the traits that the last regional call was made on (tmp.vars)
                        let cols = if rapid { last_cols.clone() } else { zero_based(&red.as_ref().unwrap().trts) };
                        let (a, rm, ab) = rapid_align(work.rapid.as_ref().unwrap(), &cols, p1, p2, o, align_thresh, false)?;
                        align_prob = a; align_bound = ab;
                        if need(or(Num::D(align_prob).le(align_thresh), reg_prob.le(reg_thresh)))? { if rm >= 1 { trts.remove(rm - 1); } }
                        align_nans = None; align_seen = true;
                    }
                } else { reg_only = 1; break; }
                if trts.len() <= 1 { break; }
            }
            let count = rows.len() + 1;
            // The default mode: the posterior of a cluster is reported rounded to four digits;
            // where its rounding is not certain, both calls are made again with the original's
            // arithmetic (see rapid_reg).
            if rapid && trts.len() >= 2 && bb_selection != "reg.only" {
                let rb = rap.as_ref().map(|r| r.bound).unwrap_or(0.0);
                if (rb > 0.0 || align_bound > 0.0) && !round4_certified(reg_prob.f64() * align_prob, rb + align_bound + 4.0 * EPS) {
                    let r = rapid_reg(work.rapid.as_ref().unwrap(), &last_cols, p1, p2, o, reg_thresh, true)?;
                    reg_prob = Num::D(r.reg_prob); rap = Some(r);
                    align_prob = rapid_align(work.rapid.as_ref().unwrap(), &last_cols, p1, p2, o, align_thresh, true)?.0;
                }
            }
            let mut row = Row { reg: Some(reg_prob.f64()), ..Row::default() };
            if trts.len() >= 2 {
                row.iteration = Some(count as f64);
                row.traits = Some(names_of(&trts));
                row.post = Some(reg_prob.times_f64(align_prob));
                if !rapid {
                    let r = reg_res.as_ref().unwrap();
                    row.nans = Some(if bb_selection != "reg.only" && !ind { r.nans + align_nans.unwrap() } else { r.nans });
                    let at: usize = r.snps.as_ref().ok_or("non-character argument")?.parse().unwrap();
                    row.snp = Some(snp_id(at));
                    row.explained = Some(exp(r.log_max_snp_full - r.log_sum_full));
                    while snp_scores.len() < count - 1 { snp_scores.push(None); }
                    snp_scores.push(Some(reg_scores.clone()));
                } else {
                    let r = rap.as_ref().unwrap();
                    row.snp = Some(snp_id(r.clc_max + 1));
                    row.explained = Some(r.scores[r.clc_max]);
                    while snp_scores.len() < count - 1 { snp_scores.push(None); }
                    snp_scores.push(Some(r.scores.clone()));
                }
            } else {
                row.iteration = Some(count as f64);
                row.traits = Some("None".into());
                row.dropped = Some(names_of(&trts));
                if reg_only == 1 && !rapid { row.nans = Some(reg_res.as_ref().unwrap().nans); }
                else if !rapid {
                    // reg.res$NaNs + align.res$NaNs: align.res is the list of rapid.align when the
                    // traits are independent, and has no NaNs
                    if !align_seen { return Err("object 'align.res' not found".into()); }
                    match align_nans { Some(a) => row.nans = Some(reg_res.as_ref().unwrap().nans + a), None => if ch.nans { row.nans = Some(reg_res.as_ref().unwrap().nans) } else { return Err("replacement has 0 rows, data has 1".into()) } }
                }
            }
            rows.push(row);
            traits.retain(|t| !trts.contains(t));
            reg_prob = Num::D(0.0); align_prob = 0.0; align_bound = 0.0;
            i = traits.len();
        }
        nans_nonzero = rows.iter().filter(|r| matches!(r.nans, Some(x) if x != 0.0)).count();
        let mut post: Vec<Option<f64>> = rows.iter().map(|r| r.post).collect();
        let mut reg: Vec<Option<f64>> = rows.iter().map(|r| r.reg).collect();
        let mut expl: Vec<Option<f64>> = rows.iter().map(|r| r.explained).collect();
        if post.iter().any(|x| x.is_some()) { round4(&mut post); round4(&mut reg); round4(&mut expl); }
        // the second assignment makes the column numeric in R even where nothing is assigned
        let expl_numeric = reg.iter().any(|x| matches!(x, Some(v) if !v.is_nan()));
        if expl_numeric { round4(&mut reg); round4(&mut expl); }
        frame.push("iteration", col_dbl(&rows.iter().map(|r| r.iteration).collect::<Vec<_>>()));
        frame.push("traits", col_chr(&rows.iter().map(|r| r.traits.clone()).collect::<Vec<_>>()));
        frame.push("posterior_prob", col_dbl(&post));
        frame.push("regional_prob", col_dbl(&reg));
        frame.push("candidate_snp", col_chr(&rows.iter().map(|r| r.snp.clone()).collect::<Vec<_>>()));
        frame.push("posterior_explained_by_snp", if expl_numeric { dbl(expl.iter().map(|x| x.unwrap_or(NA_REAL)).collect()) } else { col_dbl(&expl) });
        frame.push("dropped_trait", col_chr(&rows.iter().map(|r| r.dropped.clone()).collect::<Vec<_>>()));
    } else if !o.sensitivity {
        let all: Vec<usize> = (1..=m).collect();
        let red = work.reduce(&all);
        let (mut post, mut snp, mut expl, mut nans): (Option<f64>, Option<String>, Option<f64>, Option<f64>) = (None, None, None, None);
        let reg: Option<f64>;
        if !rapid {
            let (r, s) = regional_abf(&red, reg_thresh, p1, p2, o.reg_steps, o, ind)?;
            let reg_full = mexp(r.log_sum_full);
            let reg_prob = reg_full.div(&mexp(r.log_sum_all).add_f64(1.0)).to_f64();
            reg = Some(reg_prob);
            if need(Num::D(reg_prob).lt(reg_thresh * align_thresh))? { nans = Some(r.nans); } else {
                let align_prob;
                if !ind {
                    let a = align_abf_1(&red, work.ld.as_ref(), p1, p2, o, rng)?;
                    align_prob = reg_full.div(&reg_full.add(&mexp(a.log_sum))).to_f64();
                    nans = Some(r.nans + a.nans);
                } else {
                    let (a, _, ab) = rapid_align(work.rapid.as_ref().unwrap(), &zero_based(&all), p1, p2, o, align_thresh, false)?;
                    // the product decides and is reported: where neither is certain, the original's arithmetic
                    let rel = ab + 4.0 * EPS;
                    align_prob = if ab > 0.0 && !(side_certified(reg_prob * a, reg_thresh * align_thresh, rel) && round4_certified(reg_prob * a, rel)) { rapid_align(work.rapid.as_ref().unwrap(), &zero_based(&all), p1, p2, o, align_thresh, true)?.0 } else { a };
                    nans = Some(r.nans);
                }
                let hp = reg_prob * align_prob;
                post = Some(hp);
                if need(Num::D(hp).ge(reg_thresh * align_thresh))? {
                    let at: usize = r.snps.as_ref().ok_or("non-character argument")?.parse().unwrap();
                    snp = Some(snp_id(at));
                    expl = Some(exp(r.log_max_snp_full - r.log_sum_full));
                    scores_vec = Some(s);
                }
            }
        } else {
            let cols = zero_based(&all);
            // the regional and alignment probabilities of all traits (one base in the original;
            // the original's arithmetic gives the same from two), with the same certification
            let c = work.rapid.as_ref().unwrap();
            let mut r = rapid_reg(c, &cols, p1, p2, o, reg_thresh, false)?;
            let (mut ap, _, ab) = rapid_align(c, &cols, p1, p2, o, align_thresh, false)?;
            if (r.bound > 0.0 || ab > 0.0) && !round4_certified(r.reg_prob * ap, r.bound + ab + 4.0 * EPS) {
                r = rapid_reg(c, &cols, p1, p2, o, reg_thresh, true)?;
                ap = rapid_align(c, &cols, p1, p2, o, align_thresh, true)?.0;
            }
            reg = Some(r.reg_prob); post = Some(r.reg_prob * ap); snp = Some(snp_id(r.clc_max + 1)); expl = Some(r.scores[r.clc_max]);
            scores_vec = Some(r.scores);
        }
        let _ = (q, &nans);
        let (mut post, mut reg, mut expl) = (vec![post], vec![reg], vec![expl]);
        if post[0].is_some() { round4(&mut post); round4(&mut reg); round4(&mut expl); }
        let expl_numeric = matches!(reg[0], Some(v) if !v.is_nan());
        if expl_numeric { round4(&mut reg); round4(&mut expl); }
        frame.push("traits", chr(vec![Some(trait_names.join(", "))]));
        frame.push("posterior_prob", col_dbl(&post));
        frame.push("regional_prob", col_dbl(&reg));
        frame.push("candidate_snp", col_chr(&[snp]));
        frame.push("posterior_explained_by_snp", if expl_numeric { dbl(expl.iter().map(|x| x.unwrap_or(NA_REAL)).collect()) } else { col_dbl(&expl) });
    } else {
        // the two regional probabilities of a sensitivity assessment; the "rapid" path never made snps.clc
        if rapid && !ch.sens { return Err("object 'snps.clc' not found".into()); }
        let all: Vec<usize> = (1..=m).collect();
        let red = work.reduce(&all);
        let mut pr = [0.0; 2];
        for (k, steps) in [o.sense_1, o.sense_2].into_iter().enumerate() {
            let (r, _) = regional_abf(&red, reg_thresh, p1, p2, steps, o, ind)?;
            pr[k] = mexp(r.log_sum_full).div(&mexp(r.log_sum_all).add_f64(1.0)).to_f64();
        }
        frame.push("traits", chr(vec![Some(trait_names.join(", "))]));
        frame.push("regional_prob_1", dbl(vec![pr[0]]));
        frame.push("regional_prob_2", dbl(vec![pr[1]]));
        frame.push("relative_diff", dbl(vec![(pr[0] - pr[1]).abs() / pr[1]]));
    }
    if nans_nonzero > 1 {
        warn.push("PRINT [1] \"Results include NAs. Possible the Z score correlation matrix or adjusted prior matrix has a high condition number somewhere: consider increasing epsilon by a small amount\"".into());
    }
    let mut out = vec![("results".to_string(), Value::Frame(frame))];
    // sum(is.na(snp.scores)) == 0 & length(snp.scores) > 0 & snpscores == T
    if o.snpscores {
        if bb_alg {
            if !snp_scores.is_empty() {
                out.push(("snpscores".into(), Value::List(snp_scores.into_iter().enumerate().map(|(k, s)| ((k + 1).to_string(), match s { Some(v) => dbl(v), None => Value::Null })).collect())));
            }
        } else if let Some(s) = scores_vec { if !s.is_empty() && !s.iter().any(|x| x.is_nan()) { out.push(("snpscores".into(), dbl(s))); } }
    }
    let _ = (mp(0.0), L::None);
    Ok(Value::List(out))
}
