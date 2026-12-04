// SPDX-License-Identifier: GPL-3.0-or-later
// Part of hyprcoloc_fast (https://github.com/fast-genetics/hyprcoloc_fast). See LICENSE and THIRD_PARTY.md.
//! One call of the answer key (a line of a `calls.tsv` of tests/golden) run with the port: used
//! by the tests, which read the key from its files, and by `selftest`, which carries a part of it.
use crate::cred::{cred_sets, sensitivity_matrix, Grid};
use crate::hypr::{hyprcoloc, Input, Opts, Subset};
use crate::mat::Mat;
use fast_base::value::{Outcome, NA_REAL};
use fast_base::Table;
use fast_rlib::rng::Rng;

fn num(s: &str) -> f64 { s.parse().unwrap_or_else(|_| panic!("number {s}")) }
fn nums(s: &str) -> Vec<f64> { s.split(',').map(num).collect() }
/// A table of numbers, with a first column of names if `first_names`.
fn matrix(text: &str, first_names: bool) -> (Vec<String>, Vec<String>, Mat) {
    let t = Table::parse(text).unwrap_or_else(|e| panic!("{e}"));
    let skip = if first_names { 1 } else { 0 };
    let rows = if first_names { t.cols[0].clone() } else { Vec::new() };
    let cols: Vec<String> = t.names[skip..].to_vec();
    let r = t.nrow();
    let mut d = Vec::with_capacity(r * cols.len());
    for c in &t.cols[skip..] { for v in c { d.push(if v == "NA" { NA_REAL } else { fast_base::table::parse_f64(v).unwrap_or_else(|| panic!("number {v}")) }); } }
    (rows, cols.clone(), Mat::new(r, cols.len(), d))
}
/// The arguments of the call, as `name=value` pairs.
pub struct CallArgs<'a>(pub &'a [(String, String)]);
impl CallArgs<'_> {
    pub fn get(&self, n: &str) -> Option<&str> { self.0.iter().find(|(k, _)| k == n).map(|(_, v)| v.as_str()) }
}
pub fn input(file: &dyn Fn(&str) -> String, a: &CallArgs) -> Input {
    let (snp, names, est) = matrix(&file("betas.tsv"), true);
    let (_, _, se) = matrix(&file("ses.tsv"), true);
    let subset = if let Some(s) = a.get("subset") { Subset::Names(s.split(',').map(|x| x.to_string()).collect()) }
        else if let Some(s) = a.get("subset_int") { Subset::Ints(nums(s).iter().map(|&x| x as i64).collect()) }
        else if a.get("subset_dbl").is_some() { Subset::Doubles } else { Subset::All };
    Input {
        est, se,
        names: if a.get("names") == Some("0") { None } else { Some(names) },
        snp: if a.get("snpid") == Some("0") { None } else { Some(snp) },
        binary: a.get("binary").map(nums),
        subset,
        ld: a.get("ld").map(|_| matrix(&file("ld.tsv"), false).2),
        cor: a.get("cor").map(|_| matrix(&file("traitcor.tsv"), false).2),
        overlap: a.get("overlap").map(|_| matrix(&file("overlap.tsv"), false).2),
    }
}
pub fn opts(a: &CallArgs, exact: bool) -> Opts {
    let mut o = Opts { exact, ..Opts::default() };
    let single = |v: &&str| !v.contains(',');
    let flag = |n: &str| a.get(n).map(|v| v == "1");
    if let Some(v) = flag("bb.alg") { o.bb_alg = v; }
    if let Some(v) = a.get("bb.selection") { o.bb_selection = v.to_string(); }
    if let Some(v) = a.get("reg.steps") { o.reg_steps = num(v); }
    if let Some(v) = a.get("reg.thresh").filter(single) { o.reg_thresh = Some(num(v)); }
    if let Some(v) = a.get("align.thresh").filter(single) { o.align_thresh = Some(num(v)); }
    if let Some(v) = a.get("prior.1") { o.prior_1 = num(v); }
    if let Some(v) = a.get("prior.c").filter(single) { o.prior_c = num(v); }
    if let Some(v) = a.get("prior.12") { o.prior_12 = Some(num(v)); }
    if let Some(v) = flag("sensitivity") { o.sensitivity = v; }
    if let Some(v) = a.get("sense.1") { o.sense_1 = num(v); }
    if let Some(v) = a.get("sense.2") { o.sense_2 = num(v); }
    if let Some(v) = flag("uniform.priors") { o.uniform = v; }
    if let Some(v) = flag("ind.traits") { o.ind_traits = v; }
    if let Some(v) = flag("snpscores") { o.snpscores = v; }
    o
}
/// The call with the port: `file` gives the text of a file of the case.
pub fn outcome(file: &dyn Fn(&str) -> String, function: &str, seed: Option<u32>, args: &[(String, String)], exact: bool) -> Option<Outcome> {
    let a = CallArgs(args);
    let mut rng = seed.map(|s| Rng::set_seed(s as i32));
    match function {
        "hyprcoloc" => Some(hyprcoloc(&input(file, &a), &opts(&a, exact), &mut rng)),
        "cred.sets" => {
            let mut o = opts(&a, exact); o.snpscores = true;
            // the warnings of the hyprcoloc call are not part of this entry of the key
            let res = hyprcoloc(&input(file, &a), &o, &mut rng);
            Some(match res.value { Err(e) => Outcome::err(e), Ok(v) => cred_sets(&v, num(a.get("value").unwrap()), exact) })
        }
        "sensitivity.plot" => {
            let mut o = opts(&a, exact);
            if a.get("ind.traits").is_none() { o.ind_traits = true; }
            let mut g = Grid::default();
            if let Some(v) = a.get("reg.thresh") { g.reg_thresh = nums(v); o.reg_thresh = None; }
            if let Some(v) = a.get("align.thresh") { g.align_thresh = nums(v); o.align_thresh = None; }
            if let Some(v) = a.get("prior.c") { g.prior_c = nums(v); o.prior_c = 0.02; }
            if a.get("equal.thresholds") == Some("1") { g.equal_thresholds = true; }
            Some(sensitivity_matrix(&input(file, &a), &o, &g, &mut rng))
        }
        _ => None,
    }
}
