// SPDX-License-Identifier: GPL-3.0-or-later
// Part of hyprcoloc_fast (https://github.com/fast-genetics/hyprcoloc_fast). See LICENSE and THIRD_PARTY.md.
//! `cred.sets(res, value)` and the similarity matrix of `sensitivity.plot()`.
use crate::hypr::{hyprcoloc, Input, Opts};
use fast_base::value::{Outcome, Value};
use fast_rlib::rng::Rng;

/// The credible set of one vector of scores, as the original computes it: the scores in
/// decreasing order, those below `(1 - value) / n` removed, then the shortest head whose sum
/// reaches `value`. `Err` holds the warnings raised before the error and the error.
fn one_set(scores: &[f64], value: f64, warn: &mut Vec<String>, fixed: bool) -> Result<Vec<f64>, String> {
    let n = scores.len();
    // order(-x): decreasing, ties in their order, NaN last
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| { let (x, y) = (scores[a], scores[b]); match (x.is_nan(), y.is_nan()) { (true, true) => std::cmp::Ordering::Equal, (true, false) => std::cmp::Ordering::Greater, (false, true) => std::cmp::Ordering::Less, _ => y.partial_cmp(&x).unwrap() } });
    let sorted: Vec<f64> = idx.iter().map(|&i| scores[i]).collect();
    let thr = (1.0 - value) / n as f64;
    let removed: Vec<bool> = sorted.iter().map(|&s| s < thr).collect();
    let n_removed = removed.iter().filter(|&&r| r).count();
    let lgt = n - n_removed;
    // snp.scores[-tmp.rmv]: with nothing to remove, R's x[-integer(0)] is empty
    let kept: Vec<f64> = if n_removed == 0 && !fixed { Vec::new() } else { sorted.iter().zip(&removed).filter(|(_, &r)| !r).map(|(&s, _)| s).collect() };
    if lgt > 1 {
        if kept.is_empty() {
            return Err("error in evaluating the argument 'j' in selecting a method for function '[': error in evaluating the argument 'x' in selecting a method for function 'which': 'x' must be an array of at least two dimensions".into());
        }
        // colSums(snp.scores * snp.cols) of the upper triangle of ones: running sums in double
        let mut sum = 0.0;
        for (k, &s) in kept.iter().enumerate() {
            sum += s;
            if sum >= value { return Ok(kept[..=k].to_vec()); }
        }
        warn.push("no non-missing arguments to min; returning Inf".into());
        Err("subscript out of bounds".into())
    } else if lgt == 1 { Ok(vec![if kept.is_empty() { fast_base::value::NA_REAL } else { kept[0] }]) } else { Ok(Vec::new()) }
}

/// `cred.sets(res, value)` for the value `hyprcoloc(..., snpscores = TRUE)` returned.
pub fn cred_sets(res: &Value, value: f64, exact: bool) -> Outcome {
    let mut warnings = Vec::new();
    let value = if crate::hypr::Changes::of(exact).cred { cred_fixed(res, value, &mut warnings) } else { cred(res, value, &mut warnings) };
    Outcome { warnings, value }
}
/// The corrected `cred.sets()`: one set per cluster (a row without a cluster has none), from
/// the scores of that cluster; without branch and bound, one set from the scores of the call.
/// The set is the shortest head of the scores in decreasing order whose sum reaches `value`,
/// all of them if the sum stays below.
fn cred_fixed(res: &Value, value: f64, warn: &mut Vec<String>) -> Result<Value, String> {
    let Value::List(parts) = res else { return Err("no results".into()) };
    // no scores: no cluster was found (or the scores were not asked for), so there is no set
    let Some((_, scores)) = parts.get(1) else { return Ok(Value::List(Vec::new())) };
    let set = |v: &[f64], warn: &mut Vec<String>| -> Vec<f64> {
        match one_set(v, value, warn, true) { Ok(s) => s, Err(_) => { warn.pop(); let mut s: Vec<f64> = v.iter().copied().filter(|x| !x.is_nan()).collect(); s.sort_by(|a, b| b.partial_cmp(a).unwrap()); s } }
    };
    Ok(Value::List(match scores {
        Value::Dbl(v, _) => vec![("1".to_string(), Value::dbl(set(v, warn)))],
        Value::List(l) => l.iter().filter_map(|(k, x)| match x { Value::Dbl(v, _) => Some((k.clone(), Value::dbl(set(v, warn)))), _ => None }).collect(),
        _ => Vec::new(),
    }))
}
fn cred(res: &Value, value: f64, warn: &mut Vec<String>) -> Result<Value, String> {
    let Value::List(parts) = res else { return Err("subscript out of bounds".into()) };
    let traits: Vec<bool> = match parts.first() { Some((_, Value::Frame(f))) => match f.get("traits") { Some(Value::Str(v, _)) => v.iter().map(|x| x.is_some()).collect(), Some(other) => vec![false; other.len()], None => Vec::new() }, _ => Vec::new() };
    let clusters: Vec<usize> = (0..traits.len()).filter(|&i| traits[i]).collect();
    // a list of length(clusters); assigning NULL to an element removes it, as in R
    let mut results: Vec<Option<Vec<f64>>> = vec![None; clusters.len()];
    let mut live: Vec<bool> = vec![true; clusters.len()];
    for (count, &i) in clusters.iter().enumerate() {
        let scores: Option<Vec<f64>> = match parts.get(1) {
            None => return Err("subscript out of bounds".into()),
            Some((_, Value::List(l))) => match l.get(i) { None => return Err("subscript out of bounds".into()), Some((_, Value::Dbl(v, _))) => Some(v.clone()), Some(_) => None },
            // the vector of scores when the branch and bound algorithm is off: res[[2]][[i]] is one score
            Some((_, Value::Dbl(v, _))) => match v.get(i) { None => return Err("subscript out of bounds".into()), Some(&x) => Some(vec![x]) },
            Some(_) => return Err("subscript out of bounds".into()),
        };
        let Some(scores) = scores else { return Err("invalid argument to unary operator".into()) };
        let set = one_set(&scores, value, warn, false)?;
        // results[[count]] <- set, where count is the position among the elements still there
        let pos: Vec<usize> = (0..results.len()).filter(|&k| live[k]).collect();
        if count < pos.len() { results[pos[count]] = Some(set); } else { while results.len() < clusters.len() + count { results.push(None); live.push(true); } let p: Vec<usize> = (0..results.len()).filter(|&k| live[k]).collect(); results[p[count]] = Some(set); }
    }
    Ok(Value::List(results.into_iter().zip(live).filter(|(_, l)| *l).enumerate().map(|(k, (v, _))| ((k + 1).to_string(), match v { Some(x) => Value::dbl(x), None => Value::Null })).collect()))
}

/// The grid of `sensitivity.plot()`.
#[derive(Clone, Debug)]
pub struct Grid { pub reg_thresh: Vec<f64>, pub align_thresh: Vec<f64>, pub prior_c: Vec<f64>, pub equal_thresholds: bool }
impl Default for Grid { fn default() -> Grid { Grid { reg_thresh: vec![0.6, 0.7, 0.8, 0.9], align_thresh: vec![0.6, 0.7, 0.8, 0.9], prior_c: vec![0.02, 0.01, 0.005], equal_thresholds: false } } }

/// The similarity matrix that `sensitivity.plot(..., similarity.matrix = TRUE)` returns beside
/// its picture: for every pair of traits, the share of the grid in which `hyprcoloc()` put the
/// two in one cluster. `o` holds the options that are passed on (`bb.alg`, `bb.selection`,
/// `reg.steps`, `prior.1`, `prior.12`, `uniform.priors`, `ind.traits`).
pub fn sensitivity_matrix(inp: &Input, o: &Opts, grid: &Grid, rng: &mut Option<Rng>) -> Outcome {
    let mut warnings = Vec::new();
    let value = sens(inp, o, grid, rng, &mut warnings);
    Outcome { warnings, value }
}
fn sens(inp: &Input, o: &Opts, grid: &Grid, rng: &mut Option<Rng>, warn: &mut Vec<String>) -> Result<Value, String> {
    let m = inp.est.c;
    let names: Vec<String> = inp.names.clone().unwrap_or_else(|| (1..=m).map(|i| i.to_string()).collect());
    let prior_c: Vec<f64> = match o.prior_12 { Some(p12) => vec![p12 / (o.prior_1 + p12)], None => grid.prior_c.clone() };
    let mut sim = vec![0.0f64; m * m];
    let mut one = |rt: f64, at: f64, pc: f64, sim: &mut Vec<f64>| -> Result<(), String> {
        let call = Opts { reg_thresh: Some(rt), align_thresh: Some(at), prior_c: pc, prior_12: None, sensitivity: false, snpscores: false, sense_1: 1.0, sense_2: 2.0, ..o.clone() };
        let out = hyprcoloc(inp, &call, rng);
        warn.extend(out.warnings);
        let res = out.value?;
        let clusters: Vec<Option<String>> = match &res { Value::List(p) => match &p[0].1 { Value::Frame(f) => match f.get("traits") { Some(Value::Str(v, _)) => v.clone(), _ => Vec::new() }, _ => Vec::new() }, _ => Vec::new() };
        if clusters.is_empty() { return Err("non-character argument".into()); }
        let mut tmp = vec![0.0f64; m * m];
        for i in 0..m { tmp[i * m + i] = 1.0; }
        for c in &clusters {
            let Some(c) = c else { return Err(crate::rr::NA_COND.into()) };
            let parts: Vec<&str> = c.split(", ").collect();
            if parts[0] == "None" { continue; }
            let v: Vec<usize> = (0..m).filter(|&k| parts.contains(&names[k].as_str())).collect();
            if v.len() < 2 { return Err("a cluster with fewer than two of the trait names: not reproduced".into()); }
            for a in 0..v.len() { for b in a + 1..v.len() { tmp[v[b] * m + v[a]] = 1.0; } }
        }
        for i in 0..m { for j in 0..m { sim[j * m + i] = sim[j * m + i] + tmp[j * m + i] + tmp[i * m + j] - if i == j { 1.0 } else { 0.0 }; } }
        Ok(())
    };
    for &rt in &grid.reg_thresh { for &pc in &prior_c {
        if grid.equal_thresholds { one(rt, rt, pc, &mut sim)?; } else { for &at in &grid.align_thresh { one(rt, at, pc, &mut sim)?; } }
    } }
    let (nr, na, np) = (grid.reg_thresh.len() as f64, grid.align_thresh.len() as f64, prior_c.len() as f64);
    for x in sim.iter_mut() { *x = *x / nr / na / np; if grid.equal_thresholds { *x *= na; } }
    Ok(Value::Dbl(sim, Some(vec![m, m])))
}
