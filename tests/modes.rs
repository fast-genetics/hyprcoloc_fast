// The default mode against the exact mode on every call of the bundled answer key: every
// difference is counted and has to be one of the named changes (hyprcoloc_fast::hypr::Changes).
//  * a call the original stops on and the default mode completes (a correction), or stops on
//    with another message;
//  * numbers that differ in their last digits where the alignment sum is computed another way
//    or the traits are taken in another order (never a cluster, a variant or a text).
use fast_base::golden::{self, Call, Case};
use std::collections::BTreeMap;

fn lines(case: &Case, call: &Call, exact: bool) -> Vec<String> {
    let read = |f: &str| std::fs::read_to_string(case.dir.join(f)).unwrap_or_else(|e| panic!("{f}: {e}"));
    hyprcoloc_fast::key::outcome(&read, &call.function, call.seed, &call.args, exact).map(|o| o.lines(&call.name)).unwrap_or_default()
}
fn hexf(s: &str) -> Option<f64> {
    // C's hexadecimal notation, as the key writes numbers
    let (neg, t) = match s.strip_prefix('-') { Some(t) => (true, t), None => (false, s) };
    let t = t.strip_prefix("0x")?;
    let (m, e) = t.split_once('p')?;
    let (ip, fp) = m.split_once('.').unwrap_or((m, ""));
    let mut v = u64::from_str_radix(ip, 16).ok()? as f64;
    let mut scale = 1.0 / 16.0;
    for c in fp.chars() { v += c.to_digit(16)? as f64 * scale; scale /= 16.0; }
    let v = v * 2f64.powi(e.parse().ok()?);
    Some(if neg { -v } else { v })
}
/// The largest difference of two lines of the key that hold the same number of fields, or None
/// if a field that is not a number differs.
fn numeric_gap(a: &str, b: &str) -> Option<f64> {
    let (fa, fb): (Vec<&str>, Vec<&str>) = (a.split(' ').collect(), b.split(' ').collect());
    if fa.len() != fb.len() { return None; }
    let mut gap = 0.0f64;
    for (x, y) in fa.iter().zip(&fb) {
        if x == y { continue; }
        let (u, v) = (hexf(x)?, hexf(y)?);
        gap = gap.max((u - v).abs() / u.abs().max(v.abs()).max(1e-300));
    }
    Some(gap)
}

#[test]
fn default_mode_against_exact_mode() {
    let mut count: BTreeMap<String, usize> = BTreeMap::new();
    let mut worst = 0.0f64;
    let mut unexplained = Vec::new();
    for case in golden::cases("") {
        for call in case.calls() {
            let (e, d) = (lines(&case, &call, true), lines(&case, &call, false));
            let err = |l: &[String]| l.iter().find(|x| x.contains(" ERROR ")).cloned();
            let kind = if e == d { "identical".to_string() } else {
                match (err(&e), err(&d)) {
                    (Some(m), None) => {
                        let known = ["object 'snps.clc' not found", "replacement has 0 rows, data has 1", "subscript out of bounds", "error in evaluating the argument 'j'", "invalid argument to unary operator"];
                        if known.iter().any(|k| m.contains(k)) { format!("the original stops, the default mode does not: {}", known.iter().find(|k| m.contains(*k)).unwrap()) } else { unexplained.push(format!("{}/{}: {m}", case.name, call.name)); "unexplained".into() }
                    }
                    (Some(m), Some(n)) => {
                        if n.contains("colocalisation needs at least two") { "the original stops, the default mode stops with a clearer message".into() } else { unexplained.push(format!("{}/{}: {m} | {n}", case.name, call.name)); "unexplained".into() }
                    }
                    (None, Some(n)) => { unexplained.push(format!("{}/{}: only the default mode stops: {n}", case.name, call.name)); "unexplained".into() }
                    (None, None) => {
                        if call.function == "cred.sets" { "credible sets: the corrected rule".into() } else {
                            let mut gap = Some(0.0f64);
                            if e.len() != d.len() { gap = None; }
                            for (x, y) in e.iter().zip(&d) { gap = match (gap, numeric_gap(x, y)) { (Some(g), Some(h)) => Some(g.max(h)), _ => None }; }
                            match gap {
                                Some(g) => { worst = worst.max(g); if g <= 1e-9 { "numbers differ in their last digits (at most 1e-9, relative)".into() } else { unexplained.push(format!("{}/{}: numbers differ by {g:e}", case.name, call.name)); "unexplained".into() } }
                                None => { unexplained.push(format!("{}/{}: a text or the shape differs", case.name, call.name)); "unexplained".into() }
                            }
                        }
                    }
                }
            };
            *count.entry(kind).or_default() += 1;
        }
    }
    for (k, n) in &count { eprintln!("{n:5}  {k}"); }
    eprintln!("largest relative difference of a number: {worst:e}");
    for u in unexplained.iter().take(20) { eprintln!("  {u}"); }
    assert!(unexplained.is_empty(), "{} calls differ between the modes without a named change", unexplained.len());
}
