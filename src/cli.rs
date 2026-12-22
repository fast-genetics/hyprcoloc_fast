// SPDX-License-Identifier: GPL-3.0-or-later
// Part of hyprcoloc_fast (https://github.com/fast-genetics/hyprcoloc_fast). See LICENSE and THIRD_PARTY.md.
//! The commands: `run` (one region), `sensitivity` (the similarity matrix of
//! `sensitivity.plot()`), `batch` (many regions in one call). The inputs are tab-separated
//! tables: effects and standard errors with one row per variant (the first column names it) and
//! one column per trait; square matrices (LD, trait correlation, sample overlap) with a header.
use crate::cred::{cred_sets, sensitivity_matrix, Grid};
use crate::hypr::{hyprcoloc, Input, Opts, Subset};
use crate::mat::Mat;
use fast_base::value::{Frame, Outcome, Value};
use fast_base::Table;
use fast_rlib::rng::Rng;
use std::io::Write;

pub struct Args(pub Vec<String>);
impl Args {
    pub fn get(&self, n: &str) -> Option<&str> { self.0.iter().position(|x| x == n).and_then(|i| self.0.get(i + 1)).map(|s| s.as_str()) }
    pub fn flag(&self, n: &str) -> bool { self.0.iter().any(|x| x == n) }
    pub fn num(&self, n: &str) -> Result<Option<f64>, String> {
        match self.get(n) { None => Ok(None), Some(v) => v.parse::<f64>().map(Some).map_err(|_| format!("{n}: '{v}' is not a number")) }
    }
    pub fn nums(&self, n: &str) -> Result<Option<Vec<f64>>, String> {
        match self.get(n) { None => Ok(None), Some(v) => v.split(',').map(|x| x.parse::<f64>().map_err(|_| format!("{n}: '{x}' is not a number"))).collect::<Result<Vec<_>, _>>().map(Some) }
    }
    pub fn need(&self, n: &str) -> Result<&str, String> { self.get(n).ok_or_else(|| format!("{n} is required")) }
    /// Every option must be one of `known` (with a value) or of `flags`.
    pub fn check(&self, known: &[&str], flags: &[&str]) -> Result<(), String> {
        let mut i = 1;
        while i < self.0.len() {
            let a = self.0[i].as_str();
            if known.contains(&a) { if i + 1 >= self.0.len() { return Err(format!("{a} needs a value")); } i += 2; }
            else if flags.contains(&a) { i += 1; }
            else { return Err(format!("unknown option '{a}'")); }
        }
        Ok(())
    }
}

/// The options of `hyprcoloc()` that every command takes, with a value and without.
pub const HYPR_VALUES: [&str; 19] = ["--betas", "--ses", "--ld", "--trait-cor", "--sample-overlap", "--binary", "--traits", "--trait-numbers", "--bb-selection", "--reg-steps", "--reg-thresh", "--align-thresh", "--prior-1", "--prior-c", "--prior-12", "--seed", "--random-seed", "--trait-names", "--snp-names"];
pub const HYPR_FLAGS: [&str; 8] = ["--exact", "--no-bb", "--uniform-priors", "--ind-traits", "--number-traits", "--number-variants", "--trait-subset-not-integer", "--hex"];

/// A matrix as the call from R writes it: the eight bytes `HYPRMAT1`, the numbers of rows and of
/// columns as 64-bit integers, then the doubles column by column, all little-endian. Every bit
/// of every double arrives, R's NA included.
fn read_binary(path: &str) -> Result<Option<Mat>, String> {
    let b = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
    if b.len() < 24 || &b[..8] != b"HYPRMAT1" { return Ok(None); }
    let u = |k: usize| u64::from_le_bytes(b[k..k + 8].try_into().unwrap()) as usize;
    let (r, c) = (u(8), u(16));
    if b.len() != 24 + 8 * r * c { return Err(format!("{path}: {r} rows and {c} columns are announced, the file holds {} numbers", (b.len() - 24) / 8)); }
    Ok(Some(Mat::new(r, c, b[24..].chunks_exact(8).map(|x| f64::from_le_bytes(x.try_into().unwrap())).collect())))
}
fn read_names(path: &str) -> Result<Vec<String>, String> { Ok(std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?.lines().map(|l| l.to_string()).collect()) }

/// A number of a table: the double that data.table's fread (1.18.6.1) makes of its text when it
/// is a regular decimal number (other text, such as NA, Inf or hexadecimal, goes to the reader
/// below), which
/// now and then is the neighbour of the nearest double. A pipeline in R that reads its tables
/// with fread starts from the same bits. Both modes read numbers so: where two of the original's
/// quantities are equal but for their rounding (the two alignment sums of two traits), the last
/// bit of an input decides which trait is dropped, and the default mode has to see the bits that
/// the exact mode sees to drop the same one (it read the nearest double up to v0.1.3).
fn number(s: &str, file: &str) -> Result<f64, String> {
    let t = s.trim();
    if let Some((v, used)) = fast_base::fread::parse_double_regular(t.as_bytes(), b'.', fast_base::fread::Version::V1_18_6_1) { if used == t.len() { return Ok(v); } }
    fast_base::table::parse_f64(t).ok_or_else(|| format!("{file}: '{s}' is not a number"))
}
/// A table of numbers with a first column of row names: the row names, the column names, the matrix.
pub fn read_named(path: &str) -> Result<(Vec<String>, Vec<String>, Mat), String> {
    if let Some(m) = read_binary(path)? { return Ok(((1..=m.r).map(|i| i.to_string()).collect(), (1..=m.c).map(|i| i.to_string()).collect(), m)); }
    let t = Table::read(std::path::Path::new(path))?;
    if t.names.len() < 2 { return Err(format!("{path}: a column of variant names and one column per trait are needed")); }
    let r = t.nrow();
    let mut d = Vec::with_capacity(r * (t.names.len() - 1));
    for c in &t.cols[1..] { for v in c { d.push(number(v, path)?); } }
    Ok((t.cols[0].clone(), t.names[1..].to_vec(), Mat::new(r, t.names.len() - 1, d)))
}
/// How the labels of one axis of a square matrix stand to the names it must have.
enum Axis { Same, Order(Vec<usize>), Other(String) }
/// Labels that only number the rows or columns: 1..n, 0..n-1, V1..Vn or X1..Xn (what R and pandas
/// write when a matrix has no names). They are read by position, as a file without names is.
fn is_placeholder(labels: &[String]) -> bool {
    let n = labels.len();
    let all = |f: &dyn Fn(usize) -> String| labels.iter().enumerate().all(|(i, l)| *l == f(i));
    n > 0 && (all(&|i| (i + 1).to_string()) || all(&|i| i.to_string()) || all(&|i| format!("V{}", i + 1)) || all(&|i| format!("X{}", i + 1)))
}
/// `labels` against `expected`: the same, the same names in another order (`Order(p)`: row `i` of
/// the matrix that is wanted is row `p[i]` of the one read), or not the names.
fn axis(labels: &[String], expected: &[String]) -> Axis {
    if labels == expected || is_placeholder(labels) { return Axis::Same; }
    if labels.len() != expected.len() { return Axis::Other(format!("{} names for {}", labels.len(), expected.len())); }
    let mut seen = std::collections::HashMap::with_capacity(labels.len());
    for (i, l) in labels.iter().enumerate() { if seen.insert(l.as_str(), i).is_some() { return Axis::Other(format!("'{l}' is named twice")); } }
    let mut p = Vec::with_capacity(expected.len());
    for e in expected {
        match seen.get(e.as_str()) { Some(&i) => p.push(i), None => return Axis::Other(format!("'{e}' is missing")) }
    }
    if expected.iter().collect::<std::collections::HashSet<_>>().len() != expected.len() { return Axis::Other("the names it must match are not unique".into()); }
    Axis::Order(p)
}
/// A square matrix: a header and as many rows of numbers; a first column of row names is passed
/// over. With `expected` (the names of the traits or variants, in the order of the effect
/// tables) the labels are checked: in the default mode a matrix labelled in another order is put in
/// the order of the effects (and the second value says so), a matrix with other names stops; with
/// `exact`, which reads by position as hyprcoloc() does, another order stops and other names are
/// read by position. A matrix without labels (a binary file) or with labels that only number its rows (1..n, 0..n-1, V1..Vn, X1..Xn) is read by position.
pub fn read_square(path: &str, n: usize, what: &str, expected: Option<(&[String], &str)>, exact: bool) -> Result<(Mat, Option<String>), String> {
    if let Some(m) = read_binary(path)? { return if m.r == n && m.c == n { Ok((m, None)) } else { Err(format!("{path}: {what} must have {n} rows and {n} columns (it has {} and {})", m.r, m.c)) }; }
    // read line by line, the numbers straight into the matrix: an LD matrix of some thousand
    // variants is hundreds of megabytes of text
    use std::io::BufRead;
    let mut reader = std::io::BufReader::with_capacity(1 << 20, std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?);
    let bad = |rows: usize, k: usize| format!("{path}: {what} must have {n} rows and {n} columns of numbers under a header (it has {rows} and {k})");
    let mut line = String::new();
    if reader.read_line(&mut line).map_err(|e| format!("{path}: {e}"))? == 0 { return Err(bad(0, 0)); }
    let head: Vec<String> = line.trim_end_matches(['\n', '\r']).split('\t').map(|x| x.to_string()).collect();
    let fields = head.len();
    // a first column of row names: the header then has one name more than there are rows
    let skip = if fields == n + 1 { 1 } else { 0 };
    let k = fields - skip;
    let mut d = vec![0.0; n * n];
    let mut rows = 0usize;
    let mut row_names: Vec<String> = Vec::new();
    loop {
        line.clear();
        if reader.read_line(&mut line).map_err(|e| format!("{path}: {e}"))? == 0 { break; }
        let l = line.strip_suffix('\n').unwrap_or(&line);
        let l = l.strip_suffix('\r').unwrap_or(l);
        if l.is_empty() && fields > 1 { continue; }
        let mut c = 0usize;
        for v in l.split('\t') {
            if c == 0 && skip == 1 && expected.is_some() && rows < n { row_names.push(v.to_string()); }
            if c >= skip && c < fields && k == n && rows < n { d[(c - skip) * n + rows] = number(v, path)?; }
            c += 1;
        }
        if c != fields { return Err(format!("{path}: line {}: {c} fields, the header has {fields}", rows + 2)); }
        rows += 1;
    }
    if k != n || rows != n { return Err(bad(rows, k)); }
    let Some((names, kind)) = expected else { return Ok((Mat::new(n, n, d), None)) };
    let cols = axis(&head[skip..], names);
    let rws = if skip == 1 { axis(&row_names, names) } else { match &cols { Axis::Same => Axis::Same, Axis::Order(p) => Axis::Order(p.clone()), Axis::Other(m) => Axis::Other(m.clone()) } };
    let what_cols = if skip == 1 { "the names in its header" } else { "the names in its header (read for the rows too)" };
    match (cols, rws) {
        (Axis::Same, Axis::Same) => Ok((Mat::new(n, n, d), None)),
        (c, r) if matches!(c, Axis::Order(_)) || matches!(r, Axis::Order(_)) => {
            if let Axis::Other(m) = &c { return if exact { Ok((Mat::new(n, n, d), None)) } else { Err(format!("{path}: {what_cols} of {what} are not the names of the {kind}s ({m})")) }; }
            if let Axis::Other(m) = &r { return if exact { Ok((Mat::new(n, n, d), None)) } else { Err(format!("{path}: the names in the first column of {what} are not the names of the {kind}s ({m})")) }; }
            if exact { return Err(format!("{path}: {what} is labelled with the {kind}s in another order than the effect tables, and --exact reads a matrix by position as hyprcoloc() does: give it in the order of the {kind}s, or leave --exact out so that it is put in order by name")); }
            let id: Vec<usize> = (0..n).collect();
            let cp = match c { Axis::Order(p) => p, _ => id.clone() };
            let rp = match r { Axis::Order(p) => p, _ => id };
            let mut e = vec![0.0; n * n];
            for j in 0..n { for i in 0..n { e[j * n + i] = d[cp[j] * n + rp[i]]; } }
            Ok((Mat::new(n, n, e), Some(format!("Note: {path}: {what} is labelled with the {kind}s in another order than the effect tables; its rows and columns were put in the order of the {kind}s by name"))))
        }
        (c, r) => {
            let m = match (&c, &r) { (Axis::Other(m), _) => format!("{what_cols}: {m}"), (_, Axis::Other(m)) => format!("the names in its first column: {m}"), _ => String::new() };
            if exact { Ok((Mat::new(n, n, d), None)) } else { Err(format!("{path}: the names of {what} are not the names of the {kind}s ({m}); name them as in the effect tables, or give it without names as a binary file")) }
        }
    }
}

/// The arguments of `hyprcoloc()` from the options and the two tables.
pub fn read_input(a: &Args, betas: &str, ses: &str, ld: Option<&str>) -> Result<(Input, Vec<String>), String> {
    let (mut snp, mut names, est) = read_named(betas)?;
    let (snp2, names2, se) = read_named(ses)?;
    if est.r != se.r || est.c != se.c { return Err(format!("{betas} and {ses} do not have the same numbers of rows and columns")); }
    if names != names2 { return Err(format!("{betas} and {ses} do not have the same trait columns")); }
    if snp != snp2 { return Err(format!("{betas} and {ses} do not have the same variants in the same order")); }
    if let Some(f) = a.get("--trait-names") { names = read_names(f)?; if names.len() != est.c { return Err(format!("{f}: {} names for {} traits", names.len(), est.c)); } }
    if let Some(f) = a.get("--snp-names") { snp = read_names(f)?; if snp.len() != est.r { return Err(format!("{f}: {} names for {} variants", snp.len(), est.r)); } }
    let m = names.len();
    let binary = match a.get("--binary") {
        None => None,
        Some(v) if v.split(',').all(|x| x.parse::<f64>().is_ok()) && v.split(',').count() == m => Some(v.split(',').map(|x| x.parse::<f64>().unwrap()).collect()),
        Some(v) => {
            let want: Vec<&str> = v.split(',').collect();
            if let Some(x) = want.iter().find(|x| !names.iter().any(|n| n == *x)) { return Err(format!("--binary: no trait is called '{x}' (give trait names, or one 0 or 1 per trait)")); }
            Some(names.iter().map(|n| if want.contains(&n.as_str()) { 1.0 } else { 0.0 }).collect())
        }
    };
    let subset = match (a.get("--traits"), a.get("--trait-numbers")) {
        (Some(_), Some(_)) => return Err("--traits and --trait-numbers cannot both be given".into()),
        (Some(v), None) => Subset::Names(v.split(',').map(|x| x.to_string()).collect()),
        (None, Some(v)) => Subset::Ints(v.split(',').map(|x| x.parse::<i64>().map_err(|_| format!("--trait-numbers: '{x}' is not a whole number"))).collect::<Result<Vec<_>, _>>()?),
        (None, None) => if a.flag("--trait-subset-not-integer") { Subset::Doubles } else { Subset::All },
    };
    let exact = a.flag("--exact");
    let mut notes = Vec::new();
    let mut square = |f: &str, n: usize, what: &str, names: Option<(&[String], &str)>| -> Result<Mat, String> {
        let (m, note) = read_square(f, n, what, names, exact)?;
        notes.extend(note);
        Ok(m)
    };
    let trait_names = if a.flag("--number-traits") { None } else { Some((names.as_slice(), "trait")) };
    let variant_names = if a.flag("--number-variants") { None } else { Some((snp.as_slice(), "variant")) };
    let ld = match ld { Some(f) => Some(square(f, est.r, "the LD matrix", variant_names)?), None => None };
    let cor = match a.get("--trait-cor") { Some(f) => Some(square(f, m, "the trait correlation matrix", trait_names)?), None => None };
    let overlap = match a.get("--sample-overlap") { Some(f) => Some(square(f, m, "the sample overlap matrix", trait_names)?), None => None };
    Ok((Input {
        ld, cor, overlap,
        est, se, binary, subset,
        names: if a.flag("--number-traits") { None } else { Some(names) },
        snp: if a.flag("--number-variants") { None } else { Some(snp) },
    }, notes))
}
pub fn read_opts(a: &Args) -> Result<Opts, String> {
    let mut o = Opts { exact: a.flag("--exact"), bb_alg: !a.flag("--no-bb"), uniform: a.flag("--uniform-priors"), ind_traits: a.flag("--ind-traits"), ..Opts::default() };
    if let Some(v) = a.get("--bb-selection") { o.bb_selection = v.to_string(); }
    if let Some(v) = a.num("--reg-steps")? { o.reg_steps = v; }
    o.reg_thresh = a.num("--reg-thresh")?;
    o.align_thresh = a.num("--align-thresh")?;
    if let Some(v) = a.num("--prior-1")? { o.prior_1 = v; }
    if let Some(v) = a.num("--prior-c")? { o.prior_c = v; }
    o.prior_12 = a.num("--prior-12")?;
    Ok(o)
}
/// R's generator: `--seed N` is `set.seed(N)`; `--random-seed FILE` holds `.Random.seed`, one
/// integer per line, and receives the state the generator is left in (for the call from R).
pub fn read_rng(a: &Args) -> Result<Option<Rng>, String> {
    if let Some(f) = a.get("--random-seed") {
        let text = std::fs::read_to_string(f).map_err(|e| format!("{f}: {e}"))?;
        let seed: Vec<i32> = text.split_whitespace().map(|x| x.parse::<i32>().map_err(|_| format!("{f}: '{x}' is not an integer"))).collect::<Result<_, _>>()?;
        return Rng::from_random_seed(&seed).map(Some);
    }
    match a.num("--seed")? { Some(s) => Ok(Some(Rng::set_seed(s as i32))), None => Ok(None) }
}
pub fn write_rng(a: &Args, rng: &Option<Rng>) -> Result<(), String> {
    if let (Some(f), Some(r)) = (a.get("--random-seed"), rng) {
        std::fs::write(f, r.random_seed().iter().map(|x| x.to_string()).collect::<Vec<_>>().join("\n") + "\n").map_err(|e| format!("{f}: {e}"))?;
    }
    Ok(())
}

static HEX: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
/// A number as text that reads back as the same double; with `--hex`, in C's hexadecimal
/// notation (which R's as.numeric() reads), for the call from R.
pub fn num_text(y: f64) -> String {
    if HEX.load(std::sync::atomic::Ordering::Relaxed) { return fast_base::value::hex(y); }
    if fast_base::value::is_na(y) { "NA".into() } else if y.is_nan() { "NaN".into() } else if y.is_infinite() { if y > 0.0 { "Inf".into() } else { "-Inf".into() } }
    else if y != 0.0 && (y.abs() < 1e-5 || y.abs() >= 1e15) { format!("{y:e}") } else { format!("{y}") }
}
fn cell(v: &Value, i: usize) -> String {
    // for the call from R a missing value says which type its column has
    if HEX.load(std::sync::atomic::Ordering::Relaxed) {
        match v { Value::Dbl(x, _) if fast_base::value::is_na(x[i]) => return "NA_real_".into(), Value::Str(x, _) if x[i].is_none() => return "NA_character_".into(), _ => {} }
    }
    match v {
        Value::Dbl(x, _) => num_text(x[i]),
        Value::Int(x, _) => x[i].map(|k| k.to_string()).unwrap_or_else(|| "NA".into()),
        Value::Lgl(x, _) => match x[i] { Some(true) => "TRUE".into(), Some(false) => "FALSE".into(), None => "NA".into() },
        Value::Str(x, _) => x[i].clone().unwrap_or_else(|| "NA".into()),
        _ => String::new(),
    }
}
fn open(path: &str) -> Result<Box<dyn Write>, String> {
    Ok(if path == "-" { Box::new(std::io::stdout().lock()) } else { Box::new(std::io::BufWriter::new(std::fs::File::create(path).map_err(|e| format!("cannot write {path}: {e}"))?)) })
}
pub fn frame_lines(f: &Frame, header: bool) -> Vec<String> {
    let mut out = Vec::new();
    if header { out.push(f.cols.iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>().join("\t")); }
    for i in 0..f.nrow() { out.push(f.cols.iter().map(|(_, v)| cell(v, i)).collect::<Vec<_>>().join("\t")); }
    out
}
pub fn write_lines(lines: &[String], path: &str) -> Result<(), String> {
    let mut o = open(path)?;
    for l in lines { writeln!(o, "{l}").map_err(|e| e.to_string())?; }
    o.flush().map_err(|e| e.to_string())
}
/// What the original printed and warned, on standard error, as R shows it.
pub fn show_messages(w: &[String]) {
    // one line per message for the call from R, which puts the line breaks back
    let hex = HEX.load(std::sync::atomic::Ordering::Relaxed);
    for m in w { match m.strip_prefix("PRINT ") { Some(p) => eprintln!("{p}"), None => eprintln!("Warning: {}", if hex { m.replace('\n', "\\n") } else { m.clone() }) } }
}
pub fn results_frame(v: &Value) -> Option<&Frame> { match v { Value::List(p) => match p.first() { Some((_, Value::Frame(f))) => Some(f), _ => None }, _ => None } }
/// The scores of the variants as a table: one column per cluster (`iteration_<k>`), or the one
/// column `score` when the branch and bound algorithm is off.
pub fn scores_lines(v: &Value, snp: &[String]) -> Option<Vec<String>> {
    let Value::List(p) = v else { return None };
    let (_, s) = p.get(1)?;
    let cols: Vec<(String, &Vec<f64>)> = match s {
        Value::Dbl(x, _) => vec![("score".to_string(), x)],
        Value::List(l) => l.iter().filter_map(|(k, x)| match x { Value::Dbl(x, _) => Some((format!("iteration_{k}"), x)), _ => None }).collect(),
        _ => return None,
    };
    let mut out = vec![std::iter::once("snp".to_string()).chain(cols.iter().map(|(n, _)| n.clone())).collect::<Vec<_>>().join("\t")];
    for (i, name) in snp.iter().enumerate() { out.push(std::iter::once(name.clone()).chain(cols.iter().map(|(_, x)| x.get(i).map(|&y| num_text(y)).unwrap_or_else(|| "NA".into()))).collect::<Vec<_>>().join("\t")); }
    Some(out)
}

pub fn run(cmd: &str, a: &Args) -> Result<i32, String> {
    HEX.store(a.flag("--hex"), std::sync::atomic::Ordering::Relaxed);
    let out = a.get("--out");
    let file = |part: &str| match out { Some(p) => format!("{p}.{part}.tsv"), None => "-".to_string() };
    match cmd {
        "run" => {
            let mut known: Vec<&str> = HYPR_VALUES.to_vec(); known.extend(["--out", "--cred-sets", "--sense-1", "--sense-2"]);
            let mut flags: Vec<&str> = HYPR_FLAGS.to_vec(); flags.extend(["--snpscores", "--sensitivity"]);
            a.check(&known, &flags)?;
            let (inp, notes) = read_input(a, a.need("--betas")?, a.need("--ses")?, a.get("--ld"))?;
            for n in &notes { eprintln!("{n}"); }
            let mut o = read_opts(a)?;
            o.sensitivity = a.flag("--sensitivity");
            if let Some(v) = a.num("--sense-1")? { o.sense_1 = v; }
            if let Some(v) = a.num("--sense-2")? { o.sense_2 = v; }
            let cred = a.num("--cred-sets")?;
            o.snpscores = a.flag("--snpscores") || cred.is_some();
            let mut rng = read_rng(a)?;
            let res = hyprcoloc(&inp, &o, &mut rng);
            write_rng(a, &rng)?;
            show_messages(&res.warnings);
            let v = match res.value { Ok(v) => v, Err(e) => { eprintln!("Error: {e}"); return Ok(1); } };
            write_lines(&frame_lines(results_frame(&v).ok_or("no results")?, true), &file("results"))?;
            let snp: Vec<String> = inp.snp.clone().unwrap_or_else(|| (1..=inp.est.r).map(|i| i.to_string()).collect());
            if out.is_some() && a.flag("--snpscores") { if let Some(l) = scores_lines(&v, &snp) { write_lines(&l, &file("snpscores"))?; } }
            if let Some(value) = cred {
                let c = cred_sets(&v, value, o.exact);
                show_messages(&c.warnings);
                match c.value {
                    Err(e) => { eprintln!("Error: {e}"); return Ok(1); }
                    Ok(Value::List(sets)) => {
                        // a set is a head of the scores in decreasing order: the variants are named from that order
                        let scores_of = |k: &str| -> Option<Vec<f64>> { match &v { Value::List(p) => match p.get(1) { Some((_, Value::Dbl(x, _))) => Some(x.clone()), Some((_, Value::List(l))) => l.iter().find(|(n, _)| n == k).and_then(|(_, x)| match x { Value::Dbl(x, _) => Some(x.clone()), _ => None }), _ => None }, _ => None } };
                        let mut lines = vec!["set\tsnp\tscore".to_string()];
                        for (k, s) in &sets { if let Value::Dbl(x, _) = s {
                            let all = scores_of(k).unwrap_or_default();
                            let mut idx: Vec<usize> = (0..all.len()).collect();
                            idx.sort_by(|&a, &b| match (all[a].is_nan(), all[b].is_nan()) { (true, true) => std::cmp::Ordering::Equal, (true, false) => std::cmp::Ordering::Greater, (false, true) => std::cmp::Ordering::Less, _ => all[b].partial_cmp(&all[a]).unwrap() });
                            for (j, y) in x.iter().enumerate() {
                                let name = idx.get(j).filter(|&&i| all[i].to_bits() == y.to_bits()).map(|&i| snp[i].clone()).unwrap_or_else(|| "NA".into());
                                lines.push(format!("{k}\t{name}\t{}", num_text(*y)));
                            }
                        } }
                        write_lines(&lines, &if out.is_some() { file("credsets") } else { "-".into() })?;
                    }
                    Ok(_) => {}
                }
            }
            Ok(0)
        }
        "sensitivity" => {
            let mut known: Vec<&str> = HYPR_VALUES.to_vec(); known.push("--out");
            let mut flags: Vec<&str> = HYPR_FLAGS.to_vec(); flags.extend(["--equal-thresholds", "--traits-not-independent"]);
            a.check(&known, &flags)?;
            let (inp, notes) = read_input(a, a.need("--betas")?, a.need("--ses")?, a.get("--ld"))?;
            for n in &notes { eprintln!("{n}"); }
            let mut o = read_opts(a)?;
            // sensitivity.plot() treats the traits as independent unless told otherwise
            o.ind_traits = !a.flag("--traits-not-independent");
            let mut g = Grid::default();
            if let Some(v) = a.nums("--reg-thresh")? { g.reg_thresh = v; }
            if let Some(v) = a.nums("--align-thresh")? { g.align_thresh = v; }
            if let Some(v) = a.nums("--prior-c")? { g.prior_c = v; }
            g.equal_thresholds = a.flag("--equal-thresholds");
            o.reg_thresh = None; o.align_thresh = None; o.prior_c = 0.02;
            let mut rng = read_rng(a)?;
            let res = sensitivity_matrix(&inp, &o, &g, &mut rng);
            write_rng(a, &rng)?;
            show_messages(&res.warnings);
            match res.value {
                Err(e) => { eprintln!("Error: {e}"); Ok(1) }
                Ok(Value::Dbl(d, _)) => {
                    let m = inp.est.c;
                    let names: Vec<String> = inp.names.clone().unwrap_or_else(|| (1..=m).map(|i| i.to_string()).collect());
                    let mut lines = vec![std::iter::once("trait".to_string()).chain(names.iter().cloned()).collect::<Vec<_>>().join("\t")];
                    for i in 0..m { lines.push(std::iter::once(names[i].clone()).chain((0..m).map(|j| num_text(d[j * m + i]))).collect::<Vec<_>>().join("\t")); }
                    write_lines(&lines, &file("similarity"))?;
                    Ok(0)
                }
                Ok(_) => Ok(0),
            }
        }
        _ => Err(format!("unknown command '{cmd}'")),
    }
}

/// `batch`: the regions of a list, each with its own tables, in one call and on several threads.
/// The list has the columns `region`, `betas`, `ses` and optionally `ld`; the other options are
/// those of `run` and hold for every region. One table of results with a first column `region`
/// and a last column `status` (`ok`, or the error of the region); with `--snpscores` a second
/// table of the scores (`region`, `iteration`, `snp`, `score`).
pub fn batch(a: &Args) -> Result<i32, String> {
    use rayon::prelude::*;
    HEX.store(a.flag("--hex"), std::sync::atomic::Ordering::Relaxed);
    if a.get("--long").is_some() { return batch_long(a); }
    let mut known: Vec<&str> = HYPR_VALUES.iter().copied().filter(|k| !["--betas", "--ses", "--ld", "--random-seed", "--trait-names", "--snp-names"].contains(k)).collect();
    known.extend(["--regions", "--out", "--threads"]);
    let mut flags: Vec<&str> = HYPR_FLAGS.to_vec(); flags.push("--snpscores");
    a.check(&known, &flags)?;
    let list = a.need("--regions")?;
    let out = a.need("--out")?;
    let t = Table::read(std::path::Path::new(list))?;
    let col = |n: &str| t.col(n).ok_or_else(|| format!("{list}: no column '{n}' (the columns are region, betas, ses and optionally ld)"));
    let (regions, betas, ses) = (col("region")?, col("betas")?, col("ses")?);
    let ld = t.col("ld");
    let dir = std::path::Path::new(list).parent().map(|p| p.to_path_buf()).unwrap_or_default();
    let path = |f: &str| if std::path::Path::new(f).is_absolute() { f.to_string() } else { dir.join(f).to_string_lossy().into_owned() };
    let mut o = read_opts(a)?;
    o.snpscores = a.flag("--snpscores");
    let seed = a.num("--seed")?;
    let threads = a.num("--threads")?.map(|x| x as usize).unwrap_or(1).max(1);
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().map_err(|e| e.to_string())?;
    struct Done { rows: Vec<String>, scores: Vec<String>, messages: Vec<String>, header: Option<String>, failed: bool }
    let one = |k: usize| -> Done {
        let name = &regions[k];
        let fail = |e: String| Done { rows: Vec::new(), scores: Vec::new(), messages: vec![format!("{name}: {e}")], header: None, failed: true };
        let (inp, notes) = match read_input(a, &path(&betas[k]), &path(&ses[k]), ld.map(|c| c[k].as_str()).filter(|f| !f.is_empty() && *f != "NA").map(path).as_deref()) { Ok(i) => i, Err(e) => return fail(e) };
        let notes: Vec<String> = notes.into_iter().map(|n| format!("{name}: {n}")).collect();
        // every region starts from the same seed, so that the result of a region does not depend on the others
        let mut rng = seed.map(|s| Rng::set_seed(s as i32));
        let res: Outcome = hyprcoloc(&inp, &o, &mut rng);
        let messages: Vec<String> = notes.into_iter().chain(res.warnings.iter().map(|w| format!("{name}: {}", w.strip_prefix("PRINT ").unwrap_or(w)))).collect();
        match res.value {
            Err(e) => Done { rows: Vec::new(), scores: Vec::new(), messages: messages.into_iter().chain(std::iter::once(format!("{name}: Error: {e}"))).collect(), header: None, failed: true },
            Ok(v) => {
                let f = results_frame(&v).unwrap();
                let rows = frame_lines(f, false).into_iter().map(|l| format!("{name}\t{}\t{}\t{l}", inp.est.c, inp.est.r)).collect();
                let header = Some(format!("region\tn_traits\tn_variants\t{}", f.cols.iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>().join("\t")));
                let mut scores = Vec::new();
                if o.snpscores {
                    let snp: Vec<String> = inp.snp.clone().unwrap_or_else(|| (1..=inp.est.r).map(|i| i.to_string()).collect());
                    if let Value::List(p) = &v { if let Some((_, s)) = p.get(1) {
                        let sets: Vec<(String, &Vec<f64>)> = match s { Value::Dbl(x, _) => vec![("NA".into(), x)], Value::List(l) => l.iter().filter_map(|(k, x)| match x { Value::Dbl(x, _) => Some((k.clone(), x)), _ => None }).collect(), _ => Vec::new() };
                        for (it, x) in sets { for (i, y) in x.iter().enumerate() { scores.push(format!("{name}\t{it}\t{}\t{}", snp[i], num_text(*y))); } }
                    } }
                }
                Done { rows, scores, messages, header, failed: false }
            }
        }
    };
    let done: Vec<Done> = pool.install(|| (0..regions.len()).into_par_iter().map(one).collect());
    let header = done.iter().find_map(|d| d.header.clone());
    let mut lines = Vec::new();
    if let Some(h) = header { lines.push(h); }
    for d in &done { lines.extend(d.rows.iter().cloned()); }
    write_lines(&lines, out)?;
    if o.snpscores {
        let mut s = vec!["region\titeration\tsnp\tscore".to_string()];
        for d in &done { s.extend(d.scores.iter().cloned()); }
        write_lines(&s, &format!("{}.snpscores.tsv", out.strip_suffix(".tsv").unwrap_or(out)))?;
    }
    for d in &done { for m in &d.messages { eprintln!("{m}"); } }
    let failed = done.iter().filter(|d| d.failed).count();
    eprintln!("hyprcoloc_fast: {} regions, {failed} stopped with an error", regions.len());
    Ok(if failed > 0 { 1 } else { 0 })
}

/// One region of a long table: its name, traits and variants in the order of their first
/// row, and the effects and standard errors of the variants that every trait has.
struct LongRegion { name: String, traits: Vec<String>, snps: Vec<String>, est: Mat, se: Mat }
fn finish_region(name: String, traits: Vec<String>, snps: Vec<String>, cells: Vec<(u32, u32, f64, f64)>) -> Result<LongRegion, String> {
    let (m, n) = (traits.len(), snps.len());
    // the cells as a table of all variants by all traits; a cell without a row stays missing
    let (mut b_all, mut s_all, mut has) = (vec![0.0; n * m], vec![0.0; n * m], vec![false; n * m]);
    for &(i, k, b, s) in &cells {
        let at = k as usize * n + i as usize;
        if has[at] { return Err(format!("variant '{}' of trait '{}' is there twice in region '{name}'", snps[i as usize], traits[k as usize])); }
        has[at] = true; b_all[at] = b; s_all[at] = s;
    }
    let keep: Vec<usize> = (0..n).filter(|&i| (0..m).all(|k| has[k * n + i])).collect();
    let q = keep.len();
    let (mut est, mut se) = (Mat::zeros(q, m), Mat::zeros(q, m));
    for k in 0..m { for (r, &i) in keep.iter().enumerate() { est.d[k * q + r] = b_all[k * n + i]; se.d[k * q + r] = s_all[k * n + i]; } }
    let snps = if q == n { snps } else { keep.iter().map(|&i| snps[i].clone()).collect() };
    Ok(LongRegion { name, traits, snps, est, se })
}

/// `batch --long TABLE`: one table with the columns region, snp, trait, beta, se (tab-separated,
/// with a header, plain or gzip), the rows of a region together. In each region the traits are
/// those that have rows, and the variants those that every trait of the region has; the order of
/// both is that of their first row. The options of `run` hold for every region; a trait
/// correlation or sample overlap matrix names the traits in its header, and each region takes
/// its traits from it.
fn batch_long(a: &Args) -> Result<i32, String> {
    use rayon::prelude::*;
    use std::io::BufRead;
    let mut known: Vec<&str> = HYPR_VALUES.iter().copied().filter(|k| !["--betas", "--ses", "--ld", "--random-seed", "--trait-names", "--snp-names", "--traits", "--trait-numbers"].contains(k)).collect();
    known.extend(["--long", "--out", "--threads", "--min-variants"]);
    let mut flags: Vec<&str> = HYPR_FLAGS.to_vec(); flags.push("--snpscores");
    a.check(&known, &flags)?;
    let (path, out) = (a.need("--long")?, a.need("--out")?);
    let mut o = read_opts(a)?;
    o.snpscores = a.flag("--snpscores");
    let seed = a.num("--seed")?;
    let min_variants = a.num("--min-variants")?.map(|x| x as usize).unwrap_or(2);
    let threads = a.num("--threads")?.map(|x| x as usize).unwrap_or(1).max(1);
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().map_err(|e| e.to_string())?;
    // matrices over all traits, with the traits named in the header
    let named = |opt: &str| -> Result<Option<(Vec<String>, Mat)>, String> {
        match a.get(opt) { None => Ok(None), Some(f) => {
            let t = Table::read(std::path::Path::new(f))?;
            let skip = if t.names.len() == t.nrow() + 1 { 1 } else { 0 };
            let names: Vec<String> = t.names[skip..].to_vec();
            if names.len() != t.nrow() { return Err(format!("{f}: a square matrix under a header that names the traits is needed")); }
            let mut d = Vec::new();
            for c in &t.cols[skip..] { for v in c { d.push(number(v, f)?); } }
            Ok(Some((names.clone(), Mat::new(names.len(), names.len(), d))))
        } }
    };
    let (cor, overlap) = (named("--trait-cor")?, named("--sample-overlap")?);
    let binary: Vec<String> = a.get("--binary").map(|v| v.split(',').map(|x| x.to_string()).collect()).unwrap_or_default();
    let file = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
    let mut reader: Box<dyn BufRead> = if path.ends_with(".gz") { Box::new(std::io::BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(file))) } else { Box::new(std::io::BufReader::with_capacity(1 << 20, file)) };
    let mut header = String::new();
    if reader.read_line(&mut header).map_err(|e| format!("{path}: {e}"))? == 0 { return Err(format!("{path}: empty")); }
    let header = header.trim_end_matches(['\n', '\r']).to_string();
    let cols: Vec<&str> = header.split('\t').collect();
    let at = |n: &str| cols.iter().position(|c| *c == n).ok_or_else(|| format!("{path}: no column '{n}' (the columns are region, snp, trait, beta, se)"));
    let (c_region, c_snp, c_trait, c_beta, c_se) = (at("region")?, at("snp")?, at("trait")?, at("beta")?, at("se")?);
    let need = *[c_region, c_snp, c_trait, c_beta, c_se].iter().max().unwrap() + 1;
    let sub = |m: &Option<(Vec<String>, Mat)>, traits: &[String], what: &str| -> Result<Option<Mat>, String> {
        match m { None => Ok(None), Some((names, mat)) => {
            let idx: Vec<usize> = traits.iter().map(|t| names.iter().position(|n| n == t).ok_or_else(|| format!("the {what} matrix has no trait '{t}'"))).collect::<Result<_, _>>()?;
            Ok(Some(mat.sub(&idx)))
        } }
    };
    let one = |r: &LongRegion| -> (Vec<String>, Vec<String>, Vec<String>, bool) {
        let name = &r.name;
        if r.traits.len() < 2 || r.snps.len() < min_variants { return (Vec::new(), Vec::new(), vec![format!("{name}: left out: {} traits, {} variants that every trait has", r.traits.len(), r.snps.len())], false); }
        let inp = (|| -> Result<Input, String> { Ok(Input { est: r.est.clone(), se: r.se.clone(), names: Some(r.traits.clone()), snp: Some(r.snps.clone()),
            binary: if binary.is_empty() { None } else { Some(r.traits.iter().map(|t| if binary.contains(t) { 1.0 } else { 0.0 }).collect()) },
            subset: Subset::All, ld: None, cor: sub(&cor, &r.traits, "trait correlation")?, overlap: sub(&overlap, &r.traits, "sample overlap")? }) })();
        let inp = match inp { Ok(i) => i, Err(e) => return (Vec::new(), Vec::new(), vec![format!("{name}: {e}")], true) };
        let mut rng = seed.map(|s| Rng::set_seed(s as i32));
        let res = hyprcoloc(&inp, &o, &mut rng);
        let mut messages: Vec<String> = res.warnings.iter().map(|w| format!("{name}: {}", w.strip_prefix("PRINT ").unwrap_or(w))).collect();
        match res.value {
            Err(e) => { messages.push(format!("{name}: Error: {e}")); (Vec::new(), Vec::new(), messages, true) }
            Ok(v) => {
                let f = results_frame(&v).unwrap();
                let rows = frame_lines(f, false).into_iter().map(|l| format!("{name}\t{}\t{}\t{l}", r.traits.len(), r.snps.len())).collect();
                let mut scores = Vec::new();
                if o.snpscores { if let Value::List(p) = &v { if let Some((_, s)) = p.get(1) {
                    let sets: Vec<(String, &Vec<f64>)> = match s { Value::Dbl(x, _) => vec![("NA".into(), x)], Value::List(l) => l.iter().filter_map(|(k, x)| match x { Value::Dbl(x, _) => Some((k.clone(), x)), _ => None }).collect(), _ => Vec::new() };
                    for (it, x) in sets { for (i, y) in x.iter().enumerate() { scores.push(format!("{name}\t{it}\t{}\t{}", r.snps[i], num_text(*y))); } }
                } } }
                (rows, scores, messages, false)
            }
        }
    };
    let cols_out = if o.bb_alg && !a.flag("--sensitivity") { "iteration\ttraits\tposterior_prob\tregional_prob\tcandidate_snp\tposterior_explained_by_snp\tdropped_trait" } else { "traits\tposterior_prob\tregional_prob\tcandidate_snp\tposterior_explained_by_snp" };
    let mut w = open(out)?;
    writeln!(w, "region\tn_traits\tn_variants\t{cols_out}").map_err(|e| e.to_string())?;
    let mut ws = if o.snpscores { let mut f = open(&format!("{}.snpscores.tsv", out.strip_suffix(".tsv").unwrap_or(out)))?; writeln!(f, "region\titeration\tsnp\tscore").map_err(|e| e.to_string())?; Some(f) } else { None };
    let (mut n_regions, mut n_failed, mut n_left_out) = (0usize, 0usize, 0usize);
    let mut flush = |chunk: &mut Vec<LongRegion>| -> Result<(), String> {
        let done: Vec<_> = pool.install(|| chunk.par_iter().map(&one).collect());
        for (rows, scores, messages, failed) in done {
            for l in rows { writeln!(w, "{l}").map_err(|e| e.to_string())?; }
            if let Some(f) = ws.as_mut() { for l in scores { writeln!(f, "{l}").map_err(|e| e.to_string())?; } }
            for m in &messages { eprintln!("{m}"); if m.contains(": left out: ") { n_left_out += 1; } }
            if failed { n_failed += 1; }
        }
        n_regions += chunk.len();
        chunk.clear();
        Ok(())
    };
    let mut chunk: Vec<LongRegion> = Vec::new();
    let (mut cur, mut traits, mut snps): (Option<String>, Vec<String>, Vec<String>) = (None, Vec::new(), Vec::new());
    let (mut trait_at, mut snp_at): (std::collections::HashMap<String, u32>, std::collections::HashMap<String, u32>) = Default::default();
    let mut cells: Vec<(u32, u32, f64, f64)> = Vec::new();
    let mut seen: std::collections::HashSet<String> = Default::default();
    // the trait of the last row and the variant after the last row's: in a table sorted by trait
    // with the variants in one order, most rows are found there without a look-up by name
    let (mut last_k, mut next_i) = (u32::MAX, 0u32);
    let (mut line, mut ln) = (String::new(), 1usize);
    let mut f: Vec<(usize, usize)> = Vec::new();
    loop {
        line.clear();
        if reader.read_line(&mut line).map_err(|e| format!("{path}: {e}"))? == 0 { break; }
        ln += 1;
        let l = line.strip_suffix('\n').unwrap_or(&line);
        let l = l.strip_suffix('\r').unwrap_or(l);
        if l.is_empty() { continue; }
        f.clear();
        let mut start = 0;
        for (p, c) in l.bytes().enumerate() { if c == b'\t' { f.push((start, p)); start = p + 1; } }
        f.push((start, l.len()));
        if f.len() < need { return Err(format!("{path}: line {ln}: {} fields", f.len())); }
        let field = |c: usize| &l[f[c].0..f[c].1];
        if cur.as_deref() != Some(field(c_region)) {
            if let Some(name) = cur.take() {
                chunk.push(finish_region(name, std::mem::take(&mut traits), std::mem::take(&mut snps), std::mem::take(&mut cells)).map_err(|e| format!("{path}: {e}"))?);
                trait_at.clear(); snp_at.clear(); last_k = u32::MAX; next_i = 0;
                if chunk.len() >= 64 * threads { flush(&mut chunk)?; }
            }
            if !seen.insert(field(c_region).to_string()) { return Err(format!("{path}: line {ln}: the rows of region '{}' are not together", field(c_region))); }
            cur = Some(field(c_region).to_string());
        }
        let (t, v) = (field(c_trait), field(c_snp));
        let k = if last_k != u32::MAX && traits[last_k as usize] == t { last_k } else {
            match trait_at.get(t) { Some(&k) => k, None => { traits.push(t.to_string()); trait_at.insert(t.to_string(), traits.len() as u32 - 1); traits.len() as u32 - 1 } }
        };
        if k != last_k { next_i = 0; }
        let i = if (next_i as usize) < snps.len() && snps[next_i as usize] == v { next_i } else {
            match snp_at.get(v) { Some(&i) => i, None => { snps.push(v.to_string()); snp_at.insert(v.to_string(), snps.len() as u32 - 1); snps.len() as u32 - 1 } }
        };
        last_k = k; next_i = i + 1;
        let (b, s) = (number(field(c_beta), path)?, number(field(c_se), path)?);
        if b.is_nan() || s.is_nan() { continue; }                 // a missing value: the trait does not have this variant
        cells.push((i, k, b, s));
    }
    if let Some(name) = cur.take() { chunk.push(finish_region(name, traits, snps, cells).map_err(|e| format!("{path}: {e}"))?); }
    flush(&mut chunk)?;
    w.flush().map_err(|e| e.to_string())?;
    if let Some(f) = ws.as_mut() { f.flush().map_err(|e| e.to_string())?; }
    eprintln!("hyprcoloc_fast: {n_regions} regions, {n_left_out} left out (fewer than two traits or {min_variants} variants), {n_failed} stopped with an error");
    Ok(if n_failed > 0 { 1 } else { 0 })
}
