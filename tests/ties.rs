// Two traits that the alignment step does not put in one cluster: the trait that is dropped is
// the one with the larger of two alignment sums, and with two traits those sums are equal but
// for their rounding. Which one is larger then depends on the last bit of the numbers read. In
// v0.1.3 the default mode read a number as the double nearest to its text and `--exact` as
// data.table's fread does (now and then the neighbour), so the two modes dropped different
// traits here. Both modes now read numbers as fread does, and write the same table.
//
// The 41 variants are of two expression traits of one region of public eQTL Catalogue data,
// with the variants renamed; the smallest set of variants of that region found to show the
// difference.
use std::path::{Path, PathBuf};
use std::process::Command;

const ROWS: [(&str, &str, &str, &str); 41] = [
    ("0.163351", "-0.0188258", "0.186513", "0.183239"),
    ("-0.0381928", "-0.0358138", "0.0386649", "0.0330659"),
    ("-0.0453074", "-0.0388749", "0.0963125", "0.0885858"),
    ("-0.0453074", "-0.0388749", "0.0963125", "0.0885858"),
    ("-0.0610568", "-0.0094602", "0.0605017", "0.0530727"),
    ("0.193799", "0.168571", "0.0390351", "0.0329255"),
    ("0.1908", "0.0593837", "0.0387835", "0.0340657"),
    ("0.0442354", "0.336135", "0.0654975", "0.0563863"),
    ("-0.0150579", "-0.18947", "0.111632", "0.0965213"),
    ("0.186532", "0.0593837", "0.0388292", "0.0340657"),
    ("0.137834", "-0.0348835", "0.131496", "0.105356"),
    ("0.115967", "0.391808", "0.0731142", "0.0631762"),
    ("0.043918", "0.196562", "0.0523581", "0.0446967"),
    ("0.187677", "0.0554283", "0.0388105", "0.0341629"),
    ("0.210219", "0.155292", "0.0386168", "0.032417"),
    ("0.151192", "-0.0758072", "0.0733102", "0.0595205"),
    ("0.267608", "0.0650177", "0.0861058", "0.0769207"),
    ("0.151192", "-0.0758072", "0.0733102", "0.0595205"),
    ("0.151192", "-0.0758072", "0.0733102", "0.0595205"),
    ("0.191527", "0.0573081", "0.0387195", "0.0339576"),
    ("0.188682", "0.06124", "0.0387928", "0.0340151"),
    ("0.188682", "0.06124", "0.0387928", "0.0340151"),
    ("0.189945", "0.0589977", "0.038974", "0.0343927"),
    ("-0.175545", "-0.158625", "0.042851", "0.0359638"),
    ("0.110891", "0.126363", "0.166397", "0.165579"),
    ("0.203471", "0.160407", "0.0384629", "0.0322538"),
    ("0.157464", "0.0444702", "0.039645", "0.0345847"),
    ("0.195576", "0.404867", "0.0798266", "0.0717017"),
    ("0.0409675", "-0.182963", "0.0814868", "0.0649702"),
    ("0.0795058", "0.080287", "0.0699265", "0.0548795"),
    ("-0.120194", "0.330069", "0.166046", "0.127825"),
    ("0.0409675", "-0.182963", "0.0814868", "0.0649702"),
    ("0.151363", "0.0336717", "0.0398246", "0.0349504"),
    ("0.162692", "0.121952", "0.0442863", "0.0392155"),
    ("0.162692", "0.121952", "0.0442863", "0.0392155"),
    ("0.162692", "0.121952", "0.0442863", "0.0392155"),
    ("0.0187502", "-0.177335", "0.0754371", "0.0601766"),
    ("0.195992", "-0.0636791", "0.131378", "0.10548"),
    ("0.195257", "0.160386", "0.0384601", "0.0321863"),
    ("0.0670911", "-0.0401883", "0.0761302", "0.0674443"),
    ("0.161113", "0.116847", "0.0442641", "0.0392209"),
];

fn dir(tag: &str) -> PathBuf { let d = std::env::temp_dir().join(format!("hyprcoloc_fast_ties_{}_{tag}", std::process::id())); std::fs::create_dir_all(&d).unwrap(); d }
fn go(args: &[&str]) -> String {
    let o = Command::new(env!("CARGO_BIN_EXE_hyprcoloc_fast")).args(args).output().unwrap();
    assert!(o.status.success(), "{args:?}: {}", String::from_utf8_lossy(&o.stderr));
    String::from_utf8(o.stdout).unwrap()
}
fn s(p: &Path) -> &str { p.to_str().unwrap() }
fn wide(d: &Path) -> (PathBuf, PathBuf) {
    let (b, e) = (d.join("betas.tsv"), d.join("ses.tsv"));
    let rows = |f: fn(&(&str, &str, &str, &str)) -> (String, String)| -> String { std::iter::once("snp\tT1\tT2".to_string()).chain(ROWS.iter().enumerate().map(|(i, r)| { let (x, y) = f(r); format!("v{}\t{x}\t{y}", i + 1) })).collect::<Vec<_>>().join("\n") + "\n" };
    std::fs::write(&b, rows(|r| (r.0.to_string(), r.1.to_string()))).unwrap();
    std::fs::write(&e, rows(|r| (r.2.to_string(), r.3.to_string()))).unwrap();
    (b, e)
}

#[test]
fn run_drops_the_same_trait_in_both_modes() {
    let d = dir("run");
    let (b, e) = wide(&d);
    let exact = go(&["run", "--betas", s(&b), "--ses", s(&e), "--exact", "--hex"]);
    let default = go(&["run", "--betas", s(&b), "--ses", s(&e), "--hex"]);
    // the original drops T1 and leaves T2 alone (`dropped_trait` is the trait left)
    assert!(exact.lines().nth(1).unwrap().ends_with("\tT2"), "{exact}");
    assert_eq!(default, exact);
}

#[test]
fn batch_long_drops_the_same_trait_in_both_modes() {
    let d = dir("batch");
    let mut long = String::from("region\tsnp\ttrait\tbeta\tse\n");
    for (t, k) in [("T1", 0), ("T2", 1)] {
        for (i, r) in ROWS.iter().enumerate() { let (b, e) = if k == 0 { (r.0, r.2) } else { (r.1, r.3) }; long.push_str(&format!("R1\tv{}\t{t}\t{b}\t{e}\n", i + 1)); }
    }
    let f = d.join("long.tsv");
    std::fs::write(&f, long).unwrap();
    let (oe, od) = (d.join("exact.tsv"), d.join("default.tsv"));
    go(&["batch", "--long", s(&f), "--out", s(&oe), "--exact", "--hex"]);
    go(&["batch", "--long", s(&f), "--out", s(&od), "--hex"]);
    let (e, x) = (std::fs::read_to_string(&oe).unwrap(), std::fs::read_to_string(&od).unwrap());
    assert!(e.lines().nth(1).unwrap().ends_with("\tT2"), "{e}");
    assert_eq!(x, e);
}

// Three small synthetic cases (from the review of v0.1.4's first draft) in which the default
// mode's faster sums, not the reading, decided between two candidates that are equal or
// nearly equal: the sums over traits of a variant taken in double precision instead of
// through extended precision (A), the regional sums of two traits (B), and the alignment
// sums of three traits with two mirror-image traits (C). The trait dropped and the cluster
// found are pinned for both modes.
fn both(tag: &str, files: &[(&str, &str)], args: &[&str], check: impl Fn(&str)) {
    let d = dir(tag);
    let mut a: Vec<String> = Vec::new();
    for (name, text) in files { let p = d.join(name); std::fs::write(&p, text).unwrap(); a.push(s(&p).to_string()); }
    let mut full: Vec<String> = Vec::new();
    for x in args { full.push(if let Some(k) = x.strip_prefix('@') { a[k.parse::<usize>().unwrap()].clone() } else { x.to_string() }); }
    let run = |exact: bool| { let mut v: Vec<&str> = full.iter().map(|x| x.as_str()).collect(); if exact { v.push("--exact"); } go(&v) };
    let (e, x) = (run(true), run(false));
    check(&e);
    assert_eq!(x, e, "{tag}: the default mode against --exact");
}

#[test]
fn two_traits_row_sums_through_extended_precision() {
    let long = "region\tsnp\ttrait\tbeta\tse\nR\tv1\tT1\t0.25\t0.04\nR\tv2\tT1\t1.980101\t1.653\nR\tv1\tT2\t0.16\t0.04\nR\tv2\tT2\t0.255\t0.04\n";
    both("a", &[("long.tsv", long)], &["batch", "--long", "@0", "--out", "-"], |e| {
        let row = e.lines().nth(1).unwrap();
        assert!(row.contains("\tNone\t") && row.ends_with("\tT2"), "{e}");
    });
}

#[test]
fn two_traits_regional_sums() {
    let b = "snp\tT1\tT2\nv1\t0\t0.01\nv2\t0.01\t0.111061\nv3\t0.111061\t0\n";
    let se = "snp\tT1\tT2\nv1\t0.06\t0.06\nv2\t0.06\t0.06\nv3\t0.06\t0.06\n";
    both("b", &[("b.tsv", b), ("s.tsv", se)], &["run", "--betas", "@0", "--ses", "@1", "--bb-selection", "reg.only"], |e| {
        let row = e.lines().nth(1).unwrap();
        assert!(row.contains("\tNone\t") && row.ends_with("\tT2"), "{e}");
    });
}

#[test]
fn three_traits_alignment_sums_of_mirror_traits() {
    let b = "snp\tT1\tT2\tT3\nv1\t0.111061\t0\t0.11\nv2\t0.1\t0.1\t0.1\nv3\t0\t0.111061\t0.11\n";
    let se = "snp\tT1\tT2\tT3\nv1\t0.021\t0.021\t0.021\nv2\t0.021\t0.021\t0.021\nv3\t0.021\t0.021\t0.021\n";
    both("c", &[("b.tsv", b), ("s.tsv", se)], &["run", "--betas", "@0", "--ses", "@1"], |e| {
        let row = e.lines().nth(1).unwrap();
        assert!(row.starts_with("1\tT2, T3\t") && row.contains("\tv3\t"), "{e}");
    });
}

// Three more constructed cases (from the second review): the posterior of two regional steps
// rounded at a boundary, a credible set decided by a variant's score at its cut-off, and an
// alignment sum at the overflow boundary of a double, where the original stops.
const SE3: &str = "snp\tT1\tT2\tT3\nv1\t0.04\t0.04\t0.04\nv2\t0.04\t0.04\t0.04\nv3\t0.04\t0.04\t0.04\n";
fn go_any(args: &[&str]) -> (i32, String, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_hyprcoloc_fast")).args(args).output().unwrap();
    (o.status.code().unwrap_or(-1), String::from_utf8(o.stdout).unwrap(), String::from_utf8(o.stderr).unwrap())
}

#[test]
fn posterior_of_two_regional_steps_at_a_rounding_boundary() {
    let b = "snp\tT1\tT2\tT3\nv1\t0.233\t0.243\t0.223\nv2\t0.26\t0.001\t0.003\nv3\t0.1\t0.02\t0.04\n";
    both("d", &[("b.tsv", b), ("s.tsv", SE3)], &["run", "--betas", "@0", "--ses", "@1", "--reg-steps", "2", "--prior-1", "0.00027148807779885304"], |e| {
        assert!(e.lines().nth(1).unwrap().starts_with("1\tT1, T2, T3\t0.75\t"), "{e}");
    });
}

#[test]
fn credible_set_with_a_score_at_its_cut_off() {
    let d = dir("e");
    let b = "snp\tT1\tT2\tT3\nv1\t0.241\t0.249\t0.254\nv2\t0.2619804798433726\t0.224\t0.236\nv3\t0.1\t0.02\t0.04\n";
    let (pb, ps) = (d.join("b.tsv"), d.join("s.tsv"));
    std::fs::write(&pb, b).unwrap(); std::fs::write(&ps, SE3).unwrap();
    let sets = |exact: bool| {
        let out = d.join(if exact { "exact" } else { "default" });
        let mut a = vec!["run", "--betas", s(&pb), "--ses", s(&ps), "--cred-sets", "0.95", "--out", s(&out)];
        if exact { a.push("--exact"); }
        go(&a);
        std::fs::read_to_string(format!("{}.credsets.tsv", s(&out))).unwrap()
    };
    let (e, x) = (sets(true), sets(false));
    assert_eq!(e.lines().filter(|l| l.starts_with("1\t")).collect::<Vec<_>>(), ["1\tv1\t0.9500000000000001"], "{e}");
    assert_eq!(x, e);
}

#[test]
fn alignment_sum_at_the_overflow_boundary() {
    let d = dir("f");
    let b = "snp\tT1\tT2\tT3\nv1\t0.198\t1.2229\t1.15\nv2\t1.572125\t0\t0\nv3\t0.198\t1.2201334016195222\t1.15\n";
    let (pb, ps) = (d.join("b.tsv"), d.join("s.tsv"));
    std::fs::write(&pb, b).unwrap(); std::fs::write(&ps, SE3).unwrap();
    for extra in [&[][..], &["--no-bb"][..]] {
        let run = |exact: bool| { let mut a = vec!["run", "--betas", s(&pb), "--ses", s(&ps), "--prior-1", "1e-180"]; a.extend_from_slice(extra); if exact { a.push("--exact"); } go_any(&a) };
        let (e, x) = (run(true), run(false));
        if extra.is_empty() { assert!(e.0 == 1 && e.2.contains("missing value where TRUE/FALSE needed"), "{e:?}"); }
        assert_eq!(x, e, "{extra:?}");
    }
}
