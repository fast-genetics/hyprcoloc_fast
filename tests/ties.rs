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
