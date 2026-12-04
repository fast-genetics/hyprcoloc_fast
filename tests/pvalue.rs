// hyprcoloc reads no p-value: it takes effects and standard errors. A column of p-values in a
// table, with values stored as 0 or below the smallest double, must change nothing.
use std::process::Command;

fn run(table: &str, tag: &str) -> String {
    let dir = std::env::temp_dir().join(format!("hyprcoloc_fast_pvalue_{}_{tag}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("in.tsv"), table).unwrap();
    let out = dir.join("out.tsv");
    let st = Command::new(env!("CARGO_BIN_EXE_hyprcoloc_fast")).args(["batch", "--long", dir.join("in.tsv").to_str().unwrap(), "--out", out.to_str().unwrap(), "--snpscores", "--hex"]).output().unwrap();
    assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
    let text = std::fs::read_to_string(&out).unwrap() + &std::fs::read_to_string(dir.join("out.snpscores.tsv")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    text
}

#[test]
fn a_p_value_column_changes_nothing() {
    // the bundled region rapid_01 as a long table, without and with a column of p-values
    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/golden/rapid_01/");
    let read = |f: &str| -> Vec<Vec<String>> { std::fs::read_to_string(format!("{root}{f}")).unwrap().lines().map(|l| l.split('\t').map(|x| x.to_string()).collect()).collect() };
    let (b, s) = (read("betas.tsv"), read("ses.tsv"));
    let (mut plain, mut with_p) = (String::from("region\tsnp\ttrait\tbeta\tse\n"), String::from("region\tsnp\ttrait\tpvalue\tbeta\tse\n"));
    let ps = ["0", "1e-400", "4.9e-324", "NA", "0.5", "1"];
    let mut k = 0;
    for i in 1..b.len() { for j in 1..b[0].len() {
        plain.push_str(&format!("r1\t{}\t{}\t{}\t{}\n", b[i][0], b[0][j], b[i][j], s[i][j]));
        with_p.push_str(&format!("r1\t{}\t{}\t{}\t{}\t{}\n", b[i][0], b[0][j], ps[k % ps.len()], b[i][j], s[i][j]));
        k += 1;
    } }
    let (a, c) = (run(&plain, "plain"), run(&with_p, "p"));
    assert!(a.lines().count() > 100);
    assert_eq!(a, c);
}
