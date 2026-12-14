// A trait correlation matrix, a sample overlap matrix or an LD matrix whose labels name the
// traits or variants in another order than the effect tables (issue fast-genetics/skills#71,
// items 1 and 7). hyprcoloc() reads such a matrix by position and ignores its names. The default
// mode puts a matrix labelled in another order in the order of the effects by name, and says so
// in a `Note:` line; names that are not those of the traits or variants stop it; `--exact` reads
// by position and stops where the labels show another order. A matrix without labels is read by
// position as before.
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const M: usize = 3; // traits
const Q: usize = 14; // variants

fn lcg(s: &mut u64) -> f64 { *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((*s >> 33) as f64) / ((1u64 << 31) as f64) - 0.5 }

struct Data { traits: Vec<String>, snps: Vec<String>, betas: Vec<Vec<f64>>, ses: Vec<Vec<f64>>, cor: Vec<Vec<f64>>, ld: Vec<Vec<f64>> }
fn data() -> Data {
    let mut s = 7u64;
    let traits: Vec<String> = ["T1", "T2", "T3"].iter().map(|x| x.to_string()).collect();
    let snps: Vec<String> = (0..Q).map(|i| format!("rs{}", 100 + i * 7)).collect();
    let mut betas = vec![vec![0.0; M]; Q];
    let mut ses = vec![vec![0.0; M]; Q];
    for i in 0..Q { for j in 0..M { betas[i][j] = 0.03 * lcg(&mut s); ses[i][j] = 0.02 + 0.01 * (lcg(&mut s) + 0.5); } }
    // one shared signal of traits 1 and 2 at variant 5, a different one of trait 3 at variant 9
    for j in 0..2 { betas[5][j] = 0.25 + 0.01 * j as f64; }
    betas[9][2] = 0.3;
    let cor = vec![vec![1.0, 0.6, 0.1], vec![0.6, 1.0, 0.3], vec![0.1, 0.3, 1.0]];
    // an LD matrix without symmetry under a reversal: the correlation of random rows
    let g: Vec<Vec<f64>> = (0..Q).map(|_| (0..40).map(|_| lcg(&mut s)).collect()).collect();
    let mean = |v: &Vec<f64>| v.iter().sum::<f64>() / v.len() as f64;
    let ld = (0..Q).map(|i| (0..Q).map(|j| {
        let (a, b) = (mean(&g[i]), mean(&g[j]));
        let c: f64 = g[i].iter().zip(&g[j]).map(|(x, y)| (x - a) * (y - b)).sum();
        let (u, v): (f64, f64) = (g[i].iter().map(|x| (x - a).powi(2)).sum(), g[j].iter().map(|y| (y - b).powi(2)).sum());
        if i == j { 1.0 } else { c / (u * v).sqrt() }
    }).collect()).collect();
    Data { traits, snps, betas, ses, cor, ld }
}
fn num(x: f64) -> String { format!("{x:.6}") }
fn table(head: &[String], rows: &[(String, Vec<f64>)]) -> String {
    let mut t = format!("snp\t{}\n", head.join("\t"));
    for (n, r) in rows { t.push_str(&format!("{n}\t{}\n", r.iter().map(|x| num(*x)).collect::<Vec<_>>().join("\t"))); }
    t
}
/// A square matrix with the given names, rows and columns permuted by `p` (`p[i]` = the old index of new row i).
fn square(m: &[Vec<f64>], names: &[String], p: &[usize], row_names: bool, label: Option<&[String]>) -> String {
    let lab: Vec<String> = match label { Some(l) => l.to_vec(), None => p.iter().map(|&i| names[i].clone()).collect() };
    let mut t = format!("{}{}\n", if row_names { "x\t" } else { "" }, lab.join("\t"));
    for (a, &i) in p.iter().enumerate() {
        let r = p.iter().map(|&j| num(m[i][j])).collect::<Vec<_>>().join("\t");
        t.push_str(&if row_names { format!("{}\t{r}\n", lab[a]) } else { format!("{r}\n") });
    }
    t
}
fn binary(m: &[Vec<f64>], p: &[usize]) -> Vec<u8> {
    let n = p.len();
    let mut b = b"HYPRMAT1".to_vec();
    b.extend((n as u64).to_le_bytes()); b.extend((n as u64).to_le_bytes());
    for &j in p { for &i in p { b.extend(m[i][j].to_le_bytes()); } }
    b
}
fn dir(tag: &str) -> PathBuf { let d = std::env::temp_dir().join(format!("hyprcoloc_fast_labels_{}_{tag}", std::process::id())); std::fs::create_dir_all(&d).unwrap(); d }
fn go(args: &[&str]) -> Output { Command::new(env!("CARGO_BIN_EXE_hyprcoloc_fast")).args(args).output().unwrap() }
fn s(p: &Path) -> &str { p.to_str().unwrap() }
fn err(o: &Output) -> String { String::from_utf8_lossy(&o.stderr).into_owned() }

/// `run` on the bundled-size data with the matrices in the given files.
fn run(d: &Path, cor: Option<&Path>, ld: Option<&Path>, overlap: Option<&Path>, exact: bool, tag: &str) -> (Output, String) {
    let p = |f: &Path| f.to_str().unwrap().to_string();
    let mut a: Vec<String> = ["run", "--betas", &p(&d.join("betas")), "--ses", &p(&d.join("ses")), "--out", &p(&d.join(tag)), "--seed", "1"].iter().map(|x| x.to_string()).collect();
    if exact { a.push("--exact".into()); }
    for (opt, f) in [("--trait-cor", cor), ("--ld", ld), ("--sample-overlap", overlap)] { if let Some(f) = f { a.push(opt.into()); a.push(p(f)); } }
    let o = go(&a.iter().map(|x| x.as_str()).collect::<Vec<_>>());
    let r = std::fs::read_to_string(d.join(format!("{tag}.results.tsv"))).unwrap_or_default();
    (o, r)
}
fn setup(tag: &str) -> (PathBuf, Data) {
    let d = dir(tag); let x = data();
    let id: Vec<usize> = (0..Q).collect();
    let rows = |m: &Vec<Vec<f64>>| id.iter().map(|&i| (x.snps[i].clone(), m[i].clone())).collect::<Vec<_>>();
    std::fs::write(d.join("betas"), table(&x.traits, &rows(&x.betas))).unwrap();
    std::fs::write(d.join("ses"), table(&x.traits, &rows(&x.ses))).unwrap();
    (d, x)
}
const TP: [usize; 3] = [2, 0, 1];
const VP: [usize; 14] = [9, 3, 12, 0, 6, 13, 1, 10, 5, 2, 8, 11, 4, 7];

#[test]
fn trait_matrix_labelled_in_another_order() {
    let (d, x) = setup("trait");
    let id3: Vec<usize> = (0..M).collect();
    for (name, rn) in [("with row names", true), ("header only", false)] {
        std::fs::write(d.join("cor_ok"), square(&x.cor, &x.traits, &id3, rn, None)).unwrap();
        std::fs::write(d.join("cor_perm"), square(&x.cor, &x.traits, &TP, rn, None)).unwrap();
        let (o0, ordered) = run(&d, Some(&d.join("cor_ok")), None, None, false, "a");
        assert!(o0.status.success() && !ordered.is_empty() && !err(&o0).contains("Note:"), "{}", err(&o0));
        let (o1, got) = run(&d, Some(&d.join("cor_perm")), None, None, false, "b");
        assert!(o1.status.success(), "{name}: {}", err(&o1));
        assert_eq!(got, ordered, "{name}: a matrix labelled in another order must give the result of the ordered one");
        assert!(err(&o1).contains("Note:") && err(&o1).contains("cor_perm") && err(&o1).contains("by name"), "{name}: {}", err(&o1));
        // --exact reads by position and says that the labels show another order
        let (o2, _) = run(&d, Some(&d.join("cor_perm")), None, None, true, "c");
        assert!(!o2.status.success() && err(&o2).contains("another order") && err(&o2).contains("cor_perm"), "{name}: {}", err(&o2));
        // --exact on the ordered file is unchanged
        let (o3, exact_ordered) = run(&d, Some(&d.join("cor_ok")), None, None, true, "d");
        assert!(o3.status.success() && !exact_ordered.is_empty());
    }
}

#[test]
fn sample_overlap_labelled_in_another_order() {
    let (d, x) = setup("overlap");
    let id3: Vec<usize> = (0..M).collect();
    std::fs::write(d.join("cor_ok"), square(&x.cor, &x.traits, &id3, true, None)).unwrap();
    let ov = vec![vec![1.0, 0.5, 0.0], vec![0.5, 1.0, 0.2], vec![0.0, 0.2, 1.0]];
    std::fs::write(d.join("ov_ok"), square(&ov, &x.traits, &id3, true, None)).unwrap();
    std::fs::write(d.join("ov_perm"), square(&ov, &x.traits, &TP, true, None)).unwrap();
    let (_, ordered) = run(&d, Some(&d.join("cor_ok")), None, Some(&d.join("ov_ok")), false, "a");
    let (o, got) = run(&d, Some(&d.join("cor_ok")), None, Some(&d.join("ov_perm")), false, "b");
    assert!(o.status.success() && err(&o).contains("Note:") && err(&o).contains("ov_perm"), "{}", err(&o));
    assert_eq!(got, ordered);
}

#[test]
fn ld_matrix_labelled_in_another_order() {
    let (d, x) = setup("ld");
    let id3: Vec<usize> = (0..M).collect();
    let idq: Vec<usize> = (0..Q).collect();
    std::fs::write(d.join("cor"), square(&x.cor, &x.traits, &id3, true, None)).unwrap();
    std::fs::write(d.join("ld_ok"), square(&x.ld, &x.snps, &idq, true, None)).unwrap();
    std::fs::write(d.join("ld_perm"), square(&x.ld, &x.snps, &VP, true, None)).unwrap();
    // only the columns labelled, rows given as the columns
    std::fs::write(d.join("ld_hdr"), square(&x.ld, &x.snps, &VP, false, None)).unwrap();
    let (o0, ordered) = run(&d, Some(&d.join("cor")), Some(&d.join("ld_ok")), None, false, "a");
    assert!(o0.status.success() && !ordered.is_empty(), "{}", err(&o0));
    for f in ["ld_perm", "ld_hdr"] {
        let (o, got) = run(&d, Some(&d.join("cor")), Some(&d.join(f)), None, false, "b");
        assert!(o.status.success(), "{f}: {}", err(&o));
        assert_eq!(got, ordered, "{f}: the LD matrix in another order, labelled, must give the result of the ordered one");
        assert!(err(&o).contains("Note:") && err(&o).contains(f), "{f}: {}", err(&o));
        let (o2, _) = run(&d, Some(&d.join("cor")), Some(&d.join(f)), None, true, "c");
        assert!(!o2.status.success() && err(&o2).contains("another order") && err(&o2).contains(f), "{f}: {}", err(&o2));
    }
    // the effect tables themselves in another order than the LD file: the LD file is put in their order
    let rows = |m: &Vec<Vec<f64>>| VP.iter().map(|&i| (x.snps[i].clone(), m[i].clone())).collect::<Vec<_>>();
    let e = dir("ld_effects");
    std::fs::write(e.join("betas"), table(&x.traits, &rows(&x.betas))).unwrap();
    std::fs::write(e.join("ses"), table(&x.traits, &rows(&x.ses))).unwrap();
    std::fs::write(e.join("cor"), square(&x.cor, &x.traits, &id3, true, None)).unwrap();
    std::fs::write(e.join("ld_panel"), square(&x.ld, &x.snps, &idq, true, None)).unwrap();
    std::fs::write(e.join("ld_matched"), square(&x.ld, &x.snps, &VP, true, None)).unwrap();
    let (_, matched) = run(&e, Some(&e.join("cor")), Some(&e.join("ld_matched")), None, false, "a");
    let (o, panel) = run(&e, Some(&e.join("cor")), Some(&e.join("ld_panel")), None, false, "b");
    assert!(o.status.success() && err(&o).contains("Note:"), "{}", err(&o));
    assert_eq!(panel, matched);
}

#[test]
fn wrong_names_stop_and_unlabelled_files_are_unchanged() {
    let (d, x) = setup("wrong");
    let id3: Vec<usize> = (0..M).collect();
    let idq: Vec<usize> = (0..Q).collect();
    let wrong3: Vec<String> = ["a", "b", "c"].iter().map(|x| x.to_string()).collect();
    let wrongq: Vec<String> = (0..Q).map(|i| format!("v{i}")).collect();
    std::fs::write(d.join("cor_ok"), square(&x.cor, &x.traits, &id3, true, None)).unwrap();
    std::fs::write(d.join("ld_ok"), square(&x.ld, &x.snps, &idq, true, None)).unwrap();
    std::fs::write(d.join("cor_wrong"), square(&x.cor, &x.traits, &id3, false, Some(&wrong3))).unwrap();
    std::fs::write(d.join("ld_wrong"), square(&x.ld, &x.snps, &idq, false, Some(&wrongq))).unwrap();
    let (_, ordered) = run(&d, Some(&d.join("cor_ok")), Some(&d.join("ld_ok")), None, false, "a");
    let (o, _) = run(&d, Some(&d.join("cor_wrong")), Some(&d.join("ld_ok")), None, false, "b");
    assert!(!o.status.success() && err(&o).contains("cor_wrong") && err(&o).contains("not the names of the traits"), "{}", err(&o));
    let (o, _) = run(&d, Some(&d.join("cor_ok")), Some(&d.join("ld_wrong")), None, false, "b");
    assert!(!o.status.success() && err(&o).contains("ld_wrong") && err(&o).contains("not the names of the variants"), "{}", err(&o));
    // a file without labels (binary, as the R function writes) is read by position, in both modes, without a Note
    std::fs::write(d.join("cor_bin"), binary(&x.cor, &id3)).unwrap();
    std::fs::write(d.join("ld_bin"), binary(&x.ld, &idq)).unwrap();
    for exact in [false, true] {
        let (_, want) = run(&d, Some(&d.join("cor_ok")), Some(&d.join("ld_ok")), None, exact, "c");
        let (o, got) = run(&d, Some(&d.join("cor_bin")), Some(&d.join("ld_bin")), None, exact, "d");
        assert!(o.status.success() && !err(&o).contains("Note:"), "{}", err(&o));
        assert_eq!(got, want);
    }
    assert!(!ordered.is_empty());
    // --exact reads names that are not the traits' by position, as before
    let (o, got) = run(&d, Some(&d.join("cor_wrong")), Some(&d.join("ld_wrong")), None, true, "e");
    let (_, want) = run(&d, Some(&d.join("cor_ok")), Some(&d.join("ld_ok")), None, true, "f");
    assert!(o.status.success() && got == want, "{}", err(&o));
}

#[test]
fn batch_regions_puts_matrices_in_order_and_stops_a_region_with_wrong_names() {
    let (d, x) = setup("batch");
    let id3: Vec<usize> = (0..M).collect();
    let idq: Vec<usize> = (0..Q).collect();
    std::fs::write(d.join("cor_ok"), square(&x.cor, &x.traits, &id3, true, None)).unwrap();
    std::fs::write(d.join("cor_perm"), square(&x.cor, &x.traits, &TP, true, None)).unwrap();
    std::fs::write(d.join("ld_ok"), square(&x.ld, &x.snps, &idq, true, None)).unwrap();
    std::fs::write(d.join("ld_perm"), square(&x.ld, &x.snps, &VP, true, None)).unwrap();
    std::fs::write(d.join("list"), "region\tbetas\tses\tld\nr1\tbetas\tses\tld_ok\nr2\tbetas\tses\tld_perm\n").unwrap();
    let (list, outp) = (d.join("list"), d.join("out.tsv"));
    let b = |cor: &str, exact: bool| { let c = d.join(cor); let mut a = vec!["batch", "--regions", s(&list), "--trait-cor", s(&c), "--out", s(&outp), "--seed", "1"]; if exact { a.push("--exact"); } let o = go(&a); (o, std::fs::read_to_string(&outp).unwrap_or_default()) };
    let (o, ok) = b("cor_ok", false);
    assert!(o.status.success(), "{}", err(&o));
    // the two regions are the same data, so they give the same rows
    let rows = |t: &str, r: &str| t.lines().skip(1).filter(|l| l.starts_with(r)).map(|l| l.splitn(2, '\t').nth(1).unwrap().to_string()).collect::<Vec<_>>();
    assert_eq!(rows(&ok, "r1"), rows(&ok, "r2"));
    let (o, got) = b("cor_perm", false);
    assert!(o.status.success() && err(&o).contains("r1: Note:") && err(&o).contains("r2: Note:"), "{}", err(&o));
    assert_eq!(got, ok);
    // --exact: the regions whose labels show another order stop, and the command fails
    let (o, got) = b("cor_perm", true);
    assert!(!o.status.success() && err(&o).contains("another order"), "{}", err(&o));
    let _ = got;
}

#[test]
fn placeholder_labels_are_read_by_position() {
    // labels that only number the rows and columns: the result of the same matrix with its real
    // names in order, in both modes, without a Note
    let (d, x) = setup("placeholder");
    let id3: Vec<usize> = (0..M).collect();
    let idq: Vec<usize> = (0..Q).collect();
    std::fs::write(d.join("cor_ok"), square(&x.cor, &x.traits, &id3, true, None)).unwrap();
    std::fs::write(d.join("ld_ok"), square(&x.ld, &x.snps, &idq, true, None)).unwrap();
    let forms: [(&str, Box<dyn Fn(usize) -> String>); 4] = [
        ("one", Box::new(|i| (i + 1).to_string())), ("zero", Box::new(|i| i.to_string())),
        ("V", Box::new(|i| format!("V{}", i + 1))), ("X", Box::new(|i| format!("X{}", i + 1))),
    ];
    for exact in [false, true] {
        let (_, want) = run(&d, Some(&d.join("cor_ok")), Some(&d.join("ld_ok")), None, exact, "a");
        assert!(!want.is_empty());
        for (name, f) in &forms {
            let lt: Vec<String> = (0..M).map(|i| f(i)).collect();
            let lq: Vec<String> = (0..Q).map(|i| f(i)).collect();
            for rn in [true, false] {
                std::fs::write(d.join("cor_p"), square(&x.cor, &x.traits, &id3, rn, Some(&lt))).unwrap();
                std::fs::write(d.join("ld_p"), square(&x.ld, &x.snps, &idq, rn, Some(&lq))).unwrap();
                let (o, got) = run(&d, Some(&d.join("cor_p")), Some(&d.join("ld_p")), None, exact, "b");
                assert!(o.status.success() && !err(&o).contains("Note:"), "{name} exact={exact}: {}", err(&o));
                assert_eq!(got, want, "{name} exact={exact} row names={rn}");
            }
        }
    }
}
