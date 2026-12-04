// SPDX-License-Identifier: GPL-3.0-or-later
// Part of hyprcoloc_fast (https://github.com/fast-genetics/hyprcoloc_fast). See LICENSE and THIRD_PARTY.md.
//! `hyprcoloc_fast selftest`: cases of the bundled answer key, compiled into the program, run
//! on this machine in exact mode and compared with what the original returned, bit for bit.
macro_rules! key { ($($p:literal),*) => { &[$(($p, include_str!(concat!("../tests/golden/", $p)))),*] } }
const FILES: &[(&str, &str)] = key!(
    "rapid_01/betas.tsv", "rapid_01/ses.tsv", "rapid_01/calls.tsv", "rapid_01/expected/default.txt", "rapid_01/expected/snpscores.txt", "rapid_01/expected/uniform.txt", "rapid_01/expected/nobb.txt", "rapid_01/expected/align.txt", "rapid_01/expected/binary.txt",
    "ind_01/betas.tsv", "ind_01/ses.tsv", "ind_01/calls.tsv", "ind_01/expected/steps2.txt", "ind_01/expected/steps0.txt", "ind_01/expected/steps2_nobb.txt", "ind_01/expected/sens.txt",
    "cor_01/betas.tsv", "cor_01/ses.tsv", "cor_01/ld.tsv", "cor_01/traitcor.tsv", "cor_01/calls.tsv", "cor_01/expected/default.txt", "cor_01/expected/ld.txt", "cor_01/expected/nobb.txt", "cor_01/expected/steps2.txt", "cor_01/expected/sens.txt",
    "cred_cor/betas.tsv", "cred_cor/ses.tsv", "cred_cor/ld.tsv", "cred_cor/traitcor.tsv", "cred_cor/calls.tsv", "cred_cor/expected/c95.txt", "cred_cor/expected/c80.txt",
    "sens_01/betas.tsv", "sens_01/ses.tsv", "sens_01/calls.tsv", "sens_01/expected/default.txt", "sens_01/expected/grid.txt",
    "err_se_zero/betas.tsv", "err_se_zero/ses.tsv", "err_se_zero/calls.tsv", "err_se_zero/expected/default.txt",
    "err_cor_singular/betas.tsv", "err_cor_singular/ses.tsv", "err_cor_singular/traitcor.tsv", "err_cor_singular/calls.tsv", "err_cor_singular/expected/default.txt");
fn file(name: &str) -> &'static str { FILES.iter().find(|(n, _)| *n == name).map(|(_, t)| *t).unwrap_or("") }

pub fn run() -> i32 {
    let (mut n, mut bad) = (0, 0);
    for (name, text) in FILES.iter().filter(|(n, _)| n.ends_with("/calls.tsv")) {
        let case = name.trim_end_matches("/calls.tsv");
        for line in text.lines().skip(1) {
            let f: Vec<&str> = line.split('\t').collect();
            let want = file(&format!("{case}/expected/{}.txt", f[0]));
            if want.is_empty() { continue; }
            let args: Vec<(String, String)> = f.get(3).unwrap_or(&"").split(';').filter(|x| !x.is_empty()).filter_map(|x| x.split_once('=')).map(|(k, v)| (k.to_string(), v.to_string())).collect();
            let seed = f[2].parse::<u32>().ok();
            let got = crate::key::outcome(&|p| file(&format!("{case}/{p}")).to_string(), f[1], seed, &args, true).map(|o| o.lines(f[0])).unwrap_or_default();
            n += 1;
            if !got.iter().map(|s| s.as_str()).eq(want.lines()) { bad += 1; println!("bundled case {case}/{}: MISMATCH", f[0]); }
        }
    }
    println!("bundled cases against hyprcoloc 0.0.2 in R 4.3.3 ({n} calls, exact mode, every number bit for bit): {}", if bad == 0 { "ok" } else { "MISMATCH" });
    if bad == 0 && n > 0 { 0 } else { 1 }
}
