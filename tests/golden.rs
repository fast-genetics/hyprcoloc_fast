// The bundled answer key (tests/golden, made by validation/golden/make_golden.R with the pinned
// original): every call of every case must give what the original printed, its warnings, its
// error or its value, with every bit of every number. The port runs in exact mode.
use fast_base::golden::{self, Call, Case};
use fast_base::Outcome;

fn port(case: &Case, call: &Call) -> Option<Outcome> {
    let read = |f: &str| std::fs::read_to_string(case.dir.join(f)).unwrap_or_else(|e| panic!("{f}: {e}"));
    hyprcoloc_fast::key::outcome(&read, &call.function, call.seed, &call.args, true)
}
fn report(prefix: &str) {
    let r = golden::run(prefix, &port);
    eprintln!("{prefix}: {} identical, {} different, {} not ported", r.identical, r.different.len(), r.not_ported.len());
    for d in r.different.iter().take(12) { eprintln!("  {d}"); }
    assert!(r.different.is_empty() && r.not_ported.is_empty(), "{} calls of {prefix} differ from the original, {} are not ported", r.different.len(), r.not_ported.len());
}
#[test] fn rapid() { report("rapid_"); }
#[test] fn independent() { report("ind_"); }
#[test] fn correlated() { report("cor_"); }
#[test] fn options() { report("opts_"); }
#[test] fn errors() { report("err_"); }
#[test] fn edge() { report("edge_"); }
#[test] fn credible_sets() { report("cred_"); }
#[test] fn sensitivity() { report("sens_"); }
#[test] fn package_data() { report("pkg_"); }
