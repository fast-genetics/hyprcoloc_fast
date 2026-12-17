// The bundled answer key (tests/golden, made by validation/golden/make_golden.R with the pinned
// original): every call of every case must give what the original printed, its warnings, its
// error or its value, with every bit of every number. The port runs in exact mode.
use fast_base::golden::{self, Call, Case};
use fast_base::Outcome;

fn port(case: &Case, call: &Call) -> Option<Outcome> {
    let read = |f: &str| std::fs::read_to_string(case.dir.join(f)).unwrap_or_else(|e| panic!("{f}: {e}"));
    hyprcoloc_fast::key::outcome(&read, &call.function, call.seed, &call.args, true)
}
// Pin coverage as well as the answers. A missing calls.tsv silently removes a
// panel from golden::cases, and a truncated one can leave every remaining call green.
fn report(prefix: &str, panels: usize, calls: usize) {
    let filter = std::env::var("GOLDEN_ONLY").ok().filter(|s| !s.is_empty());
    if let Some(part) = &filter {
        // A debug selection can legitimately skip whole groups, but must run something.
        assert!(golden::cases("").iter().any(|c| c.name.contains(part) && !c.calls().is_empty()),
                "GOLDEN_ONLY={part:?} selects no calls");
    } else {
        assert_eq!(golden::cases(prefix).len(), panels, "{prefix} panel count");
    }
    let r = golden::run(prefix, &port);
    eprintln!("{prefix}: {} identical, {} different, {} not ported", r.identical, r.different.len(), r.not_ported.len());
    for d in r.different.iter().take(12) { eprintln!("  {d}"); }
    assert!(r.different.is_empty() && r.not_ported.is_empty(), "{} calls of {prefix} differ from the original, {} are not ported", r.different.len(), r.not_ported.len());
    if filter.is_none() {
        assert_eq!(r.identical, calls, "{prefix} call count");
    }
}
#[test] fn rapid() { report("rapid_", 13, 196); }
#[test] fn independent() { report("ind_", 4, 60); }
#[test] fn correlated() { report("cor_", 12, 180); }
#[test] fn options() { report("opts_", 4, 144); }
#[test] fn errors() { report("err_", 8, 34); }
#[test] fn edge() { report("edge_", 18, 72); }
#[test] fn credible_sets() { report("cred_", 5, 38); }
#[test] fn sensitivity() { report("sens_", 4, 29); }
#[test] fn package_data() { report("pkg_", 2, 20); }
