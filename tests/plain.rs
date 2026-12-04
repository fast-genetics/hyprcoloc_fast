// The plain path: the products with a diagonal matrix as full matrix products, as the original
// writes them. Every call of the key that has correlated traits must give the original's bits
// on it too. (The path is chosen once per process, so this is a test file of its own.)
use fast_base::golden::{self, Call, Case};
use fast_base::Outcome;

fn port(case: &Case, call: &Call) -> Option<Outcome> {
    if call.arg("cor").is_none() { return None; }
    let read = |f: &str| std::fs::read_to_string(case.dir.join(f)).unwrap_or_else(|e| panic!("{f}: {e}"));
    hyprcoloc_fast::key::outcome(&read, &call.function, call.seed, &call.args, true)
}
#[test]
fn correlated_traits_on_the_plain_path() {
    // before the first call of the port
    unsafe { std::env::set_var("HYPRCOLOC_FAST_PLAIN", "1"); }
    let r = golden::run("", &port);
    eprintln!("plain path: {} identical, {} different", r.identical, r.different.len());
    for d in r.different.iter().take(12) { eprintln!("  {d}"); }
    assert!(r.identical > 200 && r.different.is_empty(), "{} calls differ from the original on the plain path", r.different.len());
}
