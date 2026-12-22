// SPDX-License-Identifier: GPL-3.0-or-later
// Part of hyprcoloc_fast (https://github.com/fast-genetics/hyprcoloc_fast). See LICENSE and THIRD_PARTY.md.
use hyprcoloc_fast::cli;

const HELP: &str = "hyprcoloc_fast: multi-trait colocalisation from summary statistics, the numbers of the R package hyprcoloc 0.0.2

  hyprcoloc_fast run --betas BETAS.tsv --ses SES.tsv [options] [--out PREFIX]
      hyprcoloc() for one region. BETAS.tsv and SES.tsv: one row per variant, the first column its
      name, one column per trait (the header names the traits). The table of results goes to
      PREFIX.results.tsv, or to standard output without --out.
      --exact               the original operation for operation, its errors included
      --binary T1,T3        the binary traits, by name (or one 0 or 1 per trait)          binary.outcomes
      --traits T1,T2        only these traits (--trait-numbers 1,2 by position)           trait.subset
      --ld LD.tsv           the LD matrix of the variants: a header and one row per variant ld.matrix
      --trait-cor C.tsv     the correlation of the traits' estimates                      trait.cor
                            (the matrices are read by position, as hyprcoloc() does; their names are checked
                            against the variants and traits of the tables: the same names in another order are
                            put in order with a Note, with --exact that stops; other names stop; names 1..n, 0..n-1, V1..Vn, X1..Xn are read by position)
      --sample-overlap O.tsv                                                              sample.overlap
      --no-bb               one test of all traits, no branch and bound                   bb.alg = FALSE
      --bb-selection regional|align|reg.only                                              bb.selection
      --reg-steps N  --reg-thresh X  --align-thresh X  --prior-1 X  --prior-c X  --prior-12 X
      --uniform-priors  --ind-traits
      --sensitivity [--sense-1 N --sense-2 M]   the regional probability under two numbers of steps
      --snpscores           also PREFIX.snpscores.tsv: the score of every variant per cluster
      --cred-sets 0.95      also the credible set of every cluster (PREFIX.credsets.tsv)   cred.sets()
      --seed N              set.seed(N): with --exact the original's order of correlated traits is drawn with it
      --number-traits, --number-variants   traits or variants are called 1, 2, ..., as when hyprcoloc() is given no names
  hyprcoloc_fast sensitivity --betas .. --ses .. [--reg-thresh 0.6,0.7,0.8,0.9 --align-thresh .. --prior-c 0.02,0.01,0.005]
                             [--equal-thresholds] [--traits-not-independent] [the options of run] [--out PREFIX]
      the similarity matrix of sensitivity.plot(): for every pair of traits, the share of the grid
      of thresholds and priors in which the two are in one cluster
  hyprcoloc_fast batch --regions REGIONS.tsv --out OUT.tsv [--threads N] [the options of run]
      many regions in one call. REGIONS.tsv: the columns region, betas, ses and optionally ld
      (paths, relative to the list; an LD matrix and --trait-cor are checked against each region's tables as in run). OUT.tsv: the results of all regions with a first column region.
  hyprcoloc_fast batch --long TABLE.tsv[.gz] --out OUT.tsv [--threads N] [--min-variants 2] [the options of run]
      many regions from one table with the columns region, snp, trait, beta, se (the rows of a
      region together). A region is run on the variants that all of its traits have.
      --trait-cor and --sample-overlap name the traits in their header (matched by name); --binary takes trait names.
  Warnings and errors are the original's, on standard error; exit status 1 where the original stops.
  hyprcoloc_fast selftest      bundled cases against the stored results of the original, on this machine
  hyprcoloc_fast version
";

/// HYPRCOLOC_FAST_STATS=1: how many calls of the default mode's faster sums there were, and how
/// many of them were made again with the original's arithmetic (on standard error).
fn stats() {
    if std::env::var_os("HYPRCOLOC_FAST_STATS").is_some() { let (n, f) = hyprcoloc_fast::hypr::fast_stats(); eprintln!("fast calls {n}, made again with the original's arithmetic {f}"); }
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let args = cli::Args(a.clone());
    let fail = |cmd: &str, e: String| -> ! { eprintln!("hyprcoloc_fast {cmd}: {e}"); std::process::exit(2) };
    match a.first().map(|s| s.as_str()) {
        Some("version") | Some("--version") => println!("hyprcoloc_fast {}", env!("CARGO_PKG_VERSION")),
        Some("selftest") => std::process::exit(hyprcoloc_fast::selftest::run()),
        Some("batch") => match cli::batch(&args) { Ok(s) => { stats(); std::process::exit(s) } Err(e) => fail("batch", e) },
        Some(cmd @ ("run" | "sensitivity")) => match cli::run(cmd, &args) { Ok(s) => { stats(); std::process::exit(s) } Err(e) => fail(cmd, e) },
        _ => { print!("{HELP}"); if !(a.is_empty() || a[0] == "--help" || a[0] == "-h" || a[0] == "help") { std::process::exit(2) } }
    }
}
