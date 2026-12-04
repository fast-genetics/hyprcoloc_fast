// The two shortcuts of the default mode for correlated traits (`align_fast`: no LD matrix;
// `pair_fast`: with one) against the original's route, on the function they replace: the
// largest exponent over the pairs of variants and the sum of exp(exponent - largest). The
// cases include the one in which a single variant is the strongest for every trait, where a
// sum taken as "all pairs less the diagonal" loses every digit.
use hyprcoloc_fast::hypr::{align1, Changes};
use hyprcoloc_fast::mat::Mat;

struct Lcg(u64);
impl Lcg {
    fn unif(&mut self) -> f64 { self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((self.0 >> 11) as f64 + 0.5) / (1u64 << 53) as f64 }
    // a sum of twelve uniforms less six: near enough to a standard normal for test data
    fn norm(&mut self) -> f64 { (0..12).map(|_| self.unif()).sum::<f64>() - 6.0 }
}

fn close(a: f64, b: f64) -> bool { (a - b).abs() <= 1e-9 * a.abs().max(b.abs()).max(1e-300) }

#[test]
fn shortcuts_against_the_original_route() {
    let m = 4;
    let cor = Mat::new(m, m, vec![1.0, 0.1774, 0.8234, 0.0312, 0.1774, 1.0, 0.2306, 0.0612, 0.8234, 0.2306, 1.0, 0.0112, 0.0312, 0.0612, 0.0112, 1.0]);
    let (exact, fast) = (Changes::of(true), Changes::of(false));
    assert!(fast.align_fast && fast.pair_fast && !exact.align_fast && !exact.pair_fast);
    let mut checked = 0;
    for (case, q) in [(0u64, 12usize), (1, 40), (2, 75), (3, 40), (4, 60)] {
        let mut g = Lcg(case * 7919 + 1);
        let mut z = Mat::zeros(q, m);
        let mut w = Mat::zeros(q, m);
        for t in 0..m { for i in 0..q { z.d[t * q + i] = g.norm(); w.d[t * q + i] = 0.5 + 9.0 * g.unif(); } }
        // one variant that is the strongest for every trait; in the last cases by a wide margin
        if case >= 1 { for t in 0..m { z.d[t * q + 5] = if case >= 3 { 60.0 + t as f64 } else { 9.0 } * if t == 1 { -1.0 } else { 1.0 }; } }
        // and a second strong variant for one trait only
        if case == 4 { z.d[2 * q + 17] = 25.0; }
        let mut ld = Mat::zeros(q, q);
        for i in 0..q { for j in 0..q { ld.d[j * q + i] = if i == j { 1.0 } else { 0.9f64.powi((i as i32 - j as i32).abs()) }; } }
        for (co, no) in [(vec![2usize, 3], 1usize), (vec![1, 3], 2), (vec![1, 2, 4], 3), (vec![1], 4), (vec![1, 2, 3], 4)] {
            for with_ld in [false, true] {
                let l = if with_ld { Some(&ld) } else { None };
                let (a, b) = (align1(&z, &w, &co, no, &cor, l, &exact).unwrap(), align1(&z, &w, &co, no, &cor, l, &fast).unwrap());
                assert!(close(a.0, b.0) && close(a.1, b.1), "case {case}, traits {co:?} and {no}, LD {with_ld}: the original's route {a:?}, the shortcut {b:?}");
                assert!(a.1 > 0.0 && a.1.is_finite());
                checked += 1;
            }
        }
    }
    assert_eq!(checked, 50);
}
