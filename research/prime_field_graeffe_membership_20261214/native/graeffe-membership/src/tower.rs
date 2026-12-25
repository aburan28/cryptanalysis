//! The Kummer / Dickson tower, the factor base `V`, and the four membership arms.
//!
//! `V = {x in F_p : M_t(x) = c_top}` with `M_0(x) = x` and `M_{k+1} = M_k^2` (Kummer) or
//! `M_{k+1} = M_k^2 - 2` (Dickson). `c_top` is chosen so that `|V| = 2^t` exactly, which is what
//! makes the three arms decide the *same* predicate: every root of `M_t - c_top` then lies in
//! `F_p`, so a root outside `F_p` can never satisfy `M_t = c_top` (`REPORT.md` discusses this).

use crate::field::Fp;
use crate::hash::SplitMix64;
use crate::poly;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Kummer,
    Dickson,
}

impl Kind {
    pub fn as_str(self) -> &'static str {
        match self {
            Kind::Kummer => "kummer",
            Kind::Dickson => "dickson",
        }
    }
}

/// `M_t(x)`, with every multiplication counted.
pub fn tower_eval(f: &mut Fp, kind: Kind, t: u32, x: u64) -> u64 {
    let mut v = x % f.p;
    for _ in 0..t {
        v = f.mul(v, v);
        if kind == Kind::Dickson {
            v = f.sub(v, 2);
        }
    }
    v
}

/// `M_t(x)` without counting (fixture construction and factor-base setup).
pub fn tower_eval_raw(f: &Fp, kind: Kind, t: u32, x: u64) -> u64 {
    let mut v = x % f.p;
    for _ in 0..t {
        v = f.raw_mul(v, v);
        if kind == Kind::Dickson {
            v = f.raw_sub(v, 2);
        }
    }
    v
}

/// A frozen factor base: the chosen `c_top` and its complete preimage set.
#[derive(Clone, Debug)]
pub struct FactorBase {
    pub kind: Kind,
    pub t: u32,
    pub c_top: u64,
    /// Sorted ascending.
    pub v: Vec<u64>,
    pub on_curve: usize,
    /// Field multiplications spent constructing the base (target-independent setup,
    /// reported separately and never netted out of any arm; `PROTOCOL.md` section 8).
    pub setup_mul: u64,
}

/// Least primitive root of `F_p`.
pub fn least_primitive_root(f: &Fp) -> u64 {
    let n = f.p - 1;
    let mut factors = Vec::new();
    let mut r = n;
    let mut d = 2u64;
    while d * d <= r {
        if r.is_multiple_of(d) {
            factors.push(d);
            while r.is_multiple_of(d) {
                r /= d;
            }
        }
        d += 1;
    }
    if r > 1 {
        factors.push(r);
    }
    let mut g = 2u64;
    loop {
        if factors.iter().all(|&q| f.raw_pow(g, n / q) != 1) {
            return g;
        }
        g += 1;
    }
}

/// Build the factor base by the deterministic rule frozen in `PROTOCOL.md` section 3.
pub fn build_factor_base(f: &mut Fp, kind: Kind, t: u32, a: u64, b: u64) -> Option<FactorBase> {
    let p = f.p;
    let want = 1u64 << t;
    match kind {
        Kind::Kummer => {
            if !(p - 1).is_multiple_of(want) {
                return None;
            }
        }
        Kind::Dickson => {
            if !(p + 1).is_multiple_of(want) {
                return None;
            }
        }
    }
    let before = f.snapshot().mul;

    // Bucket every abscissa by M_t.
    let mut buckets: Vec<Vec<u64>> = vec![Vec::new(); p as usize];
    for x in 0..p {
        let v = tower_eval_raw(f, kind, t, x);
        buckets[v as usize].push(x);
    }

    let on_curve_count = |f: &Fp, v: &[u64]| -> usize {
        v.iter()
            .filter(|&&x| {
                let fx = f.raw_add(
                    f.raw_add(f.raw_mul(f.raw_mul(x, x), x), f.raw_mul(a, x)),
                    b,
                );
                f.is_square(fx)
            })
            .count()
    };

    let mut candidates: Vec<(usize, u64, u64)> = Vec::new(); // (on_curve, tiebreak, c_top)
    match kind {
        Kind::Kummer => {
            let mut seen: Vec<u64> = Vec::new();
            for s in 1..=499u64 {
                if s >= p {
                    break;
                }
                let c = f.raw_pow(s, want);
                if seen.contains(&c) {
                    continue;
                }
                seen.push(c);
                let v = &buckets[c as usize];
                if v.len() as u64 != want {
                    continue;
                }
                candidates.push((on_curve_count(f, v), s, c));
            }
        }
        Kind::Dickson => {
            for c in 0..p {
                let v = &buckets[c as usize];
                if v.len() as u64 != want {
                    continue;
                }
                candidates.push((on_curve_count(f, v), c, c));
            }
        }
    }
    // Rank by (on-curve abscissae desc, tiebreak asc); take rank 0.
    candidates.sort_by(|x, y| y.0.cmp(&x.0).then(x.1.cmp(&y.1)));
    let (on_curve, _, c_top) = *candidates.first()?;
    let mut v = buckets[c_top as usize].clone();
    v.sort_unstable();
    let setup_mul = f.snapshot().mul - before;
    Some(FactorBase {
        kind,
        t,
        c_top,
        v,
        on_curve,
        setup_mul,
    })
}

/// The verdict of one arm, with the exact counters it spent.
#[derive(Clone, Copy, Debug)]
pub struct ArmResult {
    pub accept: bool,
    pub mul: u64,
    pub inv: u64,
    pub add: u64,
    pub ns: u128,
    /// Set when the arm detected an internal inconsistency (never expected; kept, not hidden).
    pub defect: bool,
}

fn finish(f: &mut Fp, base: crate::field::Counters, t0: std::time::Instant, accept: bool, defect: bool) -> ArmResult {
    let d = f.snapshot().minus(base);
    ArmResult {
        accept,
        mul: d.mul,
        inv: d.inv,
        add: d.add,
        ns: t0.elapsed().as_nanos(),
        defect,
    }
}

/// Arm A, exactly as frozen: `t` Graeffe steps by the **full** convolution of `C(x) C(-x)`
/// with the odd-index coefficients asserted zero, plus the Dickson Taylor shift, then compare
/// against `(x - c_top)^m` (recomputed on every call: cold per-call accounting).
pub fn arm_graeffe(f: &mut Fp, c: &[u64], fb: &FactorBase) -> ArmResult {
    let base = f.snapshot();
    let t0 = std::time::Instant::now();
    let m = c.len() - 1;
    let mut cur = c.to_vec();
    let mut defect = false;
    for _ in 0..fb.t {
        match poly::graeffe_full(f, &cur) {
            Some(g) => cur = g,
            None => {
                defect = true;
                break;
            }
        }
        if fb.kind == Kind::Dickson {
            cur = poly::taylor_shift(f, &cur, 2);
        }
    }
    let accept = if defect {
        false
    } else {
        let target = poly::x_minus_c_pow(f, fb.c_top, m);
        cur == target
    };
    finish(f, base, t0, accept, defect)
}

/// Arm A', the same decision from the symmetric Graeffe recurrence. Reported alongside arm A;
/// its verdict must equal arm A's on every sample, which is itself a check on both.
pub fn arm_graeffe_sym(f: &mut Fp, c: &[u64], fb: &FactorBase) -> ArmResult {
    let base = f.snapshot();
    let t0 = std::time::Instant::now();
    let m = c.len() - 1;
    let mut cur = c.to_vec();
    for _ in 0..fb.t {
        cur = poly::graeffe_sym(f, &cur);
        if fb.kind == Kind::Dickson {
            cur = poly::taylor_shift(f, &cur, 2);
        }
    }
    let target = poly::x_minus_c_pow(f, fb.c_top, m);
    let accept = cur == target;
    finish(f, base, t0, accept, false)
}

/// Arm B: the adjacent lead's quotient-ring tower, `R^(k+1) = (R^(k))^2 (-2) mod C`,
/// accepting iff `R^(t)` is the constant `c_top`.
pub fn arm_qring(f: &mut Fp, c: &[u64], fb: &FactorBase) -> ArmResult {
    let base = f.snapshot();
    let t0 = std::time::Instant::now();
    let mut r = poly::rem_monic(f, &[0, 1], c);
    for _ in 0..fb.t {
        let s = poly::square(f, &r);
        r = poly::rem_monic(f, &s, c);
        if fb.kind == Kind::Dickson {
            r[0] = f.sub(r[0], 2);
        }
    }
    let accept = r[0] == fb.c_top && r[1..].iter().all(|&v| v == 0);
    finish(f, base, t0, accept, false)
}

/// Roots of a monic squarefree `g` that splits completely over `F_p`, by Cantor-Zassenhaus
/// equal-degree splitting with shifts drawn from the frozen `rootfind` stream.
fn cz_roots(f: &mut Fp, g: &[u64], rng: &mut SplitMix64) -> Option<Vec<u64>> {
    let mut roots = Vec::new();
    let mut stack = vec![g.to_vec()];
    let mut guard = 0u32;
    while let Some(h) = stack.pop() {
        let d = match poly::degree(&h) {
            Some(d) => d,
            None => continue,
        };
        if d == 0 {
            continue;
        }
        if d == 1 {
            // h = x + h0 (monic), root = -h0
            roots.push(f.neg(h[0]));
            continue;
        }
        loop {
            guard += 1;
            if guard > 100_000 {
                return None;
            }
            let delta = rng.below(f.p);
            let b = poly::powmod(f, &[delta, 1], (f.p - 1) / 2, &h);
            let mut bm1 = b.clone();
            bm1[0] = f.sub(bm1[0], 1);
            let gg = poly::gcd(f, &h, &bm1);
            match poly::degree(&gg) {
                Some(dg) if dg > 0 && dg < d => {
                    let (q, _) = poly::divrem_monic(f, &h, &gg);
                    stack.push(gg);
                    stack.push(q);
                    break;
                }
                _ => continue,
            }
        }
    }
    roots.sort_unstable();
    Some(roots)
}

/// Arm C: explicit root-finding. Accepts iff `C` splits completely into linear factors over
/// `F_p` **and** every root satisfies `M_t(r) = c_top`.
pub fn arm_rootfind(f: &mut Fp, c: &[u64], fb: &FactorBase, rng: &mut SplitMix64) -> ArmResult {
    let base = f.snapshot();
    let t0 = std::time::Instant::now();
    let p = f.p;

    // Radical of the F_p-rational part: gcd(C, x^p - x).
    let xp = poly::powmod(f, &[0, 1], p, c);
    let mut xpx = xp.clone();
    if xpx.len() < 2 {
        xpx.resize(2, 0);
    }
    xpx[1] = f.sub(xpx[1], 1);
    let rad = poly::gcd(f, c, &xpx);

    let accept = match poly::degree(&rad) {
        None | Some(0) => false, // no rational root at all
        Some(_) => match cz_roots(f, &rad, rng) {
            None => false,
            Some(roots) => {
                // Exhaust C by its rational roots: C splits completely iff nothing is left.
                let mut rest = c.to_vec();
                for &r in &roots {
                    let nr = f.neg(r);
                    let lin = vec![nr, 1];
                    loop {
                        let (q, rem) = poly::divrem_monic(f, &rest, &lin);
                        if poly::degree(&rem).is_none() {
                            rest = q;
                        } else {
                            break;
                        }
                    }
                }
                let splits = poly::degree(&rest) == Some(0);
                let all_in_v = !roots.is_empty()
                    && roots
                        .iter()
                        .all(|&r| tower_eval(f, fb.kind, fb.t, r) == fb.c_top);
                splits && all_in_v
            }
        },
    };
    finish(f, base, t0, accept, false)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kummer_base_has_exactly_2_to_the_t_elements() {
        let mut f = Fp::new(12289);
        for t in 1..=8u32 {
            let fb = build_factor_base(&mut f, Kind::Kummer, t, 3, 9).expect("admissible");
            assert_eq!(fb.v.len(), 1usize << t, "t={t}");
            for &x in &fb.v {
                assert_eq!(tower_eval_raw(&f, Kind::Kummer, t, x), fb.c_top);
            }
        }
    }

    #[test]
    fn dickson_base_has_exactly_2_to_the_t_elements() {
        let mut f = Fp::new(8191);
        for t in 1..=7u32 {
            let fb = build_factor_base(&mut f, Kind::Dickson, t, 3, 2).expect("admissible");
            assert_eq!(fb.v.len(), 1usize << t, "t={t}");
            for &x in &fb.v {
                assert_eq!(tower_eval_raw(&f, Kind::Dickson, t, x), fb.c_top);
            }
        }
    }

    #[test]
    fn all_three_arms_agree_on_squarefree_inputs() {
        for (p, kind, a, b) in [
            (12289u64, Kind::Kummer, 3u64, 9u64),
            (8191, Kind::Dickson, 3, 2),
        ] {
            let mut f = Fp::new(p);
            let mut rng = SplitMix64::from_state(2024);
            for t in [3u32, 4] {
                let fb = build_factor_base(&mut f, kind, t, a, b).unwrap();
                for m in 2..=4usize {
                    // positive: distinct roots drawn from V
                    for _ in 0..12 {
                        let roots = rng.sample_without_replacement(&fb.v, m);
                        let c = poly::from_roots(&mut f, &roots);
                        let g = arm_graeffe(&mut f, &c, &fb);
                        let gs = arm_graeffe_sym(&mut f, &c, &fb);
                        let q = arm_qring(&mut f, &c, &fb);
                        let r = arm_rootfind(&mut f, &c, &fb, &mut rng);
                        assert!(g.accept && gs.accept && q.accept && r.accept, "p={p} t={t} m={m} roots={roots:?}");
                    }
                    // negative: one root outside V
                    for _ in 0..12 {
                        let mut roots = rng.sample_without_replacement(&fb.v, m - 1);
                        let bad = loop {
                            let x = rng.below(p);
                            if !fb.v.contains(&x) {
                                break x;
                            }
                        };
                        roots.push(bad);
                        let c = poly::from_roots(&mut f, &roots);
                        let g = arm_graeffe(&mut f, &c, &fb);
                        let gs = arm_graeffe_sym(&mut f, &c, &fb);
                        let q = arm_qring(&mut f, &c, &fb);
                        let r = arm_rootfind(&mut f, &c, &fb, &mut rng);
                        assert!(!g.accept && !gs.accept && !q.accept && !r.accept, "p={p} t={t} m={m} roots={roots:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn repeated_root_separates_graeffe_from_the_quotient_ring_test() {
        // The registered discriminator P2: with a repeated root inside V, the Graeffe test and
        // root-finding accept while the quotient-ring test rejects.
        let mut f = Fp::new(12289);
        let mut rng = SplitMix64::from_state(31337);
        let t = 4u32;
        let fb = build_factor_base(&mut f, Kind::Kummer, t, 3, 9).unwrap();
        for m in 2..=4usize {
            for _ in 0..10 {
                let picks = rng.sample_without_replacement(&fb.v, m - 1);
                let mut roots = vec![picks[0]];
                roots.extend_from_slice(&picks);
                let c = poly::from_roots(&mut f, &roots);
                assert!(arm_graeffe(&mut f, &c, &fb).accept, "graeffe must accept {roots:?}");
                assert!(arm_graeffe_sym(&mut f, &c, &fb).accept);
                assert!(arm_rootfind(&mut f, &c, &fb, &mut rng).accept);
                assert!(
                    !arm_qring(&mut f, &c, &fb).accept,
                    "quotient-ring test must reject the repeated root {roots:?}"
                );
            }
        }
    }

    #[test]
    fn non_split_input_is_rejected_by_every_arm() {
        // A root outside F_p cannot satisfy M_t = c_top, because the c_top gate makes
        // M_t - c_top split completely over F_p.
        let mut f = Fp::new(12289);
        let mut rng = SplitMix64::from_state(5);
        let fb = build_factor_base(&mut f, Kind::Kummer, 4, 3, 9).unwrap();
        let mut found = 0;
        for _ in 0..200 {
            let c = vec![rng.below(12289), rng.below(12289), 1];
            let g = arm_graeffe(&mut f, &c, &fb);
            let q = arm_qring(&mut f, &c, &fb);
            let r = arm_rootfind(&mut f, &c, &fb, &mut rng);
            assert_eq!(g.accept, q.accept, "arms disagree on {c:?}");
            assert_eq!(g.accept, r.accept, "arms disagree on {c:?}");
            if !g.accept {
                found += 1;
            }
        }
        assert!(found > 150, "expected mostly rejects, got {found}");
    }

    #[test]
    fn graeffe_cost_is_affine_in_the_tower_depth() {
        // P3's first clause, as an exact identity rather than a fit: under dense counting the
        // Graeffe arm's multiplication count is `t (m+1)^2 + m(m+1)/2` (Kummer; the last term is
        // the cold `(x - c_top)^m` target) plus `t m(m+1)/2` Taylor-shift work in the Dickson
        // case; the quotient-ring tower costs `t (3m^2 - m)/2` in both towers. (Whether A beats B
        // is a measured question, resolved in REPORT.md, not asserted here.)
        let mut rng = SplitMix64::from_state(77);
        for kind in [Kind::Kummer, Kind::Dickson] {
            let (p, a, b) = match kind {
                Kind::Kummer => (12289u64, 3u64, 9u64),
                Kind::Dickson => (8191, 3, 2),
            };
            let mut f = Fp::new(p);
            for m in [2usize, 4, 6, 8] {
                let mut costs = Vec::new();
                for t in [2u32, 3, 4, 5, 6] {
                    if (1u64 << t) < m as u64 {
                        continue; // not a registered cell: V is too small to hold m distinct roots
                    }
                    let fb = build_factor_base(&mut f, kind, t, a, b).unwrap();
                    let roots = rng.sample_without_replacement(&fb.v, m);
                    let c = poly::from_roots(&mut f, &roots);
                    let g = arm_graeffe(&mut f, &c, &fb).mul;
                    let gs = arm_graeffe_sym(&mut f, &c, &fb).mul;
                    let q = arm_qring(&mut f, &c, &fb).mul;
                    let target = (m * (m + 1) / 2) as u64;
                    let shift = if kind == Kind::Dickson { (m * (m + 1) / 2) as u64 } else { 0 };
                    assert_eq!(
                        g,
                        t as u64 * ((m + 1) * (m + 1)) as u64 + t as u64 * shift + target,
                        "{:?} m={m} t={t}",
                        kind
                    );
                    assert_eq!(
                        gs,
                        t as u64 * ((m + 1) + m * m / 4) as u64 + t as u64 * shift + target,
                        "{:?} sym m={m} t={t}",
                        kind
                    );
                    assert_eq!(
                        q,
                        t as u64 * ((3 * m * m - m) / 2) as u64,
                        "{:?} qring m={m} t={t}",
                        kind
                    );
                    costs.push(g);
                }
                let diffs: Vec<u64> = costs.windows(2).map(|w| w[1] - w[0]).collect();
                assert!(
                    diffs.windows(2).all(|w| w[0] == w[1]),
                    "{:?} m={m}: per-step cost must be constant, got {costs:?} -> {diffs:?}",
                    kind
                );
                assert!(diffs[0] > 0);
            }
        }
    }

    #[test]
    fn every_arm_charges_a_positive_cost() {
        let mut f = Fp::new(12289);
        let mut rng = SplitMix64::from_state(78);
        let fb = build_factor_base(&mut f, Kind::Kummer, 6, 3, 9).unwrap();
        for m in [2usize, 4, 6, 8] {
            let roots = rng.sample_without_replacement(&fb.v, m);
            let c = poly::from_roots(&mut f, &roots);
            for r in [
                arm_graeffe(&mut f, &c, &fb),
                arm_graeffe_sym(&mut f, &c, &fb),
                arm_qring(&mut f, &c, &fb),
                arm_rootfind(&mut f, &c, &fb, &mut rng),
            ] {
                assert!(r.mul > 0, "m={m}: an arm reported zero multiplications");
            }
        }
    }
}
