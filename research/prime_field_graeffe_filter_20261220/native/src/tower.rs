//! Kummer / Dickson towers, factor-base construction, and the four pre-filter + CZ arms.

use crate::field::{Counters, Fp, SplitMix64};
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

#[derive(Clone, Copy, Debug)]
pub struct Instance {
    pub id: &'static str,
    pub kind: Kind,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
}

pub const INSTANCES: [Instance; 3] = [
    Instance {
        id: "K1",
        kind: Kind::Kummer,
        p: 12289,
        a: 3,
        b: 9,
        r: 12143,
    },
    Instance {
        id: "K3",
        kind: Kind::Kummer,
        p: 40961,
        a: 3,
        b: 39,
        r: 40699,
    },
    Instance {
        id: "D1",
        kind: Kind::Dickson,
        p: 8191,
        a: 3,
        b: 2,
        r: 8219,
    },
];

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

#[derive(Clone, Debug)]
pub struct FactorBase {
    pub kind: Kind,
    pub t: u32,
    pub c_top: u64,
    pub v: Vec<u64>,
    pub on_curve: usize,
}

/// Deterministic factor-base selection matching PR #2884: `|V| = 2^t` exactly, ranked by
/// on-curve abscissae descending, tiebreak ascending.
pub fn build_factor_base(f: &Fp, inst: Instance, t: u32) -> FactorBase {
    let p = f.p;
    let want = 1u64 << t;
    match inst.kind {
        Kind::Kummer => assert!((p - 1).is_multiple_of(want)),
        Kind::Dickson => assert!((p + 1).is_multiple_of(want)),
    }
    let mut buckets: Vec<Vec<u64>> = vec![Vec::new(); p as usize];
    for x in 0..p {
        let v = tower_eval_raw(f, inst.kind, t, x);
        buckets[v as usize].push(x);
    }

    let on_curve_count = |v: &[u64]| -> usize {
        v.iter()
            .filter(|&&x| {
                let x2 = f.raw_mul(x, x);
                let x3 = f.raw_mul(x2, x);
                let ax = f.raw_mul(inst.a, x);
                let fx = f.raw_add(f.raw_add(x3, ax), inst.b);
                f.is_square(fx)
            })
            .count()
    };

    let mut candidates: Vec<(usize, u64, u64)> = Vec::new();
    match inst.kind {
        Kind::Kummer => {
            let mut seen = Vec::new();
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
                candidates.push((on_curve_count(v), s, c));
            }
        }
        Kind::Dickson => {
            for c in 0..p {
                let v = &buckets[c as usize];
                if v.len() as u64 != want {
                    continue;
                }
                candidates.push((on_curve_count(v), c, c));
            }
        }
    }
    candidates.sort_by(|x, y| y.0.cmp(&x.0).then(x.1.cmp(&y.1)));
    let (on_curve, _, c_top) = *candidates.first().expect("admissible factor base");
    let mut v = buckets[c_top as usize].clone();
    v.sort_unstable();
    FactorBase {
        kind: inst.kind,
        t,
        c_top,
        v,
        on_curve,
    }
}

#[derive(Clone, Debug)]
pub struct ArmOutcome {
    pub accept: bool,
    pub roots: Vec<u64>,
    pub mul: u64,
    pub add: u64,
    pub inv: u64,
    pub ns: u128,
    pub defect: bool,
}

fn finish(
    f: &Fp,
    base: Counters,
    t0: std::time::Instant,
    accept: bool,
    roots: Vec<u64>,
    defect: bool,
) -> ArmOutcome {
    let d = f.snapshot().minus(base);
    ArmOutcome {
        accept,
        roots,
        mul: d.mul,
        add: d.add,
        inv: d.inv,
        ns: t0.elapsed().as_nanos(),
        defect,
    }
}

/// Cantor-Zassenhaus equal-degree splitting for monic squarefree `g` that splits over `F_p`.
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
            let mut bm1 = b;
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

/// Core Cantor-Zassenhaus root-finding + tower check. Returns `(accept, sorted_root_multiset)`.
fn run_cz_inner(f: &mut Fp, c: &[u64], fb: &FactorBase, rng: &mut SplitMix64) -> (bool, Vec<u64>) {
    let p = f.p;
    let xp = poly::powmod(f, &[0, 1], p, c);
    let mut xpx = xp;
    if xpx.len() < 2 {
        xpx.resize(2, 0);
    }
    xpx[1] = f.sub(xpx[1], 1);
    let rad = poly::gcd(f, c, &xpx);

    match poly::degree(&rad) {
        None | Some(0) => (false, Vec::new()),
        Some(_) => match cz_roots(f, &rad, rng) {
            None => (false, Vec::new()),
            Some(distinct_roots) => {
                let mut rest = c.to_vec();
                let mut root_multiset = Vec::with_capacity(c.len() - 1);
                for &r in &distinct_roots {
                    let nr = f.neg(r);
                    let lin = vec![nr, 1];
                    loop {
                        let (q, rem) = poly::divrem_monic(f, &rest, &lin);
                        if poly::degree(&rem).is_none() {
                            rest = q;
                            root_multiset.push(r);
                        } else {
                            break;
                        }
                    }
                }
                let splits = poly::degree(&rest) == Some(0);
                let all_in_v = !distinct_roots.is_empty()
                    && distinct_roots
                        .iter()
                        .all(|&r| tower_eval(f, fb.kind, fb.t, r) == fb.c_top);
                if splits && all_in_v {
                    root_multiset.sort_unstable();
                    (true, root_multiset)
                } else {
                    (false, Vec::new())
                }
            }
        },
    }
}

pub fn prefilter_graeffe_std(f: &mut Fp, c: &[u64], fb: &FactorBase) -> (bool, bool) {
    let m = c.len() - 1;
    let mut cur = c.to_vec();
    for _ in 0..fb.t {
        match poly::graeffe_std(f, &cur) {
            Some(g) => cur = g,
            None => return (false, true),
        }
        if fb.kind == Kind::Dickson {
            cur = poly::taylor_shift(f, &cur, 2);
        }
    }
    let target = poly::x_minus_c_pow(f, fb.c_top, m);
    (cur == target, false)
}

pub fn prefilter_graeffe_sym(f: &mut Fp, c: &[u64], fb: &FactorBase) -> bool {
    let m = c.len() - 1;
    let mut cur = c.to_vec();
    for _ in 0..fb.t {
        cur = poly::graeffe_sym(f, &cur);
        if fb.kind == Kind::Dickson {
            cur = poly::taylor_shift(f, &cur, 2);
        }
    }
    let target = poly::x_minus_c_pow(f, fb.c_top, m);
    cur == target
}

pub fn prefilter_qring(f: &mut Fp, c: &[u64], fb: &FactorBase) -> bool {
    let mut r = poly::rem_monic(f, &[0, 1], c);
    for _ in 0..fb.t {
        let s = poly::square(f, &r);
        r = poly::rem_monic(f, &s, c);
        if fb.kind == Kind::Dickson {
            r[0] = f.sub(r[0], 2);
        }
    }
    r[0] == fb.c_top && r[1..].iter().all(|&v| v == 0)
}

/// Arm 0 (baseline): unfiltered Cantor-Zassenhaus root-finding + tower check.
pub fn arm_cz_unfiltered(
    f: &mut Fp,
    c: &[u64],
    fb: &FactorBase,
    rng: &mut SplitMix64,
) -> ArmOutcome {
    let base = f.snapshot();
    let t0 = std::time::Instant::now();
    let (accept, roots) = run_cz_inner(f, c, fb, rng);
    finish(f, base, t0, accept, roots, false)
}

/// Arm 1: standard Graeffe pre-filter, then CZ root-finding iff accepted.
pub fn arm_graeffe_std_cz(
    f: &mut Fp,
    c: &[u64],
    fb: &FactorBase,
    rng: &mut SplitMix64,
) -> ArmOutcome {
    let base = f.snapshot();
    let t0 = std::time::Instant::now();
    let (pass, defect) = prefilter_graeffe_std(f, c, fb);
    if !pass {
        return finish(f, base, t0, false, Vec::new(), defect);
    }
    let (accept, roots) = run_cz_inner(f, c, fb, rng);
    finish(f, base, t0, accept, roots, defect)
}

/// Arm 2: symmetric Graeffe pre-filter, then CZ root-finding iff accepted.
pub fn arm_graeffe_sym_cz(
    f: &mut Fp,
    c: &[u64],
    fb: &FactorBase,
    rng: &mut SplitMix64,
) -> ArmOutcome {
    let base = f.snapshot();
    let t0 = std::time::Instant::now();
    let pass = prefilter_graeffe_sym(f, c, fb);
    if !pass {
        return finish(f, base, t0, false, Vec::new(), false);
    }
    let (accept, roots) = run_cz_inner(f, c, fb, rng);
    finish(f, base, t0, accept, roots, false)
}

/// Arm 3: quotient-ring tower pre-filter, then CZ root-finding iff accepted.
pub fn arm_qring_cz(
    f: &mut Fp,
    c: &[u64],
    fb: &FactorBase,
    rng: &mut SplitMix64,
) -> ArmOutcome {
    let base = f.snapshot();
    let t0 = std::time::Instant::now();
    let pass = prefilter_qring(f, c, fb);
    if !pass {
        return finish(f, base, t0, false, Vec::new(), false);
    }
    let (accept, roots) = run_cz_inner(f, c, fb, rng);
    finish(f, base, t0, accept, roots, false)
}

/// Generate a realistic candidate stream of monic degree-`m` polynomials over `F_p`:
/// `n_sat` squarefree SAT + `n_unsat_generic` uniform random UNSAT + `n_unsat_one_violator` UNSAT.
pub fn build_candidate_stream(
    f: &Fp,
    fb: &FactorBase,
    m: usize,
    n_sat: usize,
    n_unsat_generic: usize,
    n_unsat_one_violator: usize,
    rng: &mut SplitMix64,
) -> Vec<(Vec<u64>, bool)> {
    let mut items = Vec::with_capacity(n_sat + n_unsat_generic + n_unsat_one_violator);

    for _ in 0..n_sat {
        let roots = rng.sample_without_replacement(&fb.v, m);
        items.push((poly::from_roots_raw(f, &roots), true));
    }

    // Uniform random monic polynomials; reject any accidental SAT (checked via uncounted scratch Fp).
    let mut scratch = Fp::new(f.p);
    let mut built_generic = 0usize;
    while built_generic < n_unsat_generic {
        let mut c = Vec::with_capacity(m + 1);
        for _ in 0..m {
            c.push(rng.below(f.p));
        }
        c.push(1);
        if !prefilter_graeffe_sym(&mut scratch, &c, fb) {
            items.push((c, false));
            built_generic += 1;
        }
    }

    // One-violator UNSAT: m-1 distinct roots in V + 1 root in F_p \ V.
    for _ in 0..n_unsat_one_violator {
        let mut roots = rng.sample_without_replacement(&fb.v, m - 1);
        let bad = loop {
            let x = rng.below(f.p);
            if fb.v.binary_search(&x).is_err() {
                break x;
            }
        };
        roots.push(bad);
        items.push((poly::from_roots_raw(f, &roots), false));
    }

    rng.shuffle(&mut items);
    items
}

/// Build `n_rep` polynomials with a repeated root in `V`: `(x - r_1)^2 * prod_{i=2}^{m-1} (x - r_i)`.
pub fn build_sat_repeated_stream(
    f: &Fp,
    fb: &FactorBase,
    m: usize,
    n_rep: usize,
    rng: &mut SplitMix64,
) -> Vec<Vec<u64>> {
    let mut items = Vec::with_capacity(n_rep);
    for _ in 0..n_rep {
        let distinct = rng.sample_without_replacement(&fb.v, m - 1);
        let mut roots = Vec::with_capacity(m);
        roots.push(distinct[0]);
        roots.extend_from_slice(&distinct);
        items.push(poly::from_roots_raw(f, &roots));
    }
    items
}
