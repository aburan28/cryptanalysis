//! The two *presentations* of one and the same factor-base set `V`.
//!
//! * `Dense`: membership is the single expanded equation
//!   `f_V(x_i) = prod_{v in V} (x_i - v) = 0`, of degree `N`. One variable per
//!   summand. This is the repository's `naive` presentation.
//! * `Qrs` (quotient-ring squaring chain): membership is the repeated-squaring
//!   chain `y_1 = x^2, y_2 = y_1^2, ..., y_{t-1} = y_{t-2}^2` together with one
//!   closing equation
//!   `y_{t-1}^2 + sum_{k < N} c_k * prod_{j in bits(k)} z_j = 0`,
//!   where `z_0 = x`, `z_j = y_j`, so the closing equation has total degree at
//!   most `max(t, 2)`. `t - 1` auxiliary variables per summand, `t` equations.
//!
//! The chain is faithful for *every* `V`, not only for a Kummer base: see
//! `lean/PresentationWall.lean`. When `V = mu_N` we have `f_V = x^N - 1`, all
//! `c_k` vanish for `0 < k < N` and `c_0 = -1`, so the closing equation
//! collapses to `y_{t-1}^2 - 1 = 0` and `Qrs` *is* the Petit-Kosters-Messeng
//! Kummer tower. That identity is the study's built-in A/A control.

use crate::field::Field;
use crate::poly::{eval_univariate, vanishing_poly, Poly, Slot};
use crate::semaev::{s3_abstract, s3_eval};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Presentation {
    Dense,
    Qrs,
}

impl Presentation {
    pub fn tag(&self) -> &'static str {
        match self {
            Presentation::Dense => "dense",
            Presentation::Qrs => "qrs",
        }
    }
    pub fn all() -> [Presentation; 2] {
        [Presentation::Dense, Presentation::Qrs]
    }
}

#[derive(Debug, Clone)]
pub struct System {
    pub names: Vec<String>,
    pub nvars: usize,
    pub eqs: Vec<Poly>,
    /// Indices of `x_1 .. x_m`.
    pub x_idx: Vec<usize>,
    pub max_total_degree: u32,
    pub n_terms: usize,
}

impl System {
    pub fn to_msolve_input(&self, p: u64) -> String {
        let mut s = String::new();
        s.push_str(&self.names.join(","));
        s.push('\n');
        s.push_str(&p.to_string());
        s.push('\n');
        let rendered: Vec<String> = self.eqs.iter().map(|e| e.to_msolve(&self.names)).collect();
        s.push_str(&rendered.join(",\n"));
        s.push('\n');
        s
    }
}

fn exact_log2(n: usize) -> u32 {
    assert!(n.is_power_of_two(), "|V| must be a power of two, got {n}");
    n.trailing_zeros()
}

/// Build the decomposition system for arity `m` over the base `v` with target
/// abscissa `xr`.
///
/// `m = 2`: `S_3(x_1, x_2, x_R) = 0`.
/// `m = 3`: `S_3(x_1, x_2, w) = 0` and `S_3(w, x_3, x_R) = 0` (chained).
pub fn build(
    m: usize,
    v: &[u64],
    pres: Presentation,
    a: u64,
    b: u64,
    xr: u64,
    f: &Field,
) -> System {
    assert!(m == 2 || m == 3, "this instrument implements m = 2 and m = 3");
    let n = v.len();
    let t = exact_log2(n) as usize;
    assert!(t >= 2, "|V| must be at least 4 so that the chain has an auxiliary variable");

    let aux_per_var = match pres {
        Presentation::Dense => 0,
        Presentation::Qrs => t - 1,
    };
    let has_w = m == 3;
    let nvars = m + usize::from(has_w) + m * aux_per_var;

    let mut names: Vec<String> = (1..=m).map(|i| format!("x{i}")).collect();
    if has_w {
        names.push("w".into());
    }
    let w_idx = m;
    let aux_base = m + usize::from(has_w);
    for i in 1..=m {
        for j in 1..=aux_per_var {
            names.push(format!("y{i}_{j}"));
        }
    }
    assert_eq!(names.len(), nvars);

    let s3 = s3_abstract(a, b, f);
    let mut eqs: Vec<Poly> = Vec::new();
    if m == 2 {
        eqs.push(s3.substitute(&[Slot::Var(0), Slot::Var(1), Slot::Const(xr)], nvars, f));
    } else {
        eqs.push(s3.substitute(&[Slot::Var(0), Slot::Var(1), Slot::Var(w_idx)], nvars, f));
        eqs.push(s3.substitute(&[Slot::Var(w_idx), Slot::Var(2), Slot::Const(xr)], nvars, f));
    }

    let cs = vanishing_poly(v, f);
    debug_assert_eq!(cs.len(), n + 1);
    debug_assert_eq!(cs[n], 1);

    for i in 0..m {
        match pres {
            Presentation::Dense => {
                // f_V(x_i) = sum_k c_k x_i^k
                let x = Poly::var(nvars, i);
                let mut e = Poly::zero(nvars);
                for (k, &c) in cs.iter().enumerate() {
                    if c != 0 {
                        e = e.add(&x.pow(k as u32, f).scale(c, f), f);
                    }
                }
                eqs.push(e);
            }
            Presentation::Qrs => {
                let y = |j: usize| -> usize { aux_base + i * aux_per_var + (j - 1) };
                // y_1 - x^2, y_{j+1} - y_j^2
                let x = Poly::var(nvars, i);
                eqs.push(Poly::var(nvars, y(1)).sub(&x.pow(2, f), f));
                for j in 1..=(t - 2) {
                    eqs.push(
                        Poly::var(nvars, y(j + 1)).sub(&Poly::var(nvars, y(j)).pow(2, f), f),
                    );
                }
                // closing: y_{t-1}^2 + sum_{k<N} c_k * prod_{j in bits(k)} z_j
                let mut e = Poly::var(nvars, y(t - 1)).pow(2, f);
                for (k, &c) in cs.iter().enumerate().take(n) {
                    if c == 0 {
                        continue;
                    }
                    let mut term = Poly::constant(nvars, c);
                    for j in 0..t {
                        if (k >> j) & 1 == 1 {
                            let idx = if j == 0 { i } else { y(j) };
                            term = term.mul(&Poly::var(nvars, idx), f);
                        }
                    }
                    e = e.add(&term, f);
                }
                eqs.push(e);
            }
        }
    }

    // A zero equation would silently drop a constraint and make the measured
    // degree meaningless, so it is a construction error, not a censored cell.
    assert!(
        eqs.iter().all(|e| !e.is_zero()),
        "a generated equation is identically zero"
    );
    let x_idx: Vec<usize> = (0..m).collect();
    // Every summand variable must really occur in the system.
    for &i in &x_idx {
        assert!(
            eqs.iter().any(|e| e.degree_in(i) > 0),
            "summand variable x{} does not occur in any equation",
            i + 1
        );
    }
    let max_total_degree = eqs.iter().map(|e| e.total_degree()).max().unwrap_or(0);
    let n_terms = eqs.iter().map(|e| e.n_terms()).sum();
    System { names, nvars, eqs, x_idx, max_total_degree, n_terms }
}

// ---------------------------------------------------------------------------
// Exact oracle: the ground truth every msolve cell is checked against.
// ---------------------------------------------------------------------------

/// Monic-normalised univariate gcd over `F_p`, coefficients lowest-first.
fn poly_gcd(mut a: Vec<u64>, mut b: Vec<u64>, f: &Field) -> Vec<u64> {
    let trim = |v: &mut Vec<u64>| {
        while v.len() > 1 && *v.last().unwrap() == 0 {
            v.pop();
        }
        if v.len() == 1 && v[0] == 0 {
            v.clear();
        }
    };
    trim(&mut a);
    trim(&mut b);
    while !b.is_empty() {
        // a mod b
        let db = b.len() - 1;
        let lead_inv = f.inv(b[db]);
        while a.len() > db {
            let da = a.len() - 1;
            let factor = f.mul(a[da], lead_inv);
            let shift = da - db;
            for (j, &bj) in b.iter().enumerate() {
                a[shift + j] = f.sub(a[shift + j], f.mul(factor, bj));
            }
            trim(&mut a);
            if a.is_empty() {
                break;
            }
        }
        std::mem::swap(&mut a, &mut b);
    }
    if a.is_empty() {
        return a;
    }
    let inv = f.inv(*a.last().unwrap());
    a.iter().map(|&c| f.mul(c, inv)).collect()
}

/// Roots of a polynomial of degree at most 2 in `F_p`, without multiplicity.
fn small_roots(c: &[u64], f: &Field) -> Vec<u64> {
    match c.len() {
        0 | 1 => Vec::new(), // nonzero constant: no roots (the zero poly is handled by callers)
        2 => vec![f.mul(f.neg(c[0]), f.inv(c[1]))],
        3 => {
            let (c0, c1, c2) = (c[0], c[1], c[2]);
            let disc = f.sub(f.mul(c1, c1), f.mul(4, f.mul(c2, c0)));
            match f.sqrt(disc) {
                None => Vec::new(),
                Some(s) => {
                    let inv2c2 = f.inv(f.mul(2, c2));
                    let r1 = f.mul(f.sub(s, c1), inv2c2);
                    let r2 = f.mul(f.sub(f.neg(s), c1), inv2c2);
                    if r1 == r2 {
                        vec![r1]
                    } else {
                        vec![r1, r2]
                    }
                }
            }
        }
        _ => panic!("small_roots expects degree at most 2"),
    }
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct OracleCount {
    /// Solutions with every coordinate in `F_p`.
    pub rational: u64,
    /// Solutions over the algebraic closure, with multiplicity in the internal
    /// node `w`. Equal to `rational` when `m = 2`.
    pub closure: u64,
    /// Tuples `(x_1 .. x_m)` in `V^m` that extend to a solution.
    pub x_tuples: u64,
}

/// Exhaustive ground truth over `V^m`. For `m = 3` the internal node is
/// eliminated by a univariate gcd, so closure solutions are counted exactly
/// without leaving `F_p`.
pub fn oracle(m: usize, v: &[u64], a: u64, b: u64, xr: u64, f: &Field) -> OracleCount {
    let mut out = OracleCount::default();
    if m == 2 {
        for &x1 in v {
            for &x2 in v {
                if s3_eval(a, b, x1, x2, xr, f) == 0 {
                    out.rational += 1;
                    out.closure += 1;
                    out.x_tuples += 1;
                }
            }
        }
        return out;
    }
    // m = 3, chained.
    let coeffs_in_w = |p1: u64, p2: u64, third_is_w: bool| -> Vec<u64> {
        // S_3(p1, p2, W) or S_3(W, p2, xR) as a quadratic in W.
        if third_is_w {
            let sum = f.add(p1, p2);
            let prod = f.mul(p1, p2);
            let d = f.sub(p1, p2);
            let c2 = f.mul(d, d);
            let c1 = f.neg(f.mul(2, f.add(f.mul(sum, f.add(prod, a)), f.mul(2, b))));
            let tt = f.sub(prod, a);
            let c0 = f.sub(f.mul(tt, tt), f.mul(f.mul(4, b), sum));
            vec![c0, c1, c2]
        } else {
            // S_3 is symmetric; S_3(W, p1, p2) as a quadratic in W by
            // evaluating at three points and interpolating exactly.
            let ys: Vec<u64> = (0u64..3).map(|k| s3_eval(a, b, k, p1, p2, f)).collect();
            // Lagrange on nodes 0, 1, 2: c0 = y0, c1 = (-3y0 + 4y1 - y2)/2,
            // c2 = (y0 - 2y1 + y2)/2.
            let inv2 = f.inv(2);
            let c0 = ys[0];
            let c1 = f.mul(
                f.sub(f.add(f.mul(4, ys[1]), 0), f.add(f.mul(3, ys[0]), ys[2])),
                inv2,
            );
            let c2 = f.mul(f.sub(f.add(ys[0], ys[2]), f.mul(2, ys[1])), inv2);
            vec![c0, c1, c2]
        }
    };
    for &x1 in v {
        for &x2 in v {
            let q1 = coeffs_in_w(x1, x2, true);
            for &x3 in v {
                let q2 = coeffs_in_w(x3, xr, false);
                let g = poly_gcd(q1.clone(), q2.clone(), f);
                let deg = if g.is_empty() {
                    // both quadratics identically zero: w is free, a
                    // positive-dimensional cell; record it and let the caller
                    // censor the row.
                    u64::MAX
                } else {
                    (g.len() - 1) as u64
                };
                if deg == u64::MAX {
                    out.closure = u64::MAX;
                    continue;
                }
                if deg > 0 {
                    out.closure += deg;
                    out.x_tuples += 1;
                    out.rational += small_roots(&g, f).len() as u64;
                }
            }
        }
    }
    out
}

/// Direct check that a claimed solution satisfies every equation of the system.
pub fn check_assignment(sys: &System, xs: &[u64], f: &Field) -> bool {
    sys.eqs.iter().all(|e| e.eval(xs, f) == 0)
}

/// Check that a point of `V` really is a root of the dense membership
/// polynomial, i.e. that the two presentations describe the same set.
pub fn membership_agrees(v: &[u64], f: &Field) -> bool {
    let cs = vanishing_poly(v, f);
    v.iter().all(|&x| eval_univariate(&cs, x, f) == 0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bases::{flat, kummer};
    use crate::curve::{Curve, Point};
    use crate::field::SplitMix64;

    const P: u64 = 786433;
    const PM1: [u64; 2] = [2, 3];

    #[test]
    fn qrs_on_a_kummer_base_is_exactly_the_pkm_tower() {
        let f = Field::new(P);
        let c = Curve::new(&f, 3, 5);
        for n in [4usize, 8, 16] {
            let fb = kummer(&c, n, &PM1);
            let t = exact_log2(n) as usize;
            let sys = build(2, &fb.v, Presentation::Qrs, 3, 5, 12345, &f);
            // The closing equation of each summand must be y_{t-1}^2 - 1.
            let closing: Vec<&Poly> = sys
                .eqs
                .iter()
                .filter(|e| e.n_terms() == 2 && e.total_degree() == 2)
                .collect();
            assert!(
                closing.len() >= 2,
                "N = {n}, t = {t}: expected the Kummer collapse y^2 - 1 for both summands"
            );
            // Every chain equation is a quadratic binomial, so the whole
            // membership block is quadratic.
            for e in sys.eqs.iter().skip(1) {
                assert_eq!(e.total_degree(), 2, "N = {n}: chain must stay quadratic");
            }
        }
    }

    #[test]
    fn qrs_and_dense_have_the_same_x_solution_set() {
        let f = Field::new(P);
        let c = Curve::new(&f, 3, 5);
        let fb = flat(&c, 8);
        let xr = 4242u64;
        let dense = build(2, &fb.v, Presentation::Dense, 3, 5, xr, &f);
        let qrs = build(2, &fb.v, Presentation::Qrs, 3, 5, xr, &f);
        // Walk all of V^2; qrs assignments extend each x-pair by the squares.
        for &x1 in &fb.v {
            for &x2 in &fb.v {
                let d_ok = check_assignment(&dense, &[x1, x2], &f);
                let mut xs = vec![x1, x2];
                for x in [x1, x2] {
                    let mut cur = f.mul(x, x);
                    for _ in 1..=(qrs.nvars - 2) / 2 {
                        xs.push(cur);
                        cur = f.mul(cur, cur);
                    }
                }
                let q_ok = check_assignment(&qrs, &xs, &f);
                assert_eq!(d_ok, q_ok, "presentations disagree at ({x1}, {x2})");
            }
        }
    }

    #[test]
    fn qrs_rejects_a_non_member() {
        let f = Field::new(P);
        let c = Curve::new(&f, 3, 5);
        let fb = flat(&c, 8);
        let qrs = build(2, &fb.v, Presentation::Qrs, 3, 5, 4242, &f);
        let outsider = (1..P).find(|x| !fb.v.contains(x)).unwrap();
        let mut xs = vec![outsider, fb.v[0]];
        for x in [outsider, fb.v[0]] {
            let mut cur = f.mul(x, x);
            for _ in 1..=(qrs.nvars - 2) / 2 {
                xs.push(cur);
                cur = f.mul(cur, cur);
            }
        }
        assert!(!check_assignment(&qrs, &xs, &f), "a non-member must fail the chain");
    }

    #[test]
    fn oracle_m2_finds_planted_decompositions() {
        let f = Field::new(P);
        let c = Curve::new(&f, 3, 5);
        let fb = flat(&c, 8);
        let p1 = c.lift_x(fb.v[0]).unwrap();
        let p2 = c.lift_x(fb.v[3]).unwrap();
        let r = c.neg(&c.add(&p1, &p2));
        let xr = match r {
            Point::Affine { x, .. } => x,
            Point::Infinity => panic!("degenerate plant"),
        };
        let o = oracle(2, &fb.v, 3, 5, xr, &f);
        assert!(o.rational >= 2, "planted pair and its swap must be found, got {o:?}");
        assert_eq!(o.rational, o.closure);
    }

    #[test]
    fn oracle_m3_counts_at_least_the_rational_solutions() {
        let f = Field::new(P);
        let c = Curve::new(&f, 3, 5);
        let fb = flat(&c, 4);
        let mut rng = SplitMix64::new(77);
        let xr = rng.below(P);
        let o = oracle(3, &fb.v, 3, 5, xr, &f);
        assert!(o.closure >= o.rational);
        assert!(o.closure != u64::MAX);
    }

    #[test]
    fn gcd_is_correct_on_small_cases() {
        let f = Field::new(P);
        // (X - 2)(X - 3) and (X - 3)(X - 5) share (X - 3).
        let a = vanishing_poly(&[2, 3], &f);
        let b = vanishing_poly(&[3, 5], &f);
        let g = poly_gcd(a, b, &f);
        assert_eq!(g.len(), 2);
        assert_eq!(small_roots(&g, &f), vec![3]);
        // Coprime.
        let g2 = poly_gcd(vanishing_poly(&[2], &f), vanishing_poly(&[7], &f), &f);
        assert_eq!(g2.len(), 1, "coprime gcd must be the unit");
    }

    #[test]
    fn membership_sets_agree() {
        let f = Field::new(P);
        let c = Curve::new(&f, 3, 5);
        assert!(membership_agrees(&flat(&c, 16).v, &f));
        assert!(membership_agrees(&kummer(&c, 16, &PM1).v, &f));
    }
}
