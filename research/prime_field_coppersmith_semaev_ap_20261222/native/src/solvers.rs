//! Deterministic PRNG, AP factor base builder, and the three ECDLP solvers:
//!   1. `coppersmith_hg_s3` (Howgrave-Graham LLL on `S_3(x_1, x_2, x_0 + t*d) = 0 mod p`)
//!   2. `s3_direct_lookup` (direct EC subtraction / `S_3` lookup in the same AP factor base)
//!   3. `cyclefree_pollard_rho` (Brent cycle-free Pollard's rho)

#![forbid(unsafe_code)]

use crate::ec::{Curve, OpCounter, Point};
use crate::lll::howgrave_graham_solve_quad;
use std::collections::HashMap;
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self(if seed == 0 { 0x9e37_79b9_7f4a_7c15 } else { seed })
    }

    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    pub fn range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        self.next_u64() % bound
    }
}

#[derive(Clone, Debug)]
pub struct SolveStats {
    #[allow(dead_code)]
    pub k: u64,
    pub verified: bool,
    pub online_ops30: u64,
    pub cold_ops30: u64,
    #[allow(dead_code)]
    pub lll_ops: u64,
    pub lll_calls: u64,
    pub steps: u64,
    pub online_ns: u64,
    pub cold_ns: u64,
}

#[derive(Clone, Debug)]
pub struct ApFactorBase {
    pub x0: u64,
    pub d: u64,
    pub x_bound: i64,
    /// List of `(t, P, log_G(P))` with `|t| < x_bound` and `x(P) = x0 + t*d mod p`.
    pub entries: Vec<(i64, Point, u64)>,
    /// Lookup map `x(P) -> (P, log_G(P))`.
    pub by_x: HashMap<u64, (Point, u64)>,
    /// Cold setup cost in `ops30` (BSGS + AP enumeration).
    pub setup_ops30: u64,
    pub setup_ns: u64,
}

/// Baby-step giant-step to compute exact discrete log of `target` base `g` on toy prime-order curves.
/// Used strictly in offline AP factor-base setup (and charged honestly to `setup_ops30`).
fn bsgs_dlog(curve: &Curve, g: Point, target: Point, ops: &mut OpCounter) -> u64 {
    if target == Point::Inf {
        return 0;
    }
    let m = ((curve.order as f64).sqrt().ceil() as u64) + 1;
    let mut table: HashMap<(u64, u64), u64> = HashMap::with_capacity(m as usize);
    let mut cur = Point::Inf;
    for j in 0..m {
        if let Point::Affine { x, y } = cur {
            table.insert((x, y), j);
        }
        cur = curve.add(cur, g, ops);
    }
    let neg_mg = curve.neg(curve.scalar_mul(g, m, ops));
    let mut gamma = target;
    for i in 0..m {
        match gamma {
            Point::Inf => {
                return (i * m) % curve.order;
            }
            Point::Affine { x, y } => {
                if let Some(&j) = table.get(&(x, y)) {
                    return (i * m + j) % curve.order;
                }
            }
        }
        gamma = curve.add(gamma, neg_mg, ops);
    }
    panic!("BSGS failed to find dlog");
}

impl ApFactorBase {
    /// Build an x-coordinate AP factor base `{ P ∈ E : x(P) = x0 + t*d mod p, |t| < x_bound }`
    /// with known discrete logs (computed via BSGS, charged to `setup_ops30` / `setup_ns`).
    pub fn build(curve: &Curve, g: Point, x0: u64, d: u64, x_bound: i64) -> Self {
        let t0 = Instant::now();
        let mut ops = OpCounter::default();
        let mut entries = Vec::new();
        let mut by_x = HashMap::new();

        // Build BSGS table once for the entire factor base!
        let m = ((curve.order as f64).sqrt().ceil() as u64) + 1;
        let mut table: HashMap<(u64, u64), u64> = HashMap::with_capacity(m as usize);
        let mut cur = Point::Inf;
        for j in 0..m {
            if let Point::Affine { x, y } = cur {
                table.insert((x, y), j);
            }
            cur = curve.add(cur, g, &mut ops);
        }
        let neg_mg = curve.neg(curve.scalar_mul(g, m, &mut ops));

        for t in -(x_bound - 1)..x_bound {
            let x = curve.norm(x0 as i128 + (t as i128) * (d as i128));
            let rhs = curve.rhs(x, &mut ops);
            if let Some(y) = curve.sqrt_mod(rhs, &mut ops) {
                let pt = Point::Affine { x, y };
                let mut k = None;
                let mut gamma = pt;
                for i in 0..m {
                    match gamma {
                        Point::Inf => {
                            k = Some((i * m) % curve.order);
                            break;
                        }
                        Point::Affine { x: gx, y: gy } => {
                            if let Some(&j) = table.get(&(gx, gy)) {
                                k = Some((i * m + j) % curve.order);
                                break;
                            }
                        }
                    }
                    gamma = curve.add(gamma, neg_mg, &mut ops);
                }
                let log_k = k.unwrap_or_else(|| bsgs_dlog(curve, g, pt, &mut ops));
                entries.push((t, pt, log_k));
                by_x.insert(x, (pt, log_k));
            }
        }
        let setup_ns = t0.elapsed().as_nanos() as u64;
        Self {
            x0,
            d,
            x_bound,
            entries,
            by_x,
            setup_ops30: ops.ops30(),
            setup_ns,
        }
    }
}

fn check_candidate_signs(
    curve: &Curve,
    g: Point,
    q: Point,
    a: u64,
    k1: u64,
    k3: u64,
    ops: &mut OpCounter,
) -> Option<u64> {
    let r = curve.order as i128;
    for s1 in [1i128, -1i128] {
        for s3 in [1i128, -1i128] {
            let mut k = (s1 * (k1 as i128) + s3 * (k3 as i128) - (a as i128)) % r;
            if k < 0 {
                k += r;
            }
            let ku = k as u64;
            if curve.scalar_mul(g, ku, ops) == q {
                return Some(ku);
            }
        }
    }
    None
}

/// Arm 1: `coppersmith_hg_s3`
/// Uses randomized shift `R = Q + [a]G` and `P1 ∈ B`, forms `S_3(x(P1), x(R), x0 + t*d) = 0 mod p`,
/// runs exact Howgrave-Graham LLL + integer root extraction for `|t| < X`, and verifies `[k]G == Q`.
pub fn solve_coppersmith_hg_s3(
    curve: &Curve,
    g: Point,
    q: Point,
    fb: &ApFactorBase,
    m: u32,
    t_shift: u32,
    seed: u64,
) -> SolveStats {
    let t_start = Instant::now();
    let mut ops = OpCounter::default();
    let mut lll_ops_total = 0u64;
    let mut lll_calls = 0u64;
    let mut steps = 0u64;
    let mut rng = Rng::new(seed);
    let fb_len = fb.entries.len() as u64;
    assert!(fb_len > 0);

    loop {
        steps += 1;
        let a = rng.range(curve.order);
        let idx = rng.range(fb_len) as usize;
        let (_, p1, k1) = fb.entries[idx];
        let r_pt = curve.add(q, curve.scalar_mul(g, a, &mut ops), &mut ops);

        let (x1, x2) = match (p1, r_pt) {
            (Point::Affine { x: x1, .. }, Point::Affine { x: x2, .. }) => (x1, x2),
            (Point::Affine { .. }, Point::Inf) => {
                // Q + [a]G = O => k = -a mod r
                let ku = (curve.order - a) % curve.order;
                let online_ns = t_start.elapsed().as_nanos() as u64;
                let verified = curve.scalar_mul(g, ku, &mut ops) == q;
                return SolveStats {
                    k: ku,
                    verified,
                    online_ops30: ops.ops30() + lll_ops_total,
                    cold_ops30: fb.setup_ops30 + ops.ops30() + lll_ops_total,
                    lll_ops: lll_ops_total,
                    lll_calls,
                    steps,
                    online_ns,
                    cold_ns: fb.setup_ns + online_ns,
                };
            }
            _ => continue,
        };

        if let Some((a1, a0)) = curve.s3_ap_monic(x1, x2, fb.x0, fb.d, &mut ops) {
            lll_calls += 1;
            let res = howgrave_graham_solve_quad(curve, a1, a0, fb.x_bound, m, t_shift);
            lll_ops_total += res.lll_ops;
            for t0 in res.roots {
                let x3 = curve.norm(fb.x0 as i128 + (t0 as i128) * (fb.d as i128));
                if let Some(&(_, k3)) = fb.by_x.get(&x3) {
                    if let Some(ku) = check_candidate_signs(curve, g, q, a, k1, k3, &mut ops) {
                        let online_ns = t_start.elapsed().as_nanos() as u64;
                        return SolveStats {
                            k: ku,
                            verified: true,
                            online_ops30: ops.ops30() + lll_ops_total,
                            cold_ops30: fb.setup_ops30 + ops.ops30() + lll_ops_total,
                            lll_ops: lll_ops_total,
                            lll_calls,
                            steps,
                            online_ns,
                            cold_ns: fb.setup_ns + online_ns,
                        };
                    }
                }
            }
        }
    }
}

/// Arm 2: `s3_direct_lookup`
/// Identical randomized outer loop `(a, P1)` and AP factor base `B`, but uses direct EC
/// subtraction `P3 = R - P1` and hash lookup on `x(P3)`.
pub fn solve_s3_direct_lookup(
    curve: &Curve,
    g: Point,
    q: Point,
    fb: &ApFactorBase,
    seed: u64,
) -> SolveStats {
    let t_start = Instant::now();
    let mut ops = OpCounter::default();
    let mut steps = 0u64;
    let mut rng = Rng::new(seed);
    let fb_len = fb.entries.len() as u64;
    assert!(fb_len > 0);

    loop {
        steps += 1;
        let a = rng.range(curve.order);
        let idx = rng.range(fb_len) as usize;
        let (_, p1, k1) = fb.entries[idx];
        let r_pt = curve.add(q, curve.scalar_mul(g, a, &mut ops), &mut ops);
        if r_pt == Point::Inf {
            let ku = (curve.order - a) % curve.order;
            let online_ns = t_start.elapsed().as_nanos() as u64;
            let verified = curve.scalar_mul(g, ku, &mut ops) == q;
            return SolveStats {
                k: ku,
                verified,
                online_ops30: ops.ops30(),
                cold_ops30: fb.setup_ops30 + ops.ops30(),
                lll_ops: 0,
                lll_calls: 0,
                steps,
                online_ns,
                cold_ns: fb.setup_ns + online_ns,
            };
        }
        let p3 = curve.sub(r_pt, p1, &mut ops);
        if let Point::Affine { x: x3, .. } = p3 {
            if let Some(&(_, k3)) = fb.by_x.get(&x3) {
                if let Some(ku) = check_candidate_signs(curve, g, q, a, k1, k3, &mut ops) {
                    let online_ns = t_start.elapsed().as_nanos() as u64;
                    return SolveStats {
                        k: ku,
                        verified: true,
                        online_ops30: ops.ops30(),
                        cold_ops30: fb.setup_ops30 + ops.ops30(),
                        lll_ops: 0,
                        lll_calls: 0,
                        steps,
                        online_ns,
                        cold_ns: fb.setup_ns + online_ns,
                    };
                }
            }
        }
    }
}

/// Arm 3: `cyclefree_pollard_rho` (Brent cycle detection with 3-way partition walk).
pub fn solve_cyclefree_pollard_rho(
    curve: &Curve,
    g: Point,
    q: Point,
    seed: u64,
) -> SolveStats {
    let t_start = Instant::now();
    let mut ops = OpCounter::default();
    let mut rng = Rng::new(seed);
    let r = curve.order;
    let mut total_steps = 0u64;

    let step = |pt: Point, a: u64, b: u64, ops: &mut OpCounter| -> (Point, u64, u64) {
        let bucket = match pt {
            Point::Inf => 0,
            Point::Affine { x, .. } => x % 3,
        };
        match bucket {
            0 => (curve.add(pt, g, ops), (a + 1) % r, b),
            1 => (curve.add(pt, pt, ops), (a * 2) % r, (b * 2) % r),
            _ => (curve.add(pt, q, ops), a, (b + 1) % r),
        }
    };

    loop {
        let a0 = rng.range(r);
        let b0 = rng.range(r);
        let p0 = curve.add(
            curve.scalar_mul(g, a0, &mut ops),
            curve.scalar_mul(q, b0, &mut ops),
            &mut ops,
        );

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (p0, a0, b0);
        let mut hare = step(p0, a0, b0, &mut ops);
        total_steps += 1;

        while tort.0 != hare.0 {
            if power == lam {
                tort = hare;
                power *= 2;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2, &mut ops);
            lam += 1;
            total_steps += 1;
        }

        let da = (tort.1 + r - hare.1) % r;
        let db = (hare.2 + r - tort.2) % r;
        if db != 0 {
            if let Some(inv_db) = Curve::inv_mod_scalar(r, db) {
                let ku = ((da as u128 * inv_db as u128) % (r as u128)) as u64;
                if curve.scalar_mul(g, ku, &mut ops) == q {
                    let online_ns = t_start.elapsed().as_nanos() as u64;
                    return SolveStats {
                        k: ku,
                        verified: true,
                        online_ops30: ops.ops30(),
                        cold_ops30: ops.ops30(),
                        lll_ops: 0,
                        lll_calls: 0,
                        steps: total_steps,
                        online_ns,
                        cold_ns: online_ns,
                    };
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_all_three_solvers_exact_16bit() {
        let c = Curve {
            p: 65521,
            a: 1,
            b: 35,
            order: 65761,
        };
        let g = c.find_generator();
        let mut ops = OpCounter::default();
        let secret = 12345u64;
        let q = c.scalar_mul(g, secret, &mut ops);

        let x_bound = 49i64; // ~65521^0.35
        let fb = ApFactorBase::build(&c, g, 1000, 19, x_bound);
        let s1 = solve_coppersmith_hg_s3(&c, g, q, &fb, 2, 1, 42);
        let s2 = solve_s3_direct_lookup(&c, g, q, &fb, 42);
        let s3 = solve_cyclefree_pollard_rho(&c, g, q, 42);

        assert!(s1.verified && s1.k == secret);
        assert!(s2.verified && s2.k == secret);
        assert!(s3.verified && s3.k == secret);
    }
}
