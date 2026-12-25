#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

use crate::ec::{Curve, Point};
use crate::fp::{OpCounts, Rng};
use crate::poly::{s3_pair_sym_coeffs, solve_quadratic, sylvester_res_quad, QuadCoeffs};

#[derive(Clone, Debug)]
pub struct SolveResult {
    #[allow(dead_code)]
    pub x: u64,
    pub verified: bool,
    pub ops: OpCounts,
    pub wall_ns: u64,
    pub effective_b: usize,
    pub candidates_checked: u64,
}

fn build_factor_base(curve: &Curve, b: usize, ops: &mut OpCounts) -> Vec<(u64, Point)> {
    let mut rng = Rng::new(0xF8_5E4A_2026_1222u64 ^ curve.fp.p);
    let mut fb = Vec::with_capacity(b);
    while fb.len() < b {
        let k = 1 + rng.next_range(curve.n - 1);
        let pt = curve.scalar_mul(k, curve.g, ops);
        if pt != Point::Inf {
            fb.push((k, pt));
        }
    }
    fb
}

/// 1. Cycle-free Pollard's rho (16-way r-adding walk with Brent's cycle detection).
pub fn solve_cyclefree_pollard_rho(
    curve: &Curve,
    q: Point,
    seed: u64,
    partition_size: usize,
    max_steps_factor: u64,
) -> SolveResult {
    let t0 = Instant::now();
    let mut ops = OpCounts::default();
    let n = curve.n;
    let isqrt_n = (n as f64).sqrt() as u64 + 1;
    let max_steps = max_steps_factor * isqrt_n;

    let mut rng = Rng::new(seed);
    let mut step_pts = Vec::with_capacity(partition_size);
    let mut step_a = Vec::with_capacity(partition_size);
    let mut step_b = Vec::with_capacity(partition_size);

    for _ in 0..partition_size {
        let a = rng.next_range(n);
        let b = rng.next_range(n);
        let p1 = curve.scalar_mul(a, curve.g, &mut ops);
        let p2 = curve.scalar_mul(b, q, &mut ops);
        let pt = curve.add(p1, p2, &mut ops);
        step_pts.push(pt);
        step_a.push(a);
        step_b.push(b);
    }

    let step = |pt: Point, a: u64, b: u64, ops: &mut OpCounts| -> (Point, u64, u64) {
        let idx = match pt {
            Point::Inf => 0,
            Point::Aff { x, .. } => (x as usize) % partition_size,
        };
        let npt = curve.add(pt, step_pts[idx], ops);
        let na = curve.mod_add(a, step_a[idx]);
        let nb = curve.mod_add(b, step_b[idx]);
        (npt, na, nb)
    };

    let mut candidates_checked = 0u64;
    for restart in 0..64u64 {
        let mut a0 = rng.next_range(n);
        let mut b0 = rng.next_range(n);
        if restart == 0 && b0 == 0 {
            b0 = 1;
        }
        let p0 = curve.add(
            curve.scalar_mul(a0, curve.g, &mut ops),
            curve.scalar_mul(b0, q, &mut ops),
            &mut ops,
        );
        // Brent's cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tortoise = (p0, a0, b0);
        let mut hare = step(p0, a0, b0, &mut ops);
        let mut steps = 0u64;
        while tortoise.0 != hare.0 && steps < max_steps {
            if power == lam {
                tortoise = hare;
                power *= 2;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2, &mut ops);
            lam += 1;
            steps += 1;
            candidates_checked += 1;
        }
        if tortoise.0 == hare.0 {
            let db = curve.mod_sub(tortoise.2, hare.2);
            if db != 0 {
                let da = curve.mod_sub(hare.1, tortoise.1);
                if let Some(inv_db) = curve.mod_inv(db) {
                    let x = (((da as u128) * (inv_db as u128)) % (n as u128)) as u64;
                    let wall_ns = t0.elapsed().as_nanos() as u64;
                    let verified = curve.verify_dlog(x, q);
                    return SolveResult {
                        x,
                        verified,
                        ops,
                        wall_ns,
                        effective_b: partition_size,
                        candidates_checked,
                    };
                }
            }
        }
        a0 = a0.wrapping_add(1);
        let _ = a0;
    }
    let wall_ns = t0.elapsed().as_nanos() as u64;
    SolveResult {
        x: 0,
        verified: false,
        ops,
        wall_ns,
        effective_b: partition_size,
        candidates_checked,
    }
}

/// 2. Flat m=3 MITM join: Q = s1*P1 + s2*P2 + s3*P3 with P_i in FB (size B).
pub fn solve_m3_mitm_join(curve: &Curve, q: Point, initial_b: usize) -> SolveResult {
    let t0 = Instant::now();
    let mut ops = OpCounts::default();
    let mut b = initial_b;
    let mut candidates_checked = 0u64;

    loop {
        let fb = build_factor_base(curve, b, &mut ops);
        // Hash table of x(Q - s3*P3) -> scalar s3*k3
        let mut target_map: HashMap<u64, u64> = HashMap::with_capacity(fb.len() * 2 + 4);
        for &(k3, p3) in &fb {
            let np3 = curve.neg(p3);
            let q1 = curve.sub(q, p3, &mut ops);
            if let Point::Aff { x, .. } = q1 {
                target_map.insert(x, k3);
            } else if q1 == Point::Inf {
                let wall_ns = t0.elapsed().as_nanos() as u64;
                return SolveResult {
                    x: k3,
                    verified: curve.verify_dlog(k3, q),
                    ops,
                    wall_ns,
                    effective_b: b,
                    candidates_checked,
                };
            }
            let q2 = curve.sub(q, np3, &mut ops);
            if let Point::Aff { x, .. } = q2 {
                target_map.insert(x, curve.mod_neg(k3));
            } else if q2 == Point::Inf {
                let x = curve.mod_neg(k3);
                let wall_ns = t0.elapsed().as_nanos() as u64;
                return SolveResult {
                    x,
                    verified: curve.verify_dlog(x, q),
                    ops,
                    wall_ns,
                    effective_b: b,
                    candidates_checked,
                };
            }
        }

        for (i, &(k1, p1)) in fb.iter().enumerate() {
            for (j, &(k2, p2)) in fb.iter().enumerate().skip(i) {
                // P1 + P2 and P1 - P2 (negations share the same x-coord)
                let sum_pt = curve.add(p1, p2, &mut ops);
                candidates_checked += 1;
                if let Point::Aff { x, .. } = sum_pt {
                    if let Some(&k3) = target_map.get(&x) {
                        let s = curve.mod_add(k1, k2);
                        for cand in [curve.mod_add(s, k3), curve.mod_sub(k3, s)] {
                            if curve.verify_dlog(cand, q) {
                                let wall_ns = t0.elapsed().as_nanos() as u64;
                                return SolveResult {
                                    x: cand,
                                    verified: true,
                                    ops,
                                    wall_ns,
                                    effective_b: b,
                                    candidates_checked,
                                };
                            }
                        }
                    }
                }
                if i != j {
                    let diff_pt = curve.sub(p1, p2, &mut ops);
                    candidates_checked += 1;
                    if let Point::Aff { x, .. } = diff_pt {
                        if let Some(&k3) = target_map.get(&x) {
                            let d = curve.mod_sub(k1, k2);
                            for cand in [curve.mod_add(d, k3), curve.mod_sub(k3, d)] {
                                if curve.verify_dlog(cand, q) {
                                    let wall_ns = t0.elapsed().as_nanos() as u64;
                                    return SolveResult {
                                        x: cand,
                                        verified: true,
                                        ops,
                                        wall_ns,
                                        effective_b: b,
                                        candidates_checked,
                                    };
                                }
                            }
                        }
                    }
                }
            }
        }
        b = (b + 16).max((b * 3) / 2);
    }
}

/// 3. Flat m=4 MITM join: Q = s1*P1 + s2*P2 + s3*P3 + s4*P4 via pair-sum hash table.
pub fn solve_m4_mitm_join(curve: &Curve, q: Point, initial_b: usize) -> SolveResult {
    let t0 = Instant::now();
    let mut ops = OpCounts::default();
    let mut b = initial_b;
    let mut candidates_checked = 0u64;

    loop {
        let fb = build_factor_base(curve, b, &mut ops);
        let mut pair_map: HashMap<u64, u64> = HashMap::with_capacity(fb.len() * fb.len() + 8);
        let mut pairs: Vec<(u64, Point)> = Vec::with_capacity(fb.len() * fb.len());

        for (i, &(k1, p1)) in fb.iter().enumerate() {
            for (j, &(k2, p2)) in fb.iter().enumerate().skip(i) {
                let sp = curve.add(p1, p2, &mut ops);
                let sk = curve.mod_add(k1, k2);
                if let Point::Aff { x, .. } = sp {
                    pair_map.insert(x, sk);
                    pairs.push((sk, sp));
                }
                if i != j {
                    let dp = curve.sub(p1, p2, &mut ops);
                    let dk = curve.mod_sub(k1, k2);
                    if let Point::Aff { x, .. } = dp {
                        pair_map.insert(x, dk);
                        pairs.push((dk, dp));
                    }
                }
            }
        }

        for &(k34, p34) in &pairs {
            // Check Q - P34 and Q + P34 (covers all sign combinations of P34)
            for &(sk34, spt) in &[(k34, p34), (curve.mod_neg(k34), curve.neg(p34))] {
                let rem = curve.sub(q, spt, &mut ops);
                candidates_checked += 1;
                if rem == Point::Inf {
                    let wall_ns = t0.elapsed().as_nanos() as u64;
                    return SolveResult {
                        x: sk34,
                        verified: curve.verify_dlog(sk34, q),
                        ops,
                        wall_ns,
                        effective_b: b,
                        candidates_checked,
                    };
                }
                if let Point::Aff { x, .. } = rem {
                    if let Some(&k12) = pair_map.get(&x) {
                        for cand in [curve.mod_add(k12, sk34), curve.mod_sub(sk34, k12)] {
                            if curve.verify_dlog(cand, q) {
                                let wall_ns = t0.elapsed().as_nanos() as u64;
                                return SolveResult {
                                    x: cand,
                                    verified: true,
                                    ops,
                                    wall_ns,
                                    effective_b: b,
                                    candidates_checked,
                                };
                            }
                        }
                    }
                }
            }
        }
        b += 4;
    }
}

/// Symmetric S_3 quadratic root-finding over compressed pairs (e1, e2).
/// Solves S_3^{sym}(e1, e2, u) = 0 for u and joins against x(Q - s3*P3).
pub fn solve_sym_s3_quad(curve: &Curve, q: Point, initial_b: usize) -> SolveResult {
    let t0 = Instant::now();
    let mut ops = OpCounts::default();
    let mut b = initial_b;
    let mut candidates_checked = 0u64;

    loop {
        let fb = build_factor_base(curve, b, &mut ops);
        let mut target_map: HashMap<u64, u64> = HashMap::with_capacity(fb.len() * 2 + 4);
        for &(k3, p3) in &fb {
            let q1 = curve.sub(q, p3, &mut ops);
            if let Point::Aff { x, .. } = q1 {
                target_map.insert(x, k3);
            } else if q1 == Point::Inf {
                let wall_ns = t0.elapsed().as_nanos() as u64;
                return SolveResult {
                    x: k3,
                    verified: curve.verify_dlog(k3, q),
                    ops,
                    wall_ns,
                    effective_b: b,
                    candidates_checked,
                };
            }
            let q2 = curve.add(q, p3, &mut ops);
            if let Point::Aff { x, .. } = q2 {
                target_map.insert(x, curve.mod_neg(k3));
            } else if q2 == Point::Inf {
                let x = curve.mod_neg(k3);
                let wall_ns = t0.elapsed().as_nanos() as u64;
                return SolveResult {
                    x,
                    verified: curve.verify_dlog(x, q),
                    ops,
                    wall_ns,
                    effective_b: b,
                    candidates_checked,
                };
            }
        }

        for i in 0..fb.len() {
            let (k1, p1) = fb[i];
            let Point::Aff { x: x1, .. } = p1 else {
                continue;
            };
            for &(k2, p2) in &fb[i..] {
                let Point::Aff { x: x2, .. } = p2 else {
                    continue;
                };
                // Elementary symmetric compression (e1, e2) = (x1 + x2, x1 * x2)
                let e1 = curve.fp.add(x1, x2, &mut ops);
                let e2 = curve.fp.mul(x1, x2, &mut ops);
                let coeffs = s3_pair_sym_coeffs(curve.fp, curve.a, curve.b, e1, e2, &mut ops);
                let roots = solve_quadratic(curve.fp, coeffs, &mut ops);
                candidates_checked += 1;
                for root_opt in roots {
                    let Some(u) = root_opt else {
                        continue;
                    };
                    if let Some(&k3) = target_map.get(&u) {
                        for cand in [
                            curve.mod_add(curve.mod_add(k1, k2), k3),
                            curve.mod_add(curve.mod_sub(k1, k2), k3),
                            curve.mod_add(curve.mod_sub(k2, k1), k3),
                            curve.mod_sub(k3, curve.mod_add(k1, k2)),
                            curve.mod_sub(k3, curve.mod_sub(k1, k2)),
                            curve.mod_sub(k3, curve.mod_sub(k2, k1)),
                        ] {
                            if curve.verify_dlog(cand, q) {
                                let wall_ns = t0.elapsed().as_nanos() as u64;
                                return SolveResult {
                                    x: cand,
                                    verified: true,
                                    ops,
                                    wall_ns,
                                    effective_b: b,
                                    candidates_checked,
                                };
                            }
                        }
                    }
                }
            }
        }
        b = (b + 16).max((b * 3) / 2);
    }
}

/// Symmetric S_4 Sylvester resultant elimination.
/// Compresses unordered pairs {P1, P2} -> (e1, e2) -> QuadCoeffs(S_3^{sym}(e1, e2, u)),
/// forms shifted pairs {P3, P4 - Q} -> (e1', e2') -> QuadCoeffs(S_3^{sym}(e1', e2', u)),
/// evaluates exact Sylvester resultant Res_u(f, g), and tests sign combinations when 0.
pub fn solve_sym_resultant_s4(curve: &Curve, q: Point, initial_b: usize) -> SolveResult {
    let t0 = Instant::now();
    let mut ops = OpCounts::default();
    let mut b = initial_b;
    let mut candidates_checked = 0u64;

    loop {
        let fb = build_factor_base(curve, b, &mut ops);
        let m = fb.len();
        let pair_cap = (m * (m + 1)) / 2;

        // Build compressed pair-symmetric quadratic polynomials for {P1, P2}
        let mut left_polys: Vec<(u64, u64, QuadCoeffs)> = Vec::with_capacity(pair_cap);
        for i in 0..m {
            let (k1, p1) = fb[i];
            let Point::Aff { x: x1, .. } = p1 else {
                continue;
            };
            for &(k2, p2) in &fb[i..] {
                let Point::Aff { x: x2, .. } = p2 else {
                    continue;
                };
                let e1 = curve.fp.add(x1, x2, &mut ops);
                let e2 = curve.fp.mul(x1, x2, &mut ops);
                let coeffs = s3_pair_sym_coeffs(curve.fp, curve.a, curve.b, e1, e2, &mut ops);
                left_polys.push((k1, k2, coeffs));
            }
        }

        // Precompute shifted x-coordinates x(P4 - Q) and x(P4 + Q) to cover all signs of Q
        let mut shifted: Vec<(u64, u64)> = Vec::with_capacity(m * 2);
        for &(k4, p4) in &fb {
            let p4_minus_q = curve.sub(p4, q, &mut ops);
            match p4_minus_q {
                Point::Inf => {
                    let wall_ns = t0.elapsed().as_nanos() as u64;
                    return SolveResult {
                        x: k4,
                        verified: curve.verify_dlog(k4, q),
                        ops,
                        wall_ns,
                        effective_b: b,
                        candidates_checked,
                    };
                }
                Point::Aff { x, .. } => shifted.push((k4, x)),
            }
            let p4_plus_q = curve.add(p4, q, &mut ops);
            match p4_plus_q {
                Point::Inf => {
                    let x = curve.mod_neg(k4);
                    let wall_ns = t0.elapsed().as_nanos() as u64;
                    return SolveResult {
                        x,
                        verified: curve.verify_dlog(x, q),
                        ops,
                        wall_ns,
                        effective_b: b,
                        candidates_checked,
                    };
                }
                Point::Aff { x, .. } => shifted.push((curve.mod_neg(k4), x)),
            }
        }

        // For each pair (P3, P4 +- Q), evaluate Res_u(S_3^{sym}(e12, e22, u), S_3^{sym}(e34', u))
        for &(k3, p3) in &fb {
            let Point::Aff { x: x3, .. } = p3 else {
                continue;
            };
            for &(sk4, x4s) in &shifted {
                let e1 = curve.fp.add(x3, x4s, &mut ops);
                let e2 = curve.fp.mul(x3, x4s, &mut ops);
                let g = s3_pair_sym_coeffs(curve.fp, curve.a, curve.b, e1, e2, &mut ops);

                for &(k1, k2, f) in &left_polys {
                    let res = sylvester_res_quad(curve.fp, f, g, &mut ops);
                    candidates_checked += 1;
                    if res == 0 {
                        // S_4(x1, x2, x3, x(P4 - Q)) = 0 => test signs
                        let s1s = [k1, curve.mod_neg(k1)];
                        let s2s = [k2, curve.mod_neg(k2)];
                        let s3s = [k3, curve.mod_neg(k3)];
                        let s4s = [sk4, curve.mod_neg(sk4)];
                        for &a1 in &s1s {
                            for &a2 in &s2s {
                                let a12 = curve.mod_add(a1, a2);
                                for &a3 in &s3s {
                                    let a123 = curve.mod_add(a12, a3);
                                    for &a4 in &s4s {
                                        let cand = curve.mod_add(a123, a4);
                                        if curve.verify_dlog(cand, q) {
                                            let wall_ns = t0.elapsed().as_nanos() as u64;
                                            return SolveResult {
                                                x: cand,
                                                verified: true,
                                                ops,
                                                wall_ns,
                                                effective_b: b,
                                                candidates_checked,
                                            };
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        b += 4;
    }
}
