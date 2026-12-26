//! Exact 2D GLV Gauss-Lagrange lattice reduction on L = Z*(N,0) + Z*(-lambda,1),
//! exact Babai 3x3-neighbor decomposition k == k1 + k2*lambda mod N, and live 2D-BSGS
//! for both planted short-box (|k1|,|k2| <= ceil(N^{1/4})) and cold uniform scalars.

use std::collections::HashMap;
use std::time::Instant;

use crate::curve::{Curve, OpCounts, Point};
use crate::field::{add_mod, isqrt_u128, mul_mod, sub_mod};

#[derive(Clone, Copy, Debug)]
pub struct GlvBasis {
    pub v1: (i128, i128),
    pub v2: (i128, i128),
    pub det: i128,
}

#[inline]
fn norm2(v: (i128, i128)) -> i128 {
    v.0 * v.0 + v.1 * v.1
}

#[inline]
fn dot(u: (i128, i128), v: (i128, i128)) -> i128 {
    u.0 * v.0 + u.1 * v.1
}

#[inline]
fn div_round(num: i128, den: i128) -> i128 {
    debug_assert!(den > 0);
    if num >= 0 {
        (num + den / 2) / den
    } else {
        -((-num + den / 2) / den)
    }
}

/// Exact integer 2D Gauss-Lagrange lattice reduction on {(N, 0), (-lambda, 1)}.
pub fn gauss_reduce_2d(n: u64, lambda: u64) -> GlvBasis {
    let mut v1 = (i128::from(n), 0i128);
    let mut v2 = (-i128::from(lambda), 1i128);
    if norm2(v2) < norm2(v1) {
        std::mem::swap(&mut v1, &mut v2);
    }
    loop {
        let n1 = norm2(v1);
        let q = div_round(dot(v1, v2), n1);
        if q == 0 {
            break;
        }
        v2 = (v2.0 - q * v1.0, v2.1 - q * v1.1);
        if norm2(v2) < norm2(v1) {
            std::mem::swap(&mut v1, &mut v2);
        } else {
            break;
        }
    }
    let det = v1.0 * v2.1 - v1.1 * v2.0;
    if det < 0 {
        v2 = (-v2.0, -v2.1);
    }
    let det_pos = v1.0 * v2.1 - v1.1 * v2.0;
    debug_assert_eq!(det_pos, i128::from(n));
    GlvBasis {
        v1,
        v2,
        det: det_pos,
    }
}

/// Exact Babai rounding with 3x3-neighborhood L_inf optimization:
/// returns (k1, k2) with k1 + k2 * lambda == k mod N and minimal max(|k1|, |k2|).
pub fn glv_decompose(basis: &GlvBasis, k: u64) -> (i128, i128) {
    let k_i = i128::from(k);
    // Solve c1 * v1 + c2 * v2 = (k, 0): c1 = k * v2.1 / det, c2 = -k * v1.1 / det.
    let c1_0 = div_round(k_i * basis.v2.1, basis.det);
    let c2_0 = div_round(-k_i * basis.v1.1, basis.det);
    let mut best = (k_i, 0i128);
    let mut best_linf = i128::MAX;
    for d1 in -1..=1 {
        for d2 in -1..=1 {
            let c1 = c1_0 + d1;
            let c2 = c2_0 + d2;
            let k1 = k_i - c1 * basis.v1.0 - c2 * basis.v2.0;
            let k2 = -c1 * basis.v1.1 - c2 * basis.v2.1;
            let linf = k1.abs().max(k2.abs());
            if linf < best_linf {
                best_linf = linf;
                best = (k1, k2);
            }
        }
    }
    best
}

pub fn recombine_glv(k1: i128, k2: i128, lambda: u64, n: u64) -> u64 {
    let n_i = i128::from(n);
    let a = k1.rem_euclid(n_i) as u64;
    let b = k2.rem_euclid(n_i) as u64;
    add_mod(a, mul_mod(b, lambda, n), n)
}

#[allow(dead_code)]
#[derive(Clone, Copy, Debug)]
pub struct Bsgs2DResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub ops: u64,
    pub fmul: u64,
    pub ram_bytes: u64,
    pub wall_ns: u64,
    pub box_bound: u64,
}

/// Live 2D-BSGS for Q = [k1]G + [k2]phi(G) with |k1|, |k2| <= bound.
/// Uses negation symmetry on the baby table (stores [0..=bound]G indexed by x-coord),
/// then walks giant steps Q +- [k2]phi(G) for k2 = 0..=bound.
pub fn bsgs_2d_box(curve: &Curve, q: Point, bound: u64) -> Bsgs2DResult {
    let t0 = Instant::now();
    let mut cnt = OpCounts::default();

    // Baby table: x([k1]G) -> (k1, y_val) for k1 = 0..=bound.
    let mut baby: HashMap<u64, (u64, u64)> = HashMap::with_capacity(bound as usize + 2);
    let mut cur = Point::Inf;
    for k1 in 0..=bound {
        if let Point::Affine(x, y) = cur {
            baby.entry(x).or_insert((k1, y));
        }
        if k1 < bound {
            cur = curve.add_counted(cur, curve.g, &mut cnt);
        }
    }

    let ram_bytes = (baby.len() * (std::mem::size_of::<u64>() * 3 + 8)) as u64;
    let phi_g = curve.apply_auto(curve.g);
    let neg_phi_g = curve.neg(phi_g);

    let check_candidate = |pt: Point, k2_signed: i128| -> Option<u64> {
        match pt {
            Point::Inf => {
                let k_rec = recombine_glv(0, k2_signed, curve.lambda, curve.n);
                if curve.scalar_mul(k_rec, curve.g) == q {
                    return Some(k_rec);
                }
                None
            }
            Point::Affine(x, y) => {
                if let Some(&(k1_abs, y_baby)) = baby.get(&x) {
                    let k1_signed = if y == y_baby {
                        i128::from(k1_abs)
                    } else {
                        -i128::from(k1_abs)
                    };
                    let k_rec = recombine_glv(k1_signed, k2_signed, curve.lambda, curve.n);
                    if curve.scalar_mul(k_rec, curve.g) == q {
                        return Some(k_rec);
                    }
                    // Also check opposite sign in rare x-collision (if baby had duplicate x, impossible on G).
                    let k_rec2 = recombine_glv(-k1_signed, k2_signed, curve.lambda, curve.n);
                    if curve.scalar_mul(k_rec2, curve.g) == q {
                        return Some(k_rec2);
                    }
                }
                None
            }
        }
    };

    // k2 = 0
    if let Some(k_rec) = check_candidate(q, 0) {
        return Bsgs2DResult {
            recovered_k: k_rec,
            verified: true,
            ops: cnt.group_ops,
            fmul: cnt.fmul,
            ram_bytes,
            wall_ns: t0.elapsed().as_nanos() as u64,
            box_bound: bound,
        };
    }

    // Interleave +k2 and -k2 so expected giant steps scale smoothly with |k2|.
    let mut pos_cur = q; // Q - [k2]phi(G)
    let mut neg_cur = q; // Q + [k2]phi(G)
    for k2 in 1..=bound {
        pos_cur = curve.add_counted(pos_cur, neg_phi_g, &mut cnt);
        if let Some(k_rec) = check_candidate(pos_cur, i128::from(k2)) {
            return Bsgs2DResult {
                recovered_k: k_rec,
                verified: true,
                ops: cnt.group_ops,
                fmul: cnt.fmul,
                ram_bytes,
                wall_ns: t0.elapsed().as_nanos() as u64,
                box_bound: bound,
            };
        }
        neg_cur = curve.add_counted(neg_cur, phi_g, &mut cnt);
        if let Some(k_rec) = check_candidate(neg_cur, -i128::from(k2)) {
            return Bsgs2DResult {
                recovered_k: k_rec,
                verified: true,
                ops: cnt.group_ops,
                fmul: cnt.fmul,
                ram_bytes,
                wall_ns: t0.elapsed().as_nanos() as u64,
                box_bound: bound,
            };
        }
    }

    let _ = sub_mod(1, 0, curve.n);
    Bsgs2DResult {
        recovered_k: 0,
        verified: false,
        ops: cnt.group_ops,
        fmul: cnt.fmul,
        ram_bytes,
        wall_ns: t0.elapsed().as_nanos() as u64,
        box_bound: bound,
    }
}

pub fn short_box_bound(n: u64) -> u64 {
    let s2 = isqrt_u128(u128::from(n));
    let s4 = isqrt_u128(s2) as u64;
    s4.max(2)
}

pub fn full_box_bound(basis: &GlvBasis, n: u64) -> u64 {
    // Upper bound on max(|k1|, |k2|) under Babai rounding: (|v1|_inf + |v2|_inf)/2 + 1 <= sqrt(N)+2.
    let v1_inf = basis.v1.0.abs().max(basis.v1.1.abs());
    let v2_inf = basis.v2.0.abs().max(basis.v2.1.abs());
    let babai_max = ((v1_inf + v2_inf) / 2 + 2) as u64;
    let sqrt_n = (isqrt_u128(u128::from(n)) as u64) + 2;
    babai_max.min(sqrt_n)
}
