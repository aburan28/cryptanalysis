#![forbid(unsafe_code)]

use crate::field::{fp_add_raw, fp_inv_raw, fp_mul_raw, fp_sub_raw, FpmField};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FpPoint {
    Inf,
    Aff(u64, u64),
}

pub fn fp_ec_neg(p_val: u64, pt: FpPoint) -> FpPoint {
    match pt {
        FpPoint::Inf => FpPoint::Inf,
        FpPoint::Aff(x, y) => {
            let ny = if y == 0 { 0 } else { p_val - y };
            FpPoint::Aff(x, ny)
        }
    }
}

pub fn fp_ec_add(f: &mut FpmField, a: u64, p1: FpPoint, p2: FpPoint) -> FpPoint {
    match (p1, p2) {
        (FpPoint::Inf, q) => q,
        (p, FpPoint::Inf) => p,
        (FpPoint::Aff(x1, y1), FpPoint::Aff(x2, y2)) => {
            if x1 == x2 {
                if f.add(y1, y2) == 0 {
                    return FpPoint::Inf;
                }
                if y1 == 0 {
                    return FpPoint::Inf;
                }
                let x1_sq = f.sqr(x1);
                let three_x1_sq = f.mul(3 % f.p, x1_sq);
                let num = f.add(three_x1_sq, a);
                let den = f.add(y1, y1);
                let inv_den = f.inv(den);
                let lam = f.mul(num, inv_den);
                let lam_sq = f.sqr(lam);
                let x3 = f.sub(lam_sq, f.add(x1, x1));
                let x1_minus_x3 = f.sub(x1, x3);
                let lam_dx = f.mul(lam, x1_minus_x3);
                let y3 = f.sub(lam_dx, y1);
                FpPoint::Aff(x3, y3)
            } else {
                let num = f.sub(y2, y1);
                let den = f.sub(x2, x1);
                let inv_den = f.inv(den);
                let lam = f.mul(num, inv_den);
                let lam_sq = f.sqr(lam);
                let x3 = f.sub(f.sub(lam_sq, x1), x2);
                let x1_minus_x3 = f.sub(x1, x3);
                let lam_dx = f.mul(lam, x1_minus_x3);
                let y3 = f.sub(lam_dx, y1);
                FpPoint::Aff(x3, y3)
            }
        }
    }
}

pub fn fp_ec_mul(f: &mut FpmField, a: u64, pt: FpPoint, mut k: u64) -> FpPoint {
    let mut acc = FpPoint::Inf;
    let mut base = pt;
    while k > 0 {
        if k & 1 == 1 {
            acc = fp_ec_add(f, a, acc, base);
        }
        k >>= 1;
        if k > 0 {
            base = fp_ec_add(f, a, base, base);
        }
    }
    acc
}

pub fn is_nonsingular_fp(p: u64, a: u64, b: u64) -> bool {
    let a3 = fp_mul_raw(fp_mul_raw(a, a, p), a, p);
    let b2 = fp_mul_raw(b, b, p);
    let disc = fp_add_raw(fp_mul_raw(4 % p, a3, p), fp_mul_raw(27 % p, b2, p), p);
    disc != 0
}

pub fn eval_rhs_raw(p: u64, a: u64, b: u64, x: u64) -> u64 {
    let x2 = fp_mul_raw(x, x, p);
    let x3 = fp_mul_raw(x2, x, p);
    let ax = fp_mul_raw(a, x, p);
    fp_add_raw(fp_add_raw(x3, ax, p), b, p)
}

pub fn enumerate_curve_points_raw(p: u64, a: u64, b: u64) -> Vec<FpPoint> {
    let mut pts = Vec::with_capacity((p + 20) as usize);
    pts.push(FpPoint::Inf);
    let mut f = FpmField::new(p);
    for x in 0..p {
        let rhs = eval_rhs_raw(p, a, b, x);
        if rhs == 0 {
            pts.push(FpPoint::Aff(x, 0));
        } else if let Some(y) = f.sqrt(rhs) {
            pts.push(FpPoint::Aff(x, y));
            if y != 0 {
                pts.push(FpPoint::Aff(x, p - y));
            }
        }
    }
    pts
}

pub fn largest_prime_factor(mut n: u64) -> u64 {
    let mut best = 1u64;
    let mut d = 2u64;
    while d * d <= n {
        while n.is_multiple_of(d) {
            best = d;
            n /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        best = n;
    }
    best
}

pub fn select_curve_and_generator(q: u64) -> (u64, u64, u64, u64, FpPoint) {
    let mut fallback: Option<(u64, u64, u64, u64, FpPoint)> = None;
    for a in 1..q {
        for b in 1..q {
            if !is_nonsingular_fp(q, a, b) {
                continue;
            }
            let pts = enumerate_curve_points_raw(q, a, b);
            let order = pts.len() as u64;
            let trace = (q as i64) + 1 - (order as i64);
            if trace % (q as i64) == 0 {
                continue;
            }
            let r = largest_prime_factor(order);
            if r < q / 2 {
                continue;
            }
            let cofac = order / r;
            if cofac.is_multiple_of(r) {
                continue;
            }
            let mut f = FpmField::new(q);
            for &pt in &pts {
                if let FpPoint::Aff(_, y) = pt {
                    if y == 0 {
                        continue;
                    }
                    let g = fp_ec_mul(&mut f, a, pt, cofac);
                    if let FpPoint::Aff(_, gy) = g {
                        if gy != 0 {
                            let two_g = fp_ec_add(&mut f, a, g, g);
                            let three_g = fp_ec_add(&mut f, a, two_g, g);
                            if two_g != FpPoint::Inf && three_g != FpPoint::Inf {
                                if order == r {
                                    // Prefer exact prime-order curves!
                                    return (a, b, order, r, g);
                                }
                                if fallback.is_none() {
                                    fallback = Some((a, b, order, r, g));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    fallback.unwrap_or_else(|| panic!("no suitable curve found for q={q}"))
}

#[allow(dead_code)]
pub fn verify_point_on_curve(p: u64, a: u64, b: u64, pt: FpPoint) -> bool {
    match pt {
        FpPoint::Inf => true,
        FpPoint::Aff(x, y) => {
            let lhs = fp_mul_raw(y, y, p);
            let rhs = eval_rhs_raw(p, a, b, x);
            lhs == rhs
        }
    }
}

#[allow(dead_code)]
pub fn ec_add_raw(p: u64, a: u64, p1: FpPoint, p2: FpPoint) -> FpPoint {
    match (p1, p2) {
        (FpPoint::Inf, q) => q,
        (pt, FpPoint::Inf) => pt,
        (FpPoint::Aff(x1, y1), FpPoint::Aff(x2, y2)) => {
            if x1 == x2 {
                if fp_add_raw(y1, y2, p) == 0 || y1 == 0 {
                    return FpPoint::Inf;
                }
                let num = fp_add_raw(fp_mul_raw(3 % p, fp_mul_raw(x1, x1, p), p), a, p);
                let den = fp_add_raw(y1, y1, p);
                let lam = fp_mul_raw(num, fp_inv_raw(den, p), p);
                let x3 = fp_sub_raw(fp_mul_raw(lam, lam, p), fp_add_raw(x1, x1, p), p);
                let y3 = fp_sub_raw(fp_mul_raw(lam, fp_sub_raw(x1, x3, p), p), y1, p);
                FpPoint::Aff(x3, y3)
            } else {
                let num = fp_sub_raw(y2, y1, p);
                let den = fp_sub_raw(x2, x1, p);
                let lam = fp_mul_raw(num, fp_inv_raw(den, p), p);
                let x3 = fp_sub_raw(fp_sub_raw(fp_mul_raw(lam, lam, p), x1, p), x2, p);
                let y3 = fp_sub_raw(fp_mul_raw(lam, fp_sub_raw(x1, x3, p), p), y1, p);
                FpPoint::Aff(x3, y3)
            }
        }
    }
}
