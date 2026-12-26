#![forbid(unsafe_code)]

use crate::math::{add_mod, inv_mod, isqrt_u64, legendre, mul_mod, sqrt_mod, sub_mod};
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: EcPoint,
}

impl CurveFp {
    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Infinity => EcPoint::Infinity,
            EcPoint::Affine(x, y) => {
                if y == 0 {
                    EcPoint::Affine(x, 0)
                } else {
                    EcPoint::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn canonical_neg(&self, pt: EcPoint) -> (EcPoint, bool) {
        match pt {
            EcPoint::Infinity => (EcPoint::Infinity, false),
            EcPoint::Affine(x, y) => {
                if y > self.p - y {
                    (EcPoint::Affine(x, self.p - y), true)
                } else {
                    (EcPoint::Affine(x, y), false)
                }
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        let p = self.p;
        match (p1, p2) {
            (EcPoint::Infinity, q) => q,
            (q, EcPoint::Infinity) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return EcPoint::Infinity;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let lam = mul_mod(num, inv_mod(den, p).unwrap(), p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let lam = mul_mod(num, inv_mod(den, p).unwrap(), p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: EcPoint) -> EcPoint {
        let mut acc = EcPoint::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        acc
    }

    pub fn random_point(&self, start_x: u64) -> Option<EcPoint> {
        let p = self.p;
        for dx in 0..p.min(512) {
            let x = (start_x + dx) % p;
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, p), p), self.b, p);
            if let Some(y) = sqrt_mod(rhs, p) {
                return Some(EcPoint::Affine(x, y));
            }
        }
        None
    }

    /// Exact curve order `#E(F_p)` via Legendre sum (small p) or Shanks-Mestre BSGS.
    pub fn exact_order_raw(p: u64, a: u64, b: u64) -> u64 {
        if p <= 20_000 {
            let mut total = p + 1;
            for x in 0..p {
                let x2 = mul_mod(x, x, p);
                let x3 = mul_mod(x2, x, p);
                let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
                let leg = legendre(rhs as i128, p);
                if leg == 1 {
                    total += 1;
                } else if leg == -1 {
                    total -= 1;
                }
            }
            return total;
        }
        // Shanks-Mestre BSGS within Hasse interval [p+1 - 2*sqrt(p), p+1 + 2*sqrt(p)]
        let tmp = CurveFp {
            p,
            a,
            b,
            order: 0,
            gen: EcPoint::Infinity,
        };
        let bound = 2 * isqrt_u64(p) + 2;
        let lo = (p + 1).saturating_sub(bound);
        let hi = p + 1 + bound;
        let step = isqrt_u64(2 * bound) + 1;

        let mut candidates: Option<Vec<u64>> = None;
        for trial in 0u64..12 {
            let Some(pt) = tmp.random_point(trial.wrapping_mul(104_729) % p) else {
                continue;
            };
            // Baby steps: j*pt for j in 0..step
            let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity(step as usize + 1);
            let mut cur = EcPoint::Infinity;
            for j in 0..step {
                baby.entry(cur).or_insert(j);
                cur = tmp.add(cur, pt);
            }
            let giant_step = tmp.neg(cur); // -step * pt
            let mut base = tmp.mul(lo, pt);
            let mut hits = Vec::new();
            let max_i = (hi - lo) / step + 2;
            for i in 0..=max_i {
                if let Some(&j) = baby.get(&base) {
                    let n = lo + i * step + j;
                    if n >= lo && n <= hi && tmp.mul(n, pt) == EcPoint::Infinity {
                        hits.push(n);
                    }
                }
                base = tmp.add(base, giant_step);
            }
            if hits.is_empty() {
                continue;
            }
            candidates = match candidates {
                None => Some(hits),
                Some(prev) => {
                    let inter: Vec<u64> = prev.into_iter().filter(|n| hits.contains(n)).collect();
                    Some(inter)
                }
            };
            if let Some(ref c) = candidates {
                if c.len() == 1 {
                    return c[0];
                }
            }
        }
        // Fallback exact Legendre sum if Shanks-Mestre had multiple candidates (e.g. non-cyclic)
        let mut total = p + 1;
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
            let leg = legendre(rhs as i128, p);
            if leg == 1 {
                total += 1;
            } else if leg == -1 {
                total -= 1;
            }
        }
        total
    }
}

/// Complete Renes-Costello-Batina (2016) projective addition over Z / p^2 Z
/// for short Weierstrass curve y^2 = x^3 + a*x + b (exact, zero branches, zero divisions).
#[derive(Clone, Copy, Debug)]
pub struct ProjPointModP2 {
    pub x: u128,
    pub y: u128,
    pub z: u128,
}

fn add_p2(a: u128, b: u128, m: u128) -> u128 {
    let s = a + b;
    if s >= m { s - m } else { s }
}

fn sub_p2(a: u128, b: u128, m: u128) -> u128 {
    if a >= b { a - b } else { m - (b - a) }
}

fn mul_p2(a: u128, b: u128, m: u128) -> u128 {
    (a * b) % m
}

pub fn rcb_add_mod_p2(
    p1: ProjPointModP2,
    p2: ProjPointModP2,
    a: u128,
    b3: u128,
    m: u128,
) -> ProjPointModP2 {
    let (x1, y1, z1) = (p1.x, p1.y, p1.z);
    let (x2, y2, z2) = (p2.x, p2.y, p2.z);

    let mut t0 = mul_p2(x1, x2, m);
    let mut t1 = mul_p2(y1, y2, m);
    let mut t2 = mul_p2(z1, z2, m);
    let mut t3 = add_p2(x1, y1, m);
    let mut t4 = add_p2(x2, y2, m);
    t3 = mul_p2(t3, t4, m);
    t4 = add_p2(t0, t1, m);
    t3 = sub_p2(t3, t4, m);
    t4 = add_p2(x1, z1, m);
    let mut t5 = add_p2(x2, z2, m);
    t4 = mul_p2(t4, t5, m);
    t5 = add_p2(t0, t2, m);
    t4 = sub_p2(t4, t5, m);
    t5 = add_p2(y1, z1, m);
    let mut x3 = add_p2(y2, z2, m);
    t5 = mul_p2(t5, x3, m);
    x3 = add_p2(t1, t2, m);
    t5 = sub_p2(t5, x3, m);
    let mut z3 = mul_p2(a, t4, m);
    x3 = mul_p2(b3, t2, m);
    z3 = add_p2(x3, z3, m);
    x3 = sub_p2(t1, z3, m);
    z3 = add_p2(t1, z3, m);
    let mut y3 = mul_p2(x3, z3, m);
    t1 = add_p2(t0, t0, m);
    t1 = add_p2(t1, t0, m);
    t2 = mul_p2(a, t2, m);
    t4 = mul_p2(b3, t4, m);
    t1 = add_p2(t1, t2, m);
    t2 = sub_p2(t0, t2, m);
    t2 = mul_p2(a, t2, m);
    t4 = add_p2(t4, t2, m);
    t0 = mul_p2(t1, t4, m);
    y3 = add_p2(y3, t0, m);
    t0 = mul_p2(t5, t4, m);
    x3 = mul_p2(t3, x3, m);
    x3 = sub_p2(x3, t0, m);
    t0 = mul_p2(t3, t1, m);
    z3 = mul_p2(t5, z3, m);
    z3 = add_p2(z3, t0, m);

    ProjPointModP2 {
        x: x3,
        y: y3,
        z: z3,
    }
}

pub fn rcb_mul_mod_p2(
    mut k: u64,
    mut base: ProjPointModP2,
    a: u128,
    b3: u128,
    m: u128,
) -> ProjPointModP2 {
    let mut acc = ProjPointModP2 { x: 0, y: 1, z: 0 };
    while k > 0 {
        if k & 1 == 1 {
            acc = rcb_add_mod_p2(acc, base, a, b3, m);
        }
        k >>= 1;
        if k > 0 {
            base = rcb_add_mod_p2(base, base, a, b3, m);
        }
    }
    acc
}

/// Canonical Hensel lift of affine P=(x,y) on E(F_p) to E(Z/p^2 Z) with same x,
/// then compute [p]P_tilde mod p^2. Returns `Some(psi_Smart(P) mod p)` iff [p]P_tilde
/// lands in the formal-group kernel (Z == 0 mod p, Y != 0 mod p).
pub fn smart_padic_log(curve: &CurveFp, pt: EcPoint) -> Option<u64> {
    let p = curve.p as u128;
    let p2 = p * p;
    let EcPoint::Affine(x0, y0) = pt else {
        return Some(0);
    };
    if y0 == 0 {
        return None;
    }
    let x = x0 as u128;
    let y = y0 as u128;
    let a = curve.a as u128;
    let b = curve.b as u128;
    let rhs = (mul_p2(mul_p2(x, x, p2), x, p2) + mul_p2(a, x, p2) + b) % p2;
    let y_sq = mul_p2(y, y, p2);
    let diff = sub_p2(rhs, y_sq, p2);
    debug_assert_eq!(diff % p, 0);
    let q = (diff / p) as u64;
    let inv2y = inv_mod(add_mod(y0, y0, curve.p), curve.p)?;
    let delta = mul_mod(q, inv2y, curve.p) as u128;
    let y_lift = (y + p * delta) % p2;
    debug_assert_eq!(mul_p2(y_lift, y_lift, p2), rhs);

    let lift = ProjPointModP2 {
        x,
        y: y_lift,
        z: 1,
    };
    let b3 = (3 * b) % p2;
    let mp = rcb_mul_mod_p2(curve.p, lift, a, b3, p2);
    if !mp.z.is_multiple_of(p) || mp.y.is_multiple_of(p) {
        return None;
    }
    debug_assert_eq!(mp.x % p, 0);
    let x_div_p = (mp.x / p) as u64;
    let y_mod_p = (mp.y % p) as u64;
    let inv_y = inv_mod(y_mod_p, curve.p)?;
    let val = mul_mod(curve.p - x_div_p % curve.p, inv_y, curve.p);
    Some(val % curve.p)
}
