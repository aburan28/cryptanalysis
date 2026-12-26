//! Exact prime-field elliptic curve `E(F_p): y^2 = x^3 + a x + b` arithmetic,
//! CM automorphisms (`j = 0` `|Aut| = 6`, `j = 1728` `|Aut| = 4`, generic `|Aut| = 2`),
//! verified eigenvalues, `m = 2` coverage, orbit-quotiented LA, and Pollard rho.

use crate::SplitMix64;
use std::collections::HashMap;

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u128;
    let mut b = (base % m) as u128;
    let m128 = m as u128;
    while exp > 0 {
        if (exp & 1) != 0 {
            res = (res * b) % m128;
        }
        b = (b * b) % m128;
        exp >>= 1;
    }
    base = res as u64;
    base
}

/// Multiplicative inverse modulo prime `m` via extended Euclidean algorithm.
pub fn mod_inv(a: u64, m: u64) -> u64 {
    assert!(!a.is_multiple_of(m), "mod_inv of 0 mod {m}");
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "gcd({a}, {m}) != 1");
    if t < 0 {
        (t + m as i128) as u64
    } else {
        t as u64
    }
}

/// Tonelli-Shanks modular square root mod odd prime `p`.
pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if mod_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = ((t as u128 * t as u128) % p as u128) as u64;
        while tmp != 1 {
            tmp = ((tmp as u128 * tmp as u128) % p as u128) as u64;
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = ((b as u128 * b as u128) % p as u128) as u64;
        t = ((t as u128 * c as u128) % p as u128) as u64;
        r = ((r as u128 * b as u128) % p as u128) as u64;
    }
    Some(r)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FpPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurveFamily {
    J0,
    J1728,
    Generic,
}

#[derive(Clone, Debug)]
pub struct FpCurve {
    pub id: String,
    pub bits: u32,
    pub family: CurveFamily,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub cofactor: u64,
    pub r: u64,
    pub aut_order: u64,
    pub aut_field_const: u64, // omega for j=0, i_p for j=1728, 1 for generic
    pub generator: FpPoint,
    pub lambda_aut: u64, // eigenvalue of primary non-negation automorphism mod r (1 for generic)
    pub m2_base_size: usize,
    pub la_orbit_count: usize,
}

impl FpCurve {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        id: String,
        bits: u32,
        family: CurveFamily,
        p: u64,
        a: u64,
        b: u64,
        order: u64,
        cofactor: u64,
        r: u64,
        aut_order: u64,
        aut_field_const: u64,
        m2_base_size: usize,
        la_orbit_count: usize,
    ) -> Self {
        assert_eq!(order, cofactor * r);
        let mut c = Self {
            id,
            bits,
            family,
            p,
            a,
            b,
            order,
            cofactor,
            r,
            aut_order,
            aut_field_const,
            generator: FpPoint::Inf,
            lambda_aut: 1,
            m2_base_size,
            la_orbit_count,
        };

        // Find generator G of exact prime order r.
        for x in 1..p {
            if let Some(pt) = c.lift_x(x) {
                let g = c.scalar_mul(cofactor, pt);
                if g != FpPoint::Inf && c.scalar_mul(r, g) == FpPoint::Inf {
                    c.generator = g;
                    break;
                }
            }
        }
        assert_ne!(c.generator, FpPoint::Inf, "failed to find generator on {}", c.id);

        // Compute & verify automorphism eigenvalue mod r.
        c.lambda_aut = match family {
            CurveFamily::Generic => 1,
            CurveFamily::J0 => {
                // lambda^2 + lambda + 1 == 0 mod r -> (-1 +- sqrt(-3)) / 2 mod r
                let neg3 = (r - (3 % r)) % r;
                let sq = mod_sqrt(neg3, r).expect("sqrt(-3) mod r");
                let inv2 = r.div_ceil(2);
                let l1 = (((r - 1 + sq) % r) as u128 * inv2 as u128 % r as u128) as u64;
                let l2 = (((r - 1 + r - sq) % r) as u128 * inv2 as u128 % r as u128) as u64;
                let sg = c.apply_aut(c.generator, 1);
                if c.scalar_mul(l1, c.generator) == sg {
                    l1
                } else {
                    assert_eq!(c.scalar_mul(l2, c.generator), sg, "j=0 aut eigenvalue mismatch");
                    l2
                }
            }
            CurveFamily::J1728 => {
                // lambda^2 + 1 == 0 mod r -> +- sqrt(-1) mod r
                let sq = mod_sqrt(r - 1, r).expect("sqrt(-1) mod r");
                let l1 = sq;
                let l2 = r - sq;
                let sg = c.apply_aut(c.generator, 1);
                if c.scalar_mul(l1, c.generator) == sg {
                    l1
                } else {
                    assert_eq!(
                        c.scalar_mul(l2, c.generator),
                        sg,
                        "j=1728 aut eigenvalue mismatch"
                    );
                    l2
                }
            }
        };
        c
    }

    #[inline]
    pub fn is_on_curve(&self, pt: FpPoint) -> bool {
        match pt {
            FpPoint::Inf => true,
            FpPoint::Affine(x, y) => {
                let p = self.p as u128;
                let lhs = (y as u128 * y as u128) % p;
                let x2 = (x as u128 * x as u128) % p;
                let rhs = (x2 * x as u128 + self.a as u128 * x as u128 + self.b as u128) % p;
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn lift_x(&self, x: u64) -> Option<FpPoint> {
        let p = self.p as u128;
        let x2 = (x as u128 * x as u128) % p;
        let rhs = ((x2 * x as u128 + self.a as u128 * x as u128 + self.b as u128) % p) as u64;
        if rhs == 0 {
            return None; // exclude 2-torsion (x, 0)
        }
        let y = mod_sqrt(rhs, self.p)?;
        let y_min = y.min(self.p - y);
        Some(FpPoint::Affine(x, y_min))
    }

    #[inline]
    pub fn neg(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Affine(x, y) => FpPoint::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    #[inline]
    pub fn double(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Affine(x, y) => {
                if y == 0 {
                    return FpPoint::Inf;
                }
                let p = self.p as u128;
                let num = (3u128 * x as u128 * x as u128 + self.a as u128) % p;
                let den = (2u128 * y as u128) % p;
                let lam = (num * mod_inv(den as u64, self.p) as u128) % p;
                let x3 = (lam * lam + 2 * p - 2 * x as u128) % p;
                let y3 = (lam * (x as u128 + p - x3) + p - y as u128) % p;
                FpPoint::Affine(x3 as u64, y3 as u64)
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: FpPoint, p2: FpPoint) -> FpPoint {
        match (p1, p2) {
            (FpPoint::Inf, r) | (r, FpPoint::Inf) => r,
            (FpPoint::Affine(x1, y1), FpPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double(p1);
                    } else {
                        return FpPoint::Inf;
                    }
                }
                let p = self.p as u128;
                let dy = (y2 as u128 + p - y1 as u128) % p;
                let dx = (x2 as u128 + p - x1 as u128) % p;
                let lam = (dy * mod_inv(dx as u64, self.p) as u128) % p;
                let x3 = (lam * lam + 2 * p - x1 as u128 - x2 as u128) % p;
                let y3 = (lam * (x1 as u128 + p - x3) + p - y1 as u128) % p;
                FpPoint::Affine(x3 as u64, y3 as u64)
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: FpPoint) -> FpPoint {
        let mut acc = FpPoint::Inf;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    /// Apply `sigma^power` (for `j=0`: `(omega^power x, y)`; `j=1728`: `((-1)^power x, i^power y)`).
    pub fn apply_aut(&self, pt: FpPoint, power: u32) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Affine(x, y) => match self.family {
                CurveFamily::Generic => pt,
                CurveFamily::J0 => {
                    let w = mod_pow(self.aut_field_const, (power % 3) as u64, self.p);
                    let nx = ((x as u128 * w as u128) % self.p as u128) as u64;
                    FpPoint::Affine(nx, y)
                }
                CurveFamily::J1728 => {
                    let k = power % 4;
                    let nx = if k.is_multiple_of(2) {
                        x
                    } else if x == 0 {
                        0
                    } else {
                        self.p - x
                    };
                    let ip = mod_pow(self.aut_field_const, k as u64, self.p);
                    let ny = ((y as u128 * ip as u128) % self.p as u128) as u64;
                    FpPoint::Affine(nx, ny)
                }
            },
        }
    }

    /// Abscissa orbit size `|Aut(E)| / 2` (`3` for `j=0`, `2` for `j=1728`, `1` for generic).
    pub fn abscissa_orbit_size(&self) -> usize {
        (self.aut_order / 2) as usize
    }

    /// Canonical abscissa `x_canon = min_{sigma in Aut} x(sigma(P))`.
    pub fn x_orbit_canon(&self, x: u64) -> u64 {
        match self.family {
            CurveFamily::Generic => x,
            CurveFamily::J1728 => x.min(if x == 0 { 0 } else { self.p - x }),
            CurveFamily::J0 => {
                let w = self.aut_field_const as u128;
                let p = self.p as u128;
                let x1 = ((x as u128 * w) % p) as u64;
                let x2 = ((x1 as u128 * w) % p) as u64;
                x.min(x1).min(x2)
            }
        }
    }

    /// Canonicalize `P` under full `Aut(E)`, returning `(P_canon, scalar_mult_mod_r)`
    /// such that `P_canon = [scalar_mult_mod_r] P` in the prime subgroup `<G>`.
    pub fn canonicalize_aut(&self, pt: FpPoint) -> (FpPoint, u64) {
        match pt {
            FpPoint::Inf => (FpPoint::Inf, 1),
            FpPoint::Affine(x, y) => match self.family {
                CurveFamily::Generic => {
                    let ny = self.p - y;
                    if ny < y {
                        (FpPoint::Affine(x, ny), self.r - 1)
                    } else {
                        (pt, 1)
                    }
                }
                CurveFamily::J1728 => {
                    // 4 elements: (x, y) [1], (-x, i*y) [lam], (x, -y) [-1], (-x, -i*y) [-lam]
                    let lam = self.lambda_aut;
                    let cands = [
                        (pt, 1u64),
                        (self.apply_aut(pt, 1), lam),
                        (self.neg(pt), self.r - 1),
                        (self.neg(self.apply_aut(pt, 1)), self.r - lam),
                    ];
                    let mut best = cands[0];
                    for &c in &cands[1..] {
                        if let (FpPoint::Affine(bx, by), FpPoint::Affine(cx, cy)) = (best.0, c.0)
                            && (cx < bx || (cx == bx && cy < by))
                        {
                            best = c;
                        }
                    }
                    best
                }
                CurveFamily::J0 => {
                    let lam = self.lambda_aut;
                    let lam2 = ((lam as u128 * lam as u128) % self.r as u128) as u64;
                    let p1 = self.apply_aut(pt, 1);
                    let p2 = self.apply_aut(pt, 2);
                    let cands = [
                        (pt, 1u64),
                        (p1, lam),
                        (p2, lam2),
                        (self.neg(pt), self.r - 1),
                        (self.neg(p1), self.r - lam),
                        (self.neg(p2), self.r - lam2),
                    ];
                    let mut best = cands[0];
                    for &c in &cands[1..] {
                        if let (FpPoint::Affine(bx, by), FpPoint::Affine(cx, cy)) = (best.0, c.0)
                            && (cx < bx || (cx == bx && cy < by))
                        {
                            best = c;
                        }
                    }
                    best
                }
            },
        }
    }

    /// Live Pollard rho on `<G>` (either plain unquotiented or `Aut(E)`-quotiented),
    /// returning `(k_rec, steps)` with verified `[k_rec]G == Q`.
    pub fn pollard_rho(&self, q: FpPoint, use_aut: bool, branches: usize, rng: &mut SplitMix64) -> (u64, u64) {
        let mut step_pts = Vec::with_capacity(branches);
        let mut step_a = Vec::with_capacity(branches);
        let mut step_b = Vec::with_capacity(branches);
        for _ in 0..branches {
            let sa = 1 + rng.next_range(self.r - 1);
            let sb = 1 + rng.next_range(self.r - 1);
            let sp = self.add(self.scalar_mul(sa, self.generator), self.scalar_mul(sb, q));
            step_pts.push(sp);
            step_a.push(sa);
            step_b.push(sb);
        }

        let mut total_steps = 0u64;
        for _ in 0..32u64 {
            let mut a = 1 + rng.next_range(self.r - 1);
            let mut b = 1 + rng.next_range(self.r - 1);
            let mut cur = self.add(self.scalar_mul(a, self.generator), self.scalar_mul(b, q));
            let mut seen: HashMap<FpPoint, (u64, u64)> = HashMap::new();
            let mut fruitless = 0u64;
            loop {
                let (key_pt, mult) = if use_aut {
                    self.canonicalize_aut(cur)
                } else {
                    (cur, 1u64)
                };
                if use_aut && mult != 1 {
                    a = ((a as u128 * mult as u128) % self.r as u128) as u64;
                    b = ((b as u128 * mult as u128) % self.r as u128) as u64;
                    cur = key_pt;
                }
                if let Some(&(oa, ob)) = seen.get(&key_pt) {
                    let db = (ob + self.r - b) % self.r;
                    let da = (a + self.r - oa) % self.r;
                    if db != 0 {
                        let k_rec = ((da as u128 * mod_inv(db, self.r) as u128) % self.r as u128) as u64;
                        assert_eq!(
                            self.scalar_mul(k_rec, self.generator),
                            q,
                            "rho failed [k_rec]G == Q on {}",
                            self.id
                        );
                        return (k_rec, total_steps);
                    }
                    // Fruitless small cycle under negation/automorphism quotient: break via doubling step!
                    fruitless += 1;
                    cur = self.double(cur);
                    a = (a * 2) % self.r;
                    b = (b * 2) % self.r;
                    total_steps += 1;
                    if fruitless > 128 {
                        break;
                    }
                    continue;
                }
                seen.insert(key_pt, (a, b));
                let idx = match key_pt {
                    FpPoint::Inf => 0,
                    FpPoint::Affine(x, y) => {
                        let h = x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ y.wrapping_mul(0xbf58_476d);
                        (h as usize) % branches
                    }
                };
                cur = self.add(cur, step_pts[idx]);
                a = (a + step_a[idx]) % self.r;
                b = (b + step_b[idx]) % self.r;
                total_steps += 1;
            }
        }
        panic!("Pollard rho did not converge on {}", self.id);
    }
}
