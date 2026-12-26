//! Four elliptic-curve models over F_p (Short Weierstrass, Montgomery, Twisted Edwards, Hessian),
//! exact birational isomorphisms, torsion checks, and deterministic curve generators.

use crate::fp::{
    is_prime_u64, isqrt_u64, legendre, mod_add, mod_inv, mod_mul, mod_neg, mod_sqrt, mod_sub,
    poly_find_fp_roots, poly_fp_roots_gcd, SplitMix64,
};
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
    pub group_ops: u64,
}

impl OpCounter {
    #[inline]
    fn mul(&mut self, a: u64, b: u64, p: u64) -> u64 {
        self.fmul += 1;
        mod_mul(a, b, p)
    }

    #[inline]
    fn inv(&mut self, a: u64, p: u64) -> u64 {
        self.finv += 1;
        mod_inv(a, p).expect("invertible field element")
    }
}

// ============================================================================
// 1. Short Weierstrass Model: y^2 = x^3 + a*x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WeierstrassCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum WPoint {
    Infinity,
    Affine(u64, u64),
}

impl WeierstrassCurve {
    pub fn is_smooth(&self) -> bool {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let disc = mod_add(mod_mul(4 % self.p, a3, self.p), mod_mul(27 % self.p, b2, self.p), self.p);
        disc != 0
    }

    pub fn is_on_curve(&self, pt: WPoint) -> bool {
        match pt {
            WPoint::Infinity => true,
            WPoint::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: WPoint) -> WPoint {
        match pt {
            WPoint::Infinity => WPoint::Infinity,
            WPoint::Affine(x, y) => WPoint::Affine(x, mod_neg(y, self.p)),
        }
    }

    pub fn add_counted(&self, p1: WPoint, p2: WPoint, ctr: &mut OpCounter) -> WPoint {
        ctr.group_ops += 1;
        let p = self.p;
        match (p1, p2) {
            (WPoint::Infinity, q) | (q, WPoint::Infinity) => q,
            (WPoint::Affine(x1, y1), WPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return WPoint::Infinity;
                    }
                    // Doubling
                    let x1_sq = ctr.mul(x1, x1, p);
                    let num = mod_add(mod_add(mod_add(x1_sq, x1_sq, p), x1_sq, p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = ctr.inv(den, p);
                    let lam = ctr.mul(num, inv, p);
                    let lam2 = ctr.mul(lam, lam, p);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                    let dx = mod_sub(x1, x3, p);
                    let y3 = mod_sub(ctr.mul(lam, dx, p), y1, p);
                    WPoint::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = ctr.inv(den, p);
                    let lam = ctr.mul(num, inv, p);
                    let lam2 = ctr.mul(lam, lam, p);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                    let dx = mod_sub(x1, x3, p);
                    let y3 = mod_sub(ctr.mul(lam, dx, p), y1, p);
                    WPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: WPoint, p2: WPoint) -> WPoint {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn mul(&self, pt: WPoint, mut k: u64) -> WPoint {
        let mut acc = WPoint::Infinity;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> WPoint {
        loop {
            let x = rng.range_u64(0, self.p);
            let x2 = mod_mul(x, x, self.p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = mod_sqrt(rhs, self.p) {
                let y = if (rng.next_u64() & 1) == 0 {
                    y
                } else {
                    mod_neg(y, self.p)
                };
                return WPoint::Affine(x, y);
            }
        }
    }

    /// Exact count of F_p-rational 2-torsion points (excluding O): roots of x^3 + a*x + b = 0.
    pub fn count_rational_2_torsion(&self) -> usize {
        let poly = vec![self.b, self.a, 0, 1];
        let g = poly_fp_roots_gcd(&poly, self.p);
        g.len().saturating_sub(1)
    }

    /// Exact count of F_p-rational 3-torsion points (excluding O):
    /// roots x_0 of psi_3(x) = 3*x^4 + 6*a*x^2 + 12*b*x - a^2 with x_0^3 + a*x_0 + b a square in F_p.
    pub fn count_rational_3_torsion(&self, rng: &mut SplitMix64) -> usize {
        let p = self.p;
        let c0 = mod_neg(mod_mul(self.a, self.a, p), p);
        let c1 = mod_mul(12 % p, self.b, p);
        let c2 = mod_mul(6 % p, self.a, p);
        let c3 = 0u64;
        let c4 = 3 % p;
        let psi3 = vec![c0, c1, c2, c3, c4];
        let roots = poly_find_fp_roots(&psi3, p, rng);
        let mut count = 0usize;
        for x in roots {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(self.a, x, p), p), self.b, p);
            let leg = legendre(rhs, p);
            if leg == 1 {
                count += 2;
            } else if leg == 0 {
                count += 1;
            }
        }
        count
    }

    /// Exact group order #E(F_p) via Legendre sum (small p) or Hasse-interval BSGS (guaranteed exact).
    pub fn group_order(&self, rng: &mut SplitMix64) -> u64 {
        if self.p <= 4096 {
            return self.group_order_legendre();
        }
        let two_sqrt = 2 * isqrt_u64(self.p) + 2;
        let lo = (self.p + 1).saturating_sub(two_sqrt);
        let hi = self.p + 1 + two_sqrt;
        let span = hi - lo + 1;
        let m = isqrt_u64(span) + 1;

        for _ in 0..8 {
            let pt = self.random_point(rng);
            // Baby steps: map -j*pt -> j for j in 0..m
            let mut baby: HashMap<WPoint, u64> = HashMap::with_capacity(m as usize + 1);
            let mut cur = WPoint::Infinity;
            for j in 0..m {
                baby.entry(self.neg(cur)).or_insert(j);
                cur = self.add(cur, pt);
            }
            let giant_step = cur; // +m * pt
            let mut gamma = self.mul(pt, lo);
            let mut hits = Vec::new();
            for i in 0..=m {
                if let Some(&j) = baby.get(&gamma) {
                    let cand = lo + i * m + j;
                    if cand <= hi {
                        hits.push(cand);
                        if hits.len() > 1 {
                            break;
                        }
                    }
                }
                gamma = self.add(gamma, giant_step);
            }
            if hits.len() == 1 {
                debug_assert_eq!(self.mul(pt, hits[0]), WPoint::Infinity);
                return hits[0];
            }
        }
        self.group_order_legendre()
    }

    pub fn group_order_legendre(&self) -> u64 {
        let mut total: i64 = (self.p + 1) as i64;
        for x in 0..self.p {
            let x2 = mod_mul(x, x, self.p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            total += i64::from(legendre(rhs, self.p));
        }
        total as u64
    }
}

// ============================================================================
// 2. Montgomery Model: B * v^2 = u^3 + A * u^2 + u
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MontgomeryCurve {
    pub p: u64,
    pub cap_a: u64,
    pub cap_b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum MPoint {
    Infinity,
    Affine(u64, u64),
}

impl MontgomeryCurve {
    pub fn is_on_curve(&self, pt: MPoint) -> bool {
        match pt {
            MPoint::Infinity => true,
            MPoint::Affine(u, v) => {
                let p = self.p;
                let lhs = mod_mul(self.cap_b, mod_mul(v, v, p), p);
                let u2 = mod_mul(u, u, p);
                let rhs = mod_add(
                    mod_add(mod_mul(u2, u, p), mod_mul(self.cap_a, u2, p), p),
                    u,
                    p,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: MPoint) -> MPoint {
        match pt {
            MPoint::Infinity => MPoint::Infinity,
            MPoint::Affine(u, v) => MPoint::Affine(u, mod_neg(v, self.p)),
        }
    }

    pub fn add_counted(&self, p1: MPoint, p2: MPoint, ctr: &mut OpCounter) -> MPoint {
        ctr.group_ops += 1;
        let p = self.p;
        match (p1, p2) {
            (MPoint::Infinity, q) | (q, MPoint::Infinity) => q,
            (MPoint::Affine(u1, v1), MPoint::Affine(u2, v2)) => {
                if u1 == u2 {
                    if mod_add(v1, v2, p) == 0 {
                        return MPoint::Infinity;
                    }
                    // Doubling: lam = (3*u1^2 + 2*A*u1 + 1) / (2*B*v1)
                    let u1_sq = ctr.mul(u1, u1, p);
                    let three_u1_sq = mod_add(mod_add(u1_sq, u1_sq, p), u1_sq, p);
                    let a_u1 = ctr.mul(self.cap_a, u1, p);
                    let two_a_u1 = mod_add(a_u1, a_u1, p);
                    let num = mod_add(mod_add(three_u1_sq, two_a_u1, p), 1, p);
                    let bv1 = ctr.mul(self.cap_b, v1, p);
                    let den = mod_add(bv1, bv1, p);
                    let inv = ctr.inv(den, p);
                    let lam = ctr.mul(num, inv, p);
                    let lam2 = ctr.mul(lam, lam, p);
                    let b_lam2 = ctr.mul(self.cap_b, lam2, p);
                    let u3 = mod_sub(mod_sub(mod_sub(b_lam2, self.cap_a, p), u1, p), u2, p);
                    let v3 = mod_sub(ctr.mul(lam, mod_sub(u1, u3, p), p), v1, p);
                    MPoint::Affine(u3, v3)
                } else {
                    let num = mod_sub(v2, v1, p);
                    let den = mod_sub(u2, u1, p);
                    let inv = ctr.inv(den, p);
                    let lam = ctr.mul(num, inv, p);
                    let lam2 = ctr.mul(lam, lam, p);
                    let b_lam2 = ctr.mul(self.cap_b, lam2, p);
                    let u3 = mod_sub(mod_sub(mod_sub(b_lam2, self.cap_a, p), u1, p), u2, p);
                    let v3 = mod_sub(ctr.mul(lam, mod_sub(u1, u3, p), p), v1, p);
                    MPoint::Affine(u3, v3)
                }
            }
        }
    }

    pub fn add(&self, p1: MPoint, p2: MPoint) -> MPoint {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn mul(&self, pt: MPoint, mut k: u64) -> MPoint {
        let mut acc = MPoint::Infinity;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }
}

// ============================================================================
// 3. Twisted Edwards Model: a_E * x^2 + y^2 = 1 + d_E * x^2 * y^2
//    (a_E square, d_E non-square => 100% COMPLETE UNIFIED ADDITION LAW)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EdwardsCurve {
    pub p: u64,
    pub a_e: u64,
    pub d_e: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct EPoint {
    pub x: u64,
    pub y: u64,
}

impl EdwardsCurve {
    pub fn identity(&self) -> EPoint {
        EPoint { x: 0, y: 1 }
    }

    pub fn is_on_curve(&self, pt: EPoint) -> bool {
        let p = self.p;
        let x2 = mod_mul(pt.x, pt.x, p);
        let y2 = mod_mul(pt.y, pt.y, p);
        let lhs = mod_add(mod_mul(self.a_e, x2, p), y2, p);
        let rhs = mod_add(1, mod_mul(self.d_e, mod_mul(x2, y2, p), p), p);
        lhs == rhs
    }

    pub fn neg(&self, pt: EPoint) -> EPoint {
        EPoint {
            x: mod_neg(pt.x, self.p),
            y: pt.y,
        }
    }

    /// Complete unified Twisted Edwards addition law (no exceptional cases when a_E square, d_E non-square).
    pub fn add_counted(&self, p1: EPoint, p2: EPoint, ctr: &mut OpCounter) -> EPoint {
        ctr.group_ops += 1;
        let p = self.p;
        let x1y2 = ctr.mul(p1.x, p2.y, p);
        let y1x2 = ctr.mul(p1.y, p2.x, p);
        let y1y2 = ctr.mul(p1.y, p2.y, p);
        let x1x2 = ctr.mul(p1.x, p2.x, p);
        let xy_prod = ctr.mul(x1x2, y1y2, p);
        let t = ctr.mul(self.d_e, xy_prod, p);
        let num_x = mod_add(x1y2, y1x2, p);
        let den_x = mod_add(1, t, p);
        let num_y = mod_sub(y1y2, ctr.mul(self.a_e, x1x2, p), p);
        let den_y = mod_sub(1, t, p);
        let inv_x = ctr.inv(den_x, p);
        let inv_y = ctr.inv(den_y, p);
        EPoint {
            x: ctr.mul(num_x, inv_x, p),
            y: ctr.mul(num_y, inv_y, p),
        }
    }

    pub fn add(&self, p1: EPoint, p2: EPoint) -> EPoint {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn mul(&self, pt: EPoint, mut k: u64) -> EPoint {
        let mut acc = self.identity();
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }
}

// ============================================================================
// 4. Hessian Model: X^3 + Y^3 + Z^3 = 3 * d_H * X * Y * Z (p == 2 mod 3)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct HessianCurve {
    pub p: u64,
    pub d_h: u64,
}

/// Normalized projective point on H_d: either Infinity (1 : -1 : 0) or Affine (x : y : 1).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum HPoint {
    Infinity,
    Affine(u64, u64),
}

impl HessianCurve {
    pub fn is_on_curve(&self, pt: HPoint) -> bool {
        match pt {
            HPoint::Infinity => true,
            HPoint::Affine(x, y) => {
                let p = self.p;
                let x3 = mod_mul(mod_mul(x, x, p), x, p);
                let y3 = mod_mul(mod_mul(y, y, p), y, p);
                let lhs = mod_add(mod_add(x3, y3, p), 1, p);
                let rhs = mod_mul(mod_mul(3 % p, self.d_h, p), mod_mul(x, y, p), p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: HPoint) -> HPoint {
        match pt {
            HPoint::Infinity => HPoint::Infinity,
            HPoint::Affine(x, y) => HPoint::Affine(y, x),
        }
    }

    fn point_to_proj(&self, pt: HPoint) -> (u64, u64, u64) {
        match pt {
            HPoint::Infinity => (1, self.p - 1, 0),
            HPoint::Affine(x, y) => (x, y, 1),
        }
    }

    fn normalize(&self, x: u64, y: u64, z: u64, ctr: &mut OpCounter) -> HPoint {
        if z == 0 {
            HPoint::Infinity
        } else {
            let inv_z = ctr.inv(z, self.p);
            HPoint::Affine(ctr.mul(x, inv_z, self.p), ctr.mul(y, inv_z, self.p))
        }
    }

    /// Exact Joye-Quisquater Hessian addition / doubling (exception-free for p == 2 mod 3).
    pub fn add_counted(&self, p1: HPoint, p2: HPoint, ctr: &mut OpCounter) -> HPoint {
        ctr.group_ops += 1;
        let p = self.p;
        if p1 == p2 {
            // Doubling: X3 = Y1*(Z1^3 - X1^3), Y3 = X1*(Y1^3 - Z1^3), Z3 = Z1*(X1^3 - Y1^3)
            let (x1, y1, z1) = self.point_to_proj(p1);
            let x1_2 = ctr.mul(x1, x1, p);
            let x1_3 = ctr.mul(x1_2, x1, p);
            let y1_2 = ctr.mul(y1, y1, p);
            let y1_3 = ctr.mul(y1_2, y1, p);
            let z1_2 = ctr.mul(z1, z1, p);
            let z1_3 = ctr.mul(z1_2, z1, p);
            let x3 = ctr.mul(y1, mod_sub(z1_3, x1_3, p), p);
            let y3 = ctr.mul(x1, mod_sub(y1_3, z1_3, p), p);
            let z3 = ctr.mul(z1, mod_sub(x1_3, y1_3, p), p);
            return self.normalize(x3, y3, z3, ctr);
        }
        // Addition:
        // X3 = Y1^2 * X2 * Z2 - Y2^2 * X1 * Z1
        // Y3 = X1^2 * Y2 * Z2 - X2^2 * Y1 * Z1
        // Z3 = Z1^2 * X2 * Y2 - Z2^2 * X1 * Y1
        let (x1, y1, z1) = self.point_to_proj(p1);
        let (x2, y2, z2) = self.point_to_proj(p2);
        let y1_2 = ctr.mul(y1, y1, p);
        let x1_2 = ctr.mul(x1, x1, p);
        let z1_2 = ctr.mul(z1, z1, p);
        let y2_2 = ctr.mul(y2, y2, p);
        let x2_2 = ctr.mul(x2, x2, p);
        let z2_2 = ctr.mul(z2, z2, p);

        let x1z1 = ctr.mul(x1, z1, p);
        let y1z1 = ctr.mul(y1, z1, p);
        let x1y1 = ctr.mul(x1, y1, p);
        let x2z2 = ctr.mul(x2, z2, p);
        let y2z2 = ctr.mul(y2, z2, p);
        let x2y2 = ctr.mul(x2, y2, p);

        let x3 = mod_sub(ctr.mul(y1_2, x2z2, p), ctr.mul(y2_2, x1z1, p), p);
        let y3 = mod_sub(ctr.mul(x1_2, y2z2, p), ctr.mul(x2_2, y1z1, p), p);
        let z3 = mod_sub(ctr.mul(z1_2, x2y2, p), ctr.mul(z2_2, x1y1, p), p);
        self.normalize(x3, y3, z3, ctr)
    }

    pub fn add(&self, p1: HPoint, p2: HPoint) -> HPoint {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn mul(&self, pt: HPoint, mut k: u64) -> HPoint {
        let mut acc = HPoint::Infinity;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }
}

// ============================================================================
// Exact Birational Isomorphisms: E <-> M <-> W and H <-> W
// ============================================================================

pub fn edwards_to_montgomery_curve(e: &EdwardsCurve) -> MontgomeryCurve {
    let p = e.p;
    let diff = mod_sub(e.a_e, e.d_e, p);
    let inv_diff = mod_inv(diff, p).expect("a_E != d_E");
    let cap_a = mod_mul(mod_mul(2, mod_add(e.a_e, e.d_e, p), p), inv_diff, p);
    let cap_b = mod_mul(4 % p, inv_diff, p);
    MontgomeryCurve { p, cap_a, cap_b }
}

pub fn montgomery_to_weierstrass_curve(m: &MontgomeryCurve) -> WeierstrassCurve {
    let p = m.p;
    let inv_b = mod_inv(m.cap_b, p).expect("B != 0");
    let inv_b2 = mod_mul(inv_b, inv_b, p);
    let inv_b3 = mod_mul(inv_b2, inv_b, p);
    let inv_3 = mod_inv(3, p).expect("p > 3");
    let inv_27 = mod_inv(27 % p, p).expect("p > 3");
    let a2 = mod_mul(m.cap_a, m.cap_a, p);
    let a_w = mod_mul(mod_mul(mod_sub(3 % p, a2, p), inv_3, p), inv_b2, p);
    let two_a2_m9 = mod_sub(mod_mul(2, a2, p), 9 % p, p);
    let b_w = mod_mul(mod_mul(mod_mul(m.cap_a, two_a2_m9, p), inv_27, p), inv_b3, p);
    WeierstrassCurve { p, a: a_w, b: b_w }
}

pub fn edwards_to_montgomery_point(e: &EdwardsCurve, pt: EPoint) -> MPoint {
    let p = e.p;
    if pt.x == 0 && pt.y == 1 {
        return MPoint::Infinity;
    }
    if pt.x == 0 && pt.y == p - 1 {
        return MPoint::Affine(0, 0);
    }
    let u = mod_mul(
        mod_add(1, pt.y, p),
        mod_inv(mod_sub(1, pt.y, p), p).expect("1 - y != 0"),
        p,
    );
    let v = mod_mul(u, mod_inv(pt.x, p).expect("x != 0"), p);
    MPoint::Affine(u, v)
}

pub fn montgomery_to_edwards_point(m: &MontgomeryCurve, pt: MPoint) -> EPoint {
    let p = m.p;
    match pt {
        MPoint::Infinity => EPoint { x: 0, y: 1 },
        MPoint::Affine(0, 0) => EPoint { x: 0, y: p - 1 },
        MPoint::Affine(u, v) => {
            let x = mod_mul(u, mod_inv(v, p).expect("v != 0"), p);
            let y = mod_mul(
                mod_sub(u, 1, p),
                mod_inv(mod_add(u, 1, p), p).expect("u != -1"),
                p,
            );
            EPoint { x, y }
        }
    }
}

pub fn montgomery_to_weierstrass_point(m: &MontgomeryCurve, pt: MPoint) -> WPoint {
    let p = m.p;
    match pt {
        MPoint::Infinity => WPoint::Infinity,
        MPoint::Affine(u, v) => {
            let inv_b = mod_inv(m.cap_b, p).expect("B != 0");
            let inv_3 = mod_inv(3, p).expect("p > 3");
            let x_w = mod_mul(mod_add(u, mod_mul(m.cap_a, inv_3, p), p), inv_b, p);
            let y_w = mod_mul(v, inv_b, p);
            WPoint::Affine(x_w, y_w)
        }
    }
}

pub fn weierstrass_to_montgomery_point(m: &MontgomeryCurve, pt: WPoint) -> MPoint {
    let p = m.p;
    match pt {
        WPoint::Infinity => MPoint::Infinity,
        WPoint::Affine(x_w, y_w) => {
            let inv_3 = mod_inv(3, p).expect("p > 3");
            let u = mod_sub(mod_mul(m.cap_b, x_w, p), mod_mul(m.cap_a, inv_3, p), p);
            let v = mod_mul(m.cap_b, y_w, p);
            MPoint::Affine(u, v)
        }
    }
}

pub fn hessian_to_weierstrass_curve(h: &HessianCurve) -> WeierstrassCurve {
    let p = h.p;
    let d = h.d_h;
    let d2 = mod_mul(d, d, p);
    let d3 = mod_mul(d2, d, p);
    let d6 = mod_mul(d3, d3, p);
    // a_W = -27 * d * (d^3 + 8)
    let a_w = mod_neg(mod_mul(mod_mul(27 % p, d, p), mod_add(d3, 8 % p, p), p), p);
    // b_W = 54 * (d^6 - 20 * d^3 - 8)
    let inner = mod_sub(mod_sub(d6, mod_mul(20 % p, d3, p), p), 8 % p, p);
    let b_w = mod_mul(54 % p, inner, p);
    WeierstrassCurve { p, a: a_w, b: b_w }
}

pub fn hessian_to_weierstrass_point(h: &HessianCurve, pt: HPoint) -> WPoint {
    let p = h.p;
    match pt {
        HPoint::Infinity => WPoint::Infinity,
        HPoint::Affine(x, y) => {
            let d = h.d_h;
            let d2 = mod_mul(d, d, p);
            let d3 = mod_mul(d2, d, p);
            let c = mod_sub(d3, 1, p);
            let w = mod_add(mod_add(x, y, p), d, p);
            let inv_w = mod_inv(w, p).expect("x + y + d != 0");
            let u = mod_mul(mod_mul(12 % p, c, p), inv_w, p);
            let x_w = mod_sub(u, mod_mul(9 % p, d2, p), p);
            let y_w = mod_mul(mod_mul(3 % p, u, p), mod_sub(x, y, p), p);
            WPoint::Affine(x_w, y_w)
        }
    }
}

pub fn weierstrass_to_hessian_point(h: &HessianCurve, pt: WPoint) -> HPoint {
    let p = h.p;
    match pt {
        WPoint::Infinity => HPoint::Infinity,
        WPoint::Affine(x_w, y_w) => {
            let d = h.d_h;
            let d2 = mod_mul(d, d, p);
            let d3 = mod_mul(d2, d, p);
            let c = mod_sub(d3, 1, p);
            let u = mod_add(x_w, mod_mul(9 % p, d2, p), p);
            let inv_u = mod_inv(u, p).expect("U != 0 for p == 2 mod 3");
            let w = mod_mul(mod_mul(12 % p, c, p), inv_u, p);
            let sum_xy = mod_sub(w, d, p);
            let inv_3u = mod_mul(mod_inv(3, p).expect("p > 3"), inv_u, p);
            let diff_xy = mod_mul(y_w, inv_3u, p);
            let inv_2 = mod_inv(2, p).expect("p > 2");
            let x = mod_mul(mod_add(sum_xy, diff_xy, p), inv_2, p);
            let y = mod_mul(mod_sub(sum_xy, diff_xy, p), inv_2, p);
            HPoint::Affine(x, y)
        }
    }
}

// ============================================================================
// Deterministic Curve Bundle Generators
// ============================================================================

#[derive(Clone, Debug)]
pub struct MontEdBundle {
    pub bits: u32,
    pub p: u64,
    pub n_prime: u64,
    pub group_order: u64,
    pub edwards: EdwardsCurve,
    pub montgomery: MontgomeryCurve,
    pub weierstrass: WeierstrassCurve,
    pub p_full_w: WPoint,
    pub g_sub_w: WPoint,
}

#[derive(Clone, Debug)]
pub struct HessianBundle {
    pub bits: u32,
    pub p: u64,
    pub n_prime: u64,
    pub group_order: u64,
    pub hessian: HessianCurve,
    pub weierstrass: WeierstrassCurve,
    pub p_full_w: WPoint,
    pub g_sub_w: WPoint,
}

#[derive(Clone, Debug)]
pub struct ColdPrimeBundle {
    pub bits: u32,
    pub p: u64,
    pub n_prime: u64,
    pub weierstrass: WeierstrassCurve,
    pub g_w: WPoint,
}

fn random_prime_bits(bits: u32, mod3_req: Option<u64>, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let mut cand = rng.range_u64(lo, hi) | 1;
        if cand <= 5 {
            continue;
        }
        if let Some(rem) = mod3_req {
            if cand % 3 != rem {
                continue;
            }
        }
        if is_prime_u64(cand) {
            return cand;
        }
        cand += 2;
        if cand < hi && is_prime_u64(cand) {
            if let Some(rem) = mod3_req {
                if cand % 3 != rem {
                    continue;
                }
            }
            return cand;
        }
    }
}

pub fn generate_mont_ed_bundle(bits: u32, rng: &mut SplitMix64) -> MontEdBundle {
    loop {
        let p = random_prime_bits(bits, None, rng);
        // Ed25519 convention: a_E = -1 when p == 1 mod 4 (square), else a_E = 1 (square).
        let a_e = if p % 4 == 1 { p - 1 } else { 1 };
        for _ in 0..24 {
            let d_e = rng.range_u64(2, p - 1);
            if d_e == a_e || legendre(d_e, p) != -1 {
                continue;
            }
            let ed = EdwardsCurve { p, a_e, d_e };
            let mont = edwards_to_montgomery_curve(&ed);
            let w = montgomery_to_weierstrass_curve(&mont);
            if !w.is_smooth() {
                continue;
            }
            let order = w.group_order(rng);
            if !order.is_multiple_of(4) {
                continue;
            }
            let n_prime = order / 4;
            if n_prime <= 5 || !is_prime_u64(n_prime) || n_prime == p {
                continue;
            }
            // Find cyclic generator P_full of exact order 4*n_prime
            for _ in 0..32 {
                let pt = w.random_point(rng);
                if w.mul(pt, order) != WPoint::Infinity {
                    continue;
                }
                if w.mul(pt, 2 * n_prime) == WPoint::Infinity {
                    continue;
                }
                if w.mul(pt, 4) == WPoint::Infinity {
                    continue;
                }
                let g_sub = w.mul(pt, 4);
                debug_assert_ne!(g_sub, WPoint::Infinity);
                debug_assert_eq!(w.mul(g_sub, n_prime), WPoint::Infinity);
                return MontEdBundle {
                    bits,
                    p,
                    n_prime,
                    group_order: order,
                    edwards: ed,
                    montgomery: mont,
                    weierstrass: w,
                    p_full_w: pt,
                    g_sub_w: g_sub,
                };
            }
        }
    }
}

pub fn generate_hessian_bundle(bits: u32, rng: &mut SplitMix64) -> HessianBundle {
    loop {
        let p = random_prime_bits(bits, Some(2), rng);
        for _ in 0..24 {
            let d_h = rng.range_u64(2, p - 1);
            let d3 = mod_mul(mod_mul(d_h, d_h, p), d_h, p);
            if d3 == 1 {
                continue;
            }
            let h = HessianCurve { p, d_h };
            let w = hessian_to_weierstrass_curve(&h);
            if !w.is_smooth() {
                continue;
            }
            let order = w.group_order(rng);
            if !order.is_multiple_of(3) {
                continue;
            }
            let n_prime = order / 3;
            if n_prime <= 5 || !is_prime_u64(n_prime) || n_prime == p {
                continue;
            }
            for _ in 0..32 {
                let pt = w.random_point(rng);
                if w.mul(pt, order) != WPoint::Infinity {
                    continue;
                }
                if w.mul(pt, n_prime) == WPoint::Infinity {
                    continue;
                }
                if w.mul(pt, 3) == WPoint::Infinity {
                    continue;
                }
                let g_sub = w.mul(pt, 3);
                debug_assert_ne!(g_sub, WPoint::Infinity);
                debug_assert_eq!(w.mul(g_sub, n_prime), WPoint::Infinity);
                return HessianBundle {
                    bits,
                    p,
                    n_prime,
                    group_order: order,
                    hessian: h,
                    weierstrass: w,
                    p_full_w: pt,
                    g_sub_w: g_sub,
                };
            }
        }
    }
}

pub fn generate_cold_prime_bundle(bits: u32, rng: &mut SplitMix64) -> ColdPrimeBundle {
    loop {
        let p = random_prime_bits(bits, None, rng);
        for _ in 0..24 {
            let a = rng.range_u64(1, p);
            let b = rng.range_u64(1, p);
            let w = WeierstrassCurve { p, a, b };
            if !w.is_smooth() {
                continue;
            }
            let order = w.group_order(rng);
            if order <= 5 || order == p || !is_prime_u64(order) {
                continue;
            }
            let g = loop {
                let cand = w.random_point(rng);
                if cand != WPoint::Infinity && w.mul(cand, order) == WPoint::Infinity {
                    break cand;
                }
            };
            return ColdPrimeBundle {
                bits,
                p,
                n_prime: order,
                weierstrass: w,
                g_w: g,
            };
        }
    }
}
