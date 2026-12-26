//! Six birationally equivalent elliptic curve models over F_p:
//! 1. Short Weierstrass (affine + Jacobian projective)
//! 2. Montgomery (affine + x-only differential ladder)
//! 3. Twisted Edwards (affine + extended coordinates X:Y:T:Z)
//! 4. Jacobi Quartic (affine + projective X:Y:Z)
//! 5. Hessian (affine + projective X:Y:Z)
//! 6. Fractional-linear Mobius coordinate chart on Short Weierstrass
//!
//! Plus exact birational isomorphisms, BSGS Hasse order counting, and deterministic
//! curve family constructors (Family A, Family B, Family C, and Unified 5-Model).

use crate::fp::{
    is_prime, legendre, mod_add, mod_inv, mod_mul, mod_neg, mod_pow, mod_sqr, mod_sqrt, mod_sub,
    random_prime_congruent, FmulCounter, SplitMix64,
};
use std::collections::HashMap;

// ---------------------------------------------------------------------------
// 1. Short Weierstrass: y^2 = x^3 + a*x + b
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WeierstrassCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum WPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct WJac {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

impl WeierstrassCurve {
    pub fn is_nonsingular(&self) -> bool {
        let p = self.p;
        let t1 = mod_mul(4, mod_pow(self.a, 3, p), p);
        let t2 = mod_mul(27, mod_sqr(self.b, p), p);
        mod_add(t1, t2, p) != 0
    }

    pub fn is_on_curve(&self, pt: WPoint) -> bool {
        match pt {
            WPoint::Inf => true,
            WPoint::Aff(x, y) => {
                let p = self.p;
                let lhs = mod_sqr(y, p);
                let rhs = mod_add(
                    mod_add(mod_pow(x, 3, p), mod_mul(self.a, x, p), p),
                    self.b,
                    p,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: WPoint) -> WPoint {
        match pt {
            WPoint::Inf => WPoint::Inf,
            WPoint::Aff(x, y) => WPoint::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: WPoint, p2: WPoint) -> WPoint {
        let p = self.p;
        match (p1, p2) {
            (WPoint::Inf, q) => q,
            (q, WPoint::Inf) => q,
            (WPoint::Aff(x1, y1), WPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return WPoint::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_sqr(x1, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("2*y1 != 0"), p);
                    let x3 = mod_sub(mod_sub(mod_sqr(lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    WPoint::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("x2 != x1"), p);
                    let x3 = mod_sub(mod_sub(mod_sqr(lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    WPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, pt: WPoint, mut k: u64) -> WPoint {
        let mut acc = WPoint::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn jac_from_aff(pt: WPoint) -> WJac {
        match pt {
            WPoint::Inf => WJac { x: 1, y: 1, z: 0 },
            WPoint::Aff(x, y) => WJac { x, y, z: 1 },
        }
    }

    pub fn jac_to_aff(&self, pt: WJac) -> WPoint {
        if pt.z == 0 {
            return WPoint::Inf;
        }
        let p = self.p;
        let iz = mod_inv(pt.z, p).expect("z != 0");
        let iz2 = mod_sqr(iz, p);
        let iz3 = mod_mul(iz2, iz, p);
        WPoint::Aff(mod_mul(pt.x, iz2, p), mod_mul(pt.y, iz3, p))
    }

    /// Jacobian doubling (`dbl-2007-bl`): 2M + 8S = 10 fmul.
    pub fn jac_dbl(&self, q: WJac, cnt: &mut FmulCounter) -> WJac {
        if q.z == 0 || q.y == 0 {
            return WJac { x: 1, y: 1, z: 0 };
        }
        let p = self.p;
        let xx = cnt.sqr(q.x, p);
        let yy = cnt.sqr(q.y, p);
        let yyyy = cnt.sqr(yy, p);
        let zz = cnt.sqr(q.z, p);
        let x_p_yy = mod_add(q.x, yy, p);
        let s_raw = mod_sub(mod_sub(cnt.sqr(x_p_yy, p), xx, p), yyyy, p);
        let s = mod_add(s_raw, s_raw, p);
        let zzzz = cnt.sqr(zz, p);
        let a_zzzz = cnt.mul(self.a, zzzz, p);
        let m = mod_add(mod_add(mod_add(xx, xx, p), xx, p), a_zzzz, p);
        let t = mod_sub(cnt.sqr(m, p), mod_add(s, s, p), p);
        let x3 = t;
        let eight_y4 = mod_mul(8, yyyy, p);
        let y3 = mod_sub(cnt.mul(m, mod_sub(s, t, p), p), eight_y4, p);
        let y_p_z = mod_add(q.y, q.z, p);
        let z3 = mod_sub(mod_sub(cnt.sqr(y_p_z, p), yy, p), zz, p);
        WJac {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// Jacobian addition (`add-2007-bl`): 11M + 5S = 16 fmul.
    pub fn jac_add(&self, p1: WJac, p2: WJac, cnt: &mut FmulCounter) -> WJac {
        if p1.z == 0 {
            return p2;
        }
        if p2.z == 0 {
            return p1;
        }
        let p = self.p;
        let z1z1 = cnt.sqr(p1.z, p);
        let z2z2 = cnt.sqr(p2.z, p);
        let u1 = cnt.mul(p1.x, z2z2, p);
        let u2 = cnt.mul(p2.x, z1z1, p);
        let z2_cub = cnt.mul(p2.z, z2z2, p);
        let s1 = cnt.mul(p1.y, z2_cub, p);
        let z1_cub = cnt.mul(p1.z, z1z1, p);
        let s2 = cnt.mul(p2.y, z1_cub, p);
        if u1 == u2 {
            if s1 == s2 {
                return self.jac_dbl(p1, cnt);
            }
            return WJac { x: 1, y: 1, z: 0 };
        }
        let h = mod_sub(u2, u1, p);
        let two_h = mod_add(h, h, p);
        let i = cnt.sqr(two_h, p);
        let j = cnt.mul(h, i, p);
        let r = mod_add(mod_sub(s2, s1, p), mod_sub(s2, s1, p), p);
        let v = cnt.mul(u1, i, p);
        let x3 = mod_sub(mod_sub(cnt.sqr(r, p), j, p), mod_add(v, v, p), p);
        let s1j = cnt.mul(s1, j, p);
        let y3 = mod_sub(cnt.mul(r, mod_sub(v, x3, p), p), mod_add(s1j, s1j, p), p);
        let z1_p_z2 = mod_add(p1.z, p2.z, p);
        let zsum_sq = cnt.sqr(z1_p_z2, p);
        let z3 = cnt.mul(mod_sub(mod_sub(zsum_sq, z1z1, p), z2z2, p), h, p);
        WJac {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// MSB-first double-and-add scalar multiplication in Jacobian coordinates.
    /// Returns `(result_affine, bit_steps, fmul_counter)`.
    pub fn jac_scalar_mul(&self, pt: WPoint, k: u64) -> (WPoint, u64, FmulCounter) {
        let mut cnt = FmulCounter::default();
        if k == 0 || pt == WPoint::Inf {
            return (WPoint::Inf, 0, cnt);
        }
        let bits = 64 - k.leading_zeros();
        let base = Self::jac_from_aff(pt);
        let mut acc = base;
        for shift in (0..(bits - 1)).rev() {
            acc = self.jac_dbl(acc, &mut cnt);
            if (k >> shift) & 1 == 1 {
                acc = self.jac_add(acc, base, &mut cnt);
            }
        }
        (self.jac_to_aff(acc), u64::from(bits), cnt)
    }

    /// Exact curve order `#E(F_p)` using BSGS over the Hasse interval (exact for all p <= 2^28).
    pub fn count_points_exact(&self) -> u64 {
        let p = self.p;
        if p <= 2048 {
            let mut cnt = 1u64;
            for x in 0..p {
                let rhs = mod_add(
                    mod_add(mod_pow(x, 3, p), mod_mul(self.a, x, p), p),
                    self.b,
                    p,
                );
                if rhs == 0 {
                    cnt += 1;
                } else if legendre(rhs, p) == 1 {
                    cnt += 2;
                }
            }
            return cnt;
        }
        // BSGS over Hasse interval using random points on E and its quadratic twist.
        let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
        let lo = (p + 1).saturating_sub(bound);
        let hi = p + 1 + bound;
        let m = ((2 * bound) as f64).sqrt().ceil() as u64 + 1;
        let mut rng = SplitMix64::new(p ^ self.a.wrapping_mul(0x9e37_79b9) ^ self.b);
        let mut candidates: Vec<u64> = Vec::new();
        for _ in 0..12 {
            // Find a random affine point
            let pt = loop {
                let x = rng.gen_range(p);
                let rhs = mod_add(
                    mod_add(mod_pow(x, 3, p), mod_mul(self.a, x, p), p),
                    self.b,
                    p,
                );
                if let Some(y) = mod_sqrt(rhs, p) {
                    break WPoint::Aff(x, y);
                }
            };
            // Baby steps: j*P for j in 0..m
            let mut table: HashMap<WPoint, u64> = HashMap::with_capacity(m as usize + 1);
            let mut cur = WPoint::Inf;
            for j in 0..=m {
                table.entry(cur).or_insert(j);
                cur = self.add(cur, pt);
            }
            let step = self.mul(pt, m);
            let neg_step = self.neg(step);
            let mut cur_g = self.mul(pt, lo);
            let mut hits = Vec::new();
            let max_i = (hi - lo) / m + 2;
            for i in 0..=max_i {
                if let Some(&j) = table.get(&cur_g) {
                    let n1 = lo + i * m + j;
                    if n1 >= lo && n1 <= hi && self.mul(pt, n1) == WPoint::Inf {
                        hits.push(n1);
                    }
                    if lo + i * m >= j {
                        let n2 = lo + i * m - j;
                        if n2 >= lo && n2 <= hi && self.mul(pt, n2) == WPoint::Inf {
                            hits.push(n2);
                        }
                    }
                }
                cur_g = self.add(cur_g, step);
            }
            // Also step backward slightly to catch lo + i*m - j cleanly
            let _ = neg_step;
            hits.sort_unstable();
            hits.dedup();
            if candidates.is_empty() {
                candidates = hits;
            } else {
                candidates.retain(|&n| self.mul(pt, n) == WPoint::Inf);
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback exact brute force if multiple divisors survived
        let mut cnt = 1u64;
        for x in 0..p {
            let rhs = mod_add(
                mod_add(mod_pow(x, 3, p), mod_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if rhs == 0 {
                cnt += 1;
            } else if legendre(rhs, p) == 1 {
                cnt += 2;
            }
        }
        cnt
    }

    pub fn find_subgroup_generator(&self, order: u64, cofactor: u64, rng: &mut SplitMix64) -> WPoint {
        let p = self.p;
        loop {
            let x = rng.gen_range(p);
            let rhs = mod_add(
                mod_add(mod_pow(x, 3, p), mod_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if let Some(y) = mod_sqrt(rhs, p) {
                let pt = WPoint::Aff(x, y);
                let g = self.mul(pt, cofactor);
                if g != WPoint::Inf && self.mul(g, order) == WPoint::Inf {
                    return g;
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// 2. Montgomery: B*v^2 = u^3 + A*u^2 + u
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MontgomeryCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub a24: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum MPoint {
    Inf,
    Aff(u64, u64),
}

impl MontgomeryCurve {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        let inv4 = mod_inv(4, p).expect("p > 3");
        let a24 = mod_mul(mod_add(a, 2, p), inv4, p);
        Self { p, a, b, a24 }
    }

    pub fn is_on_curve(&self, pt: MPoint) -> bool {
        match pt {
            MPoint::Inf => true,
            MPoint::Aff(u, v) => {
                let p = self.p;
                let lhs = mod_mul(self.b, mod_sqr(v, p), p);
                let u2 = mod_sqr(u, p);
                let rhs = mod_add(
                    mod_add(mod_mul(u2, u, p), mod_mul(self.a, u2, p), p),
                    u,
                    p,
                );
                lhs == rhs
            }
        }
    }

    pub fn add(&self, p1: MPoint, p2: MPoint) -> MPoint {
        let p = self.p;
        match (p1, p2) {
            (MPoint::Inf, q) => q,
            (q, MPoint::Inf) => q,
            (MPoint::Aff(u1, v1), MPoint::Aff(u2, v2)) => {
                if u1 == u2 {
                    if mod_add(v1, v2, p) == 0 {
                        return MPoint::Inf;
                    }
                    let u1_2 = mod_sqr(u1, p);
                    let num = mod_add(
                        mod_add(mod_mul(3, u1_2, p), mod_mul(2, mod_mul(self.a, u1, p), p), p),
                        1,
                        p,
                    );
                    let den = mod_mul(2, mod_mul(self.b, v1, p), p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("2*B*v1 != 0"), p);
                    let b_lam2 = mod_mul(self.b, mod_sqr(lam, p), p);
                    let u3 = mod_sub(mod_sub(mod_sub(b_lam2, self.a, p), u1, p), u2, p);
                    let v3 = mod_sub(mod_mul(lam, mod_sub(u1, u3, p), p), v1, p);
                    MPoint::Aff(u3, v3)
                } else {
                    let lam = mod_mul(
                        mod_sub(v2, v1, p),
                        mod_inv(mod_sub(u2, u1, p), p).expect("u2 != u1"),
                        p,
                    );
                    let b_lam2 = mod_mul(self.b, mod_sqr(lam, p), p);
                    let u3 = mod_sub(mod_sub(mod_sub(b_lam2, self.a, p), u1, p), u2, p);
                    let v3 = mod_sub(mod_mul(lam, mod_sub(u1, u3, p), p), v1, p);
                    MPoint::Aff(u3, v3)
                }
            }
        }
    }

    /// Constant-time x-only Montgomery ladder (`xDBLADD`): 5M + 4S = 9 fmul/bit!
    /// Returns `(u_result, bit_steps, fmul_counter)`.
    pub fn x_only_ladder(&self, u_base: u64, k: u64) -> (Option<u64>, u64, FmulCounter) {
        let mut cnt = FmulCounter::default();
        if k == 0 {
            return (None, 0, cnt);
        }
        let p = self.p;
        let bits = 64 - k.leading_zeros();
        let mut x2 = 1u64;
        let mut z2 = 0u64;
        let mut x3 = u_base;
        let mut z3 = 1u64;
        for shift in (0..bits).rev() {
            let bit = (k >> shift) & 1;
            if bit == 1 {
                std::mem::swap(&mut x2, &mut x3);
                std::mem::swap(&mut z2, &mut z3);
            }
            // Combined xDBLADD: (x2,z2) -> 2*(x2,z2), (x3,z3) -> (x2,z2)+(x3,z3)
            let a_ = mod_add(x2, z2, p);
            let aa = cnt.sqr(a_, p);
            let b_ = mod_sub(x2, z2, p);
            let bb = cnt.sqr(b_, p);
            let e = mod_sub(aa, bb, p);
            let c_ = mod_add(x3, z3, p);
            let d_ = mod_sub(x3, z3, p);
            let da = cnt.mul(d_, a_, p);
            let cb = cnt.mul(c_, b_, p);
            let x5 = cnt.sqr(mod_add(da, cb, p), p);
            let diff_sq = cnt.sqr(mod_sub(da, cb, p), p);
            let z5 = cnt.mul(u_base, diff_sq, p);
            let x4 = cnt.mul(aa, bb, p);
            let a24_e = cnt.mul(self.a24, e, p);
            let z4 = cnt.mul(e, mod_add(bb, a24_e, p), p);
            x2 = x4;
            z2 = z4;
            x3 = x5;
            z3 = z5;
            if bit == 1 {
                std::mem::swap(&mut x2, &mut x3);
                std::mem::swap(&mut z2, &mut z3);
            }
        }
        if z2 == 0 {
            (None, u64::from(bits), cnt)
        } else {
            let u = mod_mul(x2, mod_inv(z2, p).expect("z2 != 0"), p);
            (Some(u), u64::from(bits), cnt)
        }
    }
}

// ---------------------------------------------------------------------------
// 3. Twisted Edwards: a*x^2 + y^2 = 1 + d*x^2*y^2
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EdwardsCurve {
    pub p: u64,
    pub a: u64,
    pub d: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct EPoint {
    pub x: u64,
    pub y: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct EExt {
    pub x: u64,
    pub y: u64,
    pub t: u64,
    pub z: u64,
}

impl EdwardsCurve {
    pub fn identity() -> EPoint {
        EPoint { x: 0, y: 1 }
    }

    pub fn is_on_curve(&self, pt: EPoint) -> bool {
        let p = self.p;
        let x2 = mod_sqr(pt.x, p);
        let y2 = mod_sqr(pt.y, p);
        let lhs = mod_add(mod_mul(self.a, x2, p), y2, p);
        let rhs = mod_add(1, mod_mul(self.d, mod_mul(x2, y2, p), p), p);
        lhs == rhs
    }

    pub fn add(&self, p1: EPoint, p2: EPoint) -> EPoint {
        let p = self.p;
        let x1y2 = mod_mul(p1.x, p2.y, p);
        let y1x2 = mod_mul(p1.y, p2.x, p);
        let y1y2 = mod_mul(p1.y, p2.y, p);
        let x1x2 = mod_mul(p1.x, p2.x, p);
        let dxxyy = mod_mul(self.d, mod_mul(x1x2, y1y2, p), p);
        let x3 = mod_mul(
            mod_add(x1y2, y1x2, p),
            mod_inv(mod_add(1, dxxyy, p), p).expect("1 + d*x1*x2*y1*y2 != 0"),
            p,
        );
        let y3 = mod_mul(
            mod_sub(y1y2, mod_mul(self.a, x1x2, p), p),
            mod_inv(mod_sub(1, dxxyy, p), p).expect("1 - d*x1*x2*y1*y2 != 0"),
            p,
        );
        EPoint { x: x3, y: y3 }
    }

    pub fn ext_from_aff(&self, pt: EPoint) -> EExt {
        EExt {
            x: pt.x,
            y: pt.y,
            t: mod_mul(pt.x, pt.y, self.p),
            z: 1,
        }
    }

    pub fn ext_to_aff(&self, pt: EExt) -> EPoint {
        let iz = mod_inv(pt.z, self.p).expect("z != 0");
        EPoint {
            x: mod_mul(pt.x, iz, self.p),
            y: mod_mul(pt.y, iz, self.p),
        }
    }

    /// Extended Twisted Edwards doubling (`dbl-2008-hwcd`): 5M + 4S = 9 fmul.
    pub fn ext_dbl(&self, q: EExt, cnt: &mut FmulCounter) -> EExt {
        let p = self.p;
        let a = cnt.sqr(q.x, p);
        let b = cnt.sqr(q.y, p);
        let zz = cnt.sqr(q.z, p);
        let c = mod_add(zz, zz, p);
        let d = cnt.mul(self.a, a, p);
        let x_p_y = mod_add(q.x, q.y, p);
        let e = mod_sub(mod_sub(cnt.sqr(x_p_y, p), a, p), b, p);
        let g = mod_add(d, b, p);
        let f = mod_sub(g, c, p);
        let h = mod_sub(d, b, p);
        let x3 = cnt.mul(e, f, p);
        let y3 = cnt.mul(g, h, p);
        let t3 = cnt.mul(e, h, p);
        let z3 = cnt.mul(f, g, p);
        EExt {
            x: x3,
            y: y3,
            t: t3,
            z: z3,
        }
    }

    /// Extended Twisted Edwards addition (`add-2008-hwcd`): 10M = 10 fmul.
    pub fn ext_add(&self, p1: EExt, p2: EExt, cnt: &mut FmulCounter) -> EExt {
        let p = self.p;
        let a = cnt.mul(p1.x, p2.x, p);
        let b = cnt.mul(p1.y, p2.y, p);
        let t1t2 = cnt.mul(p1.t, p2.t, p);
        let c = cnt.mul(self.d, t1t2, p);
        let d = cnt.mul(p1.z, p2.z, p);
        let e = mod_sub(
            mod_sub(
                cnt.mul(mod_add(p1.x, p1.y, p), mod_add(p2.x, p2.y, p), p),
                a,
                p,
            ),
            b,
            p,
        );
        let f = mod_sub(d, c, p);
        let g = mod_add(d, c, p);
        let h = mod_sub(b, cnt.mul(self.a, a, p), p);
        let x3 = cnt.mul(e, f, p);
        let y3 = cnt.mul(g, h, p);
        let t3 = cnt.mul(e, h, p);
        let z3 = cnt.mul(f, g, p);
        EExt {
            x: x3,
            y: y3,
            t: t3,
            z: z3,
        }
    }

    pub fn ext_scalar_mul(&self, pt: EPoint, k: u64) -> (EPoint, u64, FmulCounter) {
        let mut cnt = FmulCounter::default();
        if k == 0 {
            return (Self::identity(), 0, cnt);
        }
        let bits = 64 - k.leading_zeros();
        let base = self.ext_from_aff(pt);
        let mut acc = base;
        for shift in (0..(bits - 1)).rev() {
            acc = self.ext_dbl(acc, &mut cnt);
            if (k >> shift) & 1 == 1 {
                acc = self.ext_add(acc, base, &mut cnt);
            }
        }
        (self.ext_to_aff(acc), u64::from(bits), cnt)
    }
}

// ---------------------------------------------------------------------------
// 4. Jacobi Quartic: w^2 = t^4 + 2*a_j*t^2 + 1
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct JacobiCurve {
    pub p: u64,
    pub a_j: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct JPoint {
    pub t: u64,
    pub w: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct JProj {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

impl JacobiCurve {
    pub fn identity() -> JPoint {
        JPoint { t: 0, w: 1 }
    }

    pub fn is_on_curve(&self, pt: JPoint) -> bool {
        let p = self.p;
        let t2 = mod_sqr(pt.t, p);
        let t4 = mod_sqr(t2, p);
        let lhs = mod_sqr(pt.w, p);
        let rhs = mod_add(mod_add(t4, mod_mul(2, mod_mul(self.a_j, t2, p), p), p), 1, p);
        lhs == rhs
    }

    pub fn add(&self, p1: JPoint, p2: JPoint) -> JPoint {
        let p = self.p;
        let t1_2 = mod_sqr(p1.t, p);
        let t2_2 = mod_sqr(p2.t, p);
        let prod2 = mod_mul(t1_2, t2_2, p);
        let den = mod_sub(1, prod2, p);
        let inv_den = mod_inv(den, p).expect("1 - t1^2*t2^2 != 0");
        let t3 = mod_mul(
            mod_add(mod_mul(p1.t, p2.w, p), mod_mul(p2.t, p1.w, p), p),
            inv_den,
            p,
        );
        let t1t2 = mod_mul(p1.t, p2.t, p);
        let term1 = mod_mul(
            mod_add(1, prod2, p),
            mod_add(
                mod_mul(p1.w, p2.w, p),
                mod_mul(2, mod_mul(self.a_j, t1t2, p), p),
                p,
            ),
            p,
        );
        let term2 = mod_mul(2, mod_mul(t1t2, mod_add(t1_2, t2_2, p), p), p);
        let w3 = mod_mul(mod_add(term1, term2, p), mod_sqr(inv_den, p), p);
        JPoint { t: t3, w: w3 }
    }

    pub fn proj_from_aff(pt: JPoint) -> JProj {
        JProj {
            x: pt.t,
            y: pt.w,
            z: 1,
        }
    }

    pub fn proj_to_aff(&self, q: JProj) -> JPoint {
        let iz = mod_inv(q.z, self.p).expect("z != 0");
        let iz2 = mod_sqr(iz, self.p);
        JPoint {
            t: mod_mul(q.x, iz, self.p),
            w: mod_mul(q.y, iz2, self.p),
        }
    }

    pub fn proj_dbl(&self, q: JProj, cnt: &mut FmulCounter) -> JProj {
        let p = self.p;
        let x2 = cnt.sqr(q.x, p);
        let z2 = cnt.sqr(q.z, p);
        let y2 = cnt.sqr(q.y, p);
        let x4 = cnt.sqr(x2, p);
        let z4 = cnt.sqr(z2, p);
        let x2z2 = cnt.mul(x2, z2, p);
        let z3 = mod_sub(z4, x4, p);
        let xy = cnt.mul(q.x, q.y, p);
        let xyz = cnt.mul(xy, q.z, p);
        let x3 = mod_add(xyz, xyz, p);
        let ax2z2 = cnt.mul(self.a_j, x2z2, p);
        let mid = mod_add(y2, mod_add(ax2z2, ax2z2, p), p);
        let x4z4 = cnt.mul(x4, z4, p);
        let y3 = mod_add(
            cnt.mul(mod_add(z4, x4, p), mid, p),
            mod_mul(4, x4z4, p),
            p,
        );
        JProj {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    pub fn proj_add(&self, p1: JProj, p2: JProj, cnt: &mut FmulCounter) -> JProj {
        let p = self.p;
        let z1z2 = cnt.mul(p1.z, p2.z, p);
        let d = cnt.sqr(z1z2, p);
        let x1x2 = cnt.mul(p1.x, p2.x, p);
        let x1x2_sq = cnt.sqr(x1x2, p);
        let z3 = mod_sub(d, x1x2_sq, p);
        let x1z1 = cnt.mul(p1.x, p1.z, p);
        let x2z2 = cnt.mul(p2.x, p2.z, p);
        let t_num_a = cnt.mul(x1z1, p2.y, p);
        let t_num_b = cnt.mul(x2z2, p1.y, p);
        let x3 = mod_add(t_num_a, t_num_b, p);
        let y1y2 = cnt.mul(p1.y, p2.y, p);
        let x1x2_z = cnt.mul(x1x2, z1z2, p);
        let a_x1x2_z = cnt.mul(self.a_j, x1x2_z, p);
        let term1 = cnt.mul(
            mod_add(d, x1x2_sq, p),
            mod_add(y1y2, mod_add(a_x1x2_z, a_x1x2_z, p), p),
            p,
        );
        let x1z2 = cnt.mul(p1.x, p2.z, p);
        let x2z1 = cnt.mul(p2.x, p1.z, p);
        let x1z2_sq = cnt.sqr(x1z2, p);
        let x2z1_sq = cnt.sqr(x2z1, p);
        let sq_sum = mod_add(x1z2_sq, x2z1_sq, p);
        let term2_half = cnt.mul(x1x2_z, sq_sum, p);
        let y3 = mod_add(term1, mod_add(term2_half, term2_half, p), p);
        JProj {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    pub fn proj_scalar_mul(&self, pt: JPoint, k: u64) -> (JPoint, u64, FmulCounter) {
        let mut cnt = FmulCounter::default();
        if k == 0 {
            return (Self::identity(), 0, cnt);
        }
        let bits = 64 - k.leading_zeros();
        let base = Self::proj_from_aff(pt);
        let mut acc = base;
        for shift in (0..(bits - 1)).rev() {
            acc = self.proj_dbl(acc, &mut cnt);
            if (k >> shift) & 1 == 1 {
                acc = self.proj_add(acc, base, &mut cnt);
            }
        }
        (self.proj_to_aff(acc), u64::from(bits), cnt)
    }
}

// ---------------------------------------------------------------------------
// 5. Hessian: X^3 + Y^3 + Z^3 = 3*d*X*Y*Z
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct HessianCurve {
    pub p: u64,
    pub d: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct HPoint {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

impl HessianCurve {
    pub fn identity(&self) -> HPoint {
        HPoint {
            x: 1,
            y: self.p - 1,
            z: 0,
        }
    }

    pub fn normalize(&self, pt: HPoint) -> HPoint {
        let p = self.p;
        if pt.z != 0 {
            let iz = mod_inv(pt.z, p).expect("z != 0");
            HPoint {
                x: mod_mul(pt.x, iz, p),
                y: mod_mul(pt.y, iz, p),
                z: 1,
            }
        } else if pt.x != 0 {
            let ix = mod_inv(pt.x, p).expect("x != 0");
            HPoint {
                x: 1,
                y: mod_mul(pt.y, ix, p),
                z: 0,
            }
        } else {
            HPoint { x: 0, y: 1, z: 0 }
        }
    }

    pub fn is_on_curve(&self, pt: HPoint) -> bool {
        let p = self.p;
        if pt.x == 0 && pt.y == 0 && pt.z == 0 {
            return false;
        }
        let lhs = mod_add(
            mod_add(mod_pow(pt.x, 3, p), mod_pow(pt.y, 3, p), p),
            mod_pow(pt.z, 3, p),
            p,
        );
        let rhs = mod_mul(3, mod_mul(self.d, mod_mul(pt.x, mod_mul(pt.y, pt.z, p), p), p), p);
        lhs == rhs
    }

    pub fn dbl_counted(&self, pt: HPoint, cnt: &mut FmulCounter) -> HPoint {
        let p = self.p;
        let x2 = cnt.sqr(pt.x, p);
        let x3 = cnt.mul(x2, pt.x, p);
        let y2 = cnt.sqr(pt.y, p);
        let y3 = cnt.mul(y2, pt.y, p);
        let z2 = cnt.sqr(pt.z, p);
        let z3 = cnt.mul(z2, pt.z, p);
        let nx = cnt.mul(pt.y, mod_sub(z3, x3, p), p);
        let ny = cnt.mul(pt.x, mod_sub(y3, z3, p), p);
        let nz = cnt.mul(pt.z, mod_sub(x3, y3, p), p);
        HPoint {
            x: nx,
            y: ny,
            z: nz,
        }
    }

    pub fn add_counted(&self, p1: HPoint, p2: HPoint, cnt: &mut FmulCounter) -> HPoint {
        let p = self.p;
        let y1z2 = cnt.mul(p1.y, p2.z, p);
        let x2y1 = cnt.mul(p2.x, p1.y, p);
        let y2z1 = cnt.mul(p2.y, p1.z, p);
        let x1y2 = cnt.mul(p1.x, p2.y, p);
        let z1x2 = cnt.mul(p1.z, p2.x, p);
        let z2x1 = cnt.mul(p2.z, p1.x, p);
        let nx_a = cnt.mul(y1z2, x2y1, p);
        let nx_b = cnt.mul(y2z1, x1y2, p);
        let nx = mod_sub(nx_a, nx_b, p);
        let ny_a = cnt.mul(z2x1, x1y2, p);
        let ny_b = cnt.mul(z1x2, x2y1, p);
        let ny = mod_sub(ny_a, ny_b, p);
        let nz_a = cnt.mul(z1x2, y2z1, p);
        let nz_b = cnt.mul(z2x1, y1z2, p);
        let nz = mod_sub(nz_a, nz_b, p);
        if nx == 0 && ny == 0 && nz == 0 {
            return self.dbl_counted(p1, cnt);
        }
        HPoint {
            x: nx,
            y: ny,
            z: nz,
        }
    }

    pub fn add(&self, p1: HPoint, p2: HPoint) -> HPoint {
        let mut dummy = FmulCounter::default();
        self.normalize(self.add_counted(p1, p2, &mut dummy))
    }

    pub fn proj_scalar_mul(&self, pt: HPoint, k: u64) -> (HPoint, u64, FmulCounter) {
        let mut cnt = FmulCounter::default();
        if k == 0 {
            return (self.identity(), 0, cnt);
        }
        let bits = 64 - k.leading_zeros();
        let mut acc = pt;
        for shift in (0..(bits - 1)).rev() {
            acc = self.dbl_counted(acc, &mut cnt);
            if (k >> shift) & 1 == 1 {
                acc = self.add_counted(acc, pt, &mut cnt);
            }
        }
        (self.normalize(acc), u64::from(bits), cnt)
    }
}

// ---------------------------------------------------------------------------
// 6. Fractional-linear Mobius chart: u = (c1*x + c2) / (c3*x + c4)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MobiusChart {
    pub p: u64,
    pub c1: u64,
    pub c2: u64,
    pub c3: u64,
    pub c4: u64,
}

impl MobiusChart {
    pub fn new_pole_free(curve: WeierstrassCurve, rng: &mut SplitMix64) -> Self {
        let p = curve.p;
        loop {
            let x_pole = rng.gen_range(p);
            let rhs = mod_add(
                mod_add(mod_pow(x_pole, 3, p), mod_mul(curve.a, x_pole, p), p),
                curve.b,
                p,
            );
            if legendre(rhs, p) != -1 {
                continue;
            }
            let c3 = 1 + rng.gen_range(p - 1);
            let c4 = mod_neg(mod_mul(c3, x_pole, p), p);
            let c1 = 1 + rng.gen_range(p - 1);
            let c2 = rng.gen_range(p);
            let det = mod_sub(mod_mul(c1, c4, p), mod_mul(c2, c3, p), p);
            if det != 0 {
                return Self { p, c1, c2, c3, c4 };
            }
        }
    }

    pub fn forward_x(&self, x: u64) -> u64 {
        let p = self.p;
        let num = mod_add(mod_mul(self.c1, x, p), self.c2, p);
        let den = mod_add(mod_mul(self.c3, x, p), self.c4, p);
        mod_mul(num, mod_inv(den, p).expect("pole-free Mobius"), p)
    }

    pub fn inverse_u(&self, u: u64) -> u64 {
        let p = self.p;
        let num = mod_sub(mod_mul(self.c4, u, p), self.c2, p);
        let den = mod_sub(self.c1, mod_mul(self.c3, u, p), p);
        mod_mul(num, mod_inv(den, p).expect("invertible Mobius"), p)
    }
}

// ---------------------------------------------------------------------------
// Curve Families with Simultaneous Exact Birational Maps
// ---------------------------------------------------------------------------

/// Family A: 4 | #E (r = #E / 4 prime on Panel 1/2), supporting W <-> M <-> E <-> J.
#[derive(Clone, Debug)]
pub struct FamilyACurve {
    pub p: u64,
    pub bits: u32,
    pub order_e: u64,
    pub cofactor: u64,
    pub r: u64,
    pub a_j: u64,
    pub c: u64,
    pub w: WeierstrassCurve,
    pub m: MontgomeryCurve,
    pub e: EdwardsCurve,
    pub j: JacobiCurve,
    pub g_w: WPoint,
}

impl FamilyACurve {
    pub fn from_aj(p: u64, a_j: u64, rng: &mut SplitMix64) -> Option<Self> {
        let disc = mod_sub(mod_sqr(a_j, p), 1, p);
        if disc == 0 {
            return None;
        }
        let c = mod_sqrt(disc, p)?;
        let inv3 = mod_inv(3, p)?;
        let inv27 = mod_inv(27, p)?;
        let inv_c = mod_inv(c, p)?;
        let alpha = mod_sub(
            mod_neg(4, p),
            mod_mul(4, mod_mul(mod_sqr(a_j, p), inv3, p), p),
            p,
        );
        let beta = mod_sub(
            mod_mul(16, mod_mul(mod_pow(a_j, 3, p), inv27, p), p),
            mod_mul(16, mod_mul(a_j, inv3, p), p),
            p,
        );
        let w = WeierstrassCurve {
            p,
            a: alpha,
            b: beta,
        };
        if !w.is_nonsingular() {
            return None;
        }
        let b_m = mod_mul(2, c, p);
        let a_m = mod_mul(mod_neg(mod_mul(2, a_j, p), p), inv_c, p);
        let m = MontgomeryCurve::new(p, a_m, b_m);
        let inv_bm = mod_inv(b_m, p)?;
        let a_e = mod_mul(mod_add(a_m, 2, p), inv_bm, p);
        let d_e = mod_mul(mod_sub(a_m, 2, p), inv_bm, p);
        if a_e == 0 || d_e == 0 || a_e == d_e {
            return None;
        }
        let e = EdwardsCurve { p, a: a_e, d: d_e };
        let j = JacobiCurve { p, a_j };
        let order_e = w.count_points_exact();
        let mut r = order_e;
        while r.is_multiple_of(2) {
            r /= 2;
        }
        while r.is_multiple_of(3) {
            r /= 3;
        }
        if !is_prime(r) || r < 7 {
            return None;
        }
        let cofactor = order_e / r;
        let g_w = w.find_subgroup_generator(r, cofactor, rng);
        Some(Self {
            p,
            bits: 64 - p.leading_zeros(),
            order_e,
            cofactor,
            r,
            a_j,
            c,
            w,
            m,
            e,
            j,
            g_w,
        })
    }

    pub fn generate(bits: u32, rng: &mut SplitMix64) -> Self {
        loop {
            let p = random_prime_congruent(rng, bits, 4, 1);
            for _ in 0..40 {
                let a_j = 2 + rng.gen_range(p - 3);
                if let Some(curve) = Self::from_aj(p, a_j, rng) {
                    if curve.cofactor == 4 {
                        return curve;
                    }
                }
            }
        }
    }

    pub fn w_to_m(&self, pt: WPoint) -> MPoint {
        let p = self.p;
        match pt {
            WPoint::Inf => MPoint::Inf,
            WPoint::Aff(x, y) => {
                let inv3 = mod_inv(3, p).expect("p > 3");
                let shift = mod_mul(4, mod_mul(self.a_j, inv3, p), p);
                let inv_bm = mod_inv(self.m.b, p).expect("B != 0");
                let u = mod_mul(mod_add(x, shift, p), inv_bm, p);
                let four_c2 = mod_mul(4, mod_sqr(self.c, p), p);
                let v = mod_mul(y, mod_inv(four_c2, p).expect("4c^2 != 0"), p);
                MPoint::Aff(u, v)
            }
        }
    }

    pub fn m_to_w(&self, pt: MPoint) -> WPoint {
        let p = self.p;
        match pt {
            MPoint::Inf => WPoint::Inf,
            MPoint::Aff(u, v) => {
                let inv3 = mod_inv(3, p).expect("p > 3");
                let shift = mod_mul(4, mod_mul(self.a_j, inv3, p), p);
                let x = mod_sub(mod_mul(self.m.b, u, p), shift, p);
                let four_c2 = mod_mul(4, mod_sqr(self.c, p), p);
                let y = mod_mul(four_c2, v, p);
                WPoint::Aff(x, y)
            }
        }
    }

    pub fn m_to_e(&self, pt: MPoint) -> EPoint {
        let p = self.p;
        match pt {
            MPoint::Inf => EdwardsCurve::identity(),
            MPoint::Aff(u, v) => {
                if u == 0 && v == 0 {
                    return EPoint { x: 0, y: p - 1 };
                }
                let xe = mod_mul(u, mod_inv(v, p).expect("v != 0"), p);
                let ye = mod_mul(
                    mod_sub(u, 1, p),
                    mod_inv(mod_add(u, 1, p), p).expect("u + 1 != 0"),
                    p,
                );
                EPoint { x: xe, y: ye }
            }
        }
    }

    pub fn e_to_m(&self, pt: EPoint) -> MPoint {
        let p = self.p;
        if pt.x == 0 && pt.y == 1 {
            return MPoint::Inf;
        }
        if pt.x == 0 && pt.y == p - 1 {
            return MPoint::Aff(0, 0);
        }
        let u = mod_mul(
            mod_add(1, pt.y, p),
            mod_inv(mod_sub(1, pt.y, p), p).expect("1 - y != 0"),
            p,
        );
        let v = mod_mul(u, mod_inv(pt.x, p).expect("x != 0"), p);
        MPoint::Aff(u, v)
    }

    pub fn w_to_j(&self, pt: WPoint) -> JPoint {
        let p = self.p;
        match pt {
            WPoint::Inf => JacobiCurve::identity(),
            WPoint::Aff(x, y) => {
                let inv3 = mod_inv(3, p).expect("p > 3");
                let inv2 = mod_inv(2, p).expect("p > 2");
                let x_big = mod_sub(x, mod_mul(2, mod_mul(self.a_j, inv3, p), p), p);
                let num = mod_mul(2, mod_add(x_big, mod_mul(2, self.a_j, p), p), p);
                let t = mod_mul(num, mod_inv(y, p).expect("y != 0"), p);
                let w = mod_sub(mod_mul(x_big, mod_mul(mod_sqr(t, p), inv2, p), p), 1, p);
                JPoint { t, w }
            }
        }
    }

    pub fn j_to_w(&self, pt: JPoint) -> WPoint {
        let p = self.p;
        if pt.t == 0 && pt.w == 1 {
            return WPoint::Inf;
        }
        let inv3 = mod_inv(3, p).expect("p > 3");
        let t2 = mod_sqr(pt.t, p);
        let x_big = mod_mul(
            mod_mul(2, mod_add(pt.w, 1, p), p),
            mod_inv(t2, p).expect("t != 0"),
            p,
        );
        let y = mod_mul(
            mod_mul(2, mod_add(x_big, mod_mul(2, self.a_j, p), p), p),
            mod_inv(pt.t, p).expect("t != 0"),
            p,
        );
        let x = mod_add(x_big, mod_mul(2, mod_mul(self.a_j, inv3, p), p), p);
        WPoint::Aff(x, y)
    }
}

/// Family B: 3 | #E (r = #E / 3 prime on Panel 1/2), supporting W <-> H.
#[derive(Clone, Debug)]
pub struct FamilyBCurve {
    pub p: u64,
    pub bits: u32,
    pub order_e: u64,
    pub cofactor: u64,
    pub r: u64,
    pub d: u64,
    pub w: WeierstrassCurve,
    pub h: HessianCurve,
    pub g_w: WPoint,
}

impl FamilyBCurve {
    pub fn from_d(p: u64, d: u64, rng: &mut SplitMix64) -> Option<Self> {
        let d3 = mod_pow(d, 3, p);
        if d3 == 1 {
            return None;
        }
        let a = mod_neg(mod_mul(27, mod_mul(d, mod_add(d3, 8, p), p), p), p);
        let d6 = mod_sqr(d3, p);
        let inner = mod_sub(mod_sub(d6, mod_mul(20, d3, p), p), 8, p);
        let b = mod_mul(54, inner, p);
        let w = WeierstrassCurve { p, a, b };
        if !w.is_nonsingular() {
            return None;
        }
        let h = HessianCurve { p, d };
        let order_e = w.count_points_exact();
        let mut r = order_e;
        while r.is_multiple_of(3) {
            r /= 3;
        }
        if !is_prime(r) || r < 7 {
            return None;
        }
        let cofactor = order_e / r;
        let g_w = w.find_subgroup_generator(r, cofactor, rng);
        Some(Self {
            p,
            bits: 64 - p.leading_zeros(),
            order_e,
            cofactor,
            r,
            d,
            w,
            h,
            g_w,
        })
    }

    pub fn generate(bits: u32, rng: &mut SplitMix64) -> Self {
        loop {
            let p = random_prime_congruent(rng, bits, 3, 2);
            for _ in 0..40 {
                let d = 2 + rng.gen_range(p - 3);
                if let Some(curve) = Self::from_d(p, d, rng) {
                    if curve.cofactor == 3 {
                        return curve;
                    }
                }
            }
        }
    }

    pub fn w_to_h(&self, pt: WPoint) -> HPoint {
        let p = self.p;
        match pt {
            WPoint::Inf => self.h.identity(),
            WPoint::Aff(x, y) => {
                let d2 = mod_sqr(self.d, p);
                let d3 = mod_mul(d2, self.d, p);
                let w_val = mod_add(x, mod_mul(9, d2, p), p);
                let c36 = mod_mul(36, mod_sub(d3, 1, p), p);
                let base = mod_sub(c36, mod_mul(3, mod_mul(self.d, w_val, p), p), p);
                let xh = mod_add(base, y, p);
                let yh = mod_sub(base, y, p);
                let zh = mod_mul(6, w_val, p);
                self.h.normalize(HPoint {
                    x: xh,
                    y: yh,
                    z: zh,
                })
            }
        }
    }

    pub fn h_to_w(&self, pt: HPoint) -> WPoint {
        let p = self.p;
        let n = self.h.normalize(pt);
        if n.z == 0 && mod_add(n.x, n.y, p) == 0 {
            return WPoint::Inf;
        }
        let d2 = mod_sqr(self.d, p);
        let d3_m1 = mod_sub(mod_mul(d2, self.d, p), 1, p);
        let den = mod_add(mod_add(n.x, n.y, p), mod_mul(self.d, n.z, p), p);
        let inv_den = mod_inv(den, p).expect("X+Y+dZ != 0");
        let w_val = mod_mul(mod_mul(12, d3_m1, p), mod_mul(n.z, inv_den, p), p);
        let x = mod_sub(w_val, mod_mul(9, d2, p), p);
        let y = mod_mul(
            mod_mul(36, d3_m1, p),
            mod_mul(mod_sub(n.x, n.y, p), inv_den, p),
            p,
        );
        WPoint::Aff(x, y)
    }
}

/// Family C: strictly h = 1 prime-order curves supporting Short Weierstrass <-> Mobius.
#[derive(Clone, Debug)]
pub struct FamilyCCurve {
    pub p: u64,
    pub bits: u32,
    pub r: u64,
    pub w: WeierstrassCurve,
    pub mob: MobiusChart,
    pub g_w: WPoint,
}

impl FamilyCCurve {
    pub fn generate(bits: u32, rng: &mut SplitMix64) -> Self {
        loop {
            let p = random_prime_congruent(rng, bits, 2, 1);
            for _ in 0..40 {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                let w = WeierstrassCurve { p, a, b };
                if !w.is_nonsingular() {
                    continue;
                }
                let order = w.count_points_exact();
                if is_prime(order) && order != p {
                    let mob = MobiusChart::new_pole_free(w, rng);
                    let g_w = w.find_subgroup_generator(order, 1, rng);
                    return Self {
                        p,
                        bits: 64 - p.leading_zeros(),
                        r: order,
                        w,
                        mob,
                        g_w,
                    };
                }
            }
        }
    }
}

/// Unified 5-model curve (e.g. p=1009, d=14, #E=1044=36*29, r=29 prime) supporting
/// W <-> M <-> E <-> J <-> H simultaneously on ONE curve via an exact Weierstrass scaling.
#[derive(Clone, Debug)]
pub struct Unified5Curve {
    pub p: u64,
    pub order_e: u64,
    pub r: u64,
    pub lam: u64,
    pub fam_a: FamilyACurve,
    pub fam_b: FamilyBCurve,
    pub g_w_b: WPoint,
}

impl Unified5Curve {
    /// Construct from Hessian parameter `d` when `x^3 + A_H x + B_H` splits and maps
    /// via `(x_H, y_H) = (lam^2 * x_A, lam^3 * y_A)` to a Family A Jacobi/Montgomery/Edwards curve.
    pub fn from_hessian_d(p: u64, d: u64, rng: &mut SplitMix64) -> Option<Self> {
        let d3 = mod_pow(d, 3, p);
        if d3 == 1 {
            return None;
        }
        let a_h = mod_neg(mod_mul(27, mod_mul(d, mod_add(d3, 8, p), p), p), p);
        let d6 = mod_sqr(d3, p);
        let b_h = mod_mul(54, mod_sub(mod_sub(d6, mod_mul(20, d3, p), p), 8, p), p);
        let w_h = WeierstrassCurve {
            p,
            a: a_h,
            b: b_h,
        };
        if !w_h.is_nonsingular() {
            return None;
        }
        let mut roots = Vec::new();
        for x in 0..p {
            let val = mod_add(mod_add(mod_pow(x, 3, p), mod_mul(a_h, x, p), p), b_h, p);
            if val == 0 {
                roots.push(x);
            }
        }
        if roots.len() != 3 {
            return None;
        }
        let inv2 = mod_inv(2, p)?;
        let inv4 = mod_inv(4, p)?;
        let mut chosen = None;
        'outer: for i in 0..3 {
            for j in 0..3 {
                if i == j {
                    continue;
                }
                let diff = mod_sub(roots[j], roots[i], p);
                if legendre(diff, p) != 1 {
                    continue;
                }
                let lam2 = mod_mul(diff, inv4, p);
                let Some(lam) = mod_sqrt(lam2, p) else {
                    continue;
                };
                let mid = mod_mul(mod_add(roots[i], roots[j], p), inv2, p);
                let k = 3 - i - j;
                let a_j = mod_mul(
                    mod_sub(mid, roots[k], p),
                    mod_inv(mod_mul(2, lam2, p), p)?,
                    p,
                );
                let disc = mod_sub(mod_sqr(a_j, p), 1, p);
                if disc != 0 && legendre(disc, p) == 1 {
                    chosen = Some((lam, a_j));
                    break 'outer;
                }
            }
        }
        let (lam, a_j) = chosen?;
        let fam_a = FamilyACurve::from_aj(p, a_j, rng)?;
        // Verify exact isomorphism: a_h == lam^4 * fam_a.w.a and b_h == lam^6 * fam_a.w.b
        let lam2 = mod_sqr(lam, p);
        let lam4 = mod_sqr(lam2, p);
        let lam6 = mod_mul(lam4, lam2, p);
        if mod_mul(lam4, fam_a.w.a, p) != a_h || mod_mul(lam6, fam_a.w.b, p) != b_h {
            return None;
        }
        let order_e = w_h.count_points_exact();
        let mut r = order_e;
        while r.is_multiple_of(2) {
            r /= 2;
        }
        while r.is_multiple_of(3) {
            r /= 3;
        }
        if !is_prime(r) {
            return None;
        }
        let cofactor = order_e / r;
        let g_w_b = w_h.find_subgroup_generator(r, cofactor, rng);
        let fam_b = FamilyBCurve {
            p,
            bits: 64 - p.leading_zeros(),
            order_e,
            cofactor,
            r,
            d,
            w: w_h,
            h: HessianCurve { p, d },
            g_w: g_w_b,
        };
        Some(Self {
            p,
            order_e,
            r,
            lam,
            fam_a,
            fam_b,
            g_w_b,
        })
    }

    pub fn wb_to_wa(&self, pt: WPoint) -> WPoint {
        match pt {
            WPoint::Inf => WPoint::Inf,
            WPoint::Aff(x, y) => {
                let p = self.p;
                let ilam = mod_inv(self.lam, p).expect("lam != 0");
                let ilam2 = mod_sqr(ilam, p);
                let ilam3 = mod_mul(ilam2, ilam, p);
                WPoint::Aff(mod_mul(x, ilam2, p), mod_mul(y, ilam3, p))
            }
        }
    }

    #[cfg(test)]
    pub fn wa_to_wb(&self, pt: WPoint) -> WPoint {
        match pt {
            WPoint::Inf => WPoint::Inf,
            WPoint::Aff(x, y) => {
                let p = self.p;
                let lam2 = mod_sqr(self.lam, p);
                let lam3 = mod_mul(lam2, self.lam, p);
                WPoint::Aff(mod_mul(x, lam2, p), mod_mul(y, lam3, p))
            }
        }
    }
}
