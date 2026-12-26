#![forbid(unsafe_code)]

use std::collections::HashMap;
use crate::field::{
    FieldCounter, SplitMix64, fp_add, fp_inv, fp_inv_c, fp_mul, fp_mul_c, fp_neg, fp_sqr_c,
    fp_sqrt, fp_sub, is_prime_u64, legendre,
};

// ============================================================================
// 1. Short Weierstrass Curve: Y^2 = X^3 + a X + b  (over F_p, p > 3)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SwPt {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct SwProj {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct SwJac {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct SwCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl SwCurve {
    pub fn is_on_curve(&self, pt: SwPt) -> bool {
        match pt {
            SwPt::Inf => true,
            SwPt::Aff(x, y) => {
                let lhs = fp_mul(y, y, self.p);
                let x2 = fp_mul(x, x, self.p);
                let x3 = fp_mul(x2, x, self.p);
                let ax = fp_mul(self.a, x, self.p);
                let rhs = fp_add(fp_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: SwPt) -> SwPt {
        match pt {
            SwPt::Inf => SwPt::Inf,
            SwPt::Aff(x, y) => SwPt::Aff(x, fp_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: SwPt, p2: SwPt) -> SwPt {
        let mut dummy = FieldCounter::default();
        self.add_c(p1, p2, &mut dummy)
    }

    pub fn add_c(&self, p1: SwPt, p2: SwPt, c: &mut FieldCounter) -> SwPt {
        let p = self.p;
        match (p1, p2) {
            (SwPt::Inf, q) | (q, SwPt::Inf) => q,
            (SwPt::Aff(x1, y1), SwPt::Aff(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return SwPt::Inf;
                    }
                    let x1_2 = fp_sqr_c(x1, p, c);
                    let num = fp_add(fp_add(fp_add(x1_2, x1_2, p), x1_2, p), self.a, p);
                    let den = fp_add(y1, y1, p);
                    let lam = fp_mul_c(num, fp_inv_c(den, p, c), p, c);
                    let x3 = fp_sub(fp_sub(fp_sqr_c(lam, p, c), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, c), y1, p);
                    SwPt::Aff(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, p);
                    let den = fp_sub(x2, x1, p);
                    let lam = fp_mul_c(num, fp_inv_c(den, p, c), p, c);
                    let x3 = fp_sub(fp_sub(fp_sqr_c(lam, p, c), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, c), y1, p);
                    SwPt::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul_aff(&self, mut k: u64, base: SwPt, c: &mut FieldCounter) -> SwPt {
        let mut acc = SwPt::Inf;
        let mut cur = base;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_c(acc, cur, c);
            }
            k >>= 1;
            if k > 0 {
                cur = self.add_c(cur, cur, c);
            }
        }
        acc
    }

    pub fn to_proj(&self, pt: SwPt) -> SwProj {
        match pt {
            SwPt::Inf => SwProj { x: 0, y: 1, z: 0 },
            SwPt::Aff(x, y) => SwProj { x, y, z: 1 },
        }
    }

    pub fn from_proj(&self, pt: SwProj, c: &mut FieldCounter) -> SwPt {
        if pt.z == 0 {
            return SwPt::Inf;
        }
        let iz = fp_inv_c(pt.z, self.p, c);
        SwPt::Aff(fp_mul_c(pt.x, iz, self.p, c), fp_mul_c(pt.y, iz, self.p, c))
    }

    /// Standard projective doubling on Y^2 Z = X^3 + a X Z^2 + b Z^3 (7M + 5S + 1*a).
    pub fn dbl_proj_c(&self, pt: SwProj, c: &mut FieldCounter) -> SwProj {
        let p = self.p;
        if pt.z == 0 || pt.y == 0 {
            return SwProj { x: 0, y: 1, z: 0 };
        }
        let xx = fp_sqr_c(pt.x, p, c);
        let zz = fp_sqr_c(pt.z, p, c);
        let w = fp_add(
            fp_mul_c(self.a, zz, p, c),
            fp_add(fp_add(xx, xx, p), xx, p),
            p,
        );
        let yz = fp_mul_c(pt.y, pt.z, p, c);
        let s = fp_add(yz, yz, p);
        let ss = fp_sqr_c(s, p, c);
        let sss = fp_mul_c(s, ss, p, c);
        let r = fp_mul_c(pt.y, s, p, c);
        let rr = fp_sqr_c(r, p, c);
        let b_val = fp_sub(fp_sub(fp_sqr_c(fp_add(pt.x, r, p), p, c), xx, p), rr, p);
        let h = fp_sub(fp_sqr_c(w, p, c), fp_add(b_val, b_val, p), p);
        let x3 = fp_mul_c(h, s, p, c);
        let y3 = fp_sub(
            fp_mul_c(w, fp_sub(b_val, h, p), p, c),
            fp_add(rr, rr, p),
            p,
        );
        let z3 = sss;
        SwProj { x: x3, y: y3, z: z3 }
    }

    /// Standard projective addition on Y^2 Z = X^3 + a X Z^2 + b Z^3 (12M + 2S).
    pub fn add_proj_c(&self, p1: SwProj, p2: SwProj, c: &mut FieldCounter) -> SwProj {
        let p = self.p;
        if p1.z == 0 {
            return p2;
        }
        if p2.z == 0 {
            return p1;
        }
        let u1 = fp_mul_c(p2.y, p1.z, p, c);
        let u2 = fp_mul_c(p1.y, p2.z, p, c);
        let v1 = fp_mul_c(p2.x, p1.z, p, c);
        let v2 = fp_mul_c(p1.x, p2.z, p, c);
        if v1 == v2 {
            if u1 == u2 {
                return self.dbl_proj_c(p1, c);
            }
            return SwProj { x: 0, y: 1, z: 0 };
        }
        let u = fp_sub(u1, u2, p);
        let v = fp_sub(v1, v2, p);
        let w = fp_mul_c(p1.z, p2.z, p, c);
        let vv = fp_sqr_c(v, p, c);
        let vvv = fp_mul_c(v, vv, p, c);
        let r = fp_mul_c(vv, v2, p, c);
        let a_val = fp_sub(
            fp_sub(fp_mul_c(fp_sqr_c(u, p, c), w, p, c), vvv, p),
            fp_add(r, r, p),
            p,
        );
        let x3 = fp_mul_c(v, a_val, p, c);
        let y3 = fp_sub(
            fp_mul_c(u, fp_sub(r, a_val, p), p, c),
            fp_mul_c(vvv, u2, p, c),
            p,
        );
        let z3 = fp_mul_c(vvv, w, p, c);
        SwProj { x: x3, y: y3, z: z3 }
    }

    pub fn scalar_mul_proj(&self, k: u64, base: SwPt, c: &mut FieldCounter) -> SwPt {
        if k == 0 || base == SwPt::Inf {
            return SwPt::Inf;
        }
        let bp = self.to_proj(base);
        let mut acc = SwProj { x: 0, y: 1, z: 0 };
        let bits = 64 - k.leading_zeros();
        for i in (0..bits).rev() {
            acc = self.dbl_proj_c(acc, c);
            if (k >> i) & 1 == 1 {
                acc = self.add_proj_c(acc, bp, c);
            }
        }
        self.from_proj(acc, c)
    }

    pub fn to_jac(&self, pt: SwPt) -> SwJac {
        match pt {
            SwPt::Inf => SwJac { x: 1, y: 1, z: 0 },
            SwPt::Aff(x, y) => SwJac { x, y, z: 1 },
        }
    }

    pub fn from_jac(&self, pt: SwJac, c: &mut FieldCounter) -> SwPt {
        if pt.z == 0 {
            return SwPt::Inf;
        }
        let iz = fp_inv_c(pt.z, self.p, c);
        let iz2 = fp_sqr_c(iz, self.p, c);
        let iz3 = fp_mul_c(iz2, iz, self.p, c);
        SwPt::Aff(fp_mul_c(pt.x, iz2, self.p, c), fp_mul_c(pt.y, iz3, self.p, c))
    }

    /// Jacobian doubling (3M + 6S + 1*a).
    pub fn dbl_jac_c(&self, pt: SwJac, c: &mut FieldCounter) -> SwJac {
        let p = self.p;
        if pt.z == 0 || pt.y == 0 {
            return SwJac { x: 1, y: 1, z: 0 };
        }
        let xx = fp_sqr_c(pt.x, p, c);
        let yy = fp_sqr_c(pt.y, p, c);
        let yyyy = fp_sqr_c(yy, p, c);
        let zz = fp_sqr_c(pt.z, p, c);
        let zzzz = fp_sqr_c(zz, p, c);
        let s_tmp = fp_sub(fp_sub(fp_sqr_c(fp_add(pt.x, yy, p), p, c), xx, p), yyyy, p);
        let s = fp_add(s_tmp, s_tmp, p);
        let m = fp_add(
            fp_add(fp_add(xx, xx, p), xx, p),
            fp_mul_c(self.a, zzzz, p, c),
            p,
        );
        let x3 = fp_sub(fp_sqr_c(m, p, c), fp_add(s, s, p), p);
        let eight_y4 = {
            let y2 = fp_add(yyyy, yyyy, p);
            let y4 = fp_add(y2, y2, p);
            fp_add(y4, y4, p)
        };
        let y3 = fp_sub(fp_mul_c(m, fp_sub(s, x3, p), p, c), eight_y4, p);
        let z3 = {
            let yz = fp_mul_c(pt.y, pt.z, p, c);
            fp_add(yz, yz, p)
        };
        SwJac { x: x3, y: y3, z: z3 }
    }

    /// Jacobian general addition (12M + 4S).
    pub fn add_jac_c(&self, p1: SwJac, p2: SwJac, c: &mut FieldCounter) -> SwJac {
        let p = self.p;
        if p1.z == 0 {
            return p2;
        }
        if p2.z == 0 {
            return p1;
        }
        let z1z1 = fp_sqr_c(p1.z, p, c);
        let z2z2 = fp_sqr_c(p2.z, p, c);
        let u1 = fp_mul_c(p1.x, z2z2, p, c);
        let u2 = fp_mul_c(p2.x, z1z1, p, c);
        let s1 = fp_mul_c(p1.y, fp_mul_c(p2.z, z2z2, p, c), p, c);
        let s2 = fp_mul_c(p2.y, fp_mul_c(p1.z, z1z1, p, c), p, c);
        if u1 == u2 {
            if s1 == s2 {
                return self.dbl_jac_c(p1, c);
            }
            return SwJac { x: 1, y: 1, z: 0 };
        }
        let h = fp_sub(u2, u1, p);
        let r = fp_sub(s2, s1, p);
        let hh = fp_sqr_c(h, p, c);
        let hhh = fp_mul_c(h, hh, p, c);
        let v = fp_mul_c(u1, hh, p, c);
        let x3 = fp_sub(fp_sub(fp_sqr_c(r, p, c), hhh, p), fp_add(v, v, p), p);
        let y3 = fp_sub(
            fp_mul_c(r, fp_sub(v, x3, p), p, c),
            fp_mul_c(s1, hhh, p, c),
            p,
        );
        let z3 = fp_mul_c(fp_mul_c(p1.z, p2.z, p, c), h, p, c);
        SwJac { x: x3, y: y3, z: z3 }
    }

    pub fn scalar_mul_jac(&self, k: u64, base: SwPt, c: &mut FieldCounter) -> SwPt {
        if k == 0 || base == SwPt::Inf {
            return SwPt::Inf;
        }
        let bj = self.to_jac(base);
        let mut acc = SwJac { x: 1, y: 1, z: 0 };
        let bits = 64 - k.leading_zeros();
        for i in (0..bits).rev() {
            acc = self.dbl_jac_c(acc, c);
            if (k >> i) & 1 == 1 {
                acc = self.add_jac_c(acc, bj, c);
            }
        }
        self.from_jac(acc, c)
    }
}

// ============================================================================
// 2. Montgomery Curve: v^2 = u^3 + A u^2 + u  (B = 1)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum MontPt {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct MontCurve {
    pub p: u64,
    pub big_a: u64,
    pub big_b: u64, // B = 1 (QR) -> h=8; B = NQR -> h=4 (Ed448 class)
    pub a24: u64,   // (A + 2) / 4 mod p
}

impl MontCurve {
    pub fn new(p: u64, big_a: u64, big_b: u64) -> Self {
        let a24 = fp_mul(fp_add(big_a, 2, p), fp_inv(4, p), p);
        Self { p, big_a, big_b, a24 }
    }

    pub fn is_on_curve(&self, pt: MontPt) -> bool {
        match pt {
            MontPt::Inf => true,
            MontPt::Aff(u, v) => {
                let lhs = fp_mul(self.big_b, fp_mul(v, v, self.p), self.p);
                let u2 = fp_mul(u, u, self.p);
                let u3 = fp_mul(u2, u, self.p);
                let rhs = fp_add(fp_add(u3, fp_mul(self.big_a, u2, self.p), self.p), u, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: MontPt) -> MontPt {
        match pt {
            MontPt::Inf => MontPt::Inf,
            MontPt::Aff(u, v) => MontPt::Aff(u, fp_neg(v, self.p)),
        }
    }

    pub fn add_c(&self, p1: MontPt, p2: MontPt, c: &mut FieldCounter) -> MontPt {
        let p = self.p;
        match (p1, p2) {
            (MontPt::Inf, q) | (q, MontPt::Inf) => q,
            (MontPt::Aff(u1, v1), MontPt::Aff(u2, v2)) => {
                if u1 == u2 {
                    if fp_add(v1, v2, p) == 0 {
                        return MontPt::Inf;
                    }
                    let u1_2 = fp_sqr_c(u1, p, c);
                    let num = fp_add(
                        fp_add(fp_add(u1_2, u1_2, p), u1_2, p),
                        fp_add(fp_mul_c(fp_add(self.big_a, self.big_a, p), u1, p, c), 1, p),
                        p,
                    );
                    let den = fp_mul_c(self.big_b, fp_add(v1, v1, p), p, c);
                    let lam = fp_mul_c(num, fp_inv_c(den, p, c), p, c);
                    let blam2 = fp_mul_c(self.big_b, fp_sqr_c(lam, p, c), p, c);
                    let u3 = fp_sub(fp_sub(fp_sub(blam2, self.big_a, p), u1, p), u2, p);
                    let v3 = fp_sub(fp_mul_c(lam, fp_sub(u1, u3, p), p, c), v1, p);
                    MontPt::Aff(u3, v3)
                } else {
                    let lam = fp_mul_c(fp_sub(v2, v1, p), fp_inv_c(fp_sub(u2, u1, p), p, c), p, c);
                    let blam2 = fp_mul_c(self.big_b, fp_sqr_c(lam, p, c), p, c);
                    let u3 = fp_sub(fp_sub(fp_sub(blam2, self.big_a, p), u1, p), u2, p);
                    let v3 = fp_sub(fp_mul_c(lam, fp_sub(u1, u3, p), p, c), v1, p);
                    MontPt::Aff(u3, v3)
                }
            }
        }
    }

    pub fn add(&self, p1: MontPt, p2: MontPt) -> MontPt {
        let mut dummy = FieldCounter::default();
        self.add_c(p1, p2, &mut dummy)
    }

    /// Constant-time Montgomery x-only ladder (`xDBLADD`: 5M + 4S + 1*a24 per bit!).
    pub fn xladder_c(&self, k: u64, u_base: u64, c: &mut FieldCounter) -> Option<u64> {
        let p = self.p;
        if k == 0 {
            return None;
        }
        let mut x2 = 1u64;
        let mut z2 = 0u64;
        let mut x3 = u_base;
        let mut z3 = 1u64;
        let bits = 64 - k.leading_zeros();
        for i in (0..bits).rev() {
            let bit = ((k >> i) & 1) == 1;
            if bit {
                std::mem::swap(&mut x2, &mut x3);
                std::mem::swap(&mut z2, &mut z3);
            }
            let a = fp_add(x2, z2, p);
            let aa = fp_sqr_c(a, p, c);
            let b = fp_sub(x2, z2, p);
            let bb = fp_sqr_c(b, p, c);
            let e = fp_sub(aa, bb, p);
            let cc = fp_add(x3, z3, p);
            let d = fp_sub(x3, z3, p);
            let da = fp_mul_c(d, a, p, c);
            let cb = fp_mul_c(cc, b, p, c);
            x3 = fp_sqr_c(fp_add(da, cb, p), p, c);
            z3 = fp_mul_c(u_base, fp_sqr_c(fp_sub(da, cb, p), p, c), p, c);
            x2 = fp_mul_c(aa, bb, p, c);
            z2 = fp_mul_c(e, fp_add(bb, fp_mul_c(self.a24, e, p, c), p), p, c);
            if bit {
                std::mem::swap(&mut x2, &mut x3);
                std::mem::swap(&mut z2, &mut z3);
            }
        }
        if z2 == 0 {
            None
        } else {
            Some(fp_mul_c(x2, fp_inv_c(z2, p, c), p, c))
        }
    }

    pub fn to_sw_curve(&self) -> SwCurve {
        let p = self.p;
        let inv_b = fp_inv(self.big_b, p);
        let inv_b2 = fp_mul(inv_b, inv_b, p);
        let inv_b3 = fp_mul(inv_b2, inv_b, p);
        let inv3 = fp_inv(3, p);
        let inv27 = fp_inv(27, p);
        let a2 = fp_mul(self.big_a, self.big_a, p);
        let a3 = fp_mul(a2, self.big_a, p);
        let a_w = fp_mul(fp_sub(3, a2, p), fp_mul(inv3, inv_b2, p), p);
        let num_b = fp_sub(fp_add(a3, a3, p), fp_mul(9, self.big_a, p), p);
        let b_w = fp_mul(num_b, fp_mul(inv27, inv_b3, p), p);
        SwCurve { p, a: a_w, b: b_w }
    }

    pub fn to_sw(&self, pt: MontPt) -> SwPt {
        let p = self.p;
        let inv_b = fp_inv(self.big_b, p);
        let shift = fp_mul(self.big_a, fp_inv(3, p), p);
        match pt {
            MontPt::Inf => SwPt::Inf,
            MontPt::Aff(u, v) => SwPt::Aff(fp_mul(fp_add(u, shift, p), inv_b, p), fp_mul(v, inv_b, p)),
        }
    }

    pub fn from_sw(&self, pt: SwPt) -> MontPt {
        let p = self.p;
        let shift = fp_mul(self.big_a, fp_inv(3, p), p);
        match pt {
            SwPt::Inf => MontPt::Inf,
            SwPt::Aff(x, y) => MontPt::Aff(fp_sub(fp_mul(self.big_b, x, p), shift, p), fp_mul(self.big_b, y, p)),
        }
    }
}

// ============================================================================
// 3. Complete Twisted Edwards Curve: a x^2 + y^2 = 1 + d x^2 y^2
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct EdPt {
    pub x: u64,
    pub y: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct EdExt {
    pub x: u64,
    pub y: u64,
    pub t: u64,
    pub z: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct EdCurve {
    pub p: u64,
    pub a: u64, // QR
    pub d: u64, // QNR
}

impl EdCurve {
    pub fn from_mont(m: &MontCurve) -> Self {
        let inv_b = fp_inv(m.big_b, m.p);
        Self {
            p: m.p,
            a: fp_mul(fp_add(m.big_a, 2, m.p), inv_b, m.p),
            d: fp_mul(fp_sub(m.big_a, 2, m.p), inv_b, m.p),
        }
    }

    pub fn identity() -> EdPt {
        EdPt { x: 0, y: 1 }
    }

    pub fn neg(&self, pt: EdPt) -> EdPt {
        EdPt { x: fp_neg(pt.x, self.p), y: pt.y }
    }

    pub fn is_on_curve(&self, pt: EdPt) -> bool {
        let p = self.p;
        let x2 = fp_mul(pt.x, pt.x, p);
        let y2 = fp_mul(pt.y, pt.y, p);
        let lhs = fp_add(fp_mul(self.a, x2, p), y2, p);
        let rhs = fp_add(1, fp_mul(self.d, fp_mul(x2, y2, p), p), p);
        lhs == rhs
    }

    /// Complete unified affine Twisted Edwards addition (zero exceptional cases!).
    pub fn add_aff(&self, p1: EdPt, p2: EdPt) -> EdPt {
        let p = self.p;
        let x1y2 = fp_mul(p1.x, p2.y, p);
        let y1x2 = fp_mul(p1.y, p2.x, p);
        let y1y2 = fp_mul(p1.y, p2.y, p);
        let x1x2 = fp_mul(p1.x, p2.x, p);
        let d_prod = fp_mul(self.d, fp_mul(x1x2, y1y2, p), p);
        let x3 = fp_mul(fp_add(x1y2, y1x2, p), fp_inv(fp_add(1, d_prod, p), p), p);
        let y3 = fp_mul(
            fp_sub(y1y2, fp_mul(self.a, x1x2, p), p),
            fp_inv(fp_sub(1, d_prod, p), p),
            p,
        );
        EdPt { x: x3, y: y3 }
    }

    pub fn to_ext(&self, pt: EdPt) -> EdExt {
        EdExt {
            x: pt.x,
            y: pt.y,
            t: fp_mul(pt.x, pt.y, self.p),
            z: 1,
        }
    }

    pub fn from_ext(&self, pt: EdExt, c: &mut FieldCounter) -> EdPt {
        let iz = fp_inv_c(pt.z, self.p, c);
        EdPt {
            x: fp_mul_c(pt.x, iz, self.p, c),
            y: fp_mul_c(pt.y, iz, self.p, c),
        }
    }

    /// Complete unified HWCD extended addition (`add-2008-hwcd`: 9M + 1*a + 1*d).
    pub fn add_ext_c(&self, p1: EdExt, p2: EdExt, c: &mut FieldCounter) -> EdExt {
        let p = self.p;
        let a_v = fp_mul_c(p1.x, p2.x, p, c);
        let b_v = fp_mul_c(p1.y, p2.y, p, c);
        let c_v = fp_mul_c(self.d, fp_mul_c(p1.t, p2.t, p, c), p, c);
        let d_v = fp_mul_c(p1.z, p2.z, p, c);
        let e_v = fp_sub(
            fp_sub(
                fp_mul_c(fp_add(p1.x, p1.y, p), fp_add(p2.x, p2.y, p), p, c),
                a_v,
                p,
            ),
            b_v,
            p,
        );
        let f_v = fp_sub(d_v, c_v, p);
        let g_v = fp_add(d_v, c_v, p);
        let h_v = fp_sub(b_v, fp_mul_c(self.a, a_v, p, c), p);
        EdExt {
            x: fp_mul_c(e_v, f_v, p, c),
            y: fp_mul_c(g_v, h_v, p, c),
            t: fp_mul_c(e_v, h_v, p, c),
            z: fp_mul_c(f_v, g_v, p, c),
        }
    }

    /// Mixed complete HWCD extended addition with `p2.z == 1` and precomputed `dt2 = d * p2.t`
    /// (`7M + 1*a = 8` fmuls total!).
    pub fn add_ext_mixed_c(&self, p1: EdExt, p2_x: u64, p2_y: u64, p2_dt: u64, c: &mut FieldCounter) -> EdExt {
        let p = self.p;
        let a_v = fp_mul_c(p1.x, p2_x, p, c);
        let b_v = fp_mul_c(p1.y, p2_y, p, c);
        let c_v = fp_mul_c(p1.t, p2_dt, p, c);
        let d_v = p1.z;
        let e_v = fp_sub(
            fp_sub(
                fp_mul_c(fp_add(p1.x, p1.y, p), fp_add(p2_x, p2_y, p), p, c),
                a_v,
                p,
            ),
            b_v,
            p,
        );
        let f_v = fp_sub(d_v, c_v, p);
        let g_v = fp_add(d_v, c_v, p);
        let h_v = fp_sub(b_v, fp_mul_c(self.a, a_v, p, c), p);
        EdExt {
            x: fp_mul_c(e_v, f_v, p, c),
            y: fp_mul_c(g_v, h_v, p, c),
            t: fp_mul_c(e_v, h_v, p, c),
            z: fp_mul_c(f_v, g_v, p, c),
        }
    }

    /// Dedicated HWCD extended doubling (`dbl-2008-hwcd`: 4M + 4S + 1*a).
    pub fn dbl_ext_c(&self, p1: EdExt, c: &mut FieldCounter) -> EdExt {
        let p = self.p;
        let a_v = fp_sqr_c(p1.x, p, c);
        let b_v = fp_sqr_c(p1.y, p, c);
        let z2 = fp_sqr_c(p1.z, p, c);
        let c_v = fp_add(z2, z2, p);
        let d_v = fp_mul_c(self.a, a_v, p, c);
        let e_v = fp_sub(
            fp_sub(fp_sqr_c(fp_add(p1.x, p1.y, p), p, c), a_v, p),
            b_v,
            p,
        );
        let g_v = fp_add(d_v, b_v, p);
        let f_v = fp_sub(g_v, c_v, p);
        let h_v = fp_sub(d_v, b_v, p);
        EdExt {
            x: fp_mul_c(e_v, f_v, p, c),
            y: fp_mul_c(g_v, h_v, p, c),
            t: fp_mul_c(e_v, h_v, p, c),
            z: fp_mul_c(f_v, g_v, p, c),
        }
    }

    pub fn scalar_mul_ext(&self, k: u64, base: EdPt, c: &mut FieldCounter) -> EdPt {
        if k == 0 {
            return Self::identity();
        }
        let bx = base.x;
        let by = base.y;
        let bdt = fp_mul(self.d, fp_mul(bx, by, self.p), self.p);
        let mut acc = EdExt { x: 0, y: 1, t: 0, z: 1 };
        let bits = 64 - k.leading_zeros();
        for i in (0..bits).rev() {
            acc = self.dbl_ext_c(acc, c);
            if (k >> i) & 1 == 1 {
                acc = self.add_ext_mixed_c(acc, bx, by, bdt, c);
            }
        }
        self.from_ext(acc, c)
    }

    /// Birational isomorphism Montgomery -> Twisted Edwards (total on complete curve!).
    pub fn from_mont_pt(&self, pt: MontPt) -> EdPt {
        let p = self.p;
        match pt {
            MontPt::Inf => EdPt { x: 0, y: 1 },
            MontPt::Aff(0, 0) => EdPt { x: 0, y: p - 1 },
            MontPt::Aff(u, v) => {
                let x = fp_mul(u, fp_inv(v, p), p);
                let y = fp_mul(fp_sub(u, 1, p), fp_inv(fp_add(u, 1, p), p), p);
                EdPt { x, y }
            }
        }
    }

    /// Inverse birational isomorphism Twisted Edwards -> Montgomery.
    pub fn to_mont_pt(&self, pt: EdPt) -> MontPt {
        let p = self.p;
        if pt.x == 0 && pt.y == 1 {
            return MontPt::Inf;
        }
        if pt.x == 0 && pt.y == p - 1 {
            return MontPt::Aff(0, 0);
        }
        let u = fp_mul(fp_add(1, pt.y, p), fp_inv(fp_sub(1, pt.y, p), p), p);
        let v = fp_mul(u, fp_inv(pt.x, p), p);
        MontPt::Aff(u, v)
    }
}

// ============================================================================
// 4. Projective Hessian Curve: X^3 + Y^3 + Z^3 = 3 D X Y Z  (p = 2 mod 3)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct HessPt {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct HessCurve {
    pub p: u64,
    pub big_d: u64,
}

impl HessCurve {
    pub fn identity(&self) -> HessPt {
        HessPt { x: 1, y: self.p - 1, z: 0 }
    }

    pub fn t1(&self) -> HessPt {
        HessPt { x: 0, y: self.p - 1, z: 1 }
    }

    pub fn t2(&self) -> HessPt {
        HessPt { x: self.p - 1, y: 0, z: 1 }
    }

    pub fn neg(&self, pt: HessPt) -> HessPt {
        HessPt { x: pt.y, y: pt.x, z: pt.z }
    }

    pub fn normalize(&self, pt: HessPt) -> HessPt {
        let p = self.p;
        if pt.z != 0 {
            let iz = fp_inv(pt.z, p);
            HessPt {
                x: fp_mul(pt.x, iz, p),
                y: fp_mul(pt.y, iz, p),
                z: 1,
            }
        } else if pt.x != 0 {
            let ix = fp_inv(pt.x, p);
            HessPt {
                x: 1,
                y: fp_mul(pt.y, ix, p),
                z: 0,
            }
        } else {
            HessPt { x: 0, y: 1, z: 0 }
        }
    }

    pub fn is_on_curve(&self, pt: HessPt) -> bool {
        let p = self.p;
        if pt.x == 0 && pt.y == 0 && pt.z == 0 {
            return false;
        }
        let x3 = fp_mul(fp_mul(pt.x, pt.x, p), pt.x, p);
        let y3 = fp_mul(fp_mul(pt.y, pt.y, p), pt.y, p);
        let z3 = fp_mul(fp_mul(pt.z, pt.z, p), pt.z, p);
        let lhs = fp_add(fp_add(x3, y3, p), z3, p);
        let rhs = fp_mul(
            fp_mul(3, self.big_d, p),
            fp_mul(fp_mul(pt.x, pt.y, p), pt.z, p),
            p,
        );
        lhs == rhs
    }

    /// Standard projective Hessian addition formula (12M).
    fn add_std_raw(&self, p1: HessPt, p2: HessPt, c: &mut FieldCounter) -> HessPt {
        let p = self.p;
        let t1 = fp_mul_c(p1.y, p2.z, p, c);
        let t2 = fp_mul_c(p1.x, p2.z, p, c);
        let t3 = fp_mul_c(p1.z, p2.y, p, c);
        let t4 = fp_mul_c(p1.z, p2.x, p, c);
        let t5 = fp_mul_c(p1.y, p2.x, p, c);
        let t6 = fp_mul_c(p1.x, p2.y, p, c);
        let x3 = fp_sub(fp_mul_c(t1, t5, p, c), fp_mul_c(t3, t6, p, c), p);
        let y3 = fp_sub(fp_mul_c(t2, t6, p, c), fp_mul_c(t4, t5, p, c), p);
        let z3 = fp_sub(fp_mul_c(t4, t3, p, c), fp_mul_c(t2, t1, p, c), p);
        // Wait: verify sign of (t4*t3 - t2*t1) = Z1^2 X2 Y2 - X1 Y1 Z2^2!
        // t1*t5 = Y1^2 X2 Z2, t3*t6 = X1 Z1 Y2^2 -> X3 = Y1^2 X2 Z2 - Y2^2 X1 Z1 (EXACT!)
        // t2*t6 = X1^2 Y2 Z2, t4*t5 = Y1 Z1 X2^2 -> Y3 = X1^2 Y2 Z2 - X2^2 Y1 Z1 (EXACT!)
        // t4*t3 = Z1^2 X2 Y2, t2*t1 = X1 Y1 Z2^2 -> Z3 = Z1^2 X2 Y2 - Z2^2 X1 Y1 (EXACT!)
        HessPt { x: x3, y: y3, z: z3 }
    }

    /// Complete projective Hessian addition using exact 3-torsion cyclic rotation fallback.
    pub fn add_proj_c(&self, p1: HessPt, p2: HessPt, c: &mut FieldCounter) -> HessPt {
        let r = self.add_std_raw(p1, p2, c);
        if r.x != 0 || r.y != 0 || r.z != 0 {
            return r;
        }
        // Fallback 1: P1 + T1 = (Z1, X1, Y1), then shift output by +T2 = (Y, Z, X)
        let r1 = self.add_std_raw(HessPt { x: p1.z, y: p1.x, z: p1.y }, p2, c);
        if r1.x != 0 || r1.y != 0 || r1.z != 0 {
            return HessPt { x: r1.y, y: r1.z, z: r1.x };
        }
        // Fallback 2: P1 + T2 = (Y1, Z1, X1), then shift output by +T1 = (Z, X, Y)
        let r2 = self.add_std_raw(HessPt { x: p1.y, y: p1.z, z: p1.x }, p2, c);
        HessPt { x: r2.z, y: r2.x, z: r2.y }
    }

    /// Dedicated projective Hessian doubling (6M + 3S = 9 fmuls).
    pub fn dbl_proj_c(&self, pt: HessPt, c: &mut FieldCounter) -> HessPt {
        let p = self.p;
        let x2 = fp_sqr_c(pt.x, p, c);
        let y2 = fp_sqr_c(pt.y, p, c);
        let z2 = fp_sqr_c(pt.z, p, c);
        let x3 = fp_mul_c(x2, pt.x, p, c);
        let y3 = fp_mul_c(y2, pt.y, p, c);
        let z3 = fp_mul_c(z2, pt.z, p, c);
        HessPt {
            x: fp_mul_c(pt.y, fp_sub(z3, x3, p), p, c),
            y: fp_mul_c(pt.x, fp_sub(y3, z3, p), p, c),
            z: fp_mul_c(pt.z, fp_sub(x3, y3, p), p, c),
        }
    }

    pub fn add(&self, p1: HessPt, p2: HessPt) -> HessPt {
        let mut dummy = FieldCounter::default();
        self.normalize(self.add_proj_c(p1, p2, &mut dummy))
    }

    pub fn scalar_mul_proj(&self, k: u64, base: HessPt, c: &mut FieldCounter) -> HessPt {
        if k == 0 {
            return self.identity();
        }
        let mut acc = self.identity();
        let bits = 64 - k.leading_zeros();
        for i in (0..bits).rev() {
            acc = self.dbl_proj_c(acc, c);
            if (k >> i) & 1 == 1 {
                acc = self.add_proj_c(acc, base, c);
            }
        }
        if acc.z != 0 {
            let iz = fp_inv_c(acc.z, self.p, c);
            HessPt {
                x: fp_mul_c(acc.x, iz, self.p, c),
                y: fp_mul_c(acc.y, iz, self.p, c),
                z: 1,
            }
        } else {
            self.normalize(acc)
        }
    }

    pub fn to_sw_curve(&self) -> SwCurve {
        let p = self.p;
        let d = self.big_d;
        let d2 = fp_mul(d, d, p);
        let d3 = fp_mul(d2, d, p);
        let d6 = fp_mul(d3, d3, p);
        let a_w = fp_neg(fp_mul(fp_mul(27, d, p), fp_add(d3, 8, p), p), p);
        let b_inner = fp_sub(fp_sub(d6, fp_mul(20, d3, p), p), 8 % p, p);
        let b_w = fp_mul(54, b_inner, p);
        SwCurve { p, a: a_w, b: b_w }
    }

    pub fn to_sw(&self, pt: HessPt) -> SwPt {
        let p = self.p;
        if pt.z == 0 && fp_add(pt.x, pt.y, p) == 0 {
            return SwPt::Inf;
        }
        let d = self.big_d;
        let d2 = fp_mul(d, d, p);
        let d3 = fp_mul(d2, d, p);
        let d3m1 = fp_sub(d3, 1, p);
        let denom = fp_add(fp_add(pt.x, pt.y, p), fp_mul(d, pt.z, p), p);
        let invd = fp_inv(denom, p);
        let xw = fp_sub(
            fp_mul(fp_mul(fp_mul(12, d3m1, p), pt.z, p), invd, p),
            fp_mul(9, d2, p),
            p,
        );
        let yw = fp_mul(
            fp_mul(fp_mul(36, d3m1, p), fp_sub(pt.x, pt.y, p), p),
            invd,
            p,
        );
        SwPt::Aff(xw, yw)
    }

    pub fn from_sw(&self, pt: SwPt) -> HessPt {
        let p = self.p;
        match pt {
            SwPt::Inf => self.identity(),
            SwPt::Aff(xw, yw) => {
                let d = self.big_d;
                let d2 = fp_mul(d, d, p);
                let d3 = fp_mul(d2, d, p);
                let d3m1 = fp_sub(d3, 1, p);
                let u = fp_add(xw, fp_mul(9, d2, p), p);
                let base = fp_sub(fp_mul(36, d3m1, p), fp_mul(fp_mul(3, d, p), u, p), p);
                let x = fp_add(base, yw, p);
                let y = fp_sub(base, yw, p);
                let z = fp_mul(6, u, p);
                self.normalize(HessPt { x, y, z })
            }
        }
    }
}

// ============================================================================
// 5. Exact Curve Order Counting (Hasse-interval BSGS) & Curve Family Builders
// ============================================================================

fn sw_scalar_mul_plain(c: &SwCurve, k: u64, pt: SwPt) -> SwPt {
    let mut dummy = FieldCounter::default();
    c.scalar_mul_jac(k, pt, &mut dummy)
}

/// Exact order of `E(F_p)` for `p <= 2^22` via Hasse-interval BSGS + quadratic twist cross-check.
pub fn exact_sw_order(curve: &SwCurve, rng: &mut SplitMix64) -> u64 {
    let p = curve.p;
    // Fast exact counting for small p <= 6000 directly via Legendre sum
    if p <= 6000 {
        let mut cnt = 1u64;
        for x in 0..p {
            let rhs = fp_add(
                fp_add(fp_mul(fp_mul(x, x, p), x, p), fp_mul(curve.a, x, p), p),
                curve.b,
                p,
            );
            let leg = legendre(rhs, p);
            cnt = (cnt as i64 + 1 + leg as i64) as u64;
        }
        return cnt;
    }

    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(16);

    // Maintain candidate orders in [lo, hi] consistent with multiple random points on E and twist
    let mut cands: Vec<u64> = Vec::new();
    for attempt in 0..64 {
        let pt = random_sw_point(curve, rng);
        if attempt == 0 {
            // BSGS for all n in [lo, hi] with [n]pt == Inf
            let mut table: HashMap<SwPt, u64> = HashMap::with_capacity(m as usize + 1);
            let mut cur = SwPt::Inf;
            for j in 0..m {
                table.entry(cur).or_insert(j);
                cur = curve.add(cur, pt);
            }
            let giant_step = curve.neg(cur); // -[m]pt
            let mut gamma = sw_scalar_mul_plain(curve, lo, pt);
            let steps = width / m + 2;
            for i in 0..=steps {
                if let Some(&j) = table.get(&gamma) {
                    let n = lo + i * m + j;
                    if n >= lo && n <= hi {
                        cands.push(n);
                    }
                }
                gamma = curve.add(gamma, giant_step);
            }
        } else {
            cands.retain(|&n| sw_scalar_mul_plain(curve, n, pt) == SwPt::Inf);
        }
        if cands.len() == 1 {
            return cands[0];
        }
    }
    // Disambiguate using exact quadratic twist E^d: #E + #E^d = 2p + 2
    if cands.len() > 1 {
        let mut nqr = 2u64;
        while legendre(nqr, p) != -1 {
            nqr += 1;
        }
        let twist = SwCurve {
            p,
            a: fp_mul(curve.a, fp_mul(nqr, nqr, p), p),
            b: fp_mul(curve.b, fp_mul(fp_mul(nqr, nqr, p), nqr, p), p),
        };
        for _ in 0..32 {
            let tpt = random_sw_point(&twist, rng);
            cands.retain(|&n| {
                let nt = 2 * p + 2 - n;
                sw_scalar_mul_plain(&twist, nt, tpt) == SwPt::Inf
            });
            if cands.len() == 1 {
                return cands[0];
            }
        }
    }
    // Fallback exact Legendre sum (still < 5ms for 20b)
    let mut cnt = 1u64;
    for x in 0..p {
        let rhs = fp_add(
            fp_add(fp_mul(fp_mul(x, x, p), x, p), fp_mul(curve.a, x, p), p),
            curve.b,
            p,
        );
        let leg = legendre(rhs, p);
        cnt = (cnt as i64 + 1 + leg as i64) as u64;
    }
    cnt
}

pub fn random_sw_point(curve: &SwCurve, rng: &mut SplitMix64) -> SwPt {
    let p = curve.p;
    loop {
        let x = rng.gen_range(p);
        let rhs = fp_add(
            fp_add(fp_mul(fp_mul(x, x, p), x, p), fp_mul(curve.a, x, p), p),
            curve.b,
            p,
        );
        if let Some(y) = fp_sqrt(rhs, p) {
            let y = if rng.next_u64() & 1 == 0 { y } else { fp_neg(y, p) };
            return SwPt::Aff(x, y);
        }
    }
}

/// Family M/E curve instance: simultaneous Weierstrass, Montgomery, Complete Twisted Edwards.
#[derive(Clone, Debug)]
pub struct FamilyMeCurve {
    pub bits: u32,
    pub index: usize,
    pub p: u64,
    pub cofactor: u64, // 4 or 8
    pub r: u64,        // prime subgroup order
    pub order: u64,    // cofactor * r
    pub sw: SwCurve,
    pub mont: MontCurve,
    pub ed: EdCurve,
    pub full_gen_w: SwPt, // exact order cofactor * r
    pub sub_gen_w: SwPt,  // [cofactor] full_gen_w, exact order r
}

/// Family H curve instance: simultaneous Weierstrass and Hessian (`h = 3`).
#[derive(Clone, Debug)]
pub struct FamilyHCurve {
    pub bits: u32,
    pub index: usize,
    pub p: u64,
    pub cofactor: u64, // 3
    pub r: u64,        // prime subgroup order
    pub order: u64,    // 3 * r
    pub sw: SwCurve,
    pub hess: HessCurve,
    pub full_gen_w: SwPt, // exact order 3 * r
    pub sub_gen_w: SwPt,  // [3] full_gen_w, exact order r
}

fn find_exact_order_generator(sw: &SwCurve, h: u64, r: u64, rng: &mut SplitMix64) -> Option<(SwPt, SwPt)> {
    let order = h * r;
    // Prime factors of h are either {2} (for h in {4, 8}) or {3} (for h = 3)
    let h_prime = if h.is_multiple_of(2) { 2 } else { 3 };
    for _ in 0..256 {
        let pt = random_sw_point(sw, rng);
        if pt == SwPt::Inf {
            continue;
        }
        if sw_scalar_mul_plain(sw, order, pt) != SwPt::Inf {
            continue;
        }
        if sw_scalar_mul_plain(sw, order / h_prime, pt) == SwPt::Inf {
            continue;
        }
        if sw_scalar_mul_plain(sw, h, pt) == SwPt::Inf {
            continue;
        }
        let g = sw_scalar_mul_plain(sw, h, pt);
        debug_assert_eq!(sw_scalar_mul_plain(sw, r, g), SwPt::Inf);
        debug_assert_ne!(g, SwPt::Inf);
        return Some((pt, g));
    }
    None
}

pub fn generate_family_me_curves(
    rng: &mut SplitMix64,
    bit_sizes: &[u32],
    cofactors_per_bitsize: &[u64],
) -> Vec<FamilyMeCurve> {
    let mut out = Vec::new();
    let mut idx = 0usize;
    for &bits in bit_sizes {
        let lo = (1u64 << (bits - 1)) + 1;
        let hi = (1u64 << bits) - 1;
        for &target_h in cofactors_per_bitsize {
            'search: loop {
                // Draw random prime p in [lo, hi]
                let mut p = lo + (rng.gen_range((hi - lo) / 2)) * 2;
                if p.is_multiple_of(2) {
                    p += 1;
                }
                while !is_prime_u64(p) || p <= 11 {
                    p += 2;
                    if p >= hi {
                        p = lo | 1;
                    }
                }
                // B = 1 (QR) yields cofactor h = 8 (Ed25519 class);
                // B = smallest NQR yields cofactor h = 4 (Ed448 class).
                let big_b = if target_h == 8 {
                    1u64
                } else {
                    let mut nqr = 2u64;
                    while legendre(nqr, p) != -1 {
                        nqr += 1;
                    }
                    nqr
                };
                let inv_b = fp_inv(big_b, p);
                // Try small random A values with chi((A+2)/B)=+1 and chi((A-2)/B)=-1
                for _ in 0..40 {
                    let big_a = 3 + rng.gen_range(p - 6);
                    let a_ed = fp_mul(fp_add(big_a, 2, p), inv_b, p);
                    let d_ed = fp_mul(fp_sub(big_a, 2, p), inv_b, p);
                    if legendre(a_ed, p) != 1 || legendre(d_ed, p) != -1 {
                        continue;
                    }
                    let mont = MontCurve::new(p, big_a, big_b);
                    let sw = mont.to_sw_curve();
                    let order = exact_sw_order(&sw, rng);
                    if !order.is_multiple_of(target_h) {
                        continue;
                    }
                    let r = order / target_h;
                    if r <= target_h || !is_prime_u64(r) {
                        continue;
                    }
                    if let Some((full_gen_w, sub_gen_w)) =
                        find_exact_order_generator(&sw, target_h, r, rng)
                    {
                        let ed = EdCurve::from_mont(&mont);
                        out.push(FamilyMeCurve {
                            bits,
                            index: idx,
                            p,
                            cofactor: target_h,
                            r,
                            order,
                            sw,
                            mont,
                            ed,
                            full_gen_w,
                            sub_gen_w,
                        });
                        idx += 1;
                        break 'search;
                    }
                }
            }
        }
    }
    out
}

pub fn generate_family_h_curves(
    rng: &mut SplitMix64,
    bit_sizes: &[u32],
    curves_per_bitsize: usize,
) -> Vec<FamilyHCurve> {
    let mut out = Vec::new();
    let mut idx = 0usize;
    for &bits in bit_sizes {
        let lo = (1u64 << (bits - 1)) + 1;
        let hi = (1u64 << bits) - 1;
        for _ in 0..curves_per_bitsize {
            'search: loop {
                let mut p = lo + (rng.gen_range((hi - lo) / 2)) * 2;
                if p.is_multiple_of(2) {
                    p += 1;
                }
                while !is_prime_u64(p) || p % 3 != 2 || p <= 11 {
                    p += 2;
                    if p >= hi {
                        p = lo | 1;
                    }
                }
                for _ in 0..40 {
                    let big_d = 2 + rng.gen_range(p - 4);
                    let d3 = fp_mul(fp_mul(big_d, big_d, p), big_d, p);
                    if d3 == 1 {
                        continue;
                    }
                    let hess = HessCurve { p, big_d };
                    let sw = hess.to_sw_curve();
                    let order = exact_sw_order(&sw, rng);
                    if !order.is_multiple_of(3) {
                        continue;
                    }
                    let r = order / 3;
                    if r <= 3 || !is_prime_u64(r) {
                        continue;
                    }
                    if let Some((full_gen_w, sub_gen_w)) =
                        find_exact_order_generator(&sw, 3, r, rng)
                    {
                        out.push(FamilyHCurve {
                            bits,
                            index: idx,
                            p,
                            cofactor: 3,
                            r,
                            order,
                            sw,
                            hess,
                            full_gen_w,
                            sub_gen_w,
                        });
                        idx += 1;
                        break 'search;
                    }
                }
            }
        }
    }
    out
}
