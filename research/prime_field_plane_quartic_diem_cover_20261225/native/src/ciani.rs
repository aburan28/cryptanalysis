#![forbid(unsafe_code)]

use crate::ec::{EcPoint, ShortWeierstrass};
use crate::field::{add_mod, inv_mod, legendre, mul_mod, neg_mod, sqrt_mod, sub_mod};

/// Canonical projective point in P^2(F_p): last nonzero coordinate normalized to 1.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ProjPt {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

impl ProjPt {
    pub fn normalize(x: u64, y: u64, z: u64, p: u64) -> Option<Self> {
        let x = x % p;
        let y = y % p;
        let z = z % p;
        if z != 0 {
            let iz = inv_mod(z, p)?;
            Some(Self {
                x: mul_mod(x, iz, p),
                y: mul_mod(y, iz, p),
                z: 1,
            })
        } else if y != 0 {
            let iy = inv_mod(y, p)?;
            Some(Self {
                x: mul_mod(x, iy, p),
                y: 1,
                z: 0,
            })
        } else if x != 0 {
            Some(Self { x: 1, y: 0, z: 0 })
        } else {
            None
        }
    }

    pub fn iota1(self, p: u64) -> Self {
        Self::normalize(neg_mod(self.x, p), self.y, self.z, p).expect("nonzero")
    }

    pub fn iota2(self, p: u64) -> Self {
        Self::normalize(self.x, neg_mod(self.y, p), self.z, p).expect("nonzero")
    }

    pub fn iota3(self, p: u64) -> Self {
        Self::normalize(self.x, self.y, neg_mod(self.z, p), p).expect("nonzero")
    }
}

/// Precomputed data for fast secant-line evaluation on C_4(F_p).
#[derive(Clone, Copy, Debug)]
pub struct PrecompC4Pt {
    pub pt: ProjPt,
    pub gx: u64,
    pub gy: u64,
    pub gz: u64,
    pub x2: u64,
    pub y2: u64,
    pub z2: u64,
    pub xy: u64,
    pub xz: u64,
    pub yz: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct QuotientMap {
    pub s: u64,
    pub beta: u64,
    pub gamma: u64,
    pub shift_2b_over_3: u64,
    pub curve: ShortWeierstrass,
}

/// Smooth Ciani plane quartic:
/// F_4(X, Y, Z) = c1*X^4 + c2*Y^4 + c3*Z^4 + c4*X^2*Y^2 + c5*X^2*Z^2 + c6*Y^2*Z^2 = 0
#[derive(Clone, Copy, Debug)]
pub struct CianiQuartic {
    pub p: u64,
    pub c1: u64,
    pub c2: u64,
    pub c3: u64,
    pub c4: u64,
    pub c5: u64,
    pub c6: u64,
    pub delta12: u64,
    pub delta13: u64,
    pub delta23: u64,
    pub det_m: u64,
    pub q1: QuotientMap,
    pub q2: QuotientMap,
    pub q3: QuotientMap,
}

fn build_quotient_map(p: u64, s: u64, beta: u64, gamma: u64) -> QuotientMap {
    // Y_w^2 = X_w^3 - 2*beta*X_w^2 + (beta^2 - 4*s^2*gamma)*X_w
    // Shift x = X_w - 2*beta/3 => y^2 = x^3 + A*x + B
    // A = -beta^2/3 - 4*s^2*gamma, B = 2*beta^3/27 - 8*beta*s^2*gamma/3
    let inv3 = inv_mod(3, p).expect("p > 3");
    let inv27 = mul_mod(mul_mod(inv3, inv3, p), inv3, p);
    let s2 = mul_mod(s, s, p);
    let s2g = mul_mod(s2, gamma, p);
    let b2 = mul_mod(beta, beta, p);
    let b3 = mul_mod(b2, beta, p);

    let a_term1 = neg_mod(mul_mod(b2, inv3, p), p);
    let a_term2 = mul_mod(4, s2g, p);
    let a = sub_mod(a_term1, a_term2, p);

    let b_term1 = mul_mod(mul_mod(2, b3, p), inv27, p);
    let b_term2 = mul_mod(mul_mod(8, mul_mod(beta, s2g, p), p), inv3, p);
    let b = sub_mod(b_term1, b_term2, p);

    let shift = mul_mod(mul_mod(2, beta, p), inv3, p);
    let curve = ShortWeierstrass::new(p, a, b);
    QuotientMap {
        s,
        beta,
        gamma,
        shift_2b_over_3: shift,
        curve,
    }
}

impl CianiQuartic {
    /// Construct a verified smooth Ciani quartic with all 3 explicit degree-2 Weierstrass quotients.
    /// Returns None if singular over F_p-bar or if -Delta_12 or -Delta_23 is not a nonzero square.
    pub fn try_new(p: u64, c1: u64, c2: u64, c3: u64, c4: u64, c5: u64, c6: u64) -> Option<Self> {
        if p <= 3 {
            return None;
        }
        let (c1, c2, c3, c4, c5, c6) = (c1 % p, c2 % p, c3 % p, c4 % p, c5 % p, c6 % p);
        if c1 == 0 || c2 == 0 || c3 == 0 {
            return None;
        }
        // Principal 2x2 minors of M = [[2c1, c4, c5], [c4, 2c2, c6], [c5, c6, 2c3]]
        let delta12 = sub_mod(mul_mod(4, mul_mod(c1, c2, p), p), mul_mod(c4, c4, p), p);
        let delta13 = sub_mod(mul_mod(4, mul_mod(c1, c3, p), p), mul_mod(c5, c5, p), p);
        let delta23 = sub_mod(mul_mod(4, mul_mod(c2, c3, p), p), mul_mod(c6, c6, p), p);
        if delta12 == 0 || delta13 == 0 || delta23 == 0 {
            return None;
        }
        // det(M) = 8*c1*c2*c3 + 2*c4*c5*c6 - 2*c1*c6^2 - 2*c2*c5^2 - 2*c3*c4^2
        let t1 = mul_mod(8, mul_mod(mul_mod(c1, c2, p), c3, p), p);
        let t2 = mul_mod(2, mul_mod(mul_mod(c4, c5, p), c6, p), p);
        let t3 = mul_mod(2, mul_mod(c1, mul_mod(c6, c6, p), p), p);
        let t4 = mul_mod(2, mul_mod(c2, mul_mod(c5, c5, p), p), p);
        let t5 = mul_mod(2, mul_mod(c3, mul_mod(c4, c4, p), p), p);
        let det_m = sub_mod(sub_mod(sub_mod(add_mod(t1, t2, p), t3, p), t4, p), t5, p);
        if det_m == 0 {
            return None;
        }

        // Require -delta12 = s1^2 and -delta23 = s3^2 so all 3 quotients have rational basepoints
        let neg_d12 = neg_mod(delta12, p);
        let neg_d13 = neg_mod(delta13, p);
        let neg_d23 = neg_mod(delta23, p);
        let s1 = sqrt_mod(neg_d12, p)?;
        let s3 = sqrt_mod(neg_d23, p)?;
        if s1 == 0 || s3 == 0 {
            return None;
        }

        let beta1 = sub_mod(mul_mod(2, mul_mod(c4, c5, p), p), mul_mod(4, mul_mod(c1, c6, p), p), p);
        let beta2 = sub_mod(mul_mod(2, mul_mod(c4, c6, p), p), mul_mod(4, mul_mod(c2, c5, p), p), p);
        let beta3 = sub_mod(mul_mod(2, mul_mod(c5, c6, p), p), mul_mod(4, mul_mod(c3, c4, p), p), p);

        let q1 = build_quotient_map(p, s1, beta1, neg_d13);
        let q2 = build_quotient_map(p, s1, beta2, neg_d23);
        let q3 = build_quotient_map(p, s3, beta3, neg_d13);
        if !q1.curve.discriminant_nonzero()
            || !q2.curve.discriminant_nonzero()
            || !q3.curve.discriminant_nonzero()
        {
            return None;
        }

        Some(Self {
            p,
            c1,
            c2,
            c3,
            c4,
            c5,
            c6,
            delta12,
            delta13,
            delta23,
            det_m,
            q1,
            q2,
            q3,
        })
    }

    pub fn eval(&self, pt: ProjPt) -> u64 {
        let p = self.p;
        let x2 = mul_mod(pt.x, pt.x, p);
        let y2 = mul_mod(pt.y, pt.y, p);
        let z2 = mul_mod(pt.z, pt.z, p);
        let mut s = mul_mod(self.c1, mul_mod(x2, x2, p), p);
        s = add_mod(s, mul_mod(self.c2, mul_mod(y2, y2, p), p), p);
        s = add_mod(s, mul_mod(self.c3, mul_mod(z2, z2, p), p), p);
        s = add_mod(s, mul_mod(self.c4, mul_mod(x2, y2, p), p), p);
        s = add_mod(s, mul_mod(self.c5, mul_mod(x2, z2, p), p), p);
        add_mod(s, mul_mod(self.c6, mul_mod(y2, z2, p), p), p)
    }

    pub fn gradient(&self, pt: ProjPt) -> (u64, u64, u64) {
        let p = self.p;
        let x2 = mul_mod(pt.x, pt.x, p);
        let y2 = mul_mod(pt.y, pt.y, p);
        let z2 = mul_mod(pt.z, pt.z, p);
        let w1 = add_mod(
            add_mod(mul_mod(2, mul_mod(self.c1, x2, p), p), mul_mod(self.c4, y2, p), p),
            mul_mod(self.c5, z2, p),
            p,
        );
        let w2 = add_mod(
            add_mod(mul_mod(self.c4, x2, p), mul_mod(2, mul_mod(self.c2, y2, p), p), p),
            mul_mod(self.c6, z2, p),
            p,
        );
        let w3 = add_mod(
            add_mod(mul_mod(self.c5, x2, p), mul_mod(self.c6, y2, p), p),
            mul_mod(2, mul_mod(self.c3, z2, p), p),
            p,
        );
        (
            mul_mod(2, mul_mod(pt.x, w1, p), p),
            mul_mod(2, mul_mod(pt.y, w2, p), p),
            mul_mod(2, mul_mod(pt.z, w3, p), p),
        )
    }

    pub fn precompute_pt(&self, pt: ProjPt) -> PrecompC4Pt {
        let p = self.p;
        let (gx, gy, gz) = self.gradient(pt);
        PrecompC4Pt {
            pt,
            gx,
            gy,
            gz,
            x2: mul_mod(pt.x, pt.x, p),
            y2: mul_mod(pt.y, pt.y, p),
            z2: mul_mod(pt.z, pt.z, p),
            xy: mul_mod(pt.x, pt.y, p),
            xz: mul_mod(pt.x, pt.z, p),
            yz: mul_mod(pt.y, pt.z, p),
        }
    }

    fn map_uv_to_weierstrass(&self, qm: &QuotientMap, u: u64, v: u64) -> EcPoint {
        let p = self.p;
        let s = qm.s;
        let u2 = mul_mod(u, u, p);
        let s2 = mul_mod(s, s, p);
        // X_w = 2*s*v + 2*s^2*u^2 + beta
        let xw = add_mod(
            add_mod(mul_mod(2, mul_mod(s, v, p), p), mul_mod(2, mul_mod(s2, u2, p), p), p),
            qm.beta,
            p,
        );
        // Y_w = 2*s*u*X_w
        let yw = mul_mod(mul_mod(2, mul_mod(s, u, p), p), xw, p);
        let x_short = sub_mod(xw, qm.shift_2b_over_3, p);
        EcPoint::Affine(x_short, yw)
    }

    /// Exact degree-2 quotient map pi_1: C_4 -> E_1 (quotient by iota_1: X -> -X).
    pub fn pi1(&self, pt: ProjPt) -> EcPoint {
        let p = self.p;
        let x2 = mul_mod(pt.x, pt.x, p);
        let y2 = mul_mod(pt.y, pt.y, p);
        let z2 = mul_mod(pt.z, pt.z, p);
        let w1 = add_mod(
            add_mod(mul_mod(2, mul_mod(self.c1, x2, p), p), mul_mod(self.c4, y2, p), p),
            mul_mod(self.c5, z2, p),
            p,
        );
        if pt.z != 0 {
            let iz = inv_mod(pt.z, p).expect("z != 0");
            let iz2 = mul_mod(iz, iz, p);
            let u = mul_mod(pt.y, iz, p);
            let v = mul_mod(w1, iz2, p);
            self.map_uv_to_weierstrass(&self.q1, u, v)
        } else {
            let iy2 = inv_mod(y2, p).expect("y != 0 when z == 0");
            let v_inf = mul_mod(w1, iy2, p);
            if v_inf == self.q1.s {
                EcPoint::Inf
            } else {
                EcPoint::Affine(neg_mod(self.q1.shift_2b_over_3, p), 0)
            }
        }
    }

    /// Exact degree-2 quotient map pi_2: C_4 -> E_2 (quotient by iota_2: Y -> -Y).
    pub fn pi2(&self, pt: ProjPt) -> EcPoint {
        let p = self.p;
        let x2 = mul_mod(pt.x, pt.x, p);
        let y2 = mul_mod(pt.y, pt.y, p);
        let z2 = mul_mod(pt.z, pt.z, p);
        let w2 = add_mod(
            add_mod(mul_mod(self.c4, x2, p), mul_mod(2, mul_mod(self.c2, y2, p), p), p),
            mul_mod(self.c6, z2, p),
            p,
        );
        if pt.z != 0 {
            let iz = inv_mod(pt.z, p).expect("z != 0");
            let iz2 = mul_mod(iz, iz, p);
            let u = mul_mod(pt.x, iz, p);
            let v = mul_mod(w2, iz2, p);
            self.map_uv_to_weierstrass(&self.q2, u, v)
        } else {
            let ix2 = inv_mod(x2, p).expect("x != 0 when z == 0");
            let v_inf = mul_mod(w2, ix2, p);
            if v_inf == self.q2.s {
                EcPoint::Inf
            } else {
                EcPoint::Affine(neg_mod(self.q2.shift_2b_over_3, p), 0)
            }
        }
    }

    /// Exact degree-2 quotient map pi_3: C_4 -> E_3 (quotient by iota_3: Z -> -Z).
    pub fn pi3(&self, pt: ProjPt) -> EcPoint {
        let p = self.p;
        let x2 = mul_mod(pt.x, pt.x, p);
        let y2 = mul_mod(pt.y, pt.y, p);
        let z2 = mul_mod(pt.z, pt.z, p);
        let w3 = add_mod(
            add_mod(mul_mod(self.c5, x2, p), mul_mod(self.c6, y2, p), p),
            mul_mod(2, mul_mod(self.c3, z2, p), p),
            p,
        );
        if pt.x != 0 {
            let ix = inv_mod(pt.x, p).expect("x != 0");
            let ix2 = mul_mod(ix, ix, p);
            let u = mul_mod(pt.y, ix, p);
            let v = mul_mod(w3, ix2, p);
            self.map_uv_to_weierstrass(&self.q3, u, v)
        } else {
            let iy2 = inv_mod(y2, p).expect("y != 0 when x == 0");
            let v_inf = mul_mod(w3, iy2, p);
            if v_inf == self.q3.s {
                EcPoint::Inf
            } else {
                EcPoint::Affine(neg_mod(self.q3.shift_2b_over_3, p), 0)
            }
        }
    }

    /// Exhaustive O(p) enumeration of all F_p-rational points on C_4(F_p).
    pub fn enumerate_points(&self) -> Vec<ProjPt> {
        let p = self.p;
        let mut pts = Vec::with_capacity(p as usize + 128);
        let inv2c1 = inv_mod(mul_mod(2, self.c1, p), p).expect("2c1 != 0");

        // Case Z = 0, Y = 1: c1*X^4 + c4*X^2 + c2 = 0 => (2c1*X^2 + c4)^2 = -delta12 = s1^2
        let s1 = self.q1.s;
        for &sign_s in &[s1, neg_mod(s1, p)] {
            let x2 = mul_mod(sub_mod(sign_s, self.c4, p), inv2c1, p);
            if x2 == 0 {
                pts.push(ProjPt { x: 0, y: 1, z: 0 });
            } else if let Some(x) = sqrt_mod(x2, p) {
                pts.push(ProjPt { x, y: 1, z: 0 });
                pts.push(ProjPt { x: p - x, y: 1, z: 0 });
            }
        }

        // Case Z = 1, Y in 0..p: (2c1*X^2 + c4*Y^2 + c5)^2 = s1^2*Y^4 + beta1*Y^2 + gamma1
        let s1_sq = mul_mod(s1, s1, p);
        for y in 0..p {
            let y2 = mul_mod(y, y, p);
            let y4 = mul_mod(y2, y2, p);
            let rhs = add_mod(
                add_mod(mul_mod(s1_sq, y4, p), mul_mod(self.q1.beta, y2, p), p),
                self.q1.gamma,
                p,
            );
            let b_lin = add_mod(mul_mod(self.c4, y2, p), self.c5, p);
            if rhs == 0 {
                let x2 = mul_mod(neg_mod(b_lin, p), inv2c1, p);
                if x2 == 0 {
                    pts.push(ProjPt { x: 0, y, z: 1 });
                } else if let Some(x) = sqrt_mod(x2, p) {
                    pts.push(ProjPt { x, y, z: 1 });
                    pts.push(ProjPt { x: p - x, y, z: 1 });
                }
            } else if let Some(w) = sqrt_mod(rhs, p) {
                for &signed_w in &[w, p - w] {
                    let x2 = mul_mod(sub_mod(signed_w, b_lin, p), inv2c1, p);
                    if x2 == 0 {
                        pts.push(ProjPt { x: 0, y, z: 1 });
                    } else if let Some(x) = sqrt_mod(x2, p) {
                        pts.push(ProjPt { x, y, z: 1 });
                        pts.push(ProjPt { x: p - x, y, z: 1 });
                    }
                }
            }
        }
        pts.sort_unstable();
        pts.dedup();
        pts
    }

    /// Intersect secant line L(t) = P1 + t*P2 (for distinct P1, P2 on C_4) with C_4.
    /// F_4(P1 + t*P2) = t * (a1 + a2*t + a3*t^2).
    /// Returns Some((P3, P4)) if the residual quadratic splits over F_p, along with field mul-equiv ops.
    #[inline]
    pub fn intersect_secant_fast(
        &self,
        p1: &PrecompC4Pt,
        p2: &PrecompC4Pt,
    ) -> (Option<(ProjPt, ProjPt)>, u64) {
        let p = self.p;
        // a1 = grad(P1) . P2 (3 muls)
        let a1 = add_mod(
            add_mod(mul_mod(p1.gx, p2.pt.x, p), mul_mod(p1.gy, p2.pt.y, p), p),
            mul_mod(p1.gz, p2.pt.z, p),
            p,
        );
        // a3 = grad(P2) . P1 (3 muls)
        let a3 = add_mod(
            add_mod(mul_mod(p2.gx, p1.pt.x, p), mul_mod(p2.gy, p1.pt.y, p), p),
            mul_mod(p2.gz, p1.pt.z, p),
            p,
        );
        // a2 = 6*(c1*x1^2*x2^2 + c2*y1^2*y2^2 + c3*z1^2*z2^2)
        //    + c4*(x1^2*y2^2 + x2^2*y1^2 + 4*x1*y1*x2*y2)
        //    + c5*(x1^2*z2^2 + x2^2*z1^2 + 4*x1*z1*x2*z2)
        //    + c6*(y1^2*z2^2 + y2^2*z1^2 + 4*y1*z1*y2*z2)
        // (16 muls)
        let diag = add_mod(
            add_mod(
                mul_mod(self.c1, mul_mod(p1.x2, p2.x2, p), p),
                mul_mod(self.c2, mul_mod(p1.y2, p2.y2, p), p),
                p,
            ),
            mul_mod(self.c3, mul_mod(p1.z2, p2.z2, p), p),
            p,
        );
        let t_xy = add_mod(
            add_mod(mul_mod(p1.x2, p2.y2, p), mul_mod(p2.x2, p1.y2, p), p),
            mul_mod(4, mul_mod(p1.xy, p2.xy, p), p),
            p,
        );
        let t_xz = add_mod(
            add_mod(mul_mod(p1.x2, p2.z2, p), mul_mod(p2.x2, p1.z2, p), p),
            mul_mod(4, mul_mod(p1.xz, p2.xz, p), p),
            p,
        );
        let t_yz = add_mod(
            add_mod(mul_mod(p1.y2, p2.z2, p), mul_mod(p2.y2, p1.z2, p), p),
            mul_mod(4, mul_mod(p1.yz, p2.yz, p), p),
            p,
        );
        let a2 = add_mod(
            add_mod(mul_mod(6, diag, p), mul_mod(self.c4, t_xy, p), p),
            add_mod(mul_mod(self.c5, t_xz, p), mul_mod(self.c6, t_yz, p), p),
            p,
        );
        let mut ops = 24u64;

        if a3 == 0 {
            if a2 == 0 {
                // Triple root at infinity: P3 = P2, P4 = P2 (if a1 != 0)
                return (Some((p2.pt, p2.pt)), ops);
            }
            // One root at infinity (P2), one at t = -a1 / a2
            ops += 31;
            let t = mul_mod(neg_mod(a1, p), inv_mod(a2, p).expect("a2 != 0"), p);
            let p4 = Self::line_point(p1.pt, p2.pt, t, p);
            return (Some((p2.pt, p4)), ops);
        }

        // Discriminant D = a2^2 - 4*a1*a3
        let disc = sub_mod(mul_mod(a2, a2, p), mul_mod(4, mul_mod(a1, a3, p), p), p);
        // Legendre / quadratic-residue test (~1.5*log2(p) muls)
        let logp = 64 - p.leading_zeros() as u64;
        ops += 3 + (3 * logp) / 2;

        if disc == 0 {
            ops += 32;
            let inv2a3 = inv_mod(add_mod(a3, a3, p), p).expect("2a3 != 0");
            let t = mul_mod(neg_mod(a2, p), inv2a3, p);
            let pt_res = Self::line_point(p1.pt, p2.pt, t, p);
            return (Some((pt_res, pt_res)), ops);
        }
        if legendre(disc, p) != 1 {
            return (None, ops);
        }
        let r = sqrt_mod(disc, p).expect("QR");
        ops += 35 + logp;
        let inv2a3 = inv_mod(add_mod(a3, a3, p), p).expect("2a3 != 0");
        let neg_a2 = neg_mod(a2, p);
        let t_plus = mul_mod(add_mod(neg_a2, r, p), inv2a3, p);
        let t_minus = mul_mod(sub_mod(neg_a2, r, p), inv2a3, p);
        let p3 = Self::line_point(p1.pt, p2.pt, t_plus, p);
        let p4 = Self::line_point(p1.pt, p2.pt, t_minus, p);
        (Some((p3, p4)), ops)
    }

    #[inline]
    fn line_point(p1: ProjPt, p2: ProjPt, t: u64, p: u64) -> ProjPt {
        let x = add_mod(p1.x, mul_mod(t, p2.x, p), p);
        let y = add_mod(p1.y, mul_mod(t, p2.y, p), p);
        let z = add_mod(p1.z, mul_mod(t, p2.z, p), p);
        ProjPt::normalize(x, y, z, p).expect("distinct projective points")
    }
}
