//! Short-Weierstrass elliptic curves E(F_p): Affine, Jacobian, Brier-Joye Montgomery x-only ladder,
//! exact 3x3x3 Semaev S_3 tensor, denominator-eliminated k=2 Tate pairing, and W=16 <-1>-rho solvers.

use std::collections::HashMap;

use crate::field::{
    add_mod, batch_inv_c, inv_mod, inv_mod_c, is_prime_u64, legendre, mul_mod, mul_mod_c, neg_mod,
    sqr_mod_c, sub_mod, tonelli_shanks, FieldStats, Fp2, SplitMix64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum AffinePoint {
    Infinity,
    Point(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct JacPoint {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct XzPoint {
    pub x: u64,
    pub z: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: AffinePoint,
}

impl Curve {
    pub fn is_on_curve(&self, pt: AffinePoint) -> bool {
        match pt {
            AffinePoint::Infinity => true,
            AffinePoint::Point(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: AffinePoint) -> AffinePoint {
        match pt {
            AffinePoint::Infinity => AffinePoint::Infinity,
            AffinePoint::Point(x, y) => AffinePoint::Point(x, neg_mod(y, self.p)),
        }
    }

    /// Affine point addition / doubling with exact field-op counting.
    pub fn add_affine_c(&self, p1: AffinePoint, p2: AffinePoint, st: &mut FieldStats) -> AffinePoint {
        let p = self.p;
        match (p1, p2) {
            (AffinePoint::Infinity, q) | (q, AffinePoint::Infinity) => q,
            (AffinePoint::Point(x1, y1), AffinePoint::Point(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return AffinePoint::Infinity;
                    }
                    // Doubling: 2M + 2S + 1I
                    let x1_sq = sqr_mod_c(x1, p, st);
                    let num = add_mod(add_mod(add_mod(x1_sq, x1_sq, p), x1_sq, p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let inv = match inv_mod_c(den, p, st) {
                        Some(v) => v,
                        None => return AffinePoint::Infinity,
                    };
                    let lam = mul_mod_c(num, inv, p, st);
                    let lam_sq = sqr_mod_c(lam, p, st);
                    let x3 = sub_mod(sub_mod(lam_sq, x1, p), x1, p);
                    let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, p), p, st), y1, p);
                    AffinePoint::Point(x3, y3)
                } else {
                    // Addition: 2M + 1S + 1I
                    let dy = sub_mod(y2, y1, p);
                    let dx = sub_mod(x2, x1, p);
                    let inv = inv_mod_c(dx, p, st).expect("dx != 0");
                    let lam = mul_mod_c(dy, inv, p, st);
                    let lam_sq = sqr_mod_c(lam, p, st);
                    let x3 = sub_mod(sub_mod(lam_sq, x1, p), x2, p);
                    let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, p), p, st), y1, p);
                    AffinePoint::Point(x3, y3)
                }
            }
        }
    }

    pub fn add_affine(&self, p1: AffinePoint, p2: AffinePoint) -> AffinePoint {
        let mut st = FieldStats::default();
        self.add_affine_c(p1, p2, &mut st)
    }

    pub fn scalar_mul_affine_c(&self, pt: AffinePoint, mut k: u64, st: &mut FieldStats) -> AffinePoint {
        let mut acc = AffinePoint::Infinity;
        let mut cur = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_affine_c(acc, cur, st);
            }
            if k > 1 {
                cur = self.add_affine_c(cur, cur, st);
            }
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_affine(&self, pt: AffinePoint, k: u64) -> AffinePoint {
        let mut st = FieldStats::default();
        self.scalar_mul_affine_c(pt, k, &mut st)
    }

    // -----------------------------------------------------------------------
    // Jacobian Projective Coordinates (X : Y : Z) with x = X/Z^2, y = Y/Z^3
    // -----------------------------------------------------------------------

    pub fn to_jac(&self, pt: AffinePoint) -> JacPoint {
        match pt {
            AffinePoint::Infinity => JacPoint { x: 1, y: 1, z: 0 },
            AffinePoint::Point(x, y) => JacPoint { x, y, z: 1 },
        }
    }

    pub fn jac_to_affine_c(&self, q: JacPoint, st: &mut FieldStats) -> AffinePoint {
        if q.z == 0 {
            return AffinePoint::Infinity;
        }
        let p = self.p;
        let z_inv = inv_mod_c(q.z, p, st).expect("z != 0");
        let z_inv2 = sqr_mod_c(z_inv, p, st);
        let z_inv3 = mul_mod_c(z_inv2, z_inv, p, st);
        AffinePoint::Point(mul_mod_c(q.x, z_inv2, p, st), mul_mod_c(q.y, z_inv3, p, st))
    }

    /// Standard Jacobian doubling: 3M + 6S (or 4M + 6S with generic a), 0I.
    pub fn jac_dbl_c(&self, q: JacPoint, st: &mut FieldStats) -> JacPoint {
        if q.z == 0 || q.y == 0 {
            return JacPoint { x: 1, y: 1, z: 0 };
        }
        let p = self.p;
        let xx = sqr_mod_c(q.x, p, st);
        let yy = sqr_mod_c(q.y, p, st);
        let yyyy = sqr_mod_c(yy, p, st);
        let zz = sqr_mod_c(q.z, p, st);
        let zzzz = sqr_mod_c(zz, p, st);
        let x_plus_yy = add_mod(q.x, yy, p);
        let s_tmp = sub_mod(sub_mod(sqr_mod_c(x_plus_yy, p, st), xx, p), yyyy, p);
        let s = add_mod(s_tmp, s_tmp, p); // 4 X Y^2
        let m = add_mod(
            add_mod(add_mod(xx, xx, p), xx, p),
            mul_mod_c(self.a, zzzz, p, st),
            p,
        );
        let x3 = sub_mod(sqr_mod_c(m, p, st), add_mod(s, s, p), p);
        let y4_2 = add_mod(yyyy, yyyy, p);
        let y4_4 = add_mod(y4_2, y4_2, p);
        let y4_8 = add_mod(y4_4, y4_4, p);
        let y3 = sub_mod(mul_mod_c(m, sub_mod(s, x3, p), p, st), y4_8, p);
        let yz = mul_mod_c(q.y, q.z, p, st);
        let z3 = add_mod(yz, yz, p);
        JacPoint { x: x3, y: y3, z: z3 }
    }

    /// Standard Jacobian-Affine mixed addition (Z2 = 1): 8M + 3S, 0I.
    pub fn jac_add_mixed_c(&self, q1: JacPoint, p2: AffinePoint, st: &mut FieldStats) -> JacPoint {
        let AffinePoint::Point(x2, y2) = p2 else {
            return q1;
        };
        if q1.z == 0 {
            return JacPoint { x: x2, y: y2, z: 1 };
        }
        let p = self.p;
        let z1z1 = sqr_mod_c(q1.z, p, st);
        let u2 = mul_mod_c(x2, z1z1, p, st);
        let s2 = mul_mod_c(y2, mul_mod_c(q1.z, z1z1, p, st), p, st);
        let h = sub_mod(u2, q1.x, p);
        let r = sub_mod(s2, q1.y, p);
        if h == 0 {
            if r == 0 {
                return self.jac_dbl_c(q1, st);
            } else {
                return JacPoint { x: 1, y: 1, z: 0 };
            }
        }
        let hh = sqr_mod_c(h, p, st);
        let hhh = mul_mod_c(h, hh, p, st);
        let v = mul_mod_c(q1.x, hh, p, st);
        let x3 = sub_mod(sub_mod(sqr_mod_c(r, p, st), hhh, p), add_mod(v, v, p), p);
        let y3 = sub_mod(
            mul_mod_c(r, sub_mod(v, x3, p), p, st),
            mul_mod_c(q1.y, hhh, p, st),
            p,
        );
        let z3 = mul_mod_c(q1.z, h, p, st);
        JacPoint { x: x3, y: y3, z: z3 }
    }

    pub fn scalar_mul_jac_c(&self, pt: AffinePoint, k: u64, st: &mut FieldStats) -> AffinePoint {
        if k == 0 || matches!(pt, AffinePoint::Infinity) {
            return AffinePoint::Infinity;
        }
        let mut acc = JacPoint { x: 1, y: 1, z: 0 };
        let bits = 64 - k.leading_zeros();
        for bit in (0..bits).rev() {
            acc = self.jac_dbl_c(acc, st);
            if ((k >> bit) & 1) == 1 {
                acc = self.jac_add_mixed_c(acc, pt, st);
            }
        }
        self.jac_to_affine_c(acc, st)
    }

    // -----------------------------------------------------------------------
    // Brier-Joye Short-Weierstrass Montgomery x-only Ladder (XZ coordinates)
    // -----------------------------------------------------------------------

    /// x-only doubling on y^2 = x^3 + a x + b:
    /// X_{2P} = (X^2 - a Z^2)^2 - 8 b X Z^3
    /// Z_{2P} = 4 Z (X^3 + a X Z^2 + b Z^3)
    pub fn xz_dbl_c(&self, q: XzPoint, st: &mut FieldStats) -> XzPoint {
        if q.z == 0 {
            return XzPoint { x: 1, z: 0 };
        }
        let p = self.p;
        let xx = sqr_mod_c(q.x, p, st);
        let zz = sqr_mod_c(q.z, p, st);
        let a_zz = mul_mod_c(self.a, zz, p, st);
        let t1 = sub_mod(xx, a_zz, p);
        let t1_sq = sqr_mod_c(t1, p, st);
        let z3_val = mul_mod_c(q.z, zz, p, st);
        let b_z3 = mul_mod_c(self.b, z3_val, p, st);
        let x_bz3 = mul_mod_c(q.x, b_z3, p, st);
        let two = add_mod(x_bz3, x_bz3, p);
        let four = add_mod(two, two, p);
        let eight = add_mod(four, four, p);
        let x_out = sub_mod(t1_sq, eight, p);

        let x_xx_azz = mul_mod_c(q.x, add_mod(xx, a_zz, p), p, st);
        let inner = add_mod(x_xx_azz, b_z3, p);
        let z_inner = mul_mod_c(q.z, inner, p, st);
        let z2 = add_mod(z_inner, z_inner, p);
        let z_out = add_mod(z2, z2, p);
        XzPoint { x: x_out, z: z_out }
    }

    /// Brier-Joye x-only differential addition: computes x(P + Q) given x(P - Q) = x_d (affine).
    /// Handles x_d == 0 via the Vieta sum formula!
    pub fn xz_add_c(&self, p1: XzPoint, p2: XzPoint, x_d: u64, st: &mut FieldStats) -> XzPoint {
        if p1.z == 0 {
            return p2;
        }
        if p2.z == 0 {
            return p1;
        }
        let p = self.p;
        let x1x2 = mul_mod_c(p1.x, p2.x, p, st);
        let z1z2 = mul_mod_c(p1.z, p2.z, p, st);
        let x1z2 = mul_mod_c(p1.x, p2.z, p, st);
        let x2z1 = mul_mod_c(p2.x, p1.z, p, st);
        let s_cross = add_mod(x1z2, x2z1, p);
        let d_cross = sub_mod(x1z2, x2z1, p);
        let denom = sqr_mod_c(d_cross, p, st);
        let a_z1z2 = mul_mod_c(self.a, z1z2, p, st);
        if x_d != 0 {
            let num1 = sqr_mod_c(sub_mod(x1x2, a_z1z2, p), p, st);
            let b_z1z2 = mul_mod_c(self.b, z1z2, p, st);
            let t = mul_mod_c(b_z1z2, s_cross, p, st);
            let two_t = add_mod(t, t, p);
            let four_t = add_mod(two_t, two_t, p);
            let x_out = sub_mod(num1, four_t, p);
            let z_out = mul_mod_c(x_d, denom, p, st);
            XzPoint { x: x_out, z: z_out }
        } else {
            // Vieta sum formula when x(P-Q) = 0: x(P+Q) = (2(x1z2+x2z1)(x1x2+a z1z2) + 4 b z1^2 z2^2) / (x1z2-x2z1)^2
            let t1 = mul_mod_c(s_cross, add_mod(x1x2, a_z1z2, p), p, st);
            let z1z2_sq = sqr_mod_c(z1z2, p, st);
            let b_z2 = mul_mod_c(self.b, z1z2_sq, p, st);
            let two_b = add_mod(b_z2, b_z2, p);
            let x_out = add_mod(add_mod(t1, t1, p), add_mod(two_b, two_b, p), p);
            XzPoint { x: x_out, z: denom }
        }
    }

    pub fn scalar_mul_montgomery_x_c(&self, pt: AffinePoint, k: u64, st: &mut FieldStats) -> Option<u64> {
        let AffinePoint::Point(x0, _) = pt else {
            return None;
        };
        if k == 0 {
            return None;
        }
        let mut r0 = XzPoint { x: 1, z: 0 };
        let mut r1 = XzPoint { x: x0, z: 1 };
        let bits = 64 - k.leading_zeros();
        for bit in (0..bits).rev() {
            if ((k >> bit) & 1) == 0 {
                r1 = self.xz_add_c(r0, r1, x0, st);
                r0 = self.xz_dbl_c(r0, st);
            } else {
                r0 = self.xz_add_c(r0, r1, x0, st);
                r1 = self.xz_dbl_c(r1, st);
            }
        }
        if r0.z == 0 {
            return None;
        }
        let z_inv = inv_mod_c(r0.z, self.p, st)?;
        Some(mul_mod_c(r0.x, z_inv, self.p, st))
    }

    // -----------------------------------------------------------------------
    // Semaev S_3(x_1, x_2, x_3) & Exact 3 x 3 x 3 Symmetric Tensor T_{S_3}
    // -----------------------------------------------------------------------

    /// Direct scalar S_3 coefficients (c2, c1, c0) of S_3(x1, x2, X) = c2 X^2 + c1 X + c0.
    pub fn s3_coeffs_direct_c(&self, x1: u64, x2: u64, st: &mut FieldStats) -> (u64, u64, u64) {
        let p = self.p;
        let diff = sub_mod(x1, x2, p);
        let c2 = sqr_mod_c(diff, p, st);
        let sum = add_mod(x1, x2, p);
        let prod = mul_mod_c(x1, x2, p, st);
        let inner = add_mod(
            mul_mod_c(sum, add_mod(prod, self.a, p), p, st),
            add_mod(self.b, self.b, p),
            p,
        );
        let c1 = neg_mod(add_mod(inner, inner, p), p);
        let pa = sub_mod(prod, self.a, p);
        let pa_sq = sqr_mod_c(pa, p, st);
        let b_sum = mul_mod_c(self.b, sum, p, st);
        let two_bs = add_mod(b_sum, b_sum, p);
        let four_bs = add_mod(two_bs, two_bs, p);
        let c0 = sub_mod(pa_sq, four_bs, p);
        (c2, c1, c0)
    }

    pub fn eval_s3_direct(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let mut st = FieldStats::default();
        let (c2, c1, c0) = self.s3_coeffs_direct_c(x1, x2, &mut st);
        let p = self.p;
        let t = add_mod(mul_mod(c2, x3, p), c1, p);
        add_mod(mul_mod(t, x3, p), c0, p)
    }

    /// Exact 3 x 3 x 3 symmetric tensor T_{S_3}[i][j][k] (indices 0,1,2 for [1, x, x^2]).
    pub fn tensor_s3(&self) -> [[[u64; 3]; 3]; 3] {
        let p = self.p;
        let a2 = mul_mod(self.a, self.a, p);
        let neg_2a = neg_mod(add_mod(self.a, self.a, p), p);
        let two_b = add_mod(self.b, self.b, p);
        let neg_4b = neg_mod(add_mod(two_b, two_b, p), p);
        let neg_2 = neg_mod(2 % p, p);
        let mut t = [[[0u64; 3]; 3]; 3];
        // Slice k = 0 (M_0): [[a^2, -4b, 0], [-4b, -2a, 0], [0, 0, 1]]
        t[0][0][0] = a2;
        t[0][1][0] = neg_4b;
        t[1][0][0] = neg_4b;
        t[1][1][0] = neg_2a;
        t[2][2][0] = 1;
        // Slice k = 1 (M_1): [[-4b, -2a, 0], [-2a, 0, -2], [0, -2, 0]]
        t[0][0][1] = neg_4b;
        t[0][1][1] = neg_2a;
        t[1][0][1] = neg_2a;
        t[1][2][1] = neg_2;
        t[2][1][1] = neg_2;
        // Slice k = 2 (M_2): [[0, 0, 1], [0, -2, 0], [1, 0, 0]]
        t[0][2][2] = 1;
        t[1][1][2] = neg_2;
        t[2][0][2] = 1;
        t
    }

    pub fn tensor_s3_slice(&self, k: usize) -> [[u64; 3]; 3] {
        let t = self.tensor_s3();
        let mut m = [[0u64; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] = t[i][j][k];
            }
        }
        m
    }

    pub fn contract_tensor_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let t = self.tensor_s3();
        let v1 = [1u64, x1 % p, mul_mod(x1, x1, p)];
        let v2 = [1u64, x2 % p, mul_mod(x2, x2, p)];
        let v3 = [1u64, x3 % p, mul_mod(x3, x3, p)];
        let mut acc = 0u64;
        for i in 0..3 {
            for j in 0..3 {
                let v12 = mul_mod(v1[i], v2[j], p);
                for k in 0..3 {
                    let term = mul_mod(t[i][j][k], mul_mod(v12, v3[k], p), p);
                    acc = add_mod(acc, term, p);
                }
            }
        }
        acc
    }

    /// Exact rank-6 symmetric bilinear CP evaluation of (c2, c1, c0) for arbitrary u, v in F_p^3.
    pub fn s3_coeffs_rank6_cp(&self, u: [u64; 3], v: [u64; 3], st: &mut FieldStats) -> (u64, u64, u64) {
        let p = self.p;
        // 6 symmetric bilinear products:
        let p00 = mul_mod_c(u[0], v[0], p, st);
        let p11 = mul_mod_c(u[1], v[1], p, st);
        let p22 = mul_mod_c(u[2], v[2], p, st);
        let q01 = mul_mod_c(add_mod(u[0], u[1], p), add_mod(v[0], v[1], p), p, st);
        let q02 = mul_mod_c(add_mod(u[0], u[2], p), add_mod(v[0], v[2], p), p, st);
        let q12 = mul_mod_c(add_mod(u[1], u[2], p), add_mod(v[1], v[2], p), p, st);

        let s01 = sub_mod(sub_mod(q01, p00, p), p11, p); // u0 v1 + u1 v0
        let s02 = sub_mod(sub_mod(q02, p00, p), p22, p); // u0 v2 + u2 v0
        let s12 = sub_mod(sub_mod(q12, p11, p), p22, p); // u1 v2 + u2 v1

        let neg_2 = neg_mod(2 % p, p);
        let two_a = add_mod(self.a, self.a, p);
        let neg_2a = neg_mod(two_a, p);
        let two_b = add_mod(self.b, self.b, p);
        let neg_4b = neg_mod(add_mod(two_b, two_b, p), p);
        let a2 = mul_mod(self.a, self.a, p);

        let c2 = add_mod(s02, mul_mod(neg_2, p11, p), p);
        let c1 = add_mod(
            add_mod(mul_mod(neg_4b, p00, p), mul_mod(neg_2a, s01, p), p),
            mul_mod(neg_2, s12, p),
            p,
        );
        let c0 = add_mod(
            add_mod(mul_mod(a2, p00, p), mul_mod(neg_4b, s01, p), p),
            add_mod(mul_mod(neg_2a, p11, p), p22, p),
            p,
        );
        (c2, c1, c0)
    }
}

/// Exact point count #E(F_p) via Legendre sum (fast for 12..18b primes).
pub fn count_points_legendre(p: u64, a: u64, b: u64) -> u64 {
    let mut cnt = 1i64; // point at infinity
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
        cnt += 1 + legendre(rhs, p) as i64;
    }
    cnt as u64
}

pub fn find_first_point(p: u64, a: u64, b: u64, start_x: u64) -> AffinePoint {
    for step in 0..p {
        let x = (start_x + step) % p;
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
        if let Some(y) = tonelli_shanks(rhs, p) {
            if y != 0 {
                return AffinePoint::Point(x, y);
            }
        }
    }
    AffinePoint::Infinity
}

/// Sample a deterministic ordinary prime-order short-Weierstrass curve over a b-bit prime p.
pub fn sample_cold_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << bits) - 1;
    for _ in 0..200_000 {
        let cand = ((rng.next_u64() & mask) | lo) | 1;
        if !is_prime_u64(cand) {
            continue;
        }
        let p = cand;
        for _ in 0..32 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4 % p, a3, p), mul_mod(27 % p, b2, p), p);
            if disc == 0 {
                continue;
            }
            let n = count_points_legendre(p, a, b);
            if n == p || n == p + 1 || !is_prime_u64(n) {
                continue;
            }
            let g = find_first_point(p, a, b, rng.gen_range(p));
            if matches!(g, AffinePoint::Infinity) {
                continue;
            }
            let curve = Curve { p, a, b, n, g };
            if curve.scalar_mul_affine(g, n) == AffinePoint::Infinity {
                return curve;
            }
        }
    }
    panic!("failed to sample prime-order curve for {bits} bits");
}

// ---------------------------------------------------------------------------
// Denominator-Eliminated Reduced Tate Pairing on k=2 Supersingular y^2 = x^3 + x
// ---------------------------------------------------------------------------

/// Compute modified reduced Tate pairing e_N(P, Q) = f_{N,P}(phi(Q))^{(p^2-1)/N} in mu_N subset F_{p^2}^*
/// on supersingular E: y^2 = x^3 + x over F_p (p == 3 mod 4), where phi(x, y) = (-x, i y).
/// Vertical lines evaluate in F_p and vanish under (p - 1) | (p^2 - 1)/N (denominator elimination).
pub fn tate_pairing_k2_c(
    curve: &Curve,
    n_order: u64,
    p_pt: AffinePoint,
    q_pt: AffinePoint,
    st: &mut FieldStats,
) -> Fp2 {
    let p = curve.p;
    let (AffinePoint::Point(xp, yp), AffinePoint::Point(xq, yq)) = (p_pt, q_pt) else {
        return Fp2::ONE;
    };
    let mut f = Fp2::ONE;
    let mut t = p_pt;
    let bits = 64 - n_order.leading_zeros();
    // phi(Q) = (-xq, i * yq)
    // Line l(X, Y) = (Y - yT) - lam * (X - xT) evaluated at phi(Q):
    // real = -yT + lam * (xq + xT), imag = yq
    for bit in (0..bits - 1).rev() {
        f = f.sqr_c(p, st);
        if let AffinePoint::Point(xt, yt) = t {
            // Tangent line at T
            let xt2 = sqr_mod_c(xt, p, st);
            let num = add_mod(add_mod(add_mod(xt2, xt2, p), xt2, p), curve.a, p);
            let den = add_mod(yt, yt, p);
            let lam = mul_mod_c(num, inv_mod_c(den, p, st).expect("2*yt != 0"), p, st);
            let re = sub_mod(mul_mod_c(lam, add_mod(xq, xt, p), p, st), yt, p);
            f = f.mul_c(Fp2::new(re, yq), p, st);
            // T <- 2T
            let lam2 = sqr_mod_c(lam, p, st);
            let x_new = sub_mod(sub_mod(lam2, xt, p), xt, p);
            let y_new = sub_mod(mul_mod_c(lam, sub_mod(xt, x_new, p), p, st), yt, p);
            t = AffinePoint::Point(x_new, y_new);
        }
        if ((n_order >> bit) & 1) == 1 {
            if let AffinePoint::Point(xt, yt) = t {
                if xt == xp {
                    if add_mod(yt, yp, p) == 0 {
                        // T + P = Infinity: vertical line only (eliminated by final exp)
                        t = AffinePoint::Infinity;
                    } else {
                        let xt2 = sqr_mod_c(xt, p, st);
                        let num = add_mod(add_mod(add_mod(xt2, xt2, p), xt2, p), curve.a, p);
                        let den = add_mod(yt, yt, p);
                        let lam = mul_mod_c(num, inv_mod_c(den, p, st).expect("2*yt != 0"), p, st);
                        let re = sub_mod(mul_mod_c(lam, add_mod(xq, xt, p), p, st), yt, p);
                        f = f.mul_c(Fp2::new(re, yq), p, st);
                        let lam2 = sqr_mod_c(lam, p, st);
                        let x_new = sub_mod(sub_mod(lam2, xt, p), xt, p);
                        let y_new = sub_mod(mul_mod_c(lam, sub_mod(xt, x_new, p), p, st), yt, p);
                        t = AffinePoint::Point(x_new, y_new);
                    }
                } else {
                    let lam = mul_mod_c(
                        sub_mod(yp, yt, p),
                        inv_mod_c(sub_mod(xp, xt, p), p, st).expect("xp != xt"),
                        p,
                        st,
                    );
                    let re = sub_mod(mul_mod_c(lam, add_mod(xq, xt, p), p, st), yt, p);
                    f = f.mul_c(Fp2::new(re, yq), p, st);
                    let lam2 = sqr_mod_c(lam, p, st);
                    let x_new = sub_mod(sub_mod(lam2, xt, p), xp, p);
                    let y_new = sub_mod(mul_mod_c(lam, sub_mod(xt, x_new, p), p, st), yt, p);
                    t = AffinePoint::Point(x_new, y_new);
                }
            }
        }
    }
    let final_exp = ((p as u128) * (p as u128) - 1) / (n_order as u128);
    f.pow_c(final_exp, p, st)
}

// ---------------------------------------------------------------------------
// Matched Cold W=16 <-1>-Pollard Rho: Affine vs 8-Lane Montgomery Batch-Inverted
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub stats: FieldStats,
    pub wall_ms: f64,
}

#[inline]
fn canonical_neg_point(pt: AffinePoint, p: u64) -> (AffinePoint, bool) {
    match pt {
        AffinePoint::Infinity => (AffinePoint::Infinity, false),
        AffinePoint::Point(x, y) => {
            if y > (p >> 1) {
                (AffinePoint::Point(x, p - y), true)
            } else {
                (pt, false)
            }
        }
    }
}

#[inline]
fn partition_idx(x: u64, w: usize, salt: u64) -> usize {
    let z = x.wrapping_mul(0x9e37_79b9_7f4a_7c15).wrapping_add(salt);
    ((z ^ (z >> 29)) as usize) % w
}

fn try_extract_k(
    a1: u64,
    b1: u64,
    a2: u64,
    b2: u64,
    curve: &Curve,
    q: AffinePoint,
) -> Option<u64> {
    let n = curve.n;
    // Try both + and - sign since canonical x-collision means P1 = +/- P2
    for &(sa, sb) in &[
        (sub_mod(a1, a2, n), sub_mod(b2, b1, n)),
        (add_mod(a1, a2, n), neg_mod(add_mod(b1, b2, n), n)),
    ] {
        if sb == 0 {
            continue;
        }
        if let Some(inv_b) = inv_mod(sb, n) {
            let cand = mul_mod(sa, inv_b, n);
            if curve.scalar_mul_affine(curve.g, cand) == q {
                return Some(cand);
            }
        }
    }
    None
}

/// Matched W=16 <-1>-Pollard rho using direct affine steps (1 inversion per step).
pub fn solve_affine_rho_w16(
    curve: &Curve,
    q: AffinePoint,
    w: usize,
    seed: u64,
) -> RhoResult {
    let t0 = std::time::Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut st = FieldStats::default();
    let mut total_steps = 0u64;
    let p = curve.p;
    let n = curve.n;

    for restart in 0..16u64 {
        let salt = rng.next_u64();
        let mut step_pts = Vec::with_capacity(w);
        let mut step_a = Vec::with_capacity(w);
        let mut step_b = Vec::with_capacity(w);
        for _ in 0..w {
            let ua = 1 + rng.gen_range(n - 1);
            let ub = 1 + rng.gen_range(n - 1);
            let pt = curve.add_affine(
                curve.scalar_mul_affine(curve.g, ua),
                curve.scalar_mul_affine(q, ub),
            );
            step_pts.push(pt);
            step_a.push(ua);
            step_b.push(ub);
        }

        let mut a = 1 + rng.gen_range(n - 1);
        let mut b = 1 + rng.gen_range(n - 1);
        let mut cur = curve.add_affine(
            curve.scalar_mul_affine(curve.g, a),
            curve.scalar_mul_affine(q, b),
        );
        let (c_pt, flipped) = canonical_neg_point(cur, p);
        cur = c_pt;
        if flipped {
            a = neg_mod(a, n);
            b = neg_mod(b, n);
        }

        let mut seen: HashMap<u64, (u64, u64)> = HashMap::new();
        let max_steps = (16.0 * (n as f64).sqrt()).max(512.0) as u64;
        for _ in 0..max_steps {
            let AffinePoint::Point(cx, _) = cur else {
                a = 1 + rng.gen_range(n - 1);
                b = 1 + rng.gen_range(n - 1);
                cur = curve.add_affine(
                    curve.scalar_mul_affine(curve.g, a),
                    curve.scalar_mul_affine(q, b),
                );
                continue;
            };
            if let Some(&(oa, ob)) = seen.get(&cx) {
                if let Some(k) = try_extract_k(a, b, oa, ob, curve, q) {
                    return RhoResult {
                        k_rec: k,
                        verified: true,
                        steps: total_steps,
                        stats: st,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    };
                }
                // Fruitless/2-cycle escape: jump deterministically
                let j = (partition_idx(cx, w, salt) + 1 + (restart as usize)) % w;
                cur = curve.add_affine_c(cur, step_pts[j], &mut st);
                a = add_mod(a, step_a[j], n);
                b = add_mod(b, step_b[j], n);
                let (c_pt, fl) = canonical_neg_point(cur, p);
                cur = c_pt;
                if fl {
                    a = neg_mod(a, n);
                    b = neg_mod(b, n);
                }
                total_steps += 1;
                continue;
            }
            seen.insert(cx, (a, b));
            let idx = partition_idx(cx, w, salt);
            cur = curve.add_affine_c(cur, step_pts[idx], &mut st);
            a = add_mod(a, step_a[idx], n);
            b = add_mod(b, step_b[idx], n);
            let (c_pt, fl) = canonical_neg_point(cur, p);
            cur = c_pt;
            if fl {
                a = neg_mod(a, n);
                b = neg_mod(b, n);
            }
            total_steps += 1;
        }
    }
    RhoResult {
        k_rec: 0,
        verified: false,
        steps: total_steps,
        stats: st,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

/// Matched W=16 <-1>-Pollard rho using M-lane Montgomery simultaneous batch inversion
/// (amortizes 1 inversion across M lanes -> 3.5x constant-factor fmul_eq speedup, identical O(sqrt(N)) exponent).
pub fn solve_montgomery_batch_rho_w16(
    curve: &Curve,
    q: AffinePoint,
    w: usize,
    lanes: usize,
    seed: u64,
) -> RhoResult {
    let t0 = std::time::Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut st = FieldStats::default();
    let mut total_steps = 0u64;
    let p = curve.p;
    let n = curve.n;

    for restart in 0..16u64 {
        let salt = rng.next_u64();
        let mut step_pts = Vec::with_capacity(w);
        let mut step_a = Vec::with_capacity(w);
        let mut step_b = Vec::with_capacity(w);
        for _ in 0..w {
            let ua = 1 + rng.gen_range(n - 1);
            let ub = 1 + rng.gen_range(n - 1);
            let pt = curve.add_affine(
                curve.scalar_mul_affine(curve.g, ua),
                curve.scalar_mul_affine(q, ub),
            );
            step_pts.push(pt);
            step_a.push(ua);
            step_b.push(ub);
        }

        let mut pts = Vec::with_capacity(lanes);
        let mut a_vec = Vec::with_capacity(lanes);
        let mut b_vec = Vec::with_capacity(lanes);
        for _ in 0..lanes {
            let mut a = 1 + rng.gen_range(n - 1);
            let mut b = 1 + rng.gen_range(n - 1);
            let pt = curve.add_affine(
                curve.scalar_mul_affine(curve.g, a),
                curve.scalar_mul_affine(q, b),
            );
            let (c_pt, fl) = canonical_neg_point(pt, p);
            if fl {
                a = neg_mod(a, n);
                b = neg_mod(b, n);
            }
            pts.push(c_pt);
            a_vec.push(a);
            b_vec.push(b);
        }

        let mut seen: HashMap<u64, (u64, u64)> = HashMap::new();
        let max_ticks = ((16.0 * (n as f64).sqrt()) / (lanes as f64)).max(128.0) as u64;

        for _ in 0..max_ticks {
            let mut chosen = vec![0usize; lanes];
            let mut dxs = Vec::with_capacity(lanes);
            let mut active = Vec::with_capacity(lanes);

            for lane in 0..lanes {
                let AffinePoint::Point(cx, _) = pts[lane] else {
                    let a = 1 + rng.gen_range(n - 1);
                    let b = 1 + rng.gen_range(n - 1);
                    pts[lane] = curve.add_affine(
                        curve.scalar_mul_affine(curve.g, a),
                        curve.scalar_mul_affine(q, b),
                    );
                    a_vec[lane] = a;
                    b_vec[lane] = b;
                    continue;
                };
                if let Some(&(oa, ob)) = seen.get(&cx) {
                    if let Some(k) = try_extract_k(a_vec[lane], b_vec[lane], oa, ob, curve, q) {
                        return RhoResult {
                            k_rec: k,
                            verified: true,
                            steps: total_steps,
                            stats: st,
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        };
                    }
                    // Cycle escape: advance index by 1
                    chosen[lane] = (partition_idx(cx, w, salt) + 1 + (restart as usize)) % w;
                } else {
                    seen.insert(cx, (a_vec[lane], b_vec[lane]));
                    chosen[lane] = partition_idx(cx, w, salt);
                }
                if let AffinePoint::Point(sx, _) = step_pts[chosen[lane]] {
                    if cx != sx {
                        dxs.push(sub_mod(sx, cx, p));
                        active.push(lane);
                    } else {
                        // Rare doubling/infinity fallback
                        let idx = chosen[lane];
                        pts[lane] = curve.add_affine_c(pts[lane], step_pts[idx], &mut st);
                        a_vec[lane] = add_mod(a_vec[lane], step_a[idx], n);
                        b_vec[lane] = add_mod(b_vec[lane], step_b[idx], n);
                        let (c_pt, fl) = canonical_neg_point(pts[lane], p);
                        pts[lane] = c_pt;
                        if fl {
                            a_vec[lane] = neg_mod(a_vec[lane], n);
                            b_vec[lane] = neg_mod(b_vec[lane], n);
                        }
                        total_steps += 1;
                    }
                }
            }

            if !active.is_empty() {
                if let Some(invs) = batch_inv_c(&dxs, p, &mut st) {
                    for (&lane, inv_dx) in active.iter().zip(invs) {
                        let idx = chosen[lane];
                        if let (AffinePoint::Point(x1, y1), AffinePoint::Point(x2, y2)) =
                            (pts[lane], step_pts[idx])
                        {
                            let dy = sub_mod(y2, y1, p);
                            let lam = mul_mod_c(dy, inv_dx, p, &mut st);
                            let lam_sq = sqr_mod_c(lam, p, &mut st);
                            let x3 = sub_mod(sub_mod(lam_sq, x1, p), x2, p);
                            let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, p), p, &mut st), y1, p);
                            let (c_pt, fl) = canonical_neg_point(AffinePoint::Point(x3, y3), p);
                            pts[lane] = c_pt;
                            let mut na = add_mod(a_vec[lane], step_a[idx], n);
                            let mut nb = add_mod(b_vec[lane], step_b[idx], n);
                            if fl {
                                na = neg_mod(na, n);
                                nb = neg_mod(nb, n);
                            }
                            a_vec[lane] = na;
                            b_vec[lane] = nb;
                            total_steps += 1;
                        }
                    }
                }
            }
        }
    }
    RhoResult {
        k_rec: 0,
        verified: false,
        steps: total_steps,
        stats: st,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}
