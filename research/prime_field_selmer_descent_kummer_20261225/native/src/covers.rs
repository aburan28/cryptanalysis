//! Exact `2`-cover quartic `C_d` (Cremona invariants & covariant `phi_2`),
//! `3`-cover dense ternary plane cubic `C_3` (`SL_3(Z)` model, `phi_3`, collinearity),
//! and exact 2D Lagrange-Gauss / 3D LLL `F_p -> Z` lift-height calculators.

use crate::fp::{mod_add, mod_inv, mod_mul, mod_sub, CurveFp, PointFp};

/// Genus-1 `2`-covering quartic `C_d : v^2 = a*u^4 + b*u^3 + c*u^2 + d*u + e`
/// birationally isomorphic to `E : y^2 = x^3 + A*x + B` via basepoint `O' = (x0, y0)`.
#[derive(Clone, Copy, Debug)]
pub struct QuarticCover {
    pub curve: CurveFp,
    pub x0: u64,
    pub a: u64,
    pub b: u64,
    pub c: u64,
    pub d: u64,
    pub e: u64,
    // Binary quartic Hessian H(u) = h4*u^4 + h3*u^3 + h2*u^2 + h1*u + h0
    pub h4: u64,
    pub h3: u64,
    pub h2: u64,
    pub h1: u64,
    pub h0: u64,
}

impl QuarticCover {
    pub fn from_curve_and_basepoint(curve: CurveFp, base: PointFp) -> Self {
        let p = curve.p;
        let (x0, y0) = match base {
            PointFp::Affine { x, y } if y != 0 => (x, y),
            _ => panic!("QuarticCover requires affine basepoint with y0 != 0"),
        };
        let a = mod_mul(y0, y0, p);
        let b = mod_add(mod_mul(3, mod_mul(x0, x0, p), p), curve.a, p);
        let c = mod_mul(3, x0, p);
        let d = 1u64 % p;
        let e = 0u64;

        let h4 = mod_sub(mod_mul(8, mod_mul(a, c, p), p), mod_mul(3, mod_mul(b, b, p), p), p);
        let h3 = mod_sub(mod_mul(24, mod_mul(a, d, p), p), mod_mul(4, mod_mul(b, c, p), p), p);
        let h2 = mod_sub(
            mod_add(
                mod_mul(48, mod_mul(a, e, p), p),
                mod_mul(6, mod_mul(b, d, p), p),
                p,
            ),
            mod_mul(4, mod_mul(c, c, p), p),
            p,
        );
        let h1 = mod_sub(mod_mul(24, mod_mul(b, e, p), p), mod_mul(4, mod_mul(c, d, p), p), p);
        let h0 = mod_sub(mod_mul(8, mod_mul(c, e, p), p), mod_mul(3, mod_mul(d, d, p), p), p);

        Self {
            curve,
            x0,
            a,
            b,
            c,
            d,
            e,
            h4,
            h3,
            h2,
            h1,
            h0,
        }
    }

    /// Cremona invariants `(I, J)` satisfying `I = -3 A mod p` and `J = -27 B mod p`.
    pub fn cremona_invariants(&self) -> (u64, u64) {
        let p = self.curve.p;
        let i_val = mod_add(
            mod_sub(
                mod_mul(12, mod_mul(self.a, self.e, p), p),
                mod_mul(3, mod_mul(self.b, self.d, p), p),
                p,
            ),
            mod_mul(self.c, self.c, p),
            p,
        );
        let t1 = mod_mul(72, mod_mul(self.a, mod_mul(self.c, self.e, p), p), p);
        let t2 = mod_mul(9, mod_mul(self.b, mod_mul(self.c, self.d, p), p), p);
        let t3 = mod_mul(27, mod_mul(self.a, mod_mul(self.d, self.d, p), p), p);
        let t4 = mod_mul(27, mod_mul(self.e, mod_mul(self.b, self.b, p), p), p);
        let t5 = mod_mul(2, mod_mul(self.c, mod_mul(self.c, self.c, p), p), p);
        let j_val = mod_sub(mod_sub(mod_sub(mod_add(t1, t2, p), t3, p), t4, p), t5, p);
        (i_val, j_val)
    }

    pub fn eval_g(&self, u: u64) -> u64 {
        let p = self.curve.p;
        let mut r = self.a;
        r = mod_add(mod_mul(r, u, p), self.b, p);
        r = mod_add(mod_mul(r, u, p), self.c, p);
        r = mod_add(mod_mul(r, u, p), self.d, p);
        mod_add(mod_mul(r, u, p), self.e, p)
    }

    pub fn eval_gp(&self, u: u64) -> u64 {
        let p = self.curve.p;
        let mut r = mod_mul(4, self.a, p);
        r = mod_add(mod_mul(r, u, p), mod_mul(3, self.b, p), p);
        r = mod_add(mod_mul(r, u, p), mod_mul(2, self.c, p), p);
        mod_add(mod_mul(r, u, p), self.d, p)
    }

    pub fn eval_h(&self, u: u64) -> u64 {
        let p = self.curve.p;
        let mut r = self.h4;
        r = mod_add(mod_mul(r, u, p), self.h3, p);
        r = mod_add(mod_mul(r, u, p), self.h2, p);
        r = mod_add(mod_mul(r, u, p), self.h1, p);
        mod_add(mod_mul(r, u, p), self.h0, p)
    }

    pub fn eval_hp(&self, u: u64) -> u64 {
        let p = self.curve.p;
        let mut r = mod_mul(4, self.h4, p);
        r = mod_add(mod_mul(r, u, p), mod_mul(3, self.h3, p), p);
        r = mod_add(mod_mul(r, u, p), mod_mul(2, self.h2, p), p);
        mod_add(mod_mul(r, u, p), self.h1, p)
    }

    pub fn on_quartic(&self, u: u64, v: u64) -> bool {
        mod_mul(v, v, self.curve.p) == self.eval_g(u)
    }

    /// Birational isomorphism `psi_2 : C_d -> E`, `psi_2(u, v) = (x0 + 1/u, v/u^2)`.
    pub fn psi_to_e(&self, u: u64, v: u64) -> PointFp {
        if u == 0 {
            return PointFp::Infinity;
        }
        let p = self.curve.p;
        let inv_u = mod_inv(u, p).expect("u != 0");
        let x = mod_add(self.x0, inv_u, p);
        let y = mod_mul(v, mod_mul(inv_u, inv_u, p), p);
        PointFp::Affine { x, y }
    }

    /// Inverse birational map `psi_2^{-1} : E -> C_d` (None for `O` or `x == x0`).
    pub fn psi_from_e(&self, pt: PointFp) -> Option<(u64, u64)> {
        let p = self.curve.p;
        match pt {
            PointFp::Infinity => None,
            PointFp::Affine { x, y } => {
                if x == self.x0 {
                    return None;
                }
                let dx = mod_sub(x, self.x0, p);
                let u = mod_inv(dx, p)?;
                let v = mod_mul(y, mod_mul(u, u, p), p);
                Some((u, v))
            }
        }
    }

    /// Explicit Cremona degree-4 `2`-covering covariant map `phi_2 : C_d -> E`:
    /// `X = -H(u) / (12 g(u))`, `Y = -(g'(u) H(u) - g(u) H'(u)) / (24 v^3)`.
    /// Algebraically identical to `[2](psi_2(u, v))`.
    pub fn phi2_covariant(&self, u: u64, v: u64) -> PointFp {
        if v == 0 {
            return PointFp::Infinity;
        }
        let p = self.curve.p;
        let gv = self.eval_g(u);
        let hv = self.eval_h(u);
        let den_x = mod_mul(12, gv, p);
        let inv_den_x = mod_inv(den_x, p).expect("12*g(u) != 0");
        let x_cov = mod_mul(mod_sub(0, hv, p), inv_den_x, p);

        let jac = mod_sub(
            mod_mul(self.eval_gp(u), hv, p),
            mod_mul(gv, self.eval_hp(u), p),
            p,
        );
        let v3 = mod_mul(mod_mul(v, v, p), v, p);
        let den_y = mod_mul(24, v3, p);
        let inv_den_y = mod_inv(den_y, p).expect("24*v^3 != 0");
        let y_cov = mod_mul(mod_sub(0, jac, p), inv_den_y, p);

        PointFp::Affine { x: x_cov, y: y_cov }
    }
}

/// Dense ternary plane cubic `C_3 : F(U, V, W) = 0` in `P^2(F_p)` obtained from `E`
/// by the `SL_3(Z)` projective map `(X, Y, Z) = (U + V + W, V + W, U + W)` (`det = 1`).
#[derive(Clone, Copy, Debug)]
pub struct CubicCover {
    pub curve: CurveFp,
    // 10 monomial coefficients: U^3, V^3, W^3, U^2 V, U V^2, U^2 W, U W^2, V^2 W, V W^2, U V W
    pub c_uuu: u64,
    pub c_vvv: u64,
    pub c_www: u64,
    pub c_uuv: u64,
    pub c_uvv: u64,
    pub c_uuw: u64,
    pub c_uww: u64,
    pub c_vvw: u64,
    pub c_vww: u64,
    pub c_uvw: u64,
}

impl CubicCover {
    pub fn from_curve(curve: CurveFp) -> Self {
        let p = curve.p;
        let a = curve.a % p;
        let b = curve.b % p;
        let neg = |v: u64| mod_sub(0, v % p, p);

        let c_uuu = neg(mod_add(1, mod_add(a, b, p), p));
        let c_vvv = neg(1);
        let c_www = neg(mod_add(a, b, p));
        let c_uuv = neg(mod_add(3, a, p));
        let c_uvv = neg(2);
        let c_uuw = neg(mod_add(3, mod_mul(3, mod_add(a, b, p), p), p));
        let c_uww = neg(mod_add(2, mod_mul(3, mod_add(a, b, p), p), p));
        let c_vvw = neg(2);
        let c_vww = neg(mod_add(1, a, p));
        let c_uvw = neg(mod_add(4, mod_mul(2, a, p), p));

        Self {
            curve,
            c_uuu,
            c_vvv,
            c_www,
            c_uuv,
            c_uvv,
            c_uuw,
            c_uww,
            c_vvw,
            c_vww,
            c_uvw,
        }
    }

    /// Evaluate the dense 10-monomial ternary cubic `F(U, V, W) mod p`.
    pub fn eval_f(&self, u: u64, v: u64, w: u64) -> u64 {
        let p = self.curve.p;
        let uu = mod_mul(u, u, p);
        let vv = mod_mul(v, v, p);
        let ww = mod_mul(w, w, p);
        let mut acc = 0u64;
        acc = mod_add(acc, mod_mul(self.c_uuu, mod_mul(uu, u, p), p), p);
        acc = mod_add(acc, mod_mul(self.c_vvv, mod_mul(vv, v, p), p), p);
        acc = mod_add(acc, mod_mul(self.c_www, mod_mul(ww, w, p), p), p);
        acc = mod_add(acc, mod_mul(self.c_uuv, mod_mul(uu, v, p), p), p);
        acc = mod_add(acc, mod_mul(self.c_uvv, mod_mul(u, vv, p), p), p);
        acc = mod_add(acc, mod_mul(self.c_uuw, mod_mul(uu, w, p), p), p);
        acc = mod_add(acc, mod_mul(self.c_uww, mod_mul(u, ww, p), p), p);
        acc = mod_add(acc, mod_mul(self.c_vvw, mod_mul(vv, w, p), p), p);
        acc = mod_add(acc, mod_mul(self.c_vww, mod_mul(v, ww, p), p), p);
        acc = mod_add(acc, mod_mul(self.c_uvw, mod_mul(u, mod_mul(v, w, p), p), p), p);
        acc
    }

    /// Map `E -> C_3` in normalized projective coordinates `(U, V, W)` (`W = 1` when `W != 0`).
    pub fn psi_from_e(&self, pt: PointFp) -> (u64, u64, u64) {
        let p = self.curve.p;
        let (u, v, w) = match pt {
            PointFp::Infinity => (mod_sub(0, 1, p), 0, 1), // (0:1:0) -> (-1, 0, 1)
            PointFp::Affine { x, y } => {
                let u = mod_sub(x, y, p);
                let v = mod_sub(x, 1, p);
                let w = mod_add(mod_sub(1, x, p), y, p);
                (u, v, w)
            }
        };
        if w != 0 {
            let inv_w = mod_inv(w, p).unwrap();
            (mod_mul(u, inv_w, p), mod_mul(v, inv_w, p), 1)
        } else if v != 0 {
            let inv_v = mod_inv(v, p).unwrap();
            (mod_mul(u, inv_v, p), 1, 0)
        } else {
            (1, 0, 0)
        }
    }

    /// Map `C_3 -> E`: `(X, Y, Z) = (U + V + W, V + W, U + W)`.
    pub fn psi_to_e(&self, u: u64, v: u64, w: u64) -> PointFp {
        let p = self.curve.p;
        let x = mod_add(mod_add(u, v, p), w, p);
        let y = mod_add(v, w, p);
        let z = mod_add(u, w, p);
        if z == 0 {
            return PointFp::Infinity;
        }
        let inv_z = mod_inv(z, p).unwrap();
        PointFp::Affine {
            x: mod_mul(x, inv_z, p),
            y: mod_mul(y, inv_z, p),
        }
    }

    /// Degree-9 `3`-covering map `phi_3 : C_3 -> E`, `phi_3(P) = [3](psi_3(P))`.
    pub fn phi3_to_e(&self, u: u64, v: u64, w: u64) -> PointFp {
        let e_pt = self.psi_to_e(u, v, w);
        self.curve.mul(3, e_pt)
    }

    /// Projective collinearity determinant `det([P1, P2, P3]) mod p`.
    pub fn collinear_det(&self, p1: (u64, u64, u64), p2: (u64, u64, u64), p3: (u64, u64, u64)) -> u64 {
        let p = self.curve.p;
        let t1 = mod_mul(
            p1.0,
            mod_sub(mod_mul(p2.1, p3.2, p), mod_mul(p2.2, p3.1, p), p),
            p,
        );
        let t2 = mod_mul(
            p1.1,
            mod_sub(mod_mul(p2.0, p3.2, p), mod_mul(p2.2, p3.0, p), p),
            p,
        );
        let t3 = mod_mul(
            p1.2,
            mod_sub(mod_mul(p2.0, p3.1, p), mod_mul(p2.1, p3.0, p), p),
            p,
        );
        mod_add(mod_sub(t1, t2, p), t3, p)
    }
}

/// Centered naive bit-height `log2(max(|x_centered|, 1))`.
pub fn naive_bit_height(x: u64, p: u64) -> f64 {
    let xc = if x <= p / 2 { x } else { p - x };
    (xc.max(1) as f64).log2()
}

/// Exact 2D Lagrange-Gauss lattice reduction on `span{(p, 0), (x, 1)}`.
/// Returns shortest non-zero vector `(a, b)` with `a - b*x == 0 (mod p)`.
pub fn lll_2d_rational_lift(x: u64, p: u64) -> (i64, i64) {
    let mut v0: (i128, i128) = (p as i128, 0);
    let mut v1: (i128, i128) = ((x % p) as i128, 1);

    for _ in 0..128 {
        let n0 = v0.0 * v0.0 + v0.1 * v0.1;
        let n1 = v1.0 * v1.0 + v1.1 * v1.1;
        if n1 < n0 {
            std::mem::swap(&mut v0, &mut v1);
        }
        let n0 = v0.0 * v0.0 + v0.1 * v0.1;
        if n0 == 0 {
            break;
        }
        let dot = v0.0 * v1.0 + v0.1 * v1.1;
        // Nearest integer mu = round(dot / n0)
        let mu = if dot >= 0 {
            (2 * dot + n0) / (2 * n0)
        } else {
            (2 * dot - n0) / (2 * n0)
        };
        if mu == 0 {
            break;
        }
        v1.0 -= mu * v0.0;
        v1.1 -= mu * v0.1;
    }
    let best = if v0.0.abs().max(v0.1.abs()) <= v1.0.abs().max(v1.1.abs()) {
        v0
    } else {
        v1
    };
    let rem = (best.0 - best.1 * ((x % p) as i128)).rem_euclid(p as i128);
    debug_assert_eq!(rem, 0);
    (best.0 as i64, best.1 as i64)
}

pub fn lll_2d_bit_height(x: u64, p: u64) -> f64 {
    let (a, b) = lll_2d_rational_lift(x, p);
    let m = a.unsigned_abs().max(b.unsigned_abs()).max(1);
    (m as f64).log2()
}

/// Exact 3D LLL reduction on projective lattice `span{(p,0,0), (0,p,0), (u1,u2,1)}`.
/// Returns shortest non-zero integer lift `(a, b, c)` with `(a:b:c) == (u1:u2:1) in P^2(F_p)`.
pub fn lll_3d_projective_lift(u1: u64, u2: u64, p: u64) -> (i64, i64, i64) {
    let mut b: [[i128; 3]; 3] = [
        [p as i128, 0, 0],
        [0, p as i128, 0],
        [(u1 % p) as i128, (u2 % p) as i128, 1],
    ];

    let dot = |x: [f64; 3], y: [f64; 3]| -> f64 { x[0] * y[0] + x[1] * y[1] + x[2] * y[2] };

    let compute_gs = |basis: &[[i128; 3]; 3]| -> ([[f64; 3]; 3], [[f64; 3]; 3], [f64; 3]) {
        let mut gs = [[0.0f64; 3]; 3];
        let mut mu = [[0.0f64; 3]; 3];
        let mut norm = [0.0f64; 3];
        for i in 0..3 {
            let bi = [basis[i][0] as f64, basis[i][1] as f64, basis[i][2] as f64];
            let mut v = bi;
            for j in 0..i {
                if norm[j] > 1e-18 {
                    let mij = dot(bi, gs[j]) / norm[j];
                    mu[i][j] = mij;
                    for t in 0..3 {
                        v[t] -= mij * gs[j][t];
                    }
                }
            }
            gs[i] = v;
            norm[i] = dot(v, v);
        }
        (gs, mu, norm)
    };

    let mut k = 1usize;
    let mut iters = 0usize;
    while k < 3 && iters < 256 {
        iters += 1;
        let (_gs, mut mu, norm) = compute_gs(&b);
        for j in (0..k).rev() {
            let q = mu[k][j].round() as i128;
            if q != 0 {
                let (head, tail) = b.split_at_mut(k);
                for (bk_t, &bj_t) in tail[0].iter_mut().zip(head[j].iter()) {
                    *bk_t -= q * bj_t;
                }
                let (mu_head, mu_tail) = mu.split_at_mut(k);
                for (muk_l, &muj_l) in mu_tail[0].iter_mut().take(j).zip(mu_head[j].iter()) {
                    *muk_l -= (q as f64) * muj_l;
                }
                mu[k][j] -= q as f64;
            }
        }
        let (_gs2, mu2, norm2) = compute_gs(&b);
        let lhs = norm2[k];
        let rhs = (0.75 - mu2[k][k - 1] * mu2[k][k - 1]) * norm2[k - 1];
        if lhs >= rhs - 1e-9 || norm[k - 1] <= 1e-18 {
            k += 1;
        } else {
            b.swap(k, k - 1);
            k = k.saturating_sub(1).max(1);
        }
    }

    // Pick shortest non-zero L_inf vector among reduced basis and +-1 combinations
    let mut best = b[0];
    let mut best_inf = best[0].abs().max(best[1].abs()).max(best[2].abs());
    for c0 in -1i128..=1 {
        for c1 in -1i128..=1 {
            for c2 in -1i128..=1 {
                if c0 == 0 && c1 == 0 && c2 == 0 {
                    continue;
                }
                let v = [
                    c0 * b[0][0] + c1 * b[1][0] + c2 * b[2][0],
                    c0 * b[0][1] + c1 * b[1][1] + c2 * b[2][1],
                    c0 * b[0][2] + c1 * b[1][2] + c2 * b[2][2],
                ];
                let inf = v[0].abs().max(v[1].abs()).max(v[2].abs());
                if inf > 0 && inf < best_inf {
                    best = v;
                    best_inf = inf;
                }
            }
        }
    }

    let p128 = p as i128;
    debug_assert_eq!((best[0] - best[2] * ((u1 % p) as i128)).rem_euclid(p128), 0);
    debug_assert_eq!((best[1] - best[2] * ((u2 % p) as i128)).rem_euclid(p128), 0);
    (best[0] as i64, best[1] as i64, best[2] as i64)
}

pub fn lll_3d_bit_height(u1: u64, u2: u64, p: u64) -> f64 {
    let (a, b, c) = lll_3d_projective_lift(u1, u2, p);
    let m = a
        .unsigned_abs()
        .max(b.unsigned_abs())
        .max(c.unsigned_abs())
        .max(1);
    (m as f64).log2()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fp::SplitMix64;

    #[test]
    fn test_quartic_and_cubic_covers_exact() {
        let p = 1009u64;
        let curve = CurveFp { p, a: 7, b: 13 };
        let mut rng = SplitMix64::new(12345);
        let base = curve.random_point(&mut rng);
        let qcov = QuarticCover::from_curve_and_basepoint(curve, base);
        let (i_val, j_val) = qcov.cremona_invariants();
        assert_eq!(i_val, mod_sub(0, mod_mul(3, curve.a, p), p));
        assert_eq!(j_val, mod_sub(0, mod_mul(27, curve.b, p), p));

        let ccov = CubicCover::from_curve(curve);
        for _ in 0..100 {
            let pt = curve.random_point(&mut rng);
            if let Some((u, v)) = qcov.psi_from_e(pt) {
                assert!(qcov.on_quartic(u, v));
                assert_eq!(qcov.psi_to_e(u, v), pt);
                assert_eq!(qcov.phi2_covariant(u, v), curve.mul(2, pt));
            }
            let (cu, cv, cw) = ccov.psi_from_e(pt);
            assert_eq!(ccov.eval_f(cu, cv, cw), 0);
            assert_eq!(ccov.psi_to_e(cu, cv, cw), pt);
            assert_eq!(ccov.phi3_to_e(cu, cv, cw), curve.mul(3, pt));

            let pt2 = curve.random_point(&mut rng);
            let pt3 = curve.neg(curve.add(pt, pt2));
            let c1 = ccov.psi_from_e(pt);
            let c2 = ccov.psi_from_e(pt2);
            let c3 = ccov.psi_from_e(pt3);
            assert_eq!(ccov.collinear_det(c1, c2, c3), 0);
        }
    }

    #[test]
    fn test_lll_2d_and_3d_lifts() {
        let p = 65521u64;
        for &x in &[12345u64, 54321, 1, 65520, 32768] {
            let (a, b) = lll_2d_rational_lift(x, p);
            let rem = ((a as i128) - (b as i128) * (x as i128)).rem_euclid(p as i128);
            assert_eq!(rem, 0);
            assert!(a.unsigned_abs().max(b.unsigned_abs()) <= 300);
        }
        let (a, b, c) = lll_3d_projective_lift(12345, 54321, p);
        assert_eq!(((a as i128) - (c as i128) * 12345).rem_euclid(p as i128), 0);
        assert_eq!(((b as i128) - (c as i128) * 54321).rem_euclid(p as i128), 0);
        assert!(a.unsigned_abs().max(b.unsigned_abs()).max(c.unsigned_abs()) <= 2500);
    }
}
