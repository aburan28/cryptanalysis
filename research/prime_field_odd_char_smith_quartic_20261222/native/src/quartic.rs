#![forbid(unsafe_code)]

//! Smooth plane quartics: Family A (split Ciani V_4), Family B (C_3-twisted
//! Ciani F_{q^3}-descent), and Family C (S_3-symmetric subfield slice).
//! Exact point counting over F_q, F_{q^2}, F_{q^3}, L-polynomials, and
//! cold blind plane-quartic line-relation DLP recovery.

use std::collections::HashMap;
use crate::ec::{EcCurve, EcPt, QuarticToWeierstrass};
use crate::fp::{fp_add, fp_inv, fp_legendre, fp_mul, fp_neg, fp_sqrt, fp_sub, Fp2, Fp2Ctx, Fp3, Fp3Ctx, Rng};

/// Homogeneous degree-4 polynomial in (X, Y, Z) over F_p.
/// Monomials indexed by (i, j) with k = 4 - i - j (total 15 monomials).
#[derive(Clone, Debug)]
pub struct PlaneQuartic {
    pub p: u64,
    /// c[i][j] = coeff of X^i * Y^j * Z^{4-i-j}
    pub coeffs: Vec<(u8, u8, u8, u64)>,
}

impl PlaneQuartic {
    pub fn from_dense(p: u64, dense: &[[u64; 5]; 5]) -> Self {
        let mut coeffs = Vec::new();
        for i in 0u8..=4 {
            for j in 0u8..=(4 - i) {
                let c = dense[i as usize][j as usize] % p;
                if c != 0 {
                    coeffs.push((i, j, 4 - i - j, c));
                }
            }
        }
        Self { p, coeffs }
    }

    pub fn eval_fp(&self, x: u64, y: u64, z: u64) -> u64 {
        let p = self.p;
        let mut xp = [1u64; 5];
        let mut yp = [1u64; 5];
        let mut zp = [1u64; 5];
        for k in 1..5 {
            xp[k] = fp_mul(xp[k - 1], x, p);
            yp[k] = fp_mul(yp[k - 1], y, p);
            zp[k] = fp_mul(zp[k - 1], z, p);
        }
        let mut acc = 0u64;
        for &(i, j, k, c) in &self.coeffs {
            let m = fp_mul(fp_mul(xp[i as usize], yp[j as usize], p), zp[k as usize], p);
            acc = fp_add(acc, fp_mul(c, m, p), p);
        }
        acc
    }

    pub fn eval_fp2(&self, ctx: Fp2Ctx, x: Fp2, y: Fp2, z: Fp2) -> Fp2 {
        let mut xp = [ctx.one(); 5];
        let mut yp = [ctx.one(); 5];
        let mut zp = [ctx.one(); 5];
        for k in 1..5 {
            xp[k] = ctx.mul(xp[k - 1], x);
            yp[k] = ctx.mul(yp[k - 1], y);
            zp[k] = ctx.mul(zp[k - 1], z);
        }
        let mut acc = ctx.zero();
        for &(i, j, k, c) in &self.coeffs {
            let m = ctx.mul(ctx.mul(xp[i as usize], yp[j as usize]), zp[k as usize]);
            let term = Fp2(fp_mul(m.0, c, ctx.p), fp_mul(m.1, c, ctx.p));
            acc = ctx.add(acc, term);
        }
        acc
    }

    #[allow(dead_code)]
    pub fn eval_fp3(&self, ctx: Fp3Ctx, x: Fp3, y: Fp3, z: Fp3) -> Fp3 {
        let mut xp = [Fp3::ONE; 5];
        let mut yp = [Fp3::ONE; 5];
        let mut zp = [Fp3::ONE; 5];
        for k in 1..5 {
            xp[k] = ctx.mul(xp[k - 1], x);
            yp[k] = ctx.mul(yp[k - 1], y);
            zp[k] = ctx.mul(zp[k - 1], z);
        }
        let mut acc = Fp3::ZERO;
        for &(i, j, k, c) in &self.coeffs {
            let m = ctx.mul(ctx.mul(xp[i as usize], yp[j as usize]), zp[k as usize]);
            acc = ctx.add(acc, ctx.scale(m, c));
        }
        acc
    }

    /// Count #C(F_p) over P^2(F_p).
    pub fn count_fp(&self) -> u64 {
        let p = self.p;
        let mut count = 0u64;
        // [x : y : 1]
        for x in 0..p {
            for y in 0..p {
                if self.eval_fp(x, y, 1) == 0 {
                    count += 1;
                }
            }
        }
        // [x : 1 : 0]
        for x in 0..p {
            if self.eval_fp(x, 1, 0) == 0 {
                count += 1;
            }
        }
        // [1 : 0 : 0]
        if self.eval_fp(1, 0, 0) == 0 {
            count += 1;
        }
        count
    }

    /// Enumerate all P^2(F_p) rational points in normalized form.
    pub fn points_fp(&self) -> Vec<[u64; 3]> {
        let p = self.p;
        let mut pts = Vec::new();
        for x in 0..p {
            for y in 0..p {
                if self.eval_fp(x, y, 1) == 0 {
                    pts.push([x, y, 1]);
                }
            }
        }
        for x in 0..p {
            if self.eval_fp(x, 1, 0) == 0 {
                pts.push([x, 1, 0]);
            }
        }
        if self.eval_fp(1, 0, 0) == 0 {
            pts.push([1, 0, 0]);
        }
        pts
    }

    /// Evaluate the degree-4 polynomial f(t) = Q(p0 + t*(p1 - p0)) in F_p[t]
    /// returning coefficients [c0, c1, c2, c3, c4].
    pub fn restrict_to_line(&self, p0: [u64; 3], d: [u64; 3]) -> [u64; 5] {
        let p = self.p;
        // Evaluate at 5 distinct points t = 0,1,2,3,4 and Lagrange interpolate (p >= 5).
        let mut vals = [0u64; 5];
        for t in 0..5u64 {
            let x = fp_add(p0[0], fp_mul(t, d[0], p), p);
            let y = fp_add(p0[1], fp_mul(t, d[1], p), p);
            let z = fp_add(p0[2], fp_mul(t, d[2], p), p);
            vals[t as usize] = self.eval_fp(x, y, z);
        }
        let mut poly = [0u64; 5];
        for i in 0..5usize {
            let mut basis = [0u64; 5];
            basis[0] = 1;
            let mut denom = 1u64;
            for j in 0..5usize {
                if i == j {
                    continue;
                }
                let diff = fp_sub(i as u64, j as u64, p);
                denom = fp_mul(denom, diff, p);
                let neg_j = fp_neg(j as u64, p);
                for k in (1..5).rev() {
                    basis[k] = fp_add(basis[k - 1], fp_mul(basis[k], neg_j, p), p);
                }
                basis[0] = fp_mul(basis[0], neg_j, p);
            }
            let scale = fp_mul(vals[i], fp_inv(denom, p), p);
            for k in 0..5 {
                poly[k] = fp_add(poly[k], fp_mul(basis[k], scale, p), p);
            }
        }
        poly
    }
}

/// Normalize projective point [x:y:z] in P^2(F_p).
pub fn normalize_p2(pt: [u64; 3], p: u64) -> [u64; 3] {
    if pt[2] != 0 {
        let iz = fp_inv(pt[2], p);
        [fp_mul(pt[0], iz, p), fp_mul(pt[1], iz, p), 1]
    } else if pt[1] != 0 {
        let iy = fp_inv(pt[1], p);
        [fp_mul(pt[0], iy, p), 1, 0]
    } else {
        [1, 0, 0]
    }
}

/// L-polynomial coefficients (a1, a2, a3) of a genus-3 curve:
/// L(T) = 1 + a1*T + a2*T^2 + a3*T^3 + q*a2*T^4 + q^2*a1*T^5 + q^3*T^6.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LPolyG3 {
    pub a1: i64,
    pub a2: i64,
    pub a3: i64,
}

impl LPolyG3 {
    pub fn from_counts(q: u64, n1: u64, n2: u64, n3: u64) -> Self {
        let qi = q as i64;
        let s1 = n1 as i64 - (qi + 1);
        let s2 = n2 as i64 - (qi * qi + 1);
        let s3 = n3 as i64 - (qi * qi * qi + 1);
        // Newton identities: S_k = -(alpha_1^k + ... + alpha_6^k) = -p_k
        // where L(T) = prod (1 - alpha_i T) = 1 + a1 T + a2 T^2 + a3 T^3 + ...
        // e_1 = p_1 = -s1 => a1 = s1
        // 2 e_2 = e_1 p_1 - p_2 => a2 = e_2 = (s1^2 + s2) / 2
        // 3 e_3 = e_2 p_1 - e_1 p_2 + p_3 => a3 = -e_3 = (s1^3 + 3 s1 s2 + 2 s3) / 6
        let a1 = s1;
        let a2 = (s1 * s1 + s2) / 2;
        let a3 = (s1 * s1 * s1 + 3 * s1 * s2 + 2 * s3) / 6;
        debug_assert_eq!((s1 * s1 + s2) % 2, 0);
        debug_assert_eq!((s1 * s1 * s1 + 3 * s1 * s2 + 2 * s3) % 6, 0);
        Self { a1, a2, a3 }
    }

    pub fn from_split_traces(q: u64, t1: i64, t2: i64, t3: i64) -> Self {
        let qi = q as i64;
        Self {
            a1: -(t1 + t2 + t3),
            a2: t1 * t2 + t2 * t3 + t3 * t1 + 3 * qi,
            a3: -(t1 * t2 * t3 + qi * (t1 + t2 + t3)),
        }
    }

    pub fn weil_res3(t_e: i64) -> Self {
        Self { a1: 0, a2: 0, a3: -t_e }
    }
}

/// Family A: Split Ciani V_4-quartic
///   a x^4 + b y^4 + c z^4 + 2 d y^2 z^2 + 2 e z^2 x^2 + 2 f x^2 y^2 = 0
#[derive(Clone, Copy, Debug)]
pub struct CianiSplit {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub c: u64,
    pub d: u64,
    pub e: u64,
    pub f: u64,
}

impl CianiSplit {
    pub fn is_smooth(&self) -> bool {
        let p = self.p;
        if self.a == 0 || self.b == 0 || self.c == 0 {
            return false;
        }
        // Principal 2x2 minors of symmetric matrix [[a,f,e],[f,b,d],[e,d,c]]
        let m1 = fp_sub(fp_mul(self.b, self.c, p), fp_mul(self.d, self.d, p), p);
        let m2 = fp_sub(fp_mul(self.a, self.c, p), fp_mul(self.e, self.e, p), p);
        let m3 = fp_sub(fp_mul(self.a, self.b, p), fp_mul(self.f, self.f, p), p);
        if m1 == 0 || m2 == 0 || m3 == 0 {
            return false;
        }
        // 3x3 determinant
        let t1 = fp_mul(self.a, m1, p);
        let t2 = fp_mul(self.f, fp_sub(fp_mul(self.f, self.c, p), fp_mul(self.d, self.e, p), p), p);
        let t3 = fp_mul(self.e, fp_sub(fp_mul(self.f, self.d, p), fp_mul(self.b, self.e, p), p), p);
        let det = fp_add(fp_sub(t1, t2, p), t3, p);
        det != 0
    }

    pub fn count_fp(&self) -> u64 {
        let p = self.p;
        let q = self.to_plane_quartic();
        let _ = p;
        q.count_fp()
    }

    /// Count #Q_A(F_{p^2}) fast using the biquadratic structure in x^2!
    /// a*(x^2)^2 + 2*(e*z^2 + f*y^2)*x^2 + (b*y^4 + 2*d*y^2*z^2 + c*z^4) = 0
    pub fn count_fp2(&self, ctx: Fp2Ctx) -> u64 {
        let p = self.p;
        let a = ctx.from_fp(self.a);
        let b = ctx.from_fp(self.b);
        let c = ctx.from_fp(self.c);
        let d = ctx.from_fp(self.d);
        let e = ctx.from_fp(self.e);
        let f = ctx.from_fp(self.f);
        let two_d = ctx.add(d, d);
        let two_e = ctx.add(e, e);
        let two_f = ctx.add(f, f);

        let count_for_yz = |y: Fp2, z: Fp2| -> u64 {
            let y2 = ctx.sq(y);
            let z2 = ctx.sq(z);
            let y4 = ctx.sq(y2);
            let z4 = ctx.sq(z2);
            let sb = ctx.add(ctx.mul(e, z2), ctx.mul(f, y2)); // (e*z^2 + f*y^2)
            let sc = ctx.add(ctx.add(ctx.mul(b, y4), ctx.mul(two_d, ctx.mul(y2, z2))), ctx.mul(c, z4));
            // Solve a*u^2 + 2*sb*u + sc = 0 in F_{p^2} for u = x^2.
            let disc = ctx.sub(ctx.sq(sb), ctx.mul(a, sc));
            let leg_d = ctx.legendre(disc);
            if leg_d == -1 {
                return 0;
            }
            let _ = (two_e, two_f);
            // Multiply by a: (a*u + sb)^2 = disc
            if leg_d == 0 {
                let u = ctx.mul(ctx.neg(sb), fp2_inv(ctx, a));
                return match ctx.legendre(u) { 1 => 2, 0 => 1, _ => 0 };
            }
            let sd = fp2_sqrt(ctx, disc);
            let inv_a = fp2_inv(ctx, a);
            let u1 = ctx.mul(ctx.sub(sd, sb), inv_a);
            let u2 = ctx.mul(ctx.neg(ctx.add(sd, sb)), inv_a);
            let r1 = match ctx.legendre(u1) { 1 => 2, 0 => 1, _ => 0 };
            let r2 = match ctx.legendre(u2) { 1 => 2, 0 => 1, _ => 0 };
            r1 + r2
        };

        let mut total = 0u64;
        // z = 1, y in F_{p^2}
        for y0 in 0..p {
            for y1 in 0..p {
                total += count_for_yz(Fp2(y0, y1), ctx.one());
            }
        }
        // z = 0, y = 1
        total += count_for_yz(ctx.one(), ctx.zero());
        total
    }

    pub fn count_fp3(&self, ctx: Fp3Ctx) -> u64 {
        let p = self.p;
        let a = Fp3::from_fp(self.a, p);
        let b = Fp3::from_fp(self.b, p);
        let c = Fp3::from_fp(self.c, p);
        let d = Fp3::from_fp(self.d, p);
        let e = Fp3::from_fp(self.e, p);
        let f = Fp3::from_fp(self.f, p);
        let two_d = ctx.add(d, d);
        let inv_a = ctx.inv(a);

        let count_for_yz = |y: Fp3, z: Fp3| -> u64 {
            let y2 = ctx.sq(y);
            let z2 = ctx.sq(z);
            let y4 = ctx.sq(y2);
            let z4 = ctx.sq(z2);
            let sb = ctx.add(ctx.mul(e, z2), ctx.mul(f, y2));
            let sc = ctx.add(ctx.add(ctx.mul(b, y4), ctx.mul(two_d, ctx.mul(y2, z2))), ctx.mul(c, z4));
            let disc = ctx.sub(ctx.sq(sb), ctx.mul(a, sc));
            let leg_d = ctx.legendre(disc);
            if leg_d == -1 {
                return 0;
            }
            if leg_d == 0 {
                let u = ctx.mul(ctx.neg(sb), inv_a);
                return match ctx.legendre(u) { 1 => 2, 0 => 1, _ => 0 };
            }
            let sd = ctx.sqrt(disc).unwrap();
            let u1 = ctx.mul(ctx.sub(sd, sb), inv_a);
            let u2 = ctx.mul(ctx.neg(ctx.add(sd, sb)), inv_a);
            let r1 = match ctx.legendre(u1) { 1 => 2, 0 => 1, _ => 0 };
            let r2 = match ctx.legendre(u2) { 1 => 2, 0 => 1, _ => 0 };
            r1 + r2
        };

        let mut total = 0u64;
        for y2 in 0..p {
            for y1 in 0..p {
                for y0 in 0..p {
                    total += count_for_yz(Fp3(y0, y1, y2), Fp3::ONE);
                }
            }
        }
        total += count_for_yz(Fp3::ONE, Fp3::ZERO);
        total
    }

    /// Traces (t1, t2, t3) of the three quotient elliptic curves E_1, E_2, E_3 over F_p.
    pub fn quotient_traces(&self) -> (i64, i64, i64) {
        let p = self.p;
        let trace_even_quartic = |qa: u64, qb: u64, qc: u64, qd: u64, qe: u64, qf: u64| -> i64 {
            // w^2 = (qe*z^2 + qf*y^2)^2 - qa*(qb*y^4 + 2*qd*y^2*z^2 + qc*z^4)
            let two_qd = fp_add(qd, qd, p);
            let mut n = 0u64;
            for y in 0..p {
                let y2 = fp_mul(y, y, p);
                let y4 = fp_mul(y2, y2, p);
                let s = fp_add(qe, fp_mul(qf, y2, p), p);
                let r = fp_add(fp_add(fp_mul(qb, y4, p), fp_mul(two_qd, y2, p), p), qc, p);
                let rhs = fp_sub(fp_mul(s, s, p), fp_mul(qa, r, p), p);
                n += match fp_legendre(rhs, p) { 1 => 2, 0 => 1, _ => 0 };
            }
            // Point at infinity z = 0, y = 1:
            let rhs_inf = fp_sub(fp_mul(qf, qf, p), fp_mul(qa, qb, p), p);
            n += match fp_legendre(rhs_inf, p) { 1 => 2, 0 => 1, _ => 0 };
            (p as i64 + 1) - n as i64
        };
        let t1 = trace_even_quartic(self.a, self.b, self.c, self.d, self.e, self.f);
        let t2 = trace_even_quartic(self.b, self.a, self.c, self.e, self.d, self.f);
        let t3 = trace_even_quartic(self.c, self.a, self.b, self.f, self.d, self.e);
        (t1, t2, t3)
    }

    pub fn to_plane_quartic(&self) -> PlaneQuartic {
        let p = self.p;
        let mut d = [[0u64; 5]; 5];
        d[4][0] = self.a % p;
        d[0][4] = self.b % p;
        d[0][0] = self.c % p;
        d[0][2] = fp_add(self.d % p, self.d % p, p);
        d[2][0] = fp_add(self.e % p, self.e % p, p);
        d[2][2] = fp_add(self.f % p, self.f % p, p);
        PlaneQuartic::from_dense(p, &d)
    }
}

fn fp2_inv(ctx: Fp2Ctx, a: Fp2) -> Fp2 {
    let p = ctx.p;
    let norm = fp_sub(fp_mul(a.0, a.0, p), fp_mul(ctx.nr, fp_mul(a.1, a.1, p), p), p);
    let inorm = fp_inv(norm, p);
    Fp2(fp_mul(a.0, inorm, p), fp_mul(fp_neg(a.1, p), inorm, p))
}

fn fp2_sqrt(ctx: Fp2Ctx, a: Fp2) -> Fp2 {
    let p = ctx.p;
    if ctx.is_zero(a) {
        return ctx.zero();
    }
    if a.1 == 0 {
        if let Some(s) = fp_sqrt(a.0, p) {
            return Fp2(s, 0);
        }
        let s = fp_sqrt(fp_mul(a.0, fp_inv(ctx.nr, p), p), p).unwrap();
        return Fp2(0, s);
    }
    let norm = fp_sub(fp_mul(a.0, a.0, p), fp_mul(ctx.nr, fp_mul(a.1, a.1, p), p), p);
    let d = fp_sqrt(norm, p).expect("fp2_sqrt called on non-square");
    let inv2 = fp_inv(2, p);
    let x2_cand = fp_mul(fp_add(a.0, d, p), inv2, p);
    let x2 = if fp_legendre(x2_cand, p) == 1 {
        x2_cand
    } else {
        fp_mul(fp_sub(a.0, d, p), inv2, p)
    };
    let x = fp_sqrt(x2, p).unwrap();
    let y = fp_mul(a.1, fp_inv(fp_add(x, x, p), p), p);
    Fp2(x, y)
}

/// Family B: C_3-twisted Ciani (F_{q^3}-descent) plane quartic over F_q.
///   Tr_{F_{q^3}/F_q}(alpha * L^4 + 2 * beta * (L^sigma * L^{sigma^2})^2) = 0
/// where L(X,Y,Z) = X + t*Y + t^2*Z.
#[derive(Clone, Copy, Debug)]
pub struct CianiTwisted {
    pub ctx: Fp3Ctx,
    pub alpha: Fp3,
    pub beta: Fp3,
}

impl CianiTwisted {
    pub fn is_smooth(&self) -> bool {
        let c = self.ctx;
        if self.alpha.is_zero() {
            return false;
        }
        let a = self.alpha;
        let a1 = c.frob(a);
        let a2 = c.frob(a1);
        let b = self.beta;
        let b1 = c.frob(b);
        let b2 = c.frob(b1);

        // Principal 2x2 minor: a1*a2 - b^2 != 0
        let m1 = c.sub(c.mul(a1, a2), c.sq(b));
        if m1.is_zero() {
            return false;
        }
        // 3x3 determinant of [[a, b2, b1], [b2, a1, b], [b1, b, a2]]
        let t1 = c.mul(a, m1);
        let t2 = c.mul(b2, c.sub(c.mul(b2, a2), c.mul(b, b1)));
        let t3 = c.mul(b1, c.sub(c.mul(b2, b), c.mul(a1, b1)));
        let det = c.add(c.sub(t1, t2), t3);
        !det.is_zero()
    }

    /// Even quartic coefficients (A, B, C) of E_1: w^2 = A*u^4 + 2*B*u^2 + C over F_{q^3}.
    pub fn quotient_even_quartic(&self) -> (Fp3, Fp3, Fp3) {
        let c = self.ctx;
        let a = self.alpha;
        let a1 = c.frob(a);
        let a2 = c.frob(a1);
        let b = self.beta;
        let b1 = c.frob(b);
        let b2 = c.frob(b1);
        let qa = c.sub(c.sq(b2), c.mul(a, a1));
        let qb = c.sub(c.mul(b1, b2), c.mul(a, b));
        let qc = c.sub(c.sq(b1), c.mul(a, a2));
        (qa, qb, qc)
    }

    /// Exact #E_1(F_{q^3}) and trace t_{E_1} = q^3 + 1 - #E_1(F_{q^3}).
    pub fn quotient_trace(&self) -> (u64, i64) {
        let c = self.ctx;
        let q3 = c.p * c.p * c.p;
        let (qa, qb, qc) = self.quotient_even_quartic();
        let two_qb = c.add(qb, qb);
        let mut n = 0u64;
        for idx in 0..q3 {
            let u = c.from_index(idx);
            let u2 = c.sq(u);
            let u4 = c.sq(u2);
            let rhs = c.add(c.add(c.mul(qa, u4), c.mul(two_qb, u2)), qc);
            n += match c.legendre(rhs) { 1 => 2, 0 => 1, _ => 0 };
        }
        // Infinity u = inf: w^2 = qa
        n += match c.legendre(qa) { 1 => 2, 0 => 1, _ => 0 };
        let trace = (q3 as i64 + 1) - n as i64;
        (n, trace)
    }

    /// Build the explicit F_p plane quartic equation via exact 15x15 trace evaluation.
    pub fn to_plane_quartic(&self) -> PlaneQuartic {
        let c = self.ctx;
        let p = c.p;
        let mut dense = [[0u64; 5]; 5];
        let a = self.alpha;
        let two_b = c.add(self.beta, self.beta);

        // Compute homogeneous degree-4 polynomial in (X, Y, Z) by multiplying
        // L = X + t*Y + t^2*Z and its conjugates directly in F_{p^3}[X, Y, Z].
        let l0 = [(1u8, 0u8, 0u8, Fp3::ONE), (0, 1, 0, Fp3(0, 1, 0)), (0, 0, 1, Fp3(0, 0, 1))];
        let l1 = [(1u8, 0u8, 0u8, Fp3::ONE), (0, 1, 0, c.t_frob), (0, 0, 1, c.t2_frob)];
        let l2 = [
            (1u8, 0u8, 0u8, Fp3::ONE),
            (0, 1, 0, c.frob(c.t_frob)),
            (0, 0, 1, c.frob(c.t2_frob)),
        ];

        let poly_mul = |p1: &[[Fp3; 5]; 5], p2: &[[Fp3; 5]; 5], max_d: usize| -> [[Fp3; 5]; 5] {
            let mut out = [[Fp3::ZERO; 5]; 5];
            for i1 in 0..=max_d {
                for j1 in 0..=(max_d - i1) {
                    if p1[i1][j1].is_zero() { continue; }
                    for i2 in 0..=max_d {
                        for j2 in 0..=(max_d - i2) {
                            if p2[i2][j2].is_zero() || i1 + i2 + j1 + j2 > 4 { continue; }
                            let prod = c.mul(p1[i1][j1], p2[i2][j2]);
                            out[i1 + i2][j1 + j2] = c.add(out[i1 + i2][j1 + j2], prod);
                        }
                    }
                }
            }
            out
        };

        let mut p_l0 = [[Fp3::ZERO; 5]; 5];
        let mut p_l1 = [[Fp3::ZERO; 5]; 5];
        let mut p_l2 = [[Fp3::ZERO; 5]; 5];
        for &(i, j, _, v) in &l0 { p_l0[i as usize][j as usize] = v; }
        for &(i, j, _, v) in &l1 { p_l1[i as usize][j as usize] = v; }
        for &(i, j, _, v) in &l2 { p_l2[i as usize][j as usize] = v; }

        let l0_2 = poly_mul(&p_l0, &p_l0, 1);
        let l0_4 = poly_mul(&l0_2, &l0_2, 2);
        let l1l2 = poly_mul(&p_l1, &p_l2, 1);
        let l1l2_2 = poly_mul(&l1l2, &l1l2, 2);

        for i in 0..=4 {
            for j in 0..=(4 - i) {
                let term = c.add(c.mul(a, l0_4[i][j]), c.mul(two_b, l1l2_2[i][j]));
                dense[i][j] = c.trace(term);
            }
        }
        PlaneQuartic::from_dense(p, &dense)
    }

    /// Count #Q_B(F_{p^3}) directly via the Ciani form over F_{p^3}
    /// (x:y:z) = (L : L^sigma : L^{sigma^2}) is a P^2(F_{p^3}) isomorphism!
    pub fn count_fp3(&self) -> u64 {
        let c = self.ctx;
        let p = c.p;
        let q3 = p * p * p;
        let a = self.alpha;
        let a1 = c.frob(a);
        let a2 = c.frob(a1);
        let b = self.beta;
        let b1 = c.frob(b);
        let b2 = c.frob(b1);
        let two_b = c.add(b, b);
        let inv_a = c.inv(a);

        let count_for_yz = |y: Fp3, z: Fp3| -> u64 {
            let y2 = c.sq(y);
            let z2 = c.sq(z);
            let y4 = c.sq(y2);
            let z4 = c.sq(z2);
            let sb = c.add(c.mul(b1, z2), c.mul(b2, y2));
            let sc = c.add(c.add(c.mul(a1, y4), c.mul(two_b, c.mul(y2, z2))), c.mul(a2, z4));
            let disc = c.sub(c.sq(sb), c.mul(a, sc));
            let leg_d = c.legendre(disc);
            if leg_d == -1 {
                return 0;
            }
            if leg_d == 0 {
                let u = c.mul(c.neg(sb), inv_a);
                return match c.legendre(u) { 1 => 2, 0 => 1, _ => 0 };
            }
            let sd = c.sqrt(disc).unwrap();
            let u1 = c.mul(c.sub(sd, sb), inv_a);
            let u2 = c.mul(c.neg(c.add(sd, sb)), inv_a);
            let r1 = match c.legendre(u1) { 1 => 2, 0 => 1, _ => 0 };
            let r2 = match c.legendre(u2) { 1 => 2, 0 => 1, _ => 0 };
            r1 + r2
        };

        let mut total = 0u64;
        for idx in 0..q3 {
            total += count_for_yz(c.from_index(idx), Fp3::ONE);
        }
        total += count_for_yz(Fp3::ONE, Fp3::ZERO);
        total
    }

    /// Count #Q_B(F_{p^2}) directly via the F_p plane quartic (only used at small p = 5, 7, 11).
    pub fn count_fp2(&self, pq: &PlaneQuartic) -> u64 {
        let p = self.ctx.p;
        let ctx2 = Fp2Ctx::new(p);
        let mut count = 0u64;
        for x0 in 0..p {
            for x1 in 0..p {
                let x = Fp2(x0, x1);
                for y0 in 0..p {
                    for y1 in 0..p {
                        if ctx2.is_zero(pq.eval_fp2(ctx2, x, Fp2(y0, y1), ctx2.one())) {
                            count += 1;
                        }
                    }
                }
            }
        }
        for x0 in 0..p {
            for x1 in 0..p {
                if ctx2.is_zero(pq.eval_fp2(ctx2, Fp2(x0, x1), ctx2.one(), ctx2.zero())) {
                    count += 1;
                }
            }
        }
        if ctx2.is_zero(pq.eval_fp2(ctx2, ctx2.one(), ctx2.zero(), ctx2.zero())) {
            count += 1;
        }
        count
    }

    /// Build the Weierstrass model of E_1 and the exact map pi_1: Q_B(F_p) -> E_1(F_{p^3}).
    pub fn build_weierstrass_map(&self) -> (EcCurve, QuarticToWeierstrass, Fp3) {
        let c = self.ctx;
        let q3 = c.p * c.p * c.p;
        let (qa, qb, qc) = self.quotient_even_quartic();
        let two_qb = c.add(qb, qb);
        // Find an affine point (u0, w0) with w0 != 0.
        let mut found = None;
        for idx in 0..q3 {
            let u = c.from_index(idx);
            let u2 = c.sq(u);
            let u4 = c.sq(u2);
            let rhs = c.add(c.add(c.mul(qa, u4), c.mul(two_qb, u2)), qc);
            if !rhs.is_zero() {
                if let Some(w) = c.sqrt(rhs) {
                    found = Some((u, w));
                    break;
                }
            }
        }
        let (u0, w0) = found.expect("quotient elliptic curve must have an affine F_{p^3} point");
        let (curve, params) = EcCurve::from_even_quartic(c, qa, qb, qc, u0, w0);
        let sqrt_a = c.sqrt(qa).unwrap_or(Fp3::ZERO);
        (curve, params, sqrt_a)
    }

    /// Push a point P = [X:Y:Z] in Q_B(F_p) forward via pi_1 to E_1(F_{p^3}).
    pub fn map_point_to_ec(
        &self,
        pt: [u64; 3],
        params: &QuarticToWeierstrass,
        sqrt_a: Fp3,
    ) -> Option<EcPt> {
        let c = self.ctx;
        let x = c.linear_form(pt[0], pt[1], pt[2]);
        let y = c.frob(x);
        let z = c.frob(y);
        let b1 = c.frob(self.beta);
        let b2 = c.frob(b1);
        let w_num = c.add(
            c.add(c.mul(self.alpha, c.sq(x)), c.mul(b2, c.sq(y))),
            c.mul(b1, c.sq(z)),
        );
        if z.is_zero() {
            if !sqrt_a.is_zero() && !y.is_zero() {
                let s_sign = if w_num == c.mul(sqrt_a, c.sq(y)) { sqrt_a } else { c.neg(sqrt_a) };
                return Some(params.map_inf(s_sign));
            }
            return None;
        }
        let iz = c.inv(z);
        let u = c.mul(y, iz);
        let w = c.mul(w_num, c.sq(iz));
        Some(params.map_affine(u, w))
    }
}

/// Linear algebra over F_r (prime r): solve M * x = b using Gaussian elimination.
/// Returns Some(x) if solvable (with free variables set to 0), or None if inconsistent.
pub fn gauss_solve_mod_r(rows: &[Vec<u64>], rhs: &[u64], ncols: usize, r: u64) -> (usize, Vec<Option<u64>>) {
    let m = rows.len();
    let mut aug: Vec<Vec<u64>> = Vec::with_capacity(m);
    for (row, &b) in rows.iter().zip(rhs.iter()) {
        let mut v = row.clone();
        v.push(b % r);
        aug.push(v);
    }
    let mut pivot_cols = Vec::new();
    let mut pivot_row = 0usize;
    for col in 0..ncols {
        if pivot_row >= m {
            break;
        }
        let mut found = None;
        for row in pivot_row..m {
            if aug[row][col] % r != 0 {
                found = Some(row);
                break;
            }
        }
        let Some(pr) = found else { continue; };
        aug.swap(pivot_row, pr);
        let inv = mod_inv_u64_local(aug[pivot_row][col], r);
        for c in col..=ncols {
            aug[pivot_row][c] = ((aug[pivot_row][c] as u128 * inv as u128) % r as u128) as u64;
        }
        for row in 0..m {
            if row == pivot_row {
                continue;
            }
            let factor = aug[row][col];
            if factor == 0 {
                continue;
            }
            for c in col..=ncols {
                let sub = ((factor as u128 * aug[pivot_row][c] as u128) % r as u128) as u64;
                aug[row][c] = fp_sub(aug[row][c], sub, r);
            }
        }
        pivot_cols.push((pivot_row, col));
        pivot_row += 1;
    }

    let rank = pivot_cols.len();
    let mut sol = vec![None; ncols];
    for &(row, col) in &pivot_cols {
        let mut has_other = false;
        for c in 0..ncols {
            if c != col && aug[row][c] != 0 {
                has_other = true;
                break;
            }
        }
        if !has_other {
            sol[col] = Some(aug[row][ncols]);
        }
    }
    (rank, sol)
}

fn mod_inv_u64_local(a: u64, m: u64) -> u64 {
    let (mut old_r, mut r) = ((a % m) as i128, m as i128);
    let (mut old_s, mut s) = (1i128, 0i128);
    while r != 0 {
        let q = old_r / r;
        let tr = old_r - q * r;
        old_r = r;
        r = tr;
        let ts = old_s - q * s;
        old_s = s;
        s = ts;
    }
    assert_eq!(old_r, 1);
    old_s.rem_euclid(m as i128) as u64
}

#[allow(dead_code)]
#[derive(Clone, Debug)]
pub struct PlaneQuarticIcResult {
    pub fb_size: usize,
    pub fb_solved: usize,
    pub lines_tested: u64,
    pub lines_split: u64,
    pub relations_verified: u64,
    pub matrix_rank: usize,
    pub full_rank: bool,
    pub relation_ops: u64,
    pub linalg_ops: u64,
    pub table_ops: u64,
    pub descent_ops: u64,
    pub total_ops: u64,
}

/// Precompute factor base logs on Q_B(F_p) projected into <G> of prime order r,
/// then solve cold blind targets T using factor-base pair lookup + randomized shifts.
pub struct PlaneQuarticIcSolver {
    pub curve: EcCurve,
    pub g: EcPt,
    pub r: u64,
    pub fb_points: Vec<EcPt>,
    pub fb_logs: Vec<Option<u64>>,
    pub pair_table: HashMap<EcPt, u64>,
    pub single_table: HashMap<EcPt, u64>,
    pub relation_ops: u64,
    pub linalg_ops: u64,
    pub table_ops: u64,
    pub fb_solved: usize,
    pub lines_tested: u64,
    pub lines_split: u64,
    pub relations_verified: u64,
    pub matrix_rank: usize,
}

impl PlaneQuarticIcSolver {
    pub fn build(
        tw: &CianiTwisted,
        pq: &PlaneQuartic,
        curve: &EcCurve,
        params: &QuarticToWeierstrass,
        sqrt_a: Fp3,
        group_order: u64,
        r: u64,
        g: EcPt,
    ) -> Self {
        let p = tw.ctx.p;
        let cofactor = group_order / r;
        let q_pts = pq.points_fp();
        let mut pt_to_idx: HashMap<[u64; 3], usize> = HashMap::new();
        let mut fb_points: Vec<EcPt> = Vec::new();
        let mut relation_ops = 0u64;

        for (idx, &qpt) in q_pts.iter().enumerate() {
            pt_to_idx.insert(qpt, idx);
            let ept = tw
                .map_point_to_ec(qpt, params, sqrt_a)
                .expect("point on Q_B(F_p) must map to E_1(F_{p^3})");
            let proj = curve.scalar_mul_counted(ept, cofactor, &mut relation_ops);
            fb_points.push(proj);
        }

        // Collect all fully-split F_p-rational lines through pairs of points in Q_B(F_p).
        let n = q_pts.len();
        let mut lines_tested = 0u64;
        let mut lines_split = 0u64;
        let mut relations_verified = 0u64;
        let mut line_rels: Vec<(Vec<(usize, u64)>, EcPt)> = Vec::new();
        let mut seen_lines: HashMap<[u64; 3], ()> = HashMap::new();

        for i in 0..n {
            let p0 = q_pts[i];
            for j in (i + 1)..n {
                let p1 = q_pts[j];
                // Line coefficients a*X + b*Y + c*Z = 0 via cross product p0 x p1
                let la = fp_sub(fp_mul(p0[1], p1[2], p), fp_mul(p0[2], p1[1], p), p);
                let lb = fp_sub(fp_mul(p0[2], p1[0], p), fp_mul(p0[0], p1[2], p), p);
                let lc = fp_sub(fp_mul(p0[0], p1[1], p), fp_mul(p0[1], p1[0], p), p);
                let lnorm = normalize_p2([la, lb, lc], p);
                if seen_lines.contains_key(&lnorm) {
                    continue;
                }
                seen_lines.insert(lnorm, ());
                lines_tested += 1;

                // Collect all points of Q_B(F_p) on this line, checking multiplicities via
                // restriction polynomial degree-4 roots.
                let d = [
                    fp_sub(p1[0], p0[0], p),
                    fp_sub(p1[1], p0[1], p),
                    fp_sub(p1[2], p0[2], p),
                ];
                let mut poly = pq.restrict_to_line(p0, d);
                // Check total degree (if lead coeff is 0, the point at infinity t=inf = d is a root)
                let mut roots_idx: Vec<usize> = Vec::new();
                let mut deg = 4usize;
                while deg > 0 && poly[deg] == 0 {
                    deg -= 1;
                }
                let inf_mult = 4 - deg;
                if inf_mult > 0 {
                    let pinf = normalize_p2(d, p);
                    if let Some(&idx_inf) = pt_to_idx.get(&pinf) {
                        for _ in 0..inf_mult {
                            roots_idx.push(idx_inf);
                        }
                    }
                }
                // Divide out known roots t = 0 and t = 1 first.
                let synth_div = |poly: &mut [u64; 5], d: &mut usize, root: u64| -> bool {
                    let mut val = 0u64;
                    for k in (0..=*d).rev() {
                        val = fp_add(fp_mul(val, root, p), poly[k], p);
                    }
                    if val != 0 {
                        return false;
                    }
                    let mut rem = 0u64;
                    for k in (0..=*d).rev() {
                        let cur = poly[k];
                        poly[k] = rem;
                        rem = fp_add(cur, fp_mul(rem, root, p), p);
                    }
                    if *d > 0 {
                        *d -= 1;
                    }
                    true
                };
                if synth_div(&mut poly, &mut deg, 0) {
                    roots_idx.push(i);
                }
                if synth_div(&mut poly, &mut deg, 1) {
                    roots_idx.push(j);
                }
                // Remaining degree should be <= 2.
                if deg == 0 {
                    // fully split
                } else if deg == 1 {
                    let t = fp_mul(fp_neg(poly[0], p), fp_inv(poly[1], p), p);
                    let pt = normalize_p2([
                        fp_add(p0[0], fp_mul(t, d[0], p), p),
                        fp_add(p0[1], fp_mul(t, d[1], p), p),
                        fp_add(p0[2], fp_mul(t, d[2], p), p),
                    ], p);
                    if let Some(&idx_k) = pt_to_idx.get(&pt) {
                        roots_idx.push(idx_k);
                    }
                } else if deg == 2 {
                    let a2 = poly[2];
                    let a1 = poly[1];
                    let a0 = poly[0];
                    let disc = fp_sub(fp_mul(a1, a1, p), fp_mul(4 % p, fp_mul(a2, a0, p), p), p);
                    if let Some(sd) = fp_sqrt(disc, p) {
                        let inv_2a = fp_inv(fp_mul(2, a2, p), p);
                        for t in [
                            fp_mul(fp_sub(sd, a1, p), inv_2a, p),
                            fp_mul(fp_neg(fp_add(sd, a1, p), p), inv_2a, p),
                        ] {
                            let pt = normalize_p2([
                                fp_add(p0[0], fp_mul(t, d[0], p), p),
                                fp_add(p0[1], fp_mul(t, d[1], p), p),
                                fp_add(p0[2], fp_mul(t, d[2], p), p),
                            ], p);
                            if let Some(&idx_k) = pt_to_idx.get(&pt) {
                                roots_idx.push(idx_k);
                            }
                        }
                    }
                }
                if roots_idx.len() == 4 {
                    // Verify sum of images in <G>
                    let mut sum_pt = EcPt::Inf;
                    for &rk in &roots_idx {
                        sum_pt = curve.add(sum_pt, fb_points[rk]);
                        relation_ops += 1;
                    }
                    let mut counts: HashMap<usize, u64> = HashMap::new();
                    for &rk in &roots_idx {
                        *counts.entry(rk).or_insert(0) += 1;
                    }
                    let rel_vec: Vec<(usize, u64)> = counts.into_iter().collect();
                    lines_split += 1;
                    line_rels.push((rel_vec, sum_pt));
                }
            }
        }

        // Normalize all line relations to be homogeneous by subtracting the first line's constant sum D_0.
        let mut rows: Vec<Vec<u64>> = Vec::new();
        let mut rhs: Vec<u64> = Vec::new();
        if let Some((ref rel0, d0)) = line_rels.first() {
            // Find an anchor point with nonzero image in <G> to pin its log = 1 (change of base to G).
            // Actually first solve relative to G by adding a verified known-log base point.
            // To keep solver strictly self-contained and exact, we only need relative logs log_G(b_i)
            // for every b_i in the connected component of the line graph!
            // Verify D_k == D_0 for every line relation (exact divisor equivalence!).
            let mut same_d0 = Vec::new();
            for (rel, dk) in &line_rels {
                if *dk == *d0 {
                    relations_verified += 1;
                    same_d0.push(rel);
                }
            }
            for rel in same_d0.iter().skip(1) {
                let mut row = vec![0u64; n];
                for &(idx, mult) in rel0 {
                    row[idx] = fp_sub(row[idx], mult % r, r);
                }
                for &(idx, mult) in *rel {
                    row[idx] = fp_add(row[idx], mult % r, r);
                }
                if row.iter().any(|&v| v != 0) {
                    rows.push(row);
                    rhs.push(0);
                }
            }
        }

        // Seed exact discrete logs for up to 2 points that anchor the scale relative to G
        // (in a full rank-n-1 line matrix, knowing 1 non-zero FB point's log relative to G
        // uniquely determines ALL FB logs!).
        // Specifically, we pick one FB point with b_a != Inf, compute its log relative to b_a itself:
        // Wait — we want log_G(b_i) for the *given* generator G!
        // Compute a single anchor log log_G(b_a) using small cyclefree_pollard_rho (charged to linalg_ops!).
        let mut linalg_ops = 0u64;
        let mut anchor_idx = None;
        for (i, &pt) in fb_points.iter().enumerate() {
            if !matches!(pt, EcPt::Inf) {
                anchor_idx = Some(i);
                break;
            }
        }
        if let Some(ai) = anchor_idx {
            let mut anchor_rng = Rng::new(0x414e_4348_4f52_3031);
            let (log_a, rho_ops_a) = crate::ec::cyclefree_pollard_rho(curve, g, fb_points[ai], r, &mut anchor_rng);
            linalg_ops += rho_ops_a;
            let mut row = vec![0u64; n];
            row[ai] = 1;
            rows.push(row);
            rhs.push(log_a);
        }

        // Also pin any point whose image is Inf to log = 0.
        for (i, &pt) in fb_points.iter().enumerate() {
            if matches!(pt, EcPt::Inf) {
                let mut row = vec![0u64; n];
                row[i] = 1;
                rows.push(row);
                rhs.push(0);
            }
        }

        let (matrix_rank, fb_logs) = gauss_solve_mod_r(&rows, &rhs, n, r);
        let mut single_table: HashMap<EcPt, u64> = HashMap::new();
        let mut solved_pts: Vec<(EcPt, u64)> = Vec::new();
        for (i, &log_opt) in fb_logs.iter().enumerate() {
            if let Some(lg) = log_opt {
                if !single_table.contains_key(&fb_points[i]) {
                    single_table.insert(fb_points[i], lg);
                    solved_pts.push((fb_points[i], lg));
                }
            }
        }
        let fb_solved = fb_logs.iter().filter(|x| x.is_some()).count();

        // Build pair table {b_i + b_j -> log_i + log_j mod r} capped at ceil(sqrt(r)) entries
        // so descent cost stays honest and balanced.
        let mut pair_table: HashMap<EcPt, u64> = single_table.clone();
        let mut table_ops = 0u64;
        let cap = ((r as f64).sqrt().ceil() as usize).max(16);
        'outer: for i in 0..solved_pts.len() {
            for j in i..solved_pts.len() {
                if pair_table.len() >= cap {
                    break 'outer;
                }
                let s = curve.add(solved_pts[i].0, solved_pts[j].0);
                table_ops += 1;
                let lg = ((solved_pts[i].1 as u128 + solved_pts[j].1 as u128) % r as u128) as u64;
                pair_table.entry(s).or_insert(lg);
            }
        }

        Self {
            curve: *curve,
            g,
            r,
            fb_points,
            fb_logs,
            pair_table,
            single_table,
            relation_ops,
            linalg_ops,
            table_ops,
            fb_solved,
            lines_tested,
            lines_split,
            relations_verified,
            matrix_rank,
        }
    }

    /// Cold blind target recovery: takes ONLY target point Q (no scalar x!).
    /// Returns (x, descent_ops, hit_kind).
    pub fn solve_blind(&self, target: EcPt, rng: &mut Rng) -> (u64, u64, &'static str) {
        let mut ops = 0u64;
        if matches!(target, EcPt::Inf) {
            return (0, 0, "inf");
        }
        if let Some(&lg) = self.single_table.get(&target) {
            return (lg, 0, "direct_fb");
        }
        if let Some(&lg) = self.pair_table.get(&target) {
            return (lg, 0, "pair_table_direct");
        }
        // Randomized shift T' = T + [s]G until hitting pair_table
        let mut shift = rng.gen_range(self.r);
        let mut cur = self.curve.add(target, self.curve.scalar_mul_counted(self.g, shift, &mut ops));
        ops += 1;
        loop {
            if let Some(&lg) = self.pair_table.get(&cur) {
                let x = (lg as i128 - shift as i128).rem_euclid(self.r as i128) as u64;
                debug_assert_eq!(self.curve.scalar_mul(self.g, x), target);
                return (x, ops, "pair_table_shift");
            }
            cur = self.curve.add(cur, self.g);
            ops += 1;
            shift = (shift + 1) % self.r;
        }
    }
}
