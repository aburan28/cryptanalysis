#![forbid(unsafe_code)]

//! Elliptic curve arithmetic over F_{p^3}, even-quartic-to-Weierstrass map,
//! subgroup finding, cyclefree Pollard rho, and negation-aware Pollard rho.

use std::collections::HashMap;
use crate::fp::{Fp3, Fp3Ctx, Rng};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPt {
    Inf,
    Affine(Fp3, Fp3),
}

/// Short Weierstrass curve E: Y^2 = X^3 + a4*X + a6 over F_{p^3}.
#[derive(Clone, Copy, Debug)]
pub struct EcCurve {
    pub ctx: Fp3Ctx,
    pub a4: Fp3,
    pub a6: Fp3,
}

impl EcCurve {
    #[cfg(test)]
    pub fn is_on_curve(&self, pt: EcPt) -> bool {
        match pt {
            EcPt::Inf => true,
            EcPt::Affine(x, y) => {
                let c = self.ctx;
                let lhs = c.sq(y);
                let rhs = c.add(c.add(c.mul(c.sq(x), x), c.mul(self.a4, x)), self.a6);
                lhs == rhs
            }
        }
    }

    #[allow(dead_code)]
    pub fn neg(&self, pt: EcPt) -> EcPt {
        match pt {
            EcPt::Inf => EcPt::Inf,
            EcPt::Affine(x, y) => EcPt::Affine(x, self.ctx.neg(y)),
        }
    }

    pub fn add(&self, p: EcPt, q: EcPt) -> EcPt {
        let c = self.ctx;
        match (p, q) {
            (EcPt::Inf, _) => q,
            (_, EcPt::Inf) => p,
            (EcPt::Affine(x1, y1), EcPt::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == c.neg(y2) || y1.is_zero() {
                        return EcPt::Inf;
                    }
                    // doubling
                    let x1_2 = c.sq(x1);
                    let num = c.add(c.scale(x1_2, 3 % c.p), self.a4);
                    let den = c.add(y1, y1);
                    let lam = c.mul(num, c.inv(den));
                    let x3 = c.sub(c.sq(lam), c.add(x1, x1));
                    let y3 = c.sub(c.mul(lam, c.sub(x1, x3)), y1);
                    EcPt::Affine(x3, y3)
                } else {
                    let num = c.sub(y2, y1);
                    let den = c.sub(x2, x1);
                    let lam = c.mul(num, c.inv(den));
                    let x3 = c.sub(c.sub(c.sq(lam), x1), x2);
                    let y3 = c.sub(c.mul(lam, c.sub(x1, x3)), y1);
                    EcPt::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut pt: EcPt, mut k: u64) -> EcPt {
        let mut res = EcPt::Inf;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        res
    }

    pub fn scalar_mul_counted(&self, mut pt: EcPt, mut k: u64, ops: &mut u64) -> EcPt {
        let mut res = EcPt::Inf;
        while k > 0 {
            if k & 1 == 1 {
                if !matches!(res, EcPt::Inf) && !matches!(pt, EcPt::Inf) {
                    *ops += 1;
                }
                res = self.add(res, pt);
            }
            k >>= 1;
            if k > 0 {
                if !matches!(pt, EcPt::Inf) {
                    *ops += 1;
                }
                pt = self.add(pt, pt);
            }
        }
        res
    }

    /// Count #E(F_{p^3}) = 1 + sum_{x in F_{p^3}} (1 + leg(x^3 + a4*x + a6)).
    #[cfg(test)]
    pub fn count_points(&self) -> u64 {
        let c = self.ctx;
        let q3 = c.p * c.p * c.p;
        let mut count = 1u64;
        for idx in 0..q3 {
            let x = c.from_index(idx);
            let rhs = c.add(c.add(c.mul(c.sq(x), x), c.mul(self.a4, x)), self.a6);
            match c.legendre(rhs) {
                1 => count += 2,
                0 => count += 1,
                _ => {}
            }
        }
        count
    }

    /// Convert an even quartic w^2 = A*u^4 + 2*B*u^2 + C (in F_{p^3}) with a known
    /// affine point (u0, w0) (w0 != 0) to a short Weierstrass model Y^2 = X^3 + a4*X + a6.
    /// Returns (curve, map_fn_params).
    pub fn from_even_quartic(
        ctx: Fp3Ctx,
        a: Fp3,
        b: Fp3,
        _c_coef: Fp3,
        u0: Fp3,
        w0: Fp3,
    ) -> (Self, QuarticToWeierstrass) {
        // Shift u = u0 + 1/s so the point (u0, w0) moves to infinity in s.
        // f(u) = a*u^4 + 2*b*u^2 + c_coef
        // Expand f(u0 + t) = c0 + c1*t + c2*t^2 + c3*t^3 + c4*t^4
        let u2 = ctx.sq(u0);
        let u3 = ctx.mul(u2, u0);
        let two_b = ctx.add(b, b);
        let c0 = ctx.sq(w0); // = f(u0)
        let c1 = ctx.add(ctx.scale(ctx.mul(a, u3), 4 % ctx.p), ctx.scale(ctx.mul(two_b, u0), 2 % ctx.p));
        let c2 = ctx.add(ctx.scale(ctx.mul(a, u2), 6 % ctx.p), two_b);
        let c3 = ctx.scale(ctx.mul(a, u0), 4 % ctx.p);
        let c4 = a;

        // With t = 1/s and v = w/s^2: v^2 = c0*s^4 + c1*s^3 + c2*s^2 + c3*s + c4.
        // Standard transformation (w0 = sqrt(c0) != 0):
        //   X_raw = (2*w0*(v + w0*s^2) + c1*s) / 2 ... wait: use exact Cassels/Connell formula!
        // Set d = c0 = w0^2, a_0 = w0.
        // Let x1 = (2*w0*(v + w0*s^2) + c1*s) -> then v = (2*x1 - c1*s)/(2*w0) - w0*s^2.
        // Actually even simpler: substitute t = u - u0, then divide by t^4:
        //   (w/t^2)^2 = c0*(1/t)^4 + c1*(1/t)^3 + c2*(1/t)^2 + c3*(1/t) + c4.
        // Let S = 1/t, V = w/t^2.
        // Multiply by 4*c0: (2*V)^2 = (2*w0*S^2 + (c1/w0)*S)^2 + (4*c2 - c1^2/c0)*S^2 + 4*c3*S + 4*c4.
        // Set Z = 2*V - 2*w0*S^2 - (c1/w0)*S. Then:
        //   Z*(Z + 4*w0*S^2 + 2*(c1/w0)*S) = (4*c2 - c1^2/c0)*S^2 + 4*c3*S + 4*c4.
        // Rearrange as quadratic in S:
        //   (4*w0*Z - (4*c2 - c1^2/c0))*S^2 + (2*(c1/w0)*Z - 4*c3)*S + (Z^2 - 4*c4) = 0.
        // Discriminant in S is a cubic in Z!
        //   D(Z) = (2*(c1/w0)*Z - 4*c3)^2 - 4*(4*w0*Z - (4*c2 - c1^2/c0))*(Z^2 - 4*c4)
        // Wait: leading term of D(Z) is -16*w0*Z^3.
        // Multiply by (-16*w0)^2 and set x = -16*w0*Z, then we get a monic cubic y^2 = x^3 + p2*x^2 + p1*x + p0!
        //
        // Let's write down the clean coefficients:
        // Let m = c1 / w0, k = 4*c2 - m^2.
        //   D(Z) = (2*m*Z - 4*c3)^2 - 4*(4*w0*Z - k)*(Z^2 - 4*c4)
        // Expand:
        //   (2*m*Z - 4*c3)^2 = 4*m^2*Z^2 - 16*m*c3*Z + 16*c3^2
        //   -4*(4*w0*Z - k)*(Z^2 - 4*c4) = -16*w0*Z^3 + 4*k*Z^2 + 64*w0*c4*Z - 4*k*c4
        // Sum (divide by 4):
        //   (D(Z)/4) = -4*w0*Z^3 + (m^2 + k)*Z^2 + (16*w0*c4 - 4*m*c3)*Z + (4*c3^2 - k*c4)
        // Notice m^2 + k = 4*c2!! So simple!!
        //   (D(Z)/4) = -4*w0*Z^3 + 4*c2*Z^2 + (16*w0*c4 - 4*m*c3)*Z + (4*c3^2 - k*c4)
        // Divide by 4 again? Let W = (D(Z)/4) = ((4*w0*Z - k)*S + (m*Z - 2*c3))^2:
        //   W = ((4*w0*Z - k)*S + m*Z - 2*c3)^2
        // Multiply both sides by (-4*w0)^2 = 16*c0, set x = -4*w0*Z, y = (-4*w0)*((4*w0*Z - k)*S + m*Z - 2*c3):
        //   y^2 = (-4*w0)^2 * (-4*w0*Z^3 + 4*c2*Z^2 + (16*w0*c4 - 4*m*c3)*Z + (4*c3^2 - k*c4))
        //   = x^3 + 4*c2*x^2 + (-4*w0)*(16*w0*c4 - 4*m*c3)*x + 16*c0*(4*c3^2 - k*c4)
        //   = x^3 + 4*c2*x^2 + (16*c1*c3 - 64*c0*c4)*x + 16*c0*(4*c3^2 - (4*c2 - c1^2/c0)*c4)
        //   = x^3 + 4*c2*x^2 + (16*c1*c3 - 64*c0*c4)*x + 16*(4*c0*c3^2 - 4*c0*c2*c4 + c1^2*c4).
        // OMG, look at that formula — it doesn't even depend on the sign of w0 in the curve equation!
        // Depress the cubic x = X - (4*c2)/3:
        let inv3 = ctx.inv(Fp3(3 % ctx.p, 0, 0));
        let p2 = ctx.scale(c2, 4 % ctx.p);
        let p1 = ctx.sub(
            ctx.scale(ctx.mul(c1, c3), 16 % ctx.p),
            ctx.scale(ctx.mul(c0, c4), 64 % ctx.p),
        );
        let p0 = ctx.scale(
            ctx.add(
                ctx.sub(
                    ctx.scale(ctx.mul(c0, ctx.sq(c3)), 4 % ctx.p),
                    ctx.scale(ctx.mul(ctx.mul(c0, c2), c4), 16 % ctx.p),
                ),
                ctx.scale(ctx.mul(ctx.sq(c1), c4), 4 % ctx.p),
            ),
            16 % ctx.p,
        );
        let shift = ctx.mul(p2, inv3); // p2 / 3
        let shift2 = ctx.sq(shift);
        // X^3 + a4*X + a6 with x = X - shift:
        // a4 = p1 - p2^2 / 3
        // a6 = 2*(p2/3)^3 - p1*(p2/3) + p0
        let a4 = ctx.sub(p1, ctx.mul(p2, shift));
        let a6 = ctx.add(ctx.sub(ctx.scale(ctx.mul(shift2, shift), 2 % ctx.p), ctx.mul(p1, shift)), p0);

        let curve = Self { ctx, a4, a6 };
        let m = ctx.mul(c1, ctx.inv(w0));
        let k = ctx.sub(ctx.scale(c2, 4 % ctx.p), ctx.sq(m));
        let params = QuarticToWeierstrass {
            ctx,
            u0,
            w0,
            m,
            k,
            c3,
            shift,
        };
        (curve, params)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct QuarticToWeierstrass {
    pub ctx: Fp3Ctx,
    pub u0: Fp3,
    pub w0: Fp3,
    pub m: Fp3,
    pub k: Fp3,
    pub c3: Fp3,
    pub shift: Fp3,
}

impl QuarticToWeierstrass {
    /// Map affine point (u, w) on w^2 = A*u^4 + 2*B*u^2 + C to short Weierstrass curve.
    pub fn map_affine(&self, u: Fp3, w: Fp3) -> EcPt {
        let c = self.ctx;
        let t = c.sub(u, self.u0);
        if t.is_zero() {
            if w == self.w0 {
                return EcPt::Inf;
            } else {
                // (-w0) point at u = u0 maps to X = shift? Specifically limit as t -> 0:
                // Let's handle it directly using the symmetric formula or return Inf if exact pole.
                return EcPt::Inf;
            }
        }
        let s = c.inv(t);
        let s2 = c.sq(s);
        let v = c.mul(w, s2);
        let two_v = c.add(v, v);
        let two_w0_s2 = c.add(c.mul(self.w0, s2), c.mul(self.w0, s2));
        let z = c.sub(c.sub(two_v, two_w0_s2), c.mul(self.m, s));
        let neg_4w0 = c.neg(c.scale(self.w0, 4 % c.p));
        let x_raw = c.mul(neg_4w0, z);
        let inner = c.sub(
            c.add(c.mul(c.sub(c.scale(c.mul(self.w0, z), 4 % c.p), self.k), s), c.mul(self.m, z)),
            c.add(self.c3, self.c3),
        );
        let y = c.mul(neg_4w0, inner);
        let x = c.add(x_raw, self.shift);
        EcPt::Affine(x, y)
    }

    /// Map point at infinity (u = infinity, w = +/- sqrt(A)*u^2) to short Weierstrass curve.
    /// Here s = 0, v = +/- sqrt(A), so Z = 2*v.
    pub fn map_inf(&self, sqrt_a: Fp3) -> EcPt {
        let c = self.ctx;
        let z = c.add(sqrt_a, sqrt_a);
        let neg_4w0 = c.neg(c.scale(self.w0, 4 % c.p));
        let x_raw = c.mul(neg_4w0, z);
        let inner = c.sub(c.mul(self.m, z), c.add(self.c3, self.c3));
        let y = c.mul(neg_4w0, inner);
        let x = c.add(x_raw, self.shift);
        EcPt::Affine(x, y)
    }
}

pub fn largest_prime_factor(mut n: u64) -> u64 {
    let mut best = 1u64;
    let mut d = 2u64;
    while d * d <= n {
        if n % d == 0 {
            best = d;
            while n % d == 0 {
                n /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        best = n;
    }
    best
}

pub fn find_generator_of_prime_order(curve: &EcCurve, group_order: u64, r: u64, rng: &mut Rng) -> EcPt {
    let cofactor = group_order / r;
    let c = curve.ctx;
    let q3 = c.p * c.p * c.p;
    for _ in 0..1000 {
        let x = c.from_index(rng.gen_range(q3));
        let rhs = c.add(c.add(c.mul(c.sq(x), x), c.mul(curve.a4, x)), curve.a6);
        if let Some(y) = c.sqrt(rhs) {
            let p = EcPt::Affine(x, y);
            let g = curve.scalar_mul(p, cofactor);
            if !matches!(g, EcPt::Inf) {
                debug_assert!(matches!(curve.scalar_mul(g, r), EcPt::Inf));
                return g;
            }
        }
    }
    panic!("failed to find generator of order {r}");
}

fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
    let (mut old_r, mut r) = (a as i128, m as i128);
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
    if old_r != 1 {
        None
    } else {
        Some(old_s.rem_euclid(m as i128) as u64)
    }
}

fn point_bucket(pt: EcPt, branches: usize) -> usize {
    match pt {
        EcPt::Inf => 0,
        EcPt::Affine(x, _) => (x.0 as usize ^ (x.1 as usize).wrapping_mul(31) ^ (x.2 as usize).wrapping_mul(97)) % branches,
    }
}

fn canonical_neg_pt(pt: EcPt, p: u64) -> (EcPt, bool) {
    match pt {
        EcPt::Inf => (EcPt::Inf, false),
        EcPt::Affine(x, y) => {
            let ny = if y.0 == 0 { 0 } else { p - y.0 };
            let neg_y = Fp3(
                ny,
                if y.1 == 0 { 0 } else { p - y.1 },
                if y.2 == 0 { 0 } else { p - y.2 },
            );
            let tup_y = (y.2, y.1, y.0);
            let tup_ny = (neg_y.2, neg_y.1, neg_y.0);
            if tup_ny < tup_y {
                (EcPt::Affine(x, neg_y), true)
            } else {
                (pt, false)
            }
        }
    }
}

/// Cycle-free Pollard rho (Floyd/hash collision table with random walk) on <G> of prime order r.
/// Returns (x, group_ops) such that [x]G == target.
pub fn cyclefree_pollard_rho(
    curve: &EcCurve,
    g: EcPt,
    target: EcPt,
    r: u64,
    rng: &mut Rng,
) -> (u64, u64) {
    const BRANCHES: usize = 16;
    let mut ops = 0u64;
    if matches!(target, EcPt::Inf) {
        return (0, 0);
    }
    if target == g {
        return (1, 0);
    }
    loop {
        let mut step_a = [0u64; BRANCHES];
        let mut step_b = [0u64; BRANCHES];
        let mut step_p = [EcPt::Inf; BRANCHES];
        for i in 0..BRANCHES {
            let a = rng.gen_range(r);
            let b = rng.gen_range(r);
            let pa = curve.scalar_mul_counted(g, a, &mut ops);
            let pb = curve.scalar_mul_counted(target, b, &mut ops);
            step_a[i] = a;
            step_b[i] = b;
            step_p[i] = curve.add(pa, pb);
            ops += 1;
        }
        let mut a = rng.gen_range(r);
        let mut b = rng.gen_range(r);
        let pa = curve.scalar_mul_counted(g, a, &mut ops);
        let pb = curve.scalar_mul_counted(target, b, &mut ops);
        let mut x = curve.add(pa, pb);
        ops += 1;

        let mut seen: HashMap<EcPt, (u64, u64)> = HashMap::new();
        for _ in 0..(r.saturating_mul(2) + 64) {
            if let Some(&(a0, b0)) = seen.get(&x) {
                let num = (a0 as i128 - a as i128).rem_euclid(r as i128) as u64;
                let den = (b as i128 - b0 as i128).rem_euclid(r as i128) as u64;
                if let Some(inv_den) = mod_inv_u64(den, r) {
                    let cand = ((num as u128 * inv_den as u128) % r as u128) as u64;
                    if curve.scalar_mul(g, cand) == target {
                        return (cand, ops);
                    }
                }
                break;
            }
            seen.insert(x, (a, b));
            let k = point_bucket(x, BRANCHES);
            x = curve.add(x, step_p[k]);
            ops += 1;
            a = ((a as u128 + step_a[k] as u128) % r as u128) as u64;
            b = ((b as u128 + step_b[k] as u128) % r as u128) as u64;
        }
    }
}

/// Negation-map-aware Pollard rho (canonical ±P equivalence classes).
pub fn native_neg_rho(
    curve: &EcCurve,
    g: EcPt,
    target: EcPt,
    r: u64,
    rng: &mut Rng,
) -> (u64, u64) {
    const BRANCHES: usize = 16;
    let p = curve.ctx.p;
    let mut ops = 0u64;
    if matches!(target, EcPt::Inf) {
        return (0, 0);
    }
    if target == g {
        return (1, 0);
    }
    loop {
        let mut step_a = [0u64; BRANCHES];
        let mut step_b = [0u64; BRANCHES];
        let mut step_p = [EcPt::Inf; BRANCHES];
        for i in 0..BRANCHES {
            let a = rng.gen_range(r);
            let b = rng.gen_range(r);
            let pa = curve.scalar_mul_counted(g, a, &mut ops);
            let pb = curve.scalar_mul_counted(target, b, &mut ops);
            step_a[i] = a;
            step_b[i] = b;
            step_p[i] = curve.add(pa, pb);
            ops += 1;
        }
        let mut a = rng.gen_range(r);
        let mut b = rng.gen_range(r);
        let pa = curve.scalar_mul_counted(g, a, &mut ops);
        let pb = curve.scalar_mul_counted(target, b, &mut ops);
        let mut x = curve.add(pa, pb);
        ops += 1;

        let mut seen: HashMap<EcPt, (u64, u64)> = HashMap::new();
        for _ in 0..(r.saturating_mul(2) + 64) {
            let (cx, flipped) = canonical_neg_pt(x, p);
            let (ca, cb) = if flipped {
                (if a == 0 { 0 } else { r - a }, if b == 0 { 0 } else { r - b })
            } else {
                (a, b)
            };
            if let Some(&(a0, b0)) = seen.get(&cx) {
                let num = (a0 as i128 - ca as i128).rem_euclid(r as i128) as u64;
                let den = (cb as i128 - b0 as i128).rem_euclid(r as i128) as u64;
                if let Some(inv_den) = mod_inv_u64(den, r) {
                    let cand = ((num as u128 * inv_den as u128) % r as u128) as u64;
                    if curve.scalar_mul(g, cand) == target {
                        return (cand, ops);
                    }
                }
                break;
            }
            seen.insert(cx, (ca, cb));
            let k = point_bucket(cx, BRANCHES);
            x = curve.add(cx, step_p[k]);
            ops += 1;
            a = ((ca as u128 + step_a[k] as u128) % r as u128) as u64;
            b = ((cb as u128 + step_b[k] as u128) % r as u128) as u64;
        }
    }
}
