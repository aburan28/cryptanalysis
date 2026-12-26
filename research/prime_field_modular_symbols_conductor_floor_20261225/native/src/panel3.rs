//! Panel 3 — Best-Case Oracle Control: Planted Small-Conductor Rank-1 & Rank-2 E(Q) Curves
//! Reduced Mod p (37a1, 43a1, 53a1, 61a1, 389a1):
//! - Control 3A: 100% E(Q) -> E(F_p) homomorphism & quadratic canonical height blowup (>100 digits)
//! - Target 3B: Cold target lift-search (bounded-d + 2D Gauss/LLL) vs matched W=16 Pollard rho

use crate::bigint::{
    is_prime_u64, mod_inv, mod_pow, ols_fit, u128_isqrt, u64_isqrt, BigInt, BigRat, SplitMix64,
};
use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct Panel3CurveSpec {
    pub label: String,
    pub conductor: u64,
    pub rank: usize,
    pub a1: i64,
    pub a2: i64,
    pub a3: i64,
    pub a4: i64,
    pub a6: i64,
    pub generators: Vec<(i64, i64)>,
}

/// Exact affine/infinity point on E(Q).
#[derive(Clone, Eq, PartialEq, Debug)]
pub enum RatPoint {
    Inf,
    Affine(BigRat, BigRat),
}

/// Exact affine/infinity point on E(F_p).
#[derive(Clone, Copy, Eq, PartialEq, Hash, Debug)]
pub enum FpPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
struct FpCurve {
    p: u64,
    a1: u64,
    a2: u64,
    a3: u64,
    a4: u64,
    a6: u64,
}

impl FpCurve {
    fn from_spec(spec: &Panel3CurveSpec, p: u64) -> Self {
        let pi = p as i64;
        Self {
            p,
            a1: spec.a1.rem_euclid(pi) as u64,
            a2: spec.a2.rem_euclid(pi) as u64,
            a3: spec.a3.rem_euclid(pi) as u64,
            a4: spec.a4.rem_euclid(pi) as u64,
            a6: spec.a6.rem_euclid(pi) as u64,
        }
    }

    #[inline]
    fn add_m(&self, a: u64, b: u64) -> u64 {
        let s = a as u128 + b as u128;
        if s >= self.p as u128 {
            (s - self.p as u128) as u64
        } else {
            s as u64
        }
    }

    #[inline]
    fn sub_m(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }

    #[inline]
    fn mul_m(&self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    fn is_on_curve(&self, pt: FpPoint) -> bool {
        match pt {
            FpPoint::Inf => true,
            FpPoint::Affine(x, y) => {
                let lhs = self.add_m(
                    self.mul_m(y, y),
                    self.add_m(self.mul_m(self.mul_m(self.a1, x), y), self.mul_m(self.a3, y)),
                );
                let x2 = self.mul_m(x, x);
                let x3 = self.mul_m(x2, x);
                let rhs = self.add_m(
                    x3,
                    self.add_m(
                        self.mul_m(self.a2, x2),
                        self.add_m(self.mul_m(self.a4, x), self.a6),
                    ),
                );
                lhs == rhs
            }
        }
    }

    fn neg_pt(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Affine(x, y) => {
                let s = self.add_m(y, self.add_m(self.mul_m(self.a1, x), self.a3));
                FpPoint::Affine(x, if s == 0 { 0 } else { self.p - s })
            }
        }
    }

    fn add_pt(&self, p1: FpPoint, p2: FpPoint) -> FpPoint {
        match (p1, p2) {
            (FpPoint::Inf, q) => q,
            (q, FpPoint::Inf) => q,
            (FpPoint::Affine(x1, y1), FpPoint::Affine(x2, y2)) => {
                let lam = if x1 == x2 {
                    let denom = self.add_m(
                        self.add_m(y1, y2),
                        self.add_m(self.mul_m(self.a1, x1), self.a3),
                    );
                    if denom == 0 {
                        return FpPoint::Inf;
                    }
                    let x1_2 = self.mul_m(x1, x1);
                    let num = self.sub_m(
                        self.add_m(
                            self.mul_m(3 % self.p, x1_2),
                            self.add_m(self.mul_m(self.mul_m(2 % self.p, self.a2), x1), self.a4),
                        ),
                        self.mul_m(self.a1, y1),
                    );
                    let inv_d = mod_inv(denom, self.p).expect("prime p");
                    self.mul_m(num, inv_d)
                } else {
                    let num = self.sub_m(y2, y1);
                    let denom = self.sub_m(x2, x1);
                    let inv_d = mod_inv(denom, self.p).expect("prime p");
                    self.mul_m(num, inv_d)
                };
                let nu = self.sub_m(y1, self.mul_m(lam, x1));
                let lam2 = self.mul_m(lam, lam);
                let x3 = self.sub_m(
                    self.sub_m(
                        self.sub_m(self.add_m(lam2, self.mul_m(self.a1, lam)), self.a2),
                        x1,
                    ),
                    x2,
                );
                let lam_a1 = self.add_m(lam, self.a1);
                let y3 = self.sub_m(
                    0,
                    self.add_m(self.add_m(self.mul_m(lam_a1, x3), nu), self.a3),
                );
                FpPoint::Affine(x3, y3)
            }
        }
    }

    fn mul_pt(&self, mut pt: FpPoint, mut k: u64) -> FpPoint {
        let mut acc = FpPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_pt(acc, pt);
            }
            pt = self.add_pt(pt, pt);
            k >>= 1;
        }
        acc
    }

    /// Find an affine point with x >= start_x using Tonelli-Shanks.
    fn find_point_from_x(&self, start_x: u64) -> Option<FpPoint> {
        let inv2 = self.p.div_ceil(2);
        for offset in 0..2000u64 {
            let x = (start_x + offset) % self.p;
            let b = self.add_m(self.mul_m(self.a1, x), self.a3);
            let x2 = self.mul_m(x, x);
            let x3 = self.mul_m(x2, x);
            let rhs = self.add_m(
                x3,
                self.add_m(
                    self.mul_m(self.a2, x2),
                    self.add_m(self.mul_m(self.a4, x), self.a6),
                ),
            );
            let disc = self.add_m(self.mul_m(b, b), self.mul_m(4 % self.p, rhs));
            if let Some(s) = tonelli_shanks(disc, self.p) {
                let y = self.mul_m(self.sub_m(s, b), inv2);
                let pt = FpPoint::Affine(x, y);
                debug_assert!(self.is_on_curve(pt));
                return Some(pt);
            }
        }
        None
    }
}

fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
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
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = ((t as u128 * t as u128) % p as u128) as u64;
        while t2 != 1 {
            t2 = ((t2 as u128 * t2 as u128) % p as u128) as u64;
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

/// Exact Shanks-Mestre BSGS order check in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)].
/// Returns Some(N) if #E(F_p) = N is certified prime (verified on P_0 and 3 independent points).
fn certified_prime_order_bsgs(curve: &FpCurve, p0: FpPoint) -> Option<u64> {
    if p0 == FpPoint::Inf || !curve.is_on_curve(p0) {
        return None;
    }
    let p = curve.p;
    let two_sqrt = 2 * u64_isqrt(p) + 2;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let width = hi - lo + 1;
    let m = u64_isqrt(width) + 1;

    // Baby steps: j * p0 for j in 0..m.
    let mut table: HashMap<FpPoint, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = FpPoint::Inf;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = curve.add_pt(cur, p0);
    }

    // Giant steps: start at lo * p0, step by m * p0 (looking for -cur in table -> lo + i*m + j == 0 mod ord).
    let step = curve.mul_pt(p0, m);
    let mut giant = curve.mul_pt(p0, lo);
    let mut hits = Vec::new();
    let max_i = width / m + 2;
    for i in 0..=max_i {
        let neg_g = curve.neg_pt(giant);
        if let Some(&j) = table.get(&neg_g) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi && !hits.contains(&cand) {
                hits.push(cand);
            }
        }
        giant = curve.add_pt(giant, step);
    }

    if hits.len() != 1 {
        return None;
    }
    let ord = hits[0];
    if !is_prime_u64(ord) {
        return None;
    }
    // Verify [ord]P_0 == Inf and [ord]Q == Inf on 3 independent affine points.
    if curve.mul_pt(p0, ord) != FpPoint::Inf {
        return None;
    }
    for trial in 0..3u64 {
        let q = curve.find_point_from_x(101 + trial * 997)?;
        if curve.mul_pt(q, ord) != FpPoint::Inf {
            return None;
        }
    }
    Some(ord)
}

/// Exact general Weierstrass group law over Q.
fn rat_is_on_curve(spec: &Panel3CurveSpec, pt: &RatPoint) -> bool {
    match pt {
        RatPoint::Inf => true,
        RatPoint::Affine(x, y) => {
            let a1 = BigRat::from_i64(spec.a1);
            let a2 = BigRat::from_i64(spec.a2);
            let a3 = BigRat::from_i64(spec.a3);
            let a4 = BigRat::from_i64(spec.a4);
            let a6 = BigRat::from_i64(spec.a6);
            let lhs = y.mul(y).add(&a1.mul(x).mul(y)).add(&a3.mul(y));
            let x2 = x.mul(x);
            let x3 = x2.mul(x);
            let rhs = x3.add(&a2.mul(&x2)).add(&a4.mul(x)).add(&a6);
            lhs == rhs
        }
    }
}

pub fn rat_neg(spec: &Panel3CurveSpec, pt: &RatPoint) -> RatPoint {
    match pt {
        RatPoint::Inf => RatPoint::Inf,
        RatPoint::Affine(x, y) => {
            let a1 = BigRat::from_i64(spec.a1);
            let a3 = BigRat::from_i64(spec.a3);
            let ny = y.neg().sub(&a1.mul(x)).sub(&a3);
            RatPoint::Affine(x.clone(), ny)
        }
    }
}

pub fn rat_add(spec: &Panel3CurveSpec, p1: &RatPoint, p2: &RatPoint) -> RatPoint {
    match (p1, p2) {
        (RatPoint::Inf, q) => q.clone(),
        (q, RatPoint::Inf) => q.clone(),
        (RatPoint::Affine(x1, y1), RatPoint::Affine(x2, y2)) => {
            let a1 = BigRat::from_i64(spec.a1);
            let a2 = BigRat::from_i64(spec.a2);
            let a3 = BigRat::from_i64(spec.a3);
            let a4 = BigRat::from_i64(spec.a4);
            let lam = if x1 == x2 {
                let denom = y1.add(y2).add(&a1.mul(x1)).add(&a3);
                if denom.is_zero() {
                    return RatPoint::Inf;
                }
                let x1_2 = x1.mul(x1);
                let num = BigRat::from_i64(3)
                    .mul(&x1_2)
                    .add(&BigRat::from_i64(2).mul(&a2).mul(x1))
                    .add(&a4)
                    .sub(&a1.mul(y1));
                num.div(&denom)
            } else {
                y2.sub(y1).div(&x2.sub(x1))
            };
            let nu = y1.sub(&lam.mul(x1));
            let x3 = lam
                .mul(&lam)
                .add(&a1.mul(&lam))
                .sub(&a2)
                .sub(x1)
                .sub(x2);
            let y3 = lam.add(&a1).neg().mul(&x3).sub(&nu).sub(&a3);
            RatPoint::Affine(x3, y3)
        }
    }
}

fn reduce_rat_point_mod_p(pt: &RatPoint, p: u64) -> FpPoint {
    match pt {
        RatPoint::Inf => FpPoint::Inf,
        RatPoint::Affine(x, y) => match (x.reduce_mod_p(p), y.reduce_mod_p(p)) {
            (Some(xm), Some(ym)) => FpPoint::Affine(xm, ym),
            _ => FpPoint::Inf,
        },
    }
}

/// Check if rational x = u / d^2 lifts to an exact rational point (u/d^2, v/d^3) on E(Q)
/// whose reduction mod p matches y_mod.
/// Uses exact i128 fast path (safe for |u| <= 10^9, d <= 1000) with BigInt fallback.
fn check_exact_rational_lift(
    spec: &Panel3CurveSpec,
    u: i128,
    d: u64,
    p: u64,
    target_y_mod: u64,
) -> bool {
    let di = d as i128;
    if u.abs() <= 1_000_000_000 && di <= 1000 {
        let d2 = di * di;
        let d3 = d2 * di;
        let d4 = d2 * d2;
        let d6 = d3 * d3;
        let u2 = u * u;
        let u3 = u2 * u;
        let lin = (spec.a1 as i128) * u * di + (spec.a3 as i128) * d3;
        let poly = u3
            + (spec.a2 as i128) * u2 * d2
            + (spec.a4 as i128) * u * d4
            + (spec.a6 as i128) * d6;
        let disc = lin * lin + 4 * poly;
        if disc < 0 {
            return false;
        }
        let s = u128_isqrt(disc as u128);
        if s * s != disc as u128 {
            return false;
        }
        let si = s as i128;
        let d3_mod = (d3.rem_euclid(p as i128)) as u64;
        let Some(d3_inv) = mod_inv(d3_mod, p) else {
            return false;
        };
        for s_signed in [si, -si] {
            let num = s_signed - lin;
            if num % 2 != 0 {
                continue;
            }
            let v = num / 2;
            let v_mod = (v.rem_euclid(p as i128)) as u64;
            let ym = ((v_mod as u128 * d3_inv as u128) % (p as u128)) as u64;
            if ym == target_y_mod {
                return true;
            }
        }
        return false;
    }

    let u_b = BigInt::from_i128(u);
    let d_b = BigInt::from_i128(di);
    let d2 = d_b.mul(&d_b);
    let d3 = d2.mul(&d_b);
    let d4 = d2.mul(&d2);
    let d6 = d3.mul(&d3);
    let u2 = u_b.mul(&u_b);
    let u3 = u2.mul(&u_b);

    let lin = BigInt::from_i64(spec.a1)
        .mul(&u_b)
        .mul(&d_b)
        .add(&BigInt::from_i64(spec.a3).mul(&d3));
    let poly = u3
        .add(&BigInt::from_i64(spec.a2).mul(&u2).mul(&d2))
        .add(&BigInt::from_i64(spec.a4).mul(&u_b).mul(&d4))
        .add(&BigInt::from_i64(spec.a6).mul(&d6));
    let disc = lin.mul(&lin).add(&poly.mul_u64(4));

    let Some(s) = disc.exact_isqrt() else {
        return false;
    };
    for s_signed in [s.clone(), s.neg()] {
        let num = s_signed.sub(&lin);
        if num.rem_u64(2) != 0 {
            continue;
        }
        let v = num.div_trunc(&BigInt::from_i64(2));
        let y_rat = BigRat::new(v, d3.clone());
        if let Some(ym) = y_rat.reduce_mod_p(p) {
            if ym == target_y_mod {
                return true;
            }
        }
    }
    false
}

/// Bounded-denominator direct lift search (1 <= d <= d_max).
fn bounded_d_lift_probe(
    spec: &Panel3CurveSpec,
    pt: FpPoint,
    p: u64,
    d_max: u64,
) -> Option<(i128, u64)> {
    let FpPoint::Affine(xr, yr) = pt else {
        return None;
    };
    let half_p = (p / 2) as i128;
    let pi = p as i128;
    for d in 1..=d_max {
        let d2 = (d as u128) * (d as u128);
        let u_mod = ((d2 * (xr as u128)) % (p as u128)) as i128;
        let u = if u_mod > half_p { u_mod - pi } else { u_mod };
        if check_exact_rational_lift(spec, u, d, p, yr) {
            return Some((u, d));
        }
    }
    None
}

/// Exact 2D Gauss/Lagrange lattice reduction on L(x_R, p) = [[p, 0], [x_R, 1]],
/// enumerating short vectors (u, w) with 0 < w <= d_max^2 and checking w = d^2 rational lifts.
fn gauss_lll_2d_lift_probe(
    spec: &Panel3CurveSpec,
    pt: FpPoint,
    p: u64,
    d_max: u64,
) -> Option<(i128, u64)> {
    let FpPoint::Affine(xr, yr) = pt else {
        return None;
    };
    let mut v1 = (p as i128, 0i128);
    let mut v2 = (xr as i128, 1i128);

    let norm2 = |v: (i128, i128)| v.0 * v.0 + v.1 * v.1;
    let dot = |a: (i128, i128), b: (i128, i128)| a.0 * b.0 + a.1 * b.1;

    loop {
        if norm2(v2) < norm2(v1) {
            std::mem::swap(&mut v1, &mut v2);
        }
        let n1 = norm2(v1);
        if n1 == 0 {
            break;
        }
        let d12 = dot(v1, v2);
        // Nearest integer mu = round(d12 / n1)
        let mu = if d12 >= 0 {
            (2 * d12 + n1) / (2 * n1)
        } else {
            (2 * d12 - n1) / (2 * n1)
        };
        if mu == 0 {
            break;
        }
        let new_v2 = (v2.0 - mu * v1.0, v2.1 - mu * v1.1);
        if norm2(new_v2) >= norm2(v2) {
            break;
        }
        v2 = new_v2;
    }

    let w_lim = (d_max as i128) * (d_max as i128);
    for a in -2i128..=2 {
        for b in -2i128..=2 {
            if a == 0 && b == 0 {
                continue;
            }
            let mut u = a * v1.0 + b * v2.0;
            let mut w = a * v1.1 + b * v2.1;
            if w < 0 {
                u = -u;
                w = -w;
            }
            if w <= 0 || w > w_lim {
                continue;
            }
            let d = u128_isqrt(w as u128);
            if d * d != w as u128 {
                continue;
            }
            if check_exact_rational_lift(spec, u, d as u64, p, yr) {
                return Some((u, d as u64));
            }
        }
    }
    None
}

/// Scalar-blind Teske W=16 cycle-free Pollard rho with Brent cycle detection & restart.
/// Returns (recovered_k, total_group_ops, restarts).
fn pollard_rho_w16(
    curve: &FpCurve,
    p0: FpPoint,
    q: FpPoint,
    order: u64,
    walk_seed: u64,
) -> (u64, u64, usize) {
    const W: usize = 16;
    let mut restarts = 0usize;
    let mut total_ops = 0u64;

    loop {
        let mut rng = SplitMix64::new(walk_seed.wrapping_add((restarts as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        let mut step_pts = [FpPoint::Inf; W];
        for i in 0..W {
            step_a[i] = 1 + rng.gen_range(order - 1);
            step_b[i] = 1 + rng.gen_range(order - 1);
            let p_part = curve.mul_pt(p0, step_a[i]);
            let q_part = curve.mul_pt(q, step_b[i]);
            step_pts[i] = curve.add_pt(p_part, q_part);
            total_ops += 2; // amortized table setup
        }

        let step = |pt: FpPoint, a: u64, b: u64| -> (FpPoint, u64, u64) {
            let idx = match pt {
                FpPoint::Inf => 0usize,
                FpPoint::Affine(x, y) => {
                    let h = x
                        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
                        ^ y.wrapping_mul(0xBF58_476D_1CE4_E5B9);
                    ((h >> 60) as usize) & (W - 1)
                }
            };
            let npt = curve.add_pt(pt, step_pts[idx]);
            let na = (a + step_a[idx]) % order;
            let nb = (b + step_b[idx]) % order;
            (npt, na, nb)
        };

        let init_a = 1 + rng.gen_range(order - 1);
        let init_b = 1 + rng.gen_range(order - 1);
        let init_pt = curve.add_pt(curve.mul_pt(p0, init_a), curve.mul_pt(q, init_b));

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (init_pt, init_a, init_b);
        let mut hare = step(init_pt, init_a, init_b);
        total_ops += 1;

        while tort.0 != hare.0 {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2);
            total_ops += 1;
            lam += 1;
        }

        // Solve (a_t - a_h) == k * (b_h - b_t) mod order
        let db = (hare.2 + order - tort.2) % order;
        if db != 0 {
            let da = (tort.1 + order - hare.1) % order;
            if let Some(inv_db) = mod_inv(db, order) {
                let k_rec = ((da as u128 * inv_db as u128) % order as u128) as u64;
                if curve.mul_pt(p0, k_rec) == q {
                    return (k_rec, total_ops, restarts);
                }
            }
        }
        restarts += 1;
        assert!(restarts < 64, "Pollard rho exceeded max restarts");
    }
}

#[derive(Clone, Debug)]
pub struct HeightSample {
    pub m: usize,
    pub h_naive_x: f64,
    pub x_den_digits: usize,
    pub y_den_digits: usize,
}

#[derive(Clone, Debug)]
pub struct Control3ACurveReport {
    pub label: String,
    pub conductor: u64,
    pub rank: usize,
    pub max_mult: usize,
    pub h_hat_est: f64,
    pub log_h_vs_log_m_slope: f64,
    pub m15_x_den_digits: usize,
    pub m15_y_den_digits: usize,
    pub max_m_x_den_digits: usize,
    pub max_m_y_den_digits: usize,
    pub p2_m15_y_den_digits: usize,
    pub homomorphism_checks_passed: usize,
    pub homomorphism_checks_total: usize,
    pub samples: Vec<HeightSample>,
}

#[derive(Clone, Debug)]
pub struct Target3BInstanceReport {
    pub label: String,
    pub conductor: u64,
    pub rank: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub d_max: u64,
    pub m_ball_dmax: usize,
    pub planted_total: usize,
    pub planted_bounded_d_hits: usize,
    pub planted_lll_hits: usize,
    pub cold_targets: usize,
    pub cold_shifts_total: usize,
    pub cold_bounded_d_hits: usize,
    pub cold_lll_hits: usize,
    pub expected_cold_hits: f64,
    pub rho_verified: usize,
    pub rho_aa_drift: u64,
    pub rho_mean_s: f64,
    pub lift_expected_s: f64,
    pub lift_over_rho_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Target3BBitSummary {
    pub bits: u32,
    pub instances: usize,
    pub cold_shifts_total: usize,
    pub cold_hits_total: usize,
    pub expected_cold_hits_total: f64,
    pub mean_m_ball: f64,
    pub mean_rho_s: f64,
    pub mean_lift_expected_s: f64,
    pub lift_over_rho_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub total_prime_order_reductions: usize,
    pub homomorphism_checks_passed: usize,
    pub homomorphism_checks_total: usize,
    pub max_y_den_digits_overall: usize,
    pub max_m15_y_den_digits_overall: usize,
    pub planted_total: usize,
    pub planted_bounded_d_recovered: usize,
    pub planted_lll_recovered: usize,
    pub planted_recovery_rate: f64,
    pub cold_targets_total: usize,
    pub cold_shifts_total: usize,
    pub cold_bounded_d_hits_total: usize,
    pub cold_lll_hits_total: usize,
    pub cold_hits_b_ge_16: usize,
    pub expected_cold_hits_total: f64,
    pub cold_z_score: f64,
    pub rho_total_solves: usize,
    pub rho_total_verified: usize,
    pub rho_max_aa_drift: u64,
    pub rho_mean_s: f64,
    pub rho_20b_s: f64,
    pub lift_expected_20b_s: f64,
    pub lift_over_rho_20b: f64,
    pub control3a_curves: Vec<Control3ACurveReport>,
    pub target3b_instances: Vec<Target3BInstanceReport>,
    pub target3b_bit_summaries: Vec<Target3BBitSummary>,
}

fn find_good_prime_order_reduction(
    spec: &Panel3CurveSpec,
    bits: u32,
    rng: &mut SplitMix64,
) -> (u64, u64) {
    let lo = (1u64 << (bits - 1)) + 1;
    let hi = (1u64 << bits) - 1;
    let span = (hi - lo) / 2;
    let (gx, gy) = spec.generators[0];
    for _ in 0..500_000 {
        let p = lo + 2 * rng.gen_range(span);
        if p <= 37 || !is_prime_u64(p) || p.is_multiple_of(spec.conductor) {
            continue;
        }
        let curve = FpCurve::from_spec(spec, p);
        let p0 = FpPoint::Affine(gx.rem_euclid(p as i64) as u64, gy.rem_euclid(p as i64) as u64);
        if let Some(ord) = certified_prime_order_bsgs(&curve, p0) {
            return (p, ord);
        }
    }
    panic!("failed to find prime-order reduction for {} at {}b", spec.label, bits);
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel3(
    curves: &[Panel3CurveSpec],
    control3a_prime_bits: &[u32],
    target3b_prime_bits: &[u32],
    max_mult: usize,
    rank2_grid_max: i64,
    cold_targets_per_curve: usize,
    planted_scalars: &[u64],
    shifts_per_target: usize,
    prime_seed: u64,
    scalar_seed: u64,
    walk_seed: u64,
) -> Panel3Report {
    let mut prime_rng = SplitMix64::new(prime_seed);
    let mut scalar_rng = SplitMix64::new(scalar_seed);

    let mut control3a_curves = Vec::new();
    let mut target3b_instances = Vec::new();

    let mut total_prime_order_reductions = 0usize;
    let mut total_homo_passed = 0usize;
    let mut total_homo_total = 0usize;
    let mut max_y_den_digits_overall = 0usize;
    let mut max_m15_y_den_digits_overall = 0usize;

    let mut planted_total = 0usize;
    let mut planted_bounded_d_recovered = 0usize;
    let mut planted_lll_recovered = 0usize;

    let mut cold_targets_total = 0usize;
    let mut cold_shifts_total = 0usize;
    let mut cold_bounded_d_hits_total = 0usize;
    let mut cold_lll_hits_total = 0usize;
    let mut cold_hits_b_ge_16 = 0usize;
    let mut expected_cold_hits_total = 0.0f64;

    let mut rho_total_solves = 0usize;
    let mut rho_total_verified = 0usize;
    let mut rho_max_aa_drift = 0u64;
    let mut rho_s_all = Vec::new();

    for (curve_idx, spec) in curves.iter().enumerate() {
        let (gx0, gy0) = spec.generators[0];
        let p0_q = RatPoint::Affine(BigRat::from_i64(gx0), BigRat::from_i64(gy0));
        assert!(rat_is_on_curve(spec, &p0_q), "generator P0 not on {}", spec.label);

        // Compute exact [m]P_0 for m = 1..=max_mult over Q.
        let mut mults: Vec<RatPoint> = Vec::with_capacity(max_mult + 1);
        mults.push(RatPoint::Inf);
        let mut acc = RatPoint::Inf;
        for _ in 1..=max_mult {
            acc = rat_add(spec, &acc, &p0_q);
            debug_assert!(rat_is_on_curve(spec, &acc));
            mults.push(acc.clone());
        }

        // For rank-2 389a1, also compute [m]P_2 up to m=20 and the small linear-combination grid a*P1 + b*P2.
        let mut p2_m15_y_den_digits = 0usize;
        let mut rank2_points: Vec<RatPoint> = Vec::new();
        if spec.rank >= 2 && spec.generators.len() >= 2 {
            let (gx1, gy1) = spec.generators[1];
            let p2_q = RatPoint::Affine(BigRat::from_i64(gx1), BigRat::from_i64(gy1));
            assert!(rat_is_on_curve(spec, &p2_q), "generator P2 not on {}", spec.label);
            let mut p2_mults = vec![RatPoint::Inf];
            let mut acc2 = RatPoint::Inf;
            for m in 1..=20 {
                acc2 = rat_add(spec, &acc2, &p2_q);
                if m == 15 {
                    if let RatPoint::Affine(_, y) = &acc2 {
                        p2_m15_y_den_digits = y.den.decimal_digits();
                    }
                }
                p2_mults.push(acc2.clone());
            }
            for a in -rank2_grid_max..=rank2_grid_max {
                let pa = if a == 0 {
                    RatPoint::Inf
                } else if a > 0 {
                    mults[a as usize].clone()
                } else {
                    rat_neg(spec, &mults[(-a) as usize])
                };
                for b in -rank2_grid_max..=rank2_grid_max {
                    if a == 0 && b == 0 {
                        continue;
                    }
                    let pb = if b == 0 {
                        RatPoint::Inf
                    } else if b > 0 {
                        p2_mults[b as usize].clone()
                    } else {
                        rat_neg(spec, &p2_mults[(-b) as usize])
                    };
                    let sum_pt = rat_add(spec, &pa, &pb);
                    if sum_pt != RatPoint::Inf {
                        rank2_points.push(sum_pt);
                    }
                }
            }
        }

        // Measure Control 3A height & denominator digit growth on [m]P_0.
        let mut samples = Vec::with_capacity(max_mult);
        let mut log_ms = Vec::new();
        let mut log_hs = Vec::new();
        let mut m15_x_digits = 0usize;
        let mut m15_y_digits = 0usize;
        for (m, pt) in mults.iter().enumerate().skip(1) {
            if let RatPoint::Affine(x, y) = pt {
                let h = x.naive_height_ln();
                let xd = x.den.decimal_digits();
                let yd = y.den.decimal_digits();
                if m == 15 {
                    m15_x_digits = xd;
                    m15_y_digits = yd;
                }
                if m >= 6 && h > 1.0 {
                    log_ms.push((m as f64).ln());
                    log_hs.push(h.ln());
                }
                samples.push(HeightSample {
                    m,
                    h_naive_x: h,
                    x_den_digits: xd,
                    y_den_digits: yd,
                });
            }
        }
        let (quad_slope, _, _) = ols_fit(&log_ms, &log_hs);
        let last_sample = samples.last().unwrap();
        let h_hat_est = last_sample.h_naive_x / (2.0 * (max_mult as f64) * (max_mult as f64));
        max_y_den_digits_overall = max_y_den_digits_overall.max(last_sample.y_den_digits);
        max_m15_y_den_digits_overall =
            max_m15_y_den_digits_overall.max(m15_y_digits.max(p2_m15_y_den_digits));

        // Select 7 prime-order reductions (14..22b) for this curve.
        let mut curve_homo_passed = 0usize;
        let mut curve_homo_total = 0usize;

        for &bits in control3a_prime_bits {
            let (p, order) = find_good_prime_order_reduction(spec, bits, &mut prime_rng);
            total_prime_order_reductions += 1;
            let fp_curve = FpCurve::from_spec(spec, p);
            let p0_fp = reduce_rat_point_mod_p(&p0_q, p);

            // Control 3A: Verify 100% reduction homomorphism ([m]P_0) mod p == [m](P_0 mod p) for m = 1..=max_mult.
            let mut acc_fp = FpPoint::Inf;
            for pt_q in mults.iter().skip(1) {
                acc_fp = fp_curve.add_pt(acc_fp, p0_fp);
                let red_fp = reduce_rat_point_mod_p(pt_q, p);
                curve_homo_total += 1;
                total_homo_total += 1;
                if red_fp == acc_fp {
                    curve_homo_passed += 1;
                    total_homo_passed += 1;
                }
            }

            // Target 3B on 14..20b.
            if !target3b_prime_bits.contains(&bits) {
                continue;
            }
            let d_max = u64_isqrt(u64_isqrt(p)).max(4);
            let d_max2 = (d_max as u128) * (d_max as u128);
            let half_p = (p / 2) as i128;

            // Exact count of liftable rational points in Mordell-Weil ball with d <= d_max and |u| <= p/2.
            let fits_ball = |pt: &RatPoint| -> bool {
                match pt {
                    RatPoint::Inf => false,
                    RatPoint::Affine(x, _) => {
                        if let (Some(u), Some(den)) = (x.num.to_i128(), x.den.to_i128()) {
                            den > 0 && (den as u128) <= d_max2 && u.abs() <= half_p
                        } else {
                            false
                        }
                    }
                }
            };
            let m_ball = if spec.rank == 1 {
                // Both +m*P0 and -m*P0 share the same x-coordinate; count distinct nonzero points.
                2 * mults.iter().skip(1).filter(|pt| fits_ball(pt)).count()
            } else {
                // Deduplicate x-coordinates in rank-2 grid and count each affine point (both signs already in grid).
                let mut seen_pts: Vec<&RatPoint> = Vec::new();
                for pt in &rank2_points {
                    if fits_ball(pt) && !seen_pts.contains(&pt) {
                        seen_pts.push(pt);
                    }
                }
                seen_pts.len().max(2)
            };

            // Planted small-height rational point controls inside the liftable ball:
            // - For rank 1: [ks]P_0 for ks in planted_scalars ({2, 3, 4, 5}), all with d <= 3 <= d_max.
            // - For rank 2 (389a1): 4 distinct small-height rational lattice points in Z*P1 + Z*P2
            //   ([2]P_1, P_1 + P_2, P_1 - P_2, [2]P_2 — all with d <= 3 <= d_max, whereas [3]P_1 already has d > d_max!).
            let mut planted_bd = 0usize;
            let mut planted_lll = 0usize;
            let planted_fp_pts: Vec<FpPoint> = if spec.rank == 1 {
                planted_scalars
                    .iter()
                    .map(|&ks| fp_curve.mul_pt(p0_fp, ks))
                    .collect()
            } else {
                let (gx1, gy1) = spec.generators[1];
                let p2_fp = FpPoint::Affine(
                    gx1.rem_euclid(p as i64) as u64,
                    gy1.rem_euclid(p as i64) as u64,
                );
                vec![
                    fp_curve.add_pt(p0_fp, p0_fp),
                    fp_curve.add_pt(p0_fp, p2_fp),
                    fp_curve.add_pt(p0_fp, fp_curve.neg_pt(p2_fp)),
                    fp_curve.add_pt(p2_fp, p2_fp),
                ]
            };
            for q_planted in planted_fp_pts {
                planted_total += 1;
                if bounded_d_lift_probe(spec, q_planted, p, d_max).is_some() {
                    planted_bd += 1;
                    planted_bounded_d_recovered += 1;
                }
                if gauss_lll_2d_lift_probe(spec, q_planted, p, d_max).is_some() {
                    planted_lll += 1;
                    planted_lll_recovered += 1;
                }
            }

            // Cold scalar-blind targets: lift-search across shifts Q + [i]P_0 + matched W=16 Pollard rho.
            let mut inst_bd_hits = 0usize;
            let mut inst_lll_hits = 0usize;
            let mut inst_rho_verified = 0usize;
            let mut inst_rho_drift = 0u64;
            let mut inst_rho_s_sum = 0.0f64;

            for t_idx in 0..cold_targets_per_curve {
                cold_targets_total += 1;
                // Sample cold scalar well away from tiny planted range [0..50] and [N-50..N].
                let k_cold = 64 + scalar_rng.gen_range(order - 128);
                let q_cold = fp_curve.mul_pt(p0_fp, k_cold);

                // Shift probe Q + [i]P_0 for i in 0..shifts_per_target.
                let mut cur_r = q_cold;
                for _shift in 0..shifts_per_target {
                    cold_shifts_total += 1;
                    if bounded_d_lift_probe(spec, cur_r, p, d_max).is_some() {
                        inst_bd_hits += 1;
                        cold_bounded_d_hits_total += 1;
                        if bits >= 16 {
                            cold_hits_b_ge_16 += 1;
                        }
                    }
                    if gauss_lll_2d_lift_probe(spec, cur_r, p, d_max).is_some() {
                        inst_lll_hits += 1;
                        cold_lll_hits_total += 1;
                    }
                    cur_r = fp_curve.add_pt(cur_r, p0_fp);
                }

                // Matched W=16 cycle-free Pollard rho (run A and A/A duplicate).
                let wseed = walk_seed
                    .wrapping_add((curve_idx as u64) * 1000)
                    .wrapping_add((bits as u64) * 31)
                    .wrapping_add(t_idx as u64);
                let (k_rec, ops_a, _restarts_a) = pollard_rho_w16(&fp_curve, p0_fp, q_cold, order, wseed);
                let (k_rec_aa, ops_aa, _) = pollard_rho_w16(&fp_curve, p0_fp, q_cold, order, wseed);
                let drift = ops_a.abs_diff(ops_aa);
                inst_rho_drift = inst_rho_drift.max(drift);
                rho_max_aa_drift = rho_max_aa_drift.max(drift);
                rho_total_solves += 1;
                if k_rec == k_cold && k_rec_aa == k_cold && fp_curve.mul_pt(p0_fp, k_rec) == q_cold {
                    inst_rho_verified += 1;
                    rho_total_verified += 1;
                }
                let s_val = (ops_a as f64) / (order as f64).sqrt();
                inst_rho_s_sum += s_val;
                rho_s_all.push(s_val);
            }

            let inst_shifts = cold_targets_per_curve * shifts_per_target;
            let exp_hits = (inst_shifts as f64) * (m_ball as f64) / (order as f64);
            expected_cold_hits_total += exp_hits;

            let rho_mean_s = inst_rho_s_sum / (cold_targets_per_curve as f64);
            // Expected shifts to hit a liftable point is order / m_ball (even charging only 1 op/shift!).
            let lift_expected_s = ((order as f64) / (m_ball as f64)) / (order as f64).sqrt();

            target3b_instances.push(Target3BInstanceReport {
                label: spec.label.clone(),
                conductor: spec.conductor,
                rank: spec.rank,
                bits,
                p,
                order,
                d_max,
                m_ball_dmax: m_ball,
                planted_total: planted_scalars.len(),
                planted_bounded_d_hits: planted_bd,
                planted_lll_hits: planted_lll,
                cold_targets: cold_targets_per_curve,
                cold_shifts_total: inst_shifts,
                cold_bounded_d_hits: inst_bd_hits,
                cold_lll_hits: inst_lll_hits,
                expected_cold_hits: exp_hits,
                rho_verified: inst_rho_verified,
                rho_aa_drift: inst_rho_drift,
                rho_mean_s,
                lift_expected_s,
                lift_over_rho_ratio: lift_expected_s / rho_mean_s,
            });
        }

        control3a_curves.push(Control3ACurveReport {
            label: spec.label.clone(),
            conductor: spec.conductor,
            rank: spec.rank,
            max_mult,
            h_hat_est,
            log_h_vs_log_m_slope: quad_slope,
            m15_x_den_digits: m15_x_digits,
            m15_y_den_digits: m15_y_digits,
            max_m_x_den_digits: last_sample.x_den_digits,
            max_m_y_den_digits: last_sample.y_den_digits,
            p2_m15_y_den_digits,
            homomorphism_checks_passed: curve_homo_passed,
            homomorphism_checks_total: curve_homo_total,
            samples,
        });
    }

    // Aggregate Target 3B by bit-length.
    let mut target3b_bit_summaries = Vec::new();
    for &bits in target3b_prime_bits {
        let slice: Vec<&Target3BInstanceReport> = target3b_instances
            .iter()
            .filter(|r| r.bits == bits)
            .collect();
        let cnt = slice.len() as f64;
        let shifts_sum: usize = slice.iter().map(|r| r.cold_shifts_total).sum();
        let hits_sum: usize = slice.iter().map(|r| r.cold_bounded_d_hits).sum();
        let exp_sum: f64 = slice.iter().map(|r| r.expected_cold_hits).sum();
        let mean_m_ball = slice.iter().map(|r| r.m_ball_dmax as f64).sum::<f64>() / cnt;
        let mean_rho_s = slice.iter().map(|r| r.rho_mean_s).sum::<f64>() / cnt;
        let mean_lift_s = slice.iter().map(|r| r.lift_expected_s).sum::<f64>() / cnt;
        target3b_bit_summaries.push(Target3BBitSummary {
            bits,
            instances: slice.len(),
            cold_shifts_total: shifts_sum,
            cold_hits_total: hits_sum,
            expected_cold_hits_total: exp_sum,
            mean_m_ball,
            mean_rho_s,
            mean_lift_expected_s: mean_lift_s,
            lift_over_rho_ratio: mean_lift_s / mean_rho_s,
        });
    }

    let cold_z_score = if expected_cold_hits_total > 0.0 {
        (cold_bounded_d_hits_total as f64 - expected_cold_hits_total)
            / expected_cold_hits_total.sqrt()
    } else {
        0.0
    };
    let rho_mean_s = if rho_s_all.is_empty() {
        0.0
    } else {
        rho_s_all.iter().sum::<f64>() / rho_s_all.len() as f64
    };
    let last_bit = target3b_bit_summaries.last().unwrap();
    let planted_recovery_rate = if planted_total == 0 {
        0.0
    } else {
        planted_bounded_d_recovered.min(planted_lll_recovered) as f64 / planted_total as f64
    };

    Panel3Report {
        total_prime_order_reductions,
        homomorphism_checks_passed: total_homo_passed,
        homomorphism_checks_total: total_homo_total,
        max_y_den_digits_overall,
        max_m15_y_den_digits_overall,
        planted_total,
        planted_bounded_d_recovered,
        planted_lll_recovered,
        planted_recovery_rate,
        cold_targets_total,
        cold_shifts_total,
        cold_bounded_d_hits_total,
        cold_lll_hits_total,
        cold_hits_b_ge_16,
        expected_cold_hits_total,
        cold_z_score,
        rho_total_solves,
        rho_total_verified,
        rho_max_aa_drift,
        rho_mean_s,
        rho_20b_s: last_bit.mean_rho_s,
        lift_expected_20b_s: last_bit.mean_lift_expected_s,
        lift_over_rho_20b: last_bit.lift_over_rho_ratio,
        control3a_curves,
        target3b_instances,
        target3b_bit_summaries,
    }
}
