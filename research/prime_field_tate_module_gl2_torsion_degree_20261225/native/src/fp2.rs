//! Exact F_p and F_{p^2} = F_p[i]/(i^2 + 1) arithmetic, elliptic curves E(F_p)
//! and E(F_{p^2}), exact Hasse-interval point counting, exact Miller-loop Weil
//! pairings (both shifted and unshifted), and Velu 5-isogenies.

use std::collections::HashMap;
use crate::rng::{
    add_mod, inv_mod, legendre_u64, mul_mod, neg_mod, sqrt_mod, sub_mod, SplitMix64,
};

// ============================================================================
// F_{p^2} = F_p[i] / (i^2 + 1), for primes p == 3 (mod 4)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub const ONE: Self = Self { c0: 1, c1: 0 };

    pub fn new(c0: u64, c1: u64, p: u64) -> Self {
        Self {
            c0: c0 % p,
            c1: c1 % p,
        }
    }

    pub fn from_fp(c0: u64, p: u64) -> Self {
        Self { c0: c0 % p, c1: 0 }
    }

    pub fn is_zero(self) -> bool {
        self.c0 == 0 && self.c1 == 0
    }

    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            c0: add_mod(self.c0, o.c0, p),
            c1: add_mod(self.c1, o.c1, p),
        }
    }

    pub fn sub(self, o: Self, p: u64) -> Self {
        Self {
            c0: sub_mod(self.c0, o.c0, p),
            c1: sub_mod(self.c1, o.c1, p),
        }
    }

    pub fn neg(self, p: u64) -> Self {
        Self {
            c0: neg_mod(self.c0, p),
            c1: neg_mod(self.c1, p),
        }
    }

    /// (a + b*i)(c + d*i) = (ac - bd) + (ad + bc)*i
    pub fn mul(self, o: Self, p: u64) -> Self {
        let ac = mul_mod(self.c0, o.c0, p);
        let bd = mul_mod(self.c1, o.c1, p);
        let ad = mul_mod(self.c0, o.c1, p);
        let bc = mul_mod(self.c1, o.c0, p);
        Self {
            c0: sub_mod(ac, bd, p),
            c1: add_mod(ad, bc, p),
        }
    }

    pub fn sq(self, p: u64) -> Self {
        self.mul(self, p)
    }

    /// Frobenius (a + b*i)^p = a - b*i when p == 3 (mod 4).
    pub fn frob(self, p: u64) -> Self {
        Self {
            c0: self.c0,
            c1: neg_mod(self.c1, p),
        }
    }

    pub fn norm(self, p: u64) -> u64 {
        add_mod(mul_mod(self.c0, self.c0, p), mul_mod(self.c1, self.c1, p), p)
    }

    pub fn inv(self, p: u64) -> Option<Self> {
        let n = self.norm(p);
        let inv_n = inv_mod(n, p)?;
        Some(Self {
            c0: mul_mod(self.c0, inv_n, p),
            c1: mul_mod(neg_mod(self.c1, p), inv_n, p),
        })
    }

    pub fn pow(mut self, mut exp: u64, p: u64) -> Self {
        let mut res = Self::ONE;
        while exp > 0 {
            if (exp & 1) == 1 {
                res = res.mul(self, p);
            }
            self = self.sq(p);
            exp >>= 1;
        }
        res
    }

    pub fn pow_u128(mut self, mut exp: u128, p: u64) -> Self {
        let mut res = Self::ONE;
        while exp > 0 {
            if (exp & 1) == 1 {
                res = res.mul(self, p);
            }
            self = self.sq(p);
            exp >>= 1;
        }
        res
    }
}

// ============================================================================
// Short Weierstrass Curve E(F_p): y^2 = x^3 + a*x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp {
    Inf,
    Aff(u64, u64),
}

impl CurveFp {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        Self {
            p,
            a: a % p,
            b: b % p,
        }
    }

    pub fn is_nonsingular(&self) -> bool {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let disc = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: PointFp) -> bool {
        match pt {
            PointFp::Inf => true,
            PointFp::Aff(x, y) => {
                x < self.p && y < self.p && mul_mod(y, y, self.p) == self.rhs(x)
            }
        }
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Aff(x, y) => PointFp::Aff(x, neg_mod(y, self.p)),
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp) -> PointFp {
        match (p1, p2) {
            (PointFp::Inf, q) | (q, PointFp::Inf) => q,
            (PointFp::Aff(x1, y1), PointFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return PointFp::Inf;
                    }
                    // Point doubling
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mul_mod(2, y1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    PointFp::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    PointFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut pt: PointFp, mut k: u64) -> PointFp {
        let mut acc = PointFp::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PointFp {
        for _ in 0..10_000 {
            let x = rng.gen_range(self.p);
            let r = self.rhs(x);
            if let Some(y) = sqrt_mod(r, self.p) {
                let y = if (rng.next_u64() & 1) == 1 {
                    neg_mod(y, self.p)
                } else {
                    y
                };
                return PointFp::Aff(x, y);
            }
        }
        panic!("failed to sample point on curve over F_{}", self.p);
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let num = mul_mod(1728 % self.p, mul_mod(4, a3, self.p), self.p);
        let den = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        mul_mod(num, inv_mod(den, self.p).unwrap(), self.p)
    }

    /// Exact #E(F_p) via Legendre sum for small p (<= 10000) or Mestre BSGS for larger p.
    pub fn count_points_exact(&self) -> u64 {
        if self.p <= 10_000 {
            let mut sum = 0i64;
            for x in 0..self.p {
                sum += i64::from(legendre_u64(self.rhs(x), self.p));
            }
            return (i128::from(self.p) + 1 + i128::from(sum)) as u64;
        }
        self.count_points_bsgs()
    }

    /// Exact #E(F_p) via Baby-Step Giant-Step on Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)]
    /// combined with quadratic twist check for unambiguous unique order.
    fn count_points_bsgs(&self) -> u64 {
        let p = self.p;
        let bound = (2.0 * (p as f64).sqrt()).ceil() as i64 + 1;
        let lo = (i128::from(p) + 1 - i128::from(bound)) as u64;
        let hi = (i128::from(p) + 1 + i128::from(bound)) as u64;
        let span = hi - lo;
        let m = ((span as f64).sqrt().ceil() as u64).max(2);

        // Quadratic twist curve y^2 = x^3 + a*d^2*x + b*d^3
        let mut d_qnr = 2u64;
        while legendre_u64(d_qnr, p) != -1 {
            d_qnr += 1;
        }
        let d2 = mul_mod(d_qnr, d_qnr, p);
        let d3 = mul_mod(d2, d_qnr, p);
        let twist = CurveFp::new(p, mul_mod(self.a, d2, p), mul_mod(self.b, d3, p));

        let mut rng = SplitMix64::new(p ^ self.a.wrapping_mul(0x9e37_79b9) ^ self.b.wrapping_mul(0x85eb_ca6b));
        let mut candidates_e: Option<Vec<u64>> = None;

        for round in 0..32u32 {
            let use_twist = (round & 1) == 1;
            let cur = if use_twist { &twist } else { self };
            let pt = cur.random_point(&mut rng);
            if matches!(pt, PointFp::Inf) {
                continue;
            }
            let step = cur.mul(pt, m);
            let max_i = span / m + 2;
            let mut hits = Vec::new();
            // Clean exact BSGS: find all k in [lo, hi] with k*pt == Inf.
            // Write k = lo + i*m + j with 0 <= j < m => (lo + i*m)*pt == -j*pt.
            let mut table_neg: HashMap<PointFp, Vec<u64>> = HashMap::with_capacity(m as usize);
            let mut bpt = PointFp::Inf;
            for j in 0..m {
                table_neg.entry(cur.neg(bpt)).or_default().push(j);
                bpt = cur.add(bpt, pt);
            }
            let mut gpt = cur.mul(pt, lo);
            for i in 0..=max_i {
                if let Some(js) = table_neg.get(&gpt) {
                    for &j in js {
                        let cand = lo + i * m + j;
                        if cand <= hi {
                            let e_order = if use_twist {
                                (2 * i128::from(p) + 2 - i128::from(cand)) as u64
                            } else {
                                cand
                            };
                            hits.push(e_order);
                        }
                    }
                }
                gpt = cur.add(gpt, step);
            }
            hits.sort_unstable();
            hits.dedup();
            candidates_e = Some(match candidates_e {
                None => hits,
                Some(prev) => prev.into_iter().filter(|x| hits.binary_search(x).is_ok()).collect(),
            });
            if let Some(ref c) = candidates_e {
                if c.len() == 1 {
                    return c[0];
                }
            }
        }
        panic!("BSGS failed to uniquely determine #E(F_{})", p);
    }

    /// Evaluate line through P and Q at point R (affine) over F_p.
    /// Returns (line_val, vertical_val) for Miller step, or None if degenerate zero.
    fn line_and_vert_fp(&self, p1: PointFp, p2: PointFp, r: PointFp) -> Option<(u64, u64)> {
        let (rx, ry) = match r {
            PointFp::Aff(x, y) => (x, y),
            PointFp::Inf => return None,
        };
        match (p1, p2) {
            (PointFp::Inf, _) | (_, PointFp::Inf) => Some((1, 1)),
            (PointFp::Aff(x1, y1), PointFp::Aff(x2, y2)) => {
                if x1 == x2 && add_mod(y1, y2, self.p) == 0 {
                    // Vertical line x - x1
                    let v = sub_mod(rx, x1, self.p);
                    if v == 0 { return None; }
                    return Some((v, 1));
                }
                let lam = if x1 == x2 {
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mul_mod(2, y1, self.p);
                    mul_mod(num, inv_mod(den, self.p)?, self.p)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    mul_mod(num, inv_mod(den, self.p)?, self.p)
                };
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                // Line: (ry - y1) - lam * (rx - x1)
                let l_val = sub_mod(
                    sub_mod(ry, y1, self.p),
                    mul_mod(lam, sub_mod(rx, x1, self.p), self.p),
                    self.p,
                );
                let v_val = sub_mod(rx, x3, self.p);
                if l_val == 0 || v_val == 0 {
                    return None;
                }
                Some((l_val, v_val))
            }
        }
    }

    /// Exact Miller function f_{n, P}(R) over F_p; returns None if R hits a zero/pole.
    pub fn miller_fp(&self, n: u64, p_pt: PointFp, r_pt: PointFp) -> Option<u64> {
        if n == 0 || matches!(p_pt, PointFp::Inf) {
            return Some(1);
        }
        let bits = 64 - n.leading_zeros();
        let mut t = p_pt;
        let mut f_num = 1u64;
        let mut f_den = 1u64;
        for bit in (0..bits - 1).rev() {
            f_num = mul_mod(f_num, f_num, self.p);
            f_den = mul_mod(f_den, f_den, self.p);
            let (l, v) = self.line_and_vert_fp(t, t, r_pt)?;
            f_num = mul_mod(f_num, l, self.p);
            f_den = mul_mod(f_den, v, self.p);
            t = self.add(t, t);
            if ((n >> bit) & 1) == 1 {
                let (l2, v2) = self.line_and_vert_fp(t, p_pt, r_pt)?;
                f_num = mul_mod(f_num, l2, self.p);
                f_den = mul_mod(f_den, v2, self.p);
                t = self.add(t, p_pt);
            }
        }
        // When n*P == Inf, last vertical line v is (rx - x_inf), wait: at the very last
        // addition t + p_pt == Inf, line_and_vert_fp already returned (rx - x1, 1) cleanly!
        let inv_d = inv_mod(f_den, self.p)?;
        Some(mul_mod(f_num, inv_d, self.p))
    }

    /// Exact shifted Miller-loop Weil pairing e_n(P, Q) directly over F_p.
    /// e_n(P, Q) = (f_{n,P}(Q+S) / f_{n,P}(S)) / (f_{n,Q}(P-S) / f_{n,Q}(-S)).
    pub fn weil_pairing_fp(&self, n: u64, p_pt: PointFp, q_pt: PointFp, rng: &mut SplitMix64) -> u64 {
        if matches!(p_pt, PointFp::Inf) || matches!(q_pt, PointFp::Inf) {
            return 1;
        }
        for _ in 0..256 {
            let s = self.random_point(rng);
            if matches!(s, PointFp::Inf) {
                continue;
            }
            let neg_s = self.neg(s);
            let qs = self.add(q_pt, s);
            let p_minus_s = self.add(p_pt, neg_s);
            if matches!(qs, PointFp::Inf) || matches!(p_minus_s, PointFp::Inf) {
                continue;
            }
            if let (Some(a), Some(b), Some(c), Some(d)) = (
                self.miller_fp(n, p_pt, qs),
                self.miller_fp(n, p_pt, s),
                self.miller_fp(n, q_pt, p_minus_s),
                self.miller_fp(n, q_pt, neg_s),
            ) {
                // (a / b) / (c / d) = (a * d) / (b * c)
                let num = mul_mod(a, d, self.p);
                let den = mul_mod(b, c, self.p);
                if let Some(inv_den) = inv_mod(den, self.p) {
                    return mul_mod(num, inv_den, self.p);
                }
            }
        }
        panic!("failed to find valid shift point S for Weil pairing over F_{}", self.p);
    }
}

// ============================================================================
// Elliptic Curve E(F_{p^2}): y^2 = x^3 + a*x + b (coefficients in F_p, p == 3 mod 4)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PointFp2 {
    Inf,
    Aff(Fp2, Fp2),
}

impl CurveFp {
    pub fn lift_fp2(&self, pt: PointFp) -> PointFp2 {
        match pt {
            PointFp::Inf => PointFp2::Inf,
            PointFp::Aff(x, y) => PointFp2::Aff(Fp2::from_fp(x, self.p), Fp2::from_fp(y, self.p)),
        }
    }

    pub fn is_on_curve_fp2(&self, pt: PointFp2) -> bool {
        match pt {
            PointFp2::Inf => true,
            PointFp2::Aff(x, y) => {
                let lhs = y.sq(self.p);
                let x3 = x.sq(self.p).mul(x, self.p);
                let ax = Fp2::from_fp(self.a, self.p).mul(x, self.p);
                let rhs = x3.add(ax, self.p).add(Fp2::from_fp(self.b, self.p), self.p);
                lhs == rhs
            }
        }
    }

    pub fn frob_fp2(&self, pt: PointFp2) -> PointFp2 {
        match pt {
            PointFp2::Inf => PointFp2::Inf,
            PointFp2::Aff(x, y) => PointFp2::Aff(x.frob(self.p), y.frob(self.p)),
        }
    }

    pub fn neg_fp2(&self, pt: PointFp2) -> PointFp2 {
        match pt {
            PointFp2::Inf => PointFp2::Inf,
            PointFp2::Aff(x, y) => PointFp2::Aff(x, y.neg(self.p)),
        }
    }

    pub fn add_fp2(&self, p1: PointFp2, p2: PointFp2) -> PointFp2 {
        match (p1, p2) {
            (PointFp2::Inf, q) | (q, PointFp2::Inf) => q,
            (PointFp2::Aff(x1, y1), PointFp2::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1.add(y2, self.p).is_zero() {
                        return PointFp2::Inf;
                    }
                    let three = Fp2::from_fp(3, self.p);
                    let two = Fp2::from_fp(2, self.p);
                    let num = three.mul(x1.sq(self.p), self.p).add(Fp2::from_fp(self.a, self.p), self.p);
                    let den = two.mul(y1, self.p);
                    let lam = num.mul(den.inv(self.p).unwrap(), self.p);
                    let x3 = lam.sq(self.p).sub(x1, self.p).sub(x2, self.p);
                    let y3 = lam.mul(x1.sub(x3, self.p), self.p).sub(y1, self.p);
                    PointFp2::Aff(x3, y3)
                } else {
                    let num = y2.sub(y1, self.p);
                    let den = x2.sub(x1, self.p);
                    let lam = num.mul(den.inv(self.p).unwrap(), self.p);
                    let x3 = lam.sq(self.p).sub(x1, self.p).sub(x2, self.p);
                    let y3 = lam.mul(x1.sub(x3, self.p), self.p).sub(y1, self.p);
                    PointFp2::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_fp2(&self, mut pt: PointFp2, mut k: u64) -> PointFp2 {
        let mut acc = PointFp2::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_fp2(acc, pt);
            }
            pt = self.add_fp2(pt, pt);
            k >>= 1;
        }
        acc
    }

    fn line_and_vert_fp2(&self, p1: PointFp2, p2: PointFp2, r: PointFp2) -> Option<(Fp2, Fp2)> {
        let (rx, ry) = match r {
            PointFp2::Aff(x, y) => (x, y),
            PointFp2::Inf => return None,
        };
        match (p1, p2) {
            (PointFp2::Inf, _) | (_, PointFp2::Inf) => Some((Fp2::ONE, Fp2::ONE)),
            (PointFp2::Aff(x1, y1), PointFp2::Aff(x2, y2)) => {
                if x1 == x2 && y1.add(y2, self.p).is_zero() {
                    let v = rx.sub(x1, self.p);
                    if v.is_zero() {
                        return None;
                    }
                    return Some((v, Fp2::ONE));
                }
                let lam = if x1 == x2 {
                    let three = Fp2::from_fp(3, self.p);
                    let two = Fp2::from_fp(2, self.p);
                    let num = three.mul(x1.sq(self.p), self.p).add(Fp2::from_fp(self.a, self.p), self.p);
                    let den = two.mul(y1, self.p);
                    num.mul(den.inv(self.p)?, self.p)
                } else {
                    let num = y2.sub(y1, self.p);
                    let den = x2.sub(x1, self.p);
                    num.mul(den.inv(self.p)?, self.p)
                };
                let x3 = lam.sq(self.p).sub(x1, self.p).sub(x2, self.p);
                let l_val = ry.sub(y1, self.p).sub(lam.mul(rx.sub(x1, self.p), self.p), self.p);
                let v_val = rx.sub(x3, self.p);
                if l_val.is_zero() || v_val.is_zero() {
                    return None;
                }
                Some((l_val, v_val))
            }
        }
    }

    /// Exact Miller function f_{n, P}(R) over F_{p^2}, returning (value, fp2_mul_ops).
    pub fn miller_fp2(&self, n: u64, p_pt: PointFp2, r_pt: PointFp2) -> Option<(Fp2, u64)> {
        if n == 0 || matches!(p_pt, PointFp2::Inf) {
            return Some((Fp2::ONE, 0));
        }
        let bits = 64 - n.leading_zeros();
        let mut t = p_pt;
        let mut f_num = Fp2::ONE;
        let mut f_den = Fp2::ONE;
        let mut ops = 0u64;
        for bit in (0..bits - 1).rev() {
            f_num = f_num.sq(self.p);
            f_den = f_den.sq(self.p);
            let (l, v) = self.line_and_vert_fp2(t, t, r_pt)?;
            f_num = f_num.mul(l, self.p);
            f_den = f_den.mul(v, self.p);
            t = self.add_fp2(t, t);
            ops += 12;
            if ((n >> bit) & 1) == 1 {
                let (l2, v2) = self.line_and_vert_fp2(t, p_pt, r_pt)?;
                f_num = f_num.mul(l2, self.p);
                f_den = f_den.mul(v2, self.p);
                t = self.add_fp2(t, p_pt);
                ops += 12;
            }
        }
        let inv_d = f_den.inv(self.p)?;
        ops += 2;
        Some((f_num.mul(inv_d, self.p), ops))
    }

    /// Unshifted Weil pairing (-1)^n * f_{n,P}(Q) / f_{n,Q}(P) for linearly independent P, Q in E[n].
    pub fn weil_pairing_fp2_unshifted(
        &self,
        n: u64,
        p_pt: PointFp2,
        q_pt: PointFp2,
    ) -> Option<(Fp2, u64)> {
        let (fpq, o1) = self.miller_fp2(n, p_pt, q_pt)?;
        let (fqp, o2) = self.miller_fp2(n, q_pt, p_pt)?;
        let ratio = fpq.mul(fqp.inv(self.p)?, self.p);
        let val = if (n & 1) == 1 { ratio.neg(self.p) } else { ratio };
        Some((val, o1 + o2 + 2))
    }

    /// General shifted Weil pairing e_n(P, Q) over F_{p^2}, valid for ALL P, Q in E[n]
    /// including P == Q and Q in <P>.
    pub fn weil_pairing_fp2(
        &self,
        n: u64,
        p_pt: PointFp2,
        q_pt: PointFp2,
        rng: &mut SplitMix64,
    ) -> (Fp2, u64) {
        if matches!(p_pt, PointFp2::Inf) || matches!(q_pt, PointFp2::Inf) {
            return (Fp2::ONE, 0);
        }
        for _ in 0..256 {
            let s_fp = self.random_point(rng);
            // Randomize shift in E(F_{p^2}) by using S_fp or distortion iota(S_fp) if y^2=x^3+x
            let s = if self.a == 1 && self.b == 0 && (rng.next_u64() & 1) == 1 {
                match s_fp {
                    PointFp::Inf => continue,
                    PointFp::Aff(x, y) => {
                        PointFp2::Aff(Fp2::from_fp(neg_mod(x, self.p), self.p), Fp2::new(0, y, self.p))
                    }
                }
            } else {
                self.lift_fp2(s_fp)
            };
            if matches!(s, PointFp2::Inf) {
                continue;
            }
            let neg_s = self.neg_fp2(s);
            let qs = self.add_fp2(q_pt, s);
            let p_minus_s = self.add_fp2(p_pt, neg_s);
            if matches!(qs, PointFp2::Inf) || matches!(p_minus_s, PointFp2::Inf) {
                continue;
            }
            if let (Some((a, o1)), Some((b, o2)), Some((c, o3)), Some((d, o4))) = (
                self.miller_fp2(n, p_pt, qs),
                self.miller_fp2(n, p_pt, s),
                self.miller_fp2(n, q_pt, p_minus_s),
                self.miller_fp2(n, q_pt, neg_s),
            ) {
                let num = a.mul(d, self.p);
                let den = b.mul(c, self.p);
                if let Some(inv_den) = den.inv(self.p) {
                    return (num.mul(inv_den, self.p), o1 + o2 + o3 + o4 + 4);
                }
            }
        }
        panic!("failed to find valid shift S for Weil pairing over F_{{p^2}}");
    }

    /// Distortion map iota(x, y) = (-x, i*y) for supersingular y^2 = x^3 + x (p == 3 mod 4).
    pub fn distortion_iota(&self, pt: PointFp) -> PointFp2 {
        assert_eq!(self.a, 1);
        assert_eq!(self.b, 0);
        assert_eq!(self.p % 4, 3);
        match pt {
            PointFp::Inf => PointFp2::Inf,
            PointFp::Aff(x, y) => {
                PointFp2::Aff(Fp2::from_fp(neg_mod(x, self.p), self.p), Fp2::new(0, y, self.p))
            }
        }
    }
}

// ============================================================================
// Global Weierstrass Model over Q -> Short Weierstrass mod p & Exact a_p
// ============================================================================

#[derive(Clone, Debug)]
pub struct GlobalCurveQ {
    pub label: &'static str,
    pub role: &'static str,
    pub a1: i64,
    pub a2: i64,
    pub a3: i64,
    pub a4: i64,
    pub a6: i64,
    pub conductor: u64,
}

impl GlobalCurveQ {
    fn to_mod(v: i64, p: u64) -> u64 {
        let m = i128::from(p);
        let mut r = i128::from(v) % m;
        if r < 0 {
            r += m;
        }
        r as u64
    }

    /// Exact Frobenius trace a_p = p + 1 - #E(F_p) for odd prime p >= 5 not dividing conductor.
    pub fn frobenius_trace_small_p(&self, p: u64) -> i64 {
        let a1 = Self::to_mod(self.a1, p);
        let a2 = Self::to_mod(self.a2, p);
        let a3 = Self::to_mod(self.a3, p);
        let a4 = Self::to_mod(self.a4, p);
        let a6 = Self::to_mod(self.a6, p);
        let mut sum = 0i64;
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let rhs = add_mod(
                add_mod(add_mod(x3, mul_mod(a2, x2, p), p), mul_mod(a4, x, p), p),
                a6,
                p,
            );
            let lin = add_mod(mul_mod(a1, x, p), a3, p);
            let disc = add_mod(mul_mod(4, rhs, p), mul_mod(lin, lin, p), p);
            sum += i64::from(legendre_u64(disc, p));
        }
        -sum
    }

    /// Reduce general Weierstrass y^2 + a1 xy + a3 y = x^3 + a2 x^2 + a4 x + a6 mod p (p >= 5)
    /// to isomorphic short Weierstrass Y^2 = X^3 + A*X + B via standard c4, c6 invariants.
    pub fn reduce_short_weierstrass(&self, p: u64) -> CurveFp {
        assert!(p >= 5);
        let a1 = Self::to_mod(self.a1, p);
        let a2 = Self::to_mod(self.a2, p);
        let a3 = Self::to_mod(self.a3, p);
        let a4 = Self::to_mod(self.a4, p);
        let a6 = Self::to_mod(self.a6, p);

        let b2 = add_mod(mul_mod(a1, a1, p), mul_mod(4, a2, p), p);
        let b4 = add_mod(mul_mod(2, a4, p), mul_mod(a1, a3, p), p);
        let b6 = add_mod(mul_mod(a3, a3, p), mul_mod(4, a6, p), p);

        let c4 = sub_mod(mul_mod(b2, b2, p), mul_mod(24 % p, b4, p), p);
        let c6 = sub_mod(
            add_mod(
                neg_mod(mul_mod(mul_mod(b2, b2, p), b2, p), p),
                mul_mod(36 % p, mul_mod(b2, b4, p), p),
                p,
            ),
            mul_mod(216 % p, b6, p),
            p,
        );
        // Short Weierstrass: Y^2 = X^3 - 27*c4*X - 54*c6
        let a_sw = neg_mod(mul_mod(27 % p, c4, p), p);
        let b_sw = neg_mod(mul_mod(54 % p, c6, p), p);
        let c = CurveFp::new(p, a_sw, b_sw);
        assert!(c.is_nonsingular());
        c
    }
}

// ============================================================================
// Exact Velu Isogeny of Odd Prime Degree ell (used for ell = 5 on 11a1)
// ============================================================================

#[derive(Clone, Debug)]
pub struct VeluIsogeny {
    pub domain: CurveFp,
    pub codomain: CurveFp,
    /// Representative kernel points {T, 2T, ..., ((ell-1)/2)*T} with their (gx, gy, v, u).
    pub reps: Vec<(u64, u64, u64, u64)>,
}

impl VeluIsogeny {
    /// Construct Velu isogeny from odd-order kernel generator T on E(F_p): y^2 = x^3 + a*x + b.
    pub fn from_kernel(domain: CurveFp, t_gen: PointFp, deg: u64) -> Self {
        assert!(deg % 2 == 1 && deg >= 3);
        assert_eq!(domain.mul(t_gen, deg), PointFp::Inf);
        let p = domain.p;
        let half = (deg - 1) / 2;
        let mut reps = Vec::with_capacity(half as usize);
        let mut v_sum = 0u64;
        let mut w_sum = 0u64;
        let mut cur = t_gen;
        for _ in 0..half {
            let (xq, yq) = match cur {
                PointFp::Aff(x, y) => (x, y),
                PointFp::Inf => panic!("kernel point degenerated early"),
            };
            // For short Weierstrass y^2 = x^3 + a*x + b:
            // g_x = 3 x_Q^2 + a, g_y = -2 y_Q, u_Q = g_y^2 = 4 y_Q^2, t_Q = 2 g_x
            let gx = add_mod(mul_mod(3, mul_mod(xq, xq, p), p), domain.a, p);
            let gy = neg_mod(mul_mod(2, yq, p), p);
            let tq = mul_mod(2, gx, p);
            let uq = mul_mod(gy, gy, p);
            v_sum = add_mod(v_sum, tq, p);
            w_sum = add_mod(w_sum, add_mod(uq, mul_mod(xq, tq, p), p), p);
            reps.push((xq, yq, tq, uq));
            cur = domain.add(cur, t_gen);
        }
        let a_cod = sub_mod(domain.a, mul_mod(5, v_sum, p), p);
        let b_cod = sub_mod(domain.b, mul_mod(7, w_sum, p), p);
        let codomain = CurveFp::new(p, a_cod, b_cod);
        assert!(codomain.is_nonsingular());
        Self {
            domain,
            codomain,
            reps,
        }
    }

    /// Evaluate phi(P) on codomain curve.
    pub fn eval(&self, pt: PointFp) -> PointFp {
        let p = self.domain.p;
        let (xp, yp) = match pt {
            PointFp::Inf => return PointFp::Inf,
            PointFp::Aff(x, y) => (x, y),
        };
        let mut x_out = xp;
        let mut y_out = yp;
        for &(xq, _yq, tq, uq) in &self.reps {
            if xp == xq {
                return PointFp::Inf;
            }
            let dx = sub_mod(xp, xq, p);
            let inv_dx = inv_mod(dx, p).unwrap();
            let inv_dx2 = mul_mod(inv_dx, inv_dx, p);
            let inv_dx3 = mul_mod(inv_dx2, inv_dx, p);
            // x' = x + sum( t_Q / (x - x_Q) + u_Q / (x - x_Q)^2 )
            x_out = add_mod(x_out, mul_mod(tq, inv_dx, p), p);
            x_out = add_mod(x_out, mul_mod(uq, inv_dx2, p), p);
            // y' = y - sum( u_Q * 2y / (x - x_Q)^3 + t_Q * y / (x - x_Q)^2 )
            let term1 = mul_mod(mul_mod(uq, mul_mod(2, yp, p), p), inv_dx3, p);
            let term2 = mul_mod(mul_mod(tq, yp, p), inv_dx2, p);
            y_out = sub_mod(y_out, add_mod(term1, term2, p), p);
        }
        PointFp::Aff(x_out, y_out)
    }
}
