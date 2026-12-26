//! Exact elliptic-curve arithmetic over F_p, F_{p^2}, and F_{p^3},
//! Frobenius endomorphism, exact Shifted Miller Weil pairing, reduced Tate pairing,
//! and unreduced Miller intermediate evaluator.

use crate::field::{
    legendre_symbol, mod_add, mod_inv, mod_mul, mod_neg, mod_sqrt, mod_sub, Fp2, Fp2Ctx, Fp3,
    Fp3Ctx, SplitMix64,
};

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PointFp {
    Inf,
    Affine(u64, u64),
}

impl CurveFp {
    #[cfg(test)]
    pub fn on_curve(&self, pt: PointFp) -> bool {
        match pt {
            PointFp::Inf => true,
            PointFp::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Affine(x, y) => PointFp::Affine(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp) -> PointFp {
        match (p1, p2) {
            (PointFp::Inf, q) => q,
            (p, PointFp::Inf) => p,
            (PointFp::Affine(x1, y1), PointFp::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return PointFp::Inf;
                    }
                    // Double
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_mul(2, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("2y!=0"), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_mul(2, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    PointFp::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("dx!=0"), self.p);
                    let x3 = mod_sub(
                        mod_sub(mod_mul(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    PointFp::Affine(x3, y3)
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

    /// Exact point count #E(F_p) via Legendre sum (fast for p <= 2^{19}).
    pub fn count_points_exact(&self) -> u64 {
        let p = self.p;
        let mut total: i64 = 1; // point at infinity
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, p), p), self.b, p);
            total += 1 + (legendre_symbol(rhs, p) as i64);
        }
        total as u64
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PointFp {
        loop {
            let x = rng.gen_range(self.p);
            let x2 = mod_mul(x, x, self.p);
            let x3 = mod_mul(x2, x, self.p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = mod_sqrt(rhs, self.p) {
                let y = if (rng.next_u64() & 1) == 1 {
                    mod_neg(y, self.p)
                } else {
                    y
                };
                return PointFp::Affine(x, y);
            }
        }
    }
}

// ============================================================================
// Elliptic curve over F_{p^2} + Exact Shifted Miller Weil & Reduced Tate Pairings
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PointFp2 {
    Inf,
    Affine(Fp2, Fp2),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp2 {
    pub ctx: Fp2Ctx,
    pub a: Fp2,
    pub b: Fp2,
}

impl CurveFp2 {
    pub fn from_fp_curve(c: CurveFp) -> Self {
        let ctx = Fp2Ctx::new(c.p);
        Self {
            ctx,
            a: ctx.lift(c.a),
            b: ctx.lift(c.b),
        }
    }

    pub fn lift_fp(&self, pt: PointFp) -> PointFp2 {
        match pt {
            PointFp::Inf => PointFp2::Inf,
            PointFp::Affine(x, y) => PointFp2::Affine(self.ctx.lift(x), self.ctx.lift(y)),
        }
    }

    pub fn on_curve(&self, pt: PointFp2) -> bool {
        match pt {
            PointFp2::Inf => true,
            PointFp2::Affine(x, y) => {
                let lhs = self.ctx.sq(y);
                let x2 = self.ctx.sq(x);
                let x3 = self.ctx.mul(x2, x);
                let rhs = self.ctx.add(self.ctx.add(x3, self.ctx.mul(self.a, x)), self.b);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PointFp2) -> PointFp2 {
        match pt {
            PointFp2::Inf => PointFp2::Inf,
            PointFp2::Affine(x, y) => PointFp2::Affine(x, self.ctx.neg(y)),
        }
    }

    pub fn frob(&self, pt: PointFp2) -> PointFp2 {
        match pt {
            PointFp2::Inf => PointFp2::Inf,
            PointFp2::Affine(x, y) => PointFp2::Affine(self.ctx.frob(x), self.ctx.frob(y)),
        }
    }

    pub fn add(&self, p1: PointFp2, p2: PointFp2) -> PointFp2 {
        match (p1, p2) {
            (PointFp2::Inf, q) => q,
            (p, PointFp2::Inf) => p,
            (PointFp2::Affine(x1, y1), PointFp2::Affine(x2, y2)) => {
                if x1 == x2 {
                    if self.ctx.add(y1, y2) == self.ctx.zero() {
                        return PointFp2::Inf;
                    }
                    let three = self.ctx.lift(3);
                    let two = self.ctx.lift(2);
                    let num = self.ctx.add(self.ctx.mul(three, self.ctx.sq(x1)), self.a);
                    let den = self.ctx.mul(two, y1);
                    let lam = self.ctx.mul(num, self.ctx.inv(den).expect("2y!=0"));
                    let x3 = self.ctx.sub(self.ctx.sq(lam), self.ctx.mul(two, x1));
                    let y3 = self.ctx.sub(self.ctx.mul(lam, self.ctx.sub(x1, x3)), y1);
                    PointFp2::Affine(x3, y3)
                } else {
                    let num = self.ctx.sub(y2, y1);
                    let den = self.ctx.sub(x2, x1);
                    let lam = self.ctx.mul(num, self.ctx.inv(den).expect("dx!=0"));
                    let x3 = self.ctx.sub(self.ctx.sub(self.ctx.sq(lam), x1), x2);
                    let y3 = self.ctx.sub(self.ctx.mul(lam, self.ctx.sub(x1, x3)), y1);
                    PointFp2::Affine(x3, y3)
                }
            }
        }
    }

    #[cfg(test)]
    pub fn mul(&self, mut pt: PointFp2, mut k: u128) -> PointFp2 {
        let mut acc = PointFp2::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    /// Sample a random point in E(F_{p^2}) \ E(F_p).
    pub fn random_non_fp_point(&self, rng: &mut SplitMix64) -> PointFp2 {
        loop {
            let c0 = rng.gen_range(self.ctx.p);
            let mut c1 = rng.gen_range(self.ctx.p);
            if c1 == 0 {
                c1 = 1;
            }
            let x = Fp2 { c0, c1 };
            let x2 = self.ctx.sq(x);
            let x3 = self.ctx.mul(x2, x);
            let rhs = self.ctx.add(self.ctx.add(x3, self.ctx.mul(self.a, x)), self.b);
            if let Some(y) = self.ctx.sqrt(rhs) {
                let y = if (rng.next_u64() & 1) == 1 {
                    self.ctx.neg(y)
                } else {
                    y
                };
                return PointFp2::Affine(x, y);
            }
        }
    }

    /// Evaluate line through p1, p2 at x_pt (tangent if p1 == p2; vertical if p1 == -p2).
    fn eval_line(&self, p1: PointFp2, p2: PointFp2, x_pt: PointFp2) -> Option<Fp2> {
        let (x, y) = match x_pt {
            PointFp2::Affine(x, y) => (x, y),
            PointFp2::Inf => return None,
        };
        match (p1, p2) {
            (PointFp2::Affine(x1, y1), PointFp2::Affine(x2, y2)) => {
                if x1 == x2 && self.ctx.add(y1, y2) == self.ctx.zero() {
                    let v = self.ctx.sub(x, x1);
                    if v == self.ctx.zero() {
                        None
                    } else {
                        Some(v)
                    }
                } else {
                    let lam = if x1 == x2 {
                        let three = self.ctx.lift(3);
                        let two = self.ctx.lift(2);
                        let num = self.ctx.add(self.ctx.mul(three, self.ctx.sq(x1)), self.a);
                        let den = self.ctx.mul(two, y1);
                        self.ctx.mul(num, self.ctx.inv(den)?)
                    } else {
                        let num = self.ctx.sub(y2, y1);
                        let den = self.ctx.sub(x2, x1);
                        self.ctx.mul(num, self.ctx.inv(den)?)
                    };
                    let val = self.ctx.sub(
                        self.ctx.sub(y, y1),
                        self.ctx.mul(lam, self.ctx.sub(x, x1)),
                    );
                    if val == self.ctx.zero() {
                        None
                    } else {
                        Some(val)
                    }
                }
            }
            _ => None,
        }
    }

    fn eval_vertical(&self, p: PointFp2, x_pt: PointFp2) -> Option<Fp2> {
        match (p, x_pt) {
            (PointFp2::Inf, _) => Some(self.ctx.one()),
            (PointFp2::Affine(xp, _), PointFp2::Affine(x, _)) => {
                let v = self.ctx.sub(x, xp);
                if v == self.ctx.zero() {
                    None
                } else {
                    Some(v)
                }
            }
            _ => None,
        }
    }

    /// Miller function f_{n, P}(X) with div(f_{n,P}) = n(P) - n(O) for P in E[n].
    pub fn miller_fn(&self, p_pt: PointFp2, n: u64, x_pt: PointFp2) -> Option<Fp2> {
        if p_pt == PointFp2::Inf || n == 0 {
            return Some(self.ctx.one());
        }
        let bits = 64 - n.leading_zeros();
        let mut t = p_pt;
        let mut f = self.ctx.one();
        for bit_idx in (0..(bits - 1)).rev() {
            let l_tt = self.eval_line(t, t, x_pt)?;
            t = self.add(t, t);
            let v_2t = self.eval_vertical(t, x_pt)?;
            f = self.ctx.mul(self.ctx.sq(f), self.ctx.mul(l_tt, self.ctx.inv(v_2t)?));
            if ((n >> bit_idx) & 1) == 1 {
                let l_tp = self.eval_line(t, p_pt, x_pt)?;
                t = self.add(t, p_pt);
                let v_tp = self.eval_vertical(t, x_pt)?;
                f = self.ctx.mul(f, self.ctx.mul(l_tp, self.ctx.inv(v_tp)?));
            }
        }
        debug_assert_eq!(t, PointFp2::Inf);
        Some(f)
    }

    /// Shifted Miller function g_{P, R}(X) = f_{n,P}(X) * (v_{P+R}(X) / l_{P,R}(X))^n
    /// with exact divisor n(P + R) - n(R).
    fn shifted_miller_ratio(
        &self,
        p_pt: PointFp2,
        r_pt: PointFp2,
        n: u64,
        q_plus_s: PointFp2,
        s_pt: PointFp2,
    ) -> Option<Fp2> {
        let p_plus_r = self.add(p_pt, r_pt);
        let f_qs = self.miller_fn(p_pt, n, q_plus_s)?;
        let f_s = self.miller_fn(p_pt, n, s_pt)?;
        let f_ratio = self.ctx.mul(f_qs, self.ctx.inv(f_s)?);

        let v_qs = self.eval_vertical(p_plus_r, q_plus_s)?;
        let l_qs = self.eval_line(p_pt, r_pt, q_plus_s)?;
        let v_s = self.eval_vertical(p_plus_r, s_pt)?;
        let l_s = self.eval_line(p_pt, r_pt, s_pt)?;

        let h_qs = self.ctx.mul(v_qs, self.ctx.inv(l_qs)?);
        let h_s = self.ctx.mul(v_s, self.ctx.inv(l_s)?);
        let h_ratio = self.ctx.mul(h_qs, self.ctx.inv(h_s)?);
        let h_pow = self.ctx.pow(h_ratio, n as u128);
        Some(self.ctx.mul(f_ratio, h_pow))
    }

    /// Exact Weil pairing e_n(P, Q) over F_{p^2}, valid for ALL P, Q in E[n] (including Q = [k]P).
    pub fn weil_pairing(&self, n: u64, p_pt: PointFp2, q_pt: PointFp2, rng: &mut SplitMix64) -> Fp2 {
        if p_pt == PointFp2::Inf || q_pt == PointFp2::Inf {
            return self.ctx.one();
        }
        for _ in 0..256 {
            let r_pt = self.random_non_fp_point(rng);
            let s_pt = self.random_non_fp_point(rng);
            if r_pt == s_pt {
                continue;
            }
            let p_plus_r = self.add(p_pt, r_pt);
            let q_plus_s = self.add(q_pt, s_pt);
            if p_plus_r == q_plus_s || p_plus_r == s_pt || r_pt == q_plus_s {
                continue;
            }
            if let (Some(num), Some(den)) = (
                self.shifted_miller_ratio(p_pt, r_pt, n, q_plus_s, s_pt),
                self.shifted_miller_ratio(q_pt, s_pt, n, p_plus_r, r_pt),
            ) {
                if let Some(den_inv) = self.ctx.inv(den) {
                    return self.ctx.mul(num, den_inv);
                }
            }
        }
        panic!("weil_pairing_fp2 failed to find disjoint auxiliary points");
    }

    /// Exact reduced Tate pairing t_n(P, Q) = (f_{n,P}(Q+S)/f_{n,P}(S))^{(p^2-1)/n}.
    pub fn tate_pairing(&self, n: u64, p_pt: PointFp2, q_pt: PointFp2, rng: &mut SplitMix64) -> Fp2 {
        if p_pt == PointFp2::Inf || q_pt == PointFp2::Inf {
            return self.ctx.one();
        }
        let p128 = self.ctx.p as u128;
        let exp = (p128 * p128 - 1) / (n as u128);
        for _ in 0..256 {
            let s_pt = self.random_non_fp_point(rng);
            let q_plus_s = self.add(q_pt, s_pt);
            if let (Some(f_qs), Some(f_s)) = (
                self.miller_fn(p_pt, n, q_plus_s),
                self.miller_fn(p_pt, n, s_pt),
            ) {
                if let Some(f_s_inv) = self.ctx.inv(f_s) {
                    let ratio = self.ctx.mul(f_qs, f_s_inv);
                    return self.ctx.pow(ratio, exp);
                }
            }
        }
        panic!("tate_pairing_fp2 failed to find valid shift point");
    }

    /// Unreduced Miller ratio f_{n,P}(Q+S) / f_{n,P}(S) for a fixed shift S.
    pub fn unreduced_miller_ratio(&self, n: u64, p_pt: PointFp2, q_pt: PointFp2, s_pt: PointFp2) -> Option<Fp2> {
        let q_plus_s = self.add(q_pt, s_pt);
        let f_qs = self.miller_fn(p_pt, n, q_plus_s)?;
        let f_s = self.miller_fn(p_pt, n, s_pt)?;
        Some(self.ctx.mul(f_qs, self.ctx.inv(f_s)?))
    }
}

// ============================================================================
// Elliptic curve over F_{p^3} + Exact Shifted Miller Weil Pairing (Panel 2 k=3)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PointFp3 {
    Inf,
    Affine(Fp3, Fp3),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp3 {
    pub ctx: Fp3Ctx,
    pub a: Fp3,
    pub b: Fp3,
}

impl CurveFp3 {
    pub fn from_fp_curve(c: CurveFp) -> Self {
        let ctx = Fp3Ctx::new(c.p);
        Self {
            ctx,
            a: ctx.lift(c.a),
            b: ctx.lift(c.b),
        }
    }

    pub fn lift_fp(&self, pt: PointFp) -> PointFp3 {
        match pt {
            PointFp::Inf => PointFp3::Inf,
            PointFp::Affine(x, y) => PointFp3::Affine(self.ctx.lift(x), self.ctx.lift(y)),
        }
    }

    #[cfg(test)]
    pub fn on_curve(&self, pt: PointFp3) -> bool {
        match pt {
            PointFp3::Inf => true,
            PointFp3::Affine(x, y) => {
                let lhs = self.ctx.sq(y);
                let x2 = self.ctx.sq(x);
                let x3 = self.ctx.mul(x2, x);
                let rhs = self.ctx.add(self.ctx.add(x3, self.ctx.mul(self.a, x)), self.b);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PointFp3) -> PointFp3 {
        match pt {
            PointFp3::Inf => PointFp3::Inf,
            PointFp3::Affine(x, y) => PointFp3::Affine(x, self.ctx.neg(y)),
        }
    }

    pub fn frob(&self, pt: PointFp3) -> PointFp3 {
        match pt {
            PointFp3::Inf => PointFp3::Inf,
            PointFp3::Affine(x, y) => PointFp3::Affine(self.ctx.frob(x), self.ctx.frob(y)),
        }
    }

    pub fn add(&self, p1: PointFp3, p2: PointFp3) -> PointFp3 {
        match (p1, p2) {
            (PointFp3::Inf, q) => q,
            (p, PointFp3::Inf) => p,
            (PointFp3::Affine(x1, y1), PointFp3::Affine(x2, y2)) => {
                if x1 == x2 {
                    if self.ctx.add(y1, y2) == self.ctx.zero() {
                        return PointFp3::Inf;
                    }
                    let three = self.ctx.lift(3);
                    let two = self.ctx.lift(2);
                    let num = self.ctx.add(self.ctx.mul(three, self.ctx.sq(x1)), self.a);
                    let den = self.ctx.mul(two, y1);
                    let lam = self.ctx.mul(num, self.ctx.inv(den).expect("2y!=0"));
                    let x3 = self.ctx.sub(self.ctx.sq(lam), self.ctx.mul(two, x1));
                    let y3 = self.ctx.sub(self.ctx.mul(lam, self.ctx.sub(x1, x3)), y1);
                    PointFp3::Affine(x3, y3)
                } else {
                    let num = self.ctx.sub(y2, y1);
                    let den = self.ctx.sub(x2, x1);
                    let lam = self.ctx.mul(num, self.ctx.inv(den).expect("dx!=0"));
                    let x3 = self.ctx.sub(self.ctx.sub(self.ctx.sq(lam), x1), x2);
                    let y3 = self.ctx.sub(self.ctx.mul(lam, self.ctx.sub(x1, x3)), y1);
                    PointFp3::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut pt: PointFp3, mut k: u128) -> PointFp3 {
        let mut acc = PointFp3::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn random_non_fp_point(&self, rng: &mut SplitMix64) -> PointFp3 {
        loop {
            let a0 = rng.gen_range(self.ctx.p);
            let mut a1 = rng.gen_range(self.ctx.p);
            let a2 = rng.gen_range(self.ctx.p);
            if a1 == 0 && a2 == 0 {
                a1 = 1;
            }
            let x = Fp3 { a0, a1, a2 };
            let x2 = self.ctx.sq(x);
            let x3 = self.ctx.mul(x2, x);
            let rhs = self.ctx.add(self.ctx.add(x3, self.ctx.mul(self.a, x)), self.b);
            if let Some(y) = self.ctx.sqrt(rhs, rng) {
                let y = if (rng.next_u64() & 1) == 1 {
                    self.ctx.neg(y)
                } else {
                    y
                };
                return PointFp3::Affine(x, y);
            }
        }
    }

    fn eval_line(&self, p1: PointFp3, p2: PointFp3, x_pt: PointFp3) -> Option<Fp3> {
        let (x, y) = match x_pt {
            PointFp3::Affine(x, y) => (x, y),
            PointFp3::Inf => return None,
        };
        match (p1, p2) {
            (PointFp3::Affine(x1, y1), PointFp3::Affine(x2, y2)) => {
                if x1 == x2 && self.ctx.add(y1, y2) == self.ctx.zero() {
                    let v = self.ctx.sub(x, x1);
                    if v == self.ctx.zero() {
                        None
                    } else {
                        Some(v)
                    }
                } else {
                    let lam = if x1 == x2 {
                        let three = self.ctx.lift(3);
                        let two = self.ctx.lift(2);
                        let num = self.ctx.add(self.ctx.mul(three, self.ctx.sq(x1)), self.a);
                        let den = self.ctx.mul(two, y1);
                        self.ctx.mul(num, self.ctx.inv(den)?)
                    } else {
                        let num = self.ctx.sub(y2, y1);
                        let den = self.ctx.sub(x2, x1);
                        self.ctx.mul(num, self.ctx.inv(den)?)
                    };
                    let val = self.ctx.sub(
                        self.ctx.sub(y, y1),
                        self.ctx.mul(lam, self.ctx.sub(x, x1)),
                    );
                    if val == self.ctx.zero() {
                        None
                    } else {
                        Some(val)
                    }
                }
            }
            _ => None,
        }
    }

    fn eval_vertical(&self, p: PointFp3, x_pt: PointFp3) -> Option<Fp3> {
        match (p, x_pt) {
            (PointFp3::Inf, _) => Some(self.ctx.one()),
            (PointFp3::Affine(xp, _), PointFp3::Affine(x, _)) => {
                let v = self.ctx.sub(x, xp);
                if v == self.ctx.zero() {
                    None
                } else {
                    Some(v)
                }
            }
            _ => None,
        }
    }

    pub fn miller_fn(&self, p_pt: PointFp3, n: u64, x_pt: PointFp3) -> Option<Fp3> {
        if p_pt == PointFp3::Inf || n == 0 {
            return Some(self.ctx.one());
        }
        let bits = 64 - n.leading_zeros();
        let mut t = p_pt;
        let mut f = self.ctx.one();
        for bit_idx in (0..(bits - 1)).rev() {
            let l_tt = self.eval_line(t, t, x_pt)?;
            t = self.add(t, t);
            let v_2t = self.eval_vertical(t, x_pt)?;
            f = self.ctx.mul(self.ctx.sq(f), self.ctx.mul(l_tt, self.ctx.inv(v_2t)?));
            if ((n >> bit_idx) & 1) == 1 {
                let l_tp = self.eval_line(t, p_pt, x_pt)?;
                t = self.add(t, p_pt);
                let v_tp = self.eval_vertical(t, x_pt)?;
                f = self.ctx.mul(f, self.ctx.mul(l_tp, self.ctx.inv(v_tp)?));
            }
        }
        debug_assert_eq!(t, PointFp3::Inf);
        Some(f)
    }

    fn shifted_miller_ratio(
        &self,
        p_pt: PointFp3,
        r_pt: PointFp3,
        n: u64,
        q_plus_s: PointFp3,
        s_pt: PointFp3,
    ) -> Option<Fp3> {
        let p_plus_r = self.add(p_pt, r_pt);
        let f_qs = self.miller_fn(p_pt, n, q_plus_s)?;
        let f_s = self.miller_fn(p_pt, n, s_pt)?;
        let f_ratio = self.ctx.mul(f_qs, self.ctx.inv(f_s)?);

        let v_qs = self.eval_vertical(p_plus_r, q_plus_s)?;
        let l_qs = self.eval_line(p_pt, r_pt, q_plus_s)?;
        let v_s = self.eval_vertical(p_plus_r, s_pt)?;
        let l_s = self.eval_line(p_pt, r_pt, s_pt)?;

        let h_qs = self.ctx.mul(v_qs, self.ctx.inv(l_qs)?);
        let h_s = self.ctx.mul(v_s, self.ctx.inv(l_s)?);
        let h_ratio = self.ctx.mul(h_qs, self.ctx.inv(h_s)?);
        let h_pow = self.ctx.pow(h_ratio, n as u128);
        Some(self.ctx.mul(f_ratio, h_pow))
    }

    pub fn weil_pairing(&self, n: u64, p_pt: PointFp3, q_pt: PointFp3, rng: &mut SplitMix64) -> Fp3 {
        if p_pt == PointFp3::Inf || q_pt == PointFp3::Inf {
            return self.ctx.one();
        }
        for _ in 0..256 {
            let r_pt = self.random_non_fp_point(rng);
            let s_pt = self.random_non_fp_point(rng);
            if r_pt == s_pt {
                continue;
            }
            let p_plus_r = self.add(p_pt, r_pt);
            let q_plus_s = self.add(q_pt, s_pt);
            if p_plus_r == q_plus_s || p_plus_r == s_pt || r_pt == q_plus_s {
                continue;
            }
            if let (Some(num), Some(den)) = (
                self.shifted_miller_ratio(p_pt, r_pt, n, q_plus_s, s_pt),
                self.shifted_miller_ratio(q_pt, s_pt, n, p_plus_r, r_pt),
            ) {
                if let Some(den_inv) = self.ctx.inv(den) {
                    return self.ctx.mul(num, den_inv);
                }
            }
        }
        panic!("weil_pairing_fp3 failed to find disjoint auxiliary points");
    }
}
