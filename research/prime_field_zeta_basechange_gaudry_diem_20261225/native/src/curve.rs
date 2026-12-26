//! Elliptic curve arithmetic over F_p, F_{p^2}, F_{p^3}, F_{p^4}, Weil Zeta Lucas towers,
//! exact point counting, and curve generation.

use std::collections::HashMap;

use crate::field::{
    add_mod, inv_mod, inv_mod_c, is_prime_u64, legendre, mul_mod, mul_mod_c, neg_mod, sqrt_mod,
    sub_mod, Fp2, Fp2Ctx, Fp3, Fp3Ctx, Fp4, Fp4Ctx, SplitMix64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub trace: i64,
}

impl CurveFp {
    pub fn is_smooth(p: u64, a: u64, b: u64) -> bool {
        let a3 = mul_mod(mul_mod(a, a, p), a, p);
        let b2 = mul_mod(b, b, p);
        let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
        disc != 0
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn on_curve(&self, pt: PtFp) -> bool {
        match pt {
            PtFp::Inf => true,
            PtFp::Aff(x, y) => mul_mod(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: PtFp) -> PtFp {
        match pt {
            PtFp::Inf => PtFp::Inf,
            PtFp::Aff(x, y) => PtFp::Aff(x, neg_mod(y, self.p)),
        }
    }

    pub fn add_c(&self, p1: PtFp, p2: PtFp, gops: &mut u64, muls: &mut u64) -> PtFp {
        match (p1, p2) {
            (PtFp::Inf, q) => q,
            (q, PtFp::Inf) => q,
            (PtFp::Aff(x1, y1), PtFp::Aff(x2, y2)) => {
                *gops += 1;
                let p = self.p;
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return PtFp::Inf;
                    }
                    let x1_sq = mul_mod_c(x1, x1, p, muls);
                    let num = add_mod(add_mod(add_mod(x1_sq, x1_sq, p), x1_sq, p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let inv = match inv_mod_c(den, p, muls) {
                        Some(v) => v,
                        None => return PtFp::Inf,
                    };
                    let lam = mul_mod_c(num, inv, p, muls);
                    let lam2 = mul_mod_c(lam, lam, p, muls);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
                    let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, p), p, muls), y1, p);
                    PtFp::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let inv = match inv_mod_c(den, p, muls) {
                        Some(v) => v,
                        None => return PtFp::Inf,
                    };
                    let lam = mul_mod_c(num, inv, p, muls);
                    let lam2 = mul_mod_c(lam, lam, p, muls);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
                    let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, p), p, muls), y1, p);
                    PtFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: PtFp, p2: PtFp) -> PtFp {
        match (p1, p2) {
            (PtFp::Inf, q) => q,
            (q, PtFp::Inf) => q,
            (PtFp::Aff(x1, y1), PtFp::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return PtFp::Inf;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let inv = match inv_mod(den, p) {
                        Some(v) => v,
                        None => return PtFp::Inf,
                    };
                    let lam = mul_mod(num, inv, p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    PtFp::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let inv = match inv_mod(den, p) {
                        Some(v) => v,
                        None => return PtFp::Inf,
                    };
                    let lam = mul_mod(num, inv, p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    PtFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, pt: PtFp, mut k: u128) -> PtFp {
        let mut acc = PtFp::Inf;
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

    pub fn generator(&self) -> PtFp {
        for x in 0..self.p {
            let r = self.rhs(x);
            if let Some(y) = sqrt_mod(r, self.p) {
                let y = y.min(neg_mod(y, self.p));
                if y != 0 {
                    return PtFp::Aff(x, y);
                }
            }
        }
        panic!("no non-2-torsion point on prime-order curve");
    }
}

/// Exact exhaustive point count on E(F_p): y^2 = x^3 + a*x + b.
pub fn count_points_fp_exhaustive(p: u64, a: u64, b: u64) -> u64 {
    let mut cnt = 1u64;
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
        match legendre(rhs, p) {
            0 => cnt += 1,
            1 => cnt += 2,
            _ => {}
        }
    }
    cnt
}

/// Fast exact Shanks-Mestre point counting on E(F_p) for 10b..24b primes.
pub fn count_points_fp_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> u64 {
    if p <= 2000 {
        return count_points_fp_exhaustive(p, a, b);
    }
    let tmp = CurveFp {
        p,
        a,
        b,
        order: 0,
        trace: 0,
    };
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let step = ((2.0 * (bound as f64)).sqrt().ceil() as u64).max(2);

    // Intersect candidate orders in [lo, hi] across random points on E and its twist.
    let mut candidates: Vec<u64> = Vec::new();
    for _attempt in 0..24 {
        let pt = loop {
            let x = rng.gen_range(p);
            let rhs = tmp.rhs(x);
            if let Some(y) = sqrt_mod(rhs, p) {
                if y != 0 {
                    break PtFp::Aff(x, y);
                }
            }
        };
        // Baby steps: j*P for j in 0..step
        let mut table: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity(step as usize);
        let mut cur = PtFp::Inf;
        for j in 0..step {
            match cur {
                PtFp::Inf => table.entry(u64::MAX).or_default().push((u64::MAX, j)),
                PtFp::Aff(x, y) => table.entry(x).or_default().push((y, j)),
            }
            cur = tmp.add(cur, pt);
        }
        let giant = cur; // step * P
        let mut g_cur = tmp.scalar_mul(pt, lo as u128);
        let mut found_here: Vec<u64> = Vec::new();
        let mut m = lo;
        while m <= hi + step {
            let key = match g_cur {
                PtFp::Inf => u64::MAX,
                PtFp::Aff(x, _) => x,
            };
            if let Some(entries) = table.get(&key) {
                for &(ty, j) in entries {
                    let cand1 = m.saturating_sub(j);
                    if cand1 >= lo && cand1 <= hi && tmp.scalar_mul(pt, cand1 as u128) == PtFp::Inf
                    {
                        found_here.push(cand1);
                    }
                    if ty != u64::MAX {
                        let cand2 = m + j;
                        if cand2 >= lo
                            && cand2 <= hi
                            && tmp.scalar_mul(pt, cand2 as u128) == PtFp::Inf
                        {
                            found_here.push(cand2);
                        }
                    }
                }
            }
            g_cur = tmp.add(g_cur, giant);
            m += step;
        }
        found_here.sort_unstable();
        found_here.dedup();
        if candidates.is_empty() {
            candidates = found_here;
        } else {
            candidates.retain(|c| found_here.binary_search(c).is_ok());
        }
        if candidates.len() == 1 {
            return candidates[0];
        }
    }
    if candidates.len() == 1 {
        candidates[0]
    } else {
        count_points_fp_exhaustive(p, a, b)
    }
}

/// Generate a deterministic ordinary prime-order curve E/F_p for a given prime p.
pub fn gen_prime_order_curve_for_p(p: u64, rng: &mut SplitMix64) -> CurveFp {
    loop {
        let a = rng.gen_range(p - 1) + 1;
        let b = rng.gen_range(p - 1) + 1;
        if !CurveFp::is_smooth(p, a, b) {
            continue;
        }
        let n = count_points_fp_bsgs(p, a, b, rng);
        let trace = (p as i64) + 1 - (n as i64);
        // Require prime order N > 3 and ordinary (trace != 0) and non-anomalous (N != p).
        if n > 3 && trace != 0 && n != p && is_prime_u64(n) {
            return CurveFp {
                p,
                a,
                b,
                order: n,
                trace,
            };
        }
    }
}

/// Generate a deterministic prime-order curve E/F_p with p having exactly `bits` bits.
pub fn gen_prime_order_curve_bits(bits: u32, rng: &mut SplitMix64) -> CurveFp {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if !is_prime_u64(cand) {
            continue;
        }
        for _ in 0..8 {
            let a = rng.gen_range(cand - 1) + 1;
            let b = rng.gen_range(cand - 1) + 1;
            if !CurveFp::is_smooth(cand, a, b) {
                continue;
            }
            let n = count_points_fp_bsgs(cand, a, b, rng);
            let trace = (cand as i64) + 1 - (n as i64);
            if n > 3 && trace != 0 && n != cand && is_prime_u64(n) {
                return CurveFp {
                    p: cand,
                    a,
                    b,
                    order: n,
                    trace,
                };
            }
        }
    }
}

/// Exact Weil Zeta-function Lucas trace tower:
/// t_0 = 2, t_1 = t_E, t_n = t_E * t_{n-1} - p * t_{n-2}; M_n = p^n + 1 - t_n.
pub fn weil_zeta_tower(p: u64, trace: i64, max_n: usize) -> Vec<(i128, i128)> {
    let pi = p as i128;
    let ti = trace as i128;
    let mut out = Vec::with_capacity(max_n + 1);
    let mut t_prev2 = 2i128;
    let mut t_prev1 = ti;
    let mut p_pow = 1i128;
    out.push((t_prev2, 0i128)); // n = 0
    if max_n >= 1 {
        p_pow *= pi;
        out.push((t_prev1, p_pow + 1 - t_prev1));
    }
    for _n in 2..=max_n {
        p_pow *= pi;
        let t_cur = ti * t_prev1 - pi * t_prev2;
        let m_cur = p_pow + 1 - t_cur;
        out.push((t_cur, m_cur));
        t_prev2 = t_prev1;
        t_prev1 = t_cur;
    }
    out
}

/// Elliptic curve over F_{p^2}.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp2 {
    Inf,
    Aff(Fp2, Fp2),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp2 {
    pub ctx: Fp2Ctx,
    pub a: Fp2,
    pub b: Fp2,
}

impl CurveFp2 {
    pub fn base_change(c: &CurveFp, ctx: Fp2Ctx) -> Self {
        Self {
            ctx,
            a: ctx.from_fp(c.a),
            b: ctx.from_fp(c.b),
        }
    }

    pub fn rhs(&self, x: Fp2) -> Fp2 {
        let x2 = self.ctx.mul(x, x);
        let x3 = self.ctx.mul(x2, x);
        self.ctx.add(self.ctx.add(x3, self.ctx.mul(self.a, x)), self.b)
    }

    pub fn on_curve(&self, pt: PtFp2) -> bool {
        match pt {
            PtFp2::Inf => true,
            PtFp2::Aff(x, y) => self.ctx.mul(y, y) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: PtFp2) -> PtFp2 {
        match pt {
            PtFp2::Inf => PtFp2::Inf,
            PtFp2::Aff(x, y) => PtFp2::Aff(x, self.ctx.neg(y)),
        }
    }

    pub fn frob(&self, pt: PtFp2) -> PtFp2 {
        match pt {
            PtFp2::Inf => PtFp2::Inf,
            PtFp2::Aff(x, y) => PtFp2::Aff(self.ctx.frob(x), self.ctx.frob(y)),
        }
    }

    pub fn add_c(&self, p1: PtFp2, p2: PtFp2, gops: &mut u64, muls: &mut u64) -> PtFp2 {
        match (p1, p2) {
            (PtFp2::Inf, q) => q,
            (q, PtFp2::Inf) => q,
            (PtFp2::Aff(x1, y1), PtFp2::Aff(x2, y2)) => {
                *gops += 1;
                if x1 == x2 {
                    if self.ctx.add(y1, y2) == self.ctx.zero() {
                        return PtFp2::Inf;
                    }
                    let x1_sq = self.ctx.sqr_c(x1, muls);
                    let num = self
                        .ctx
                        .add(self.ctx.add(self.ctx.add(x1_sq, x1_sq), x1_sq), self.a);
                    let den = self.ctx.add(y1, y1);
                    let inv = match self.ctx.inv_c(den, muls) {
                        Some(v) => v,
                        None => return PtFp2::Inf,
                    };
                    let lam = self.ctx.mul_c(num, inv, muls);
                    let lam2 = self.ctx.sqr_c(lam, muls);
                    let x3 = self.ctx.sub(self.ctx.sub(lam2, x1), x2);
                    let y3 = self
                        .ctx
                        .sub(self.ctx.mul_c(lam, self.ctx.sub(x1, x3), muls), y1);
                    PtFp2::Aff(x3, y3)
                } else {
                    let num = self.ctx.sub(y2, y1);
                    let den = self.ctx.sub(x2, x1);
                    let inv = match self.ctx.inv_c(den, muls) {
                        Some(v) => v,
                        None => return PtFp2::Inf,
                    };
                    let lam = self.ctx.mul_c(num, inv, muls);
                    let lam2 = self.ctx.sqr_c(lam, muls);
                    let x3 = self.ctx.sub(self.ctx.sub(lam2, x1), x2);
                    let y3 = self
                        .ctx
                        .sub(self.ctx.mul_c(lam, self.ctx.sub(x1, x3), muls), y1);
                    PtFp2::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: PtFp2, p2: PtFp2) -> PtFp2 {
        let mut g = 0u64;
        let mut m = 0u64;
        self.add_c(p1, p2, &mut g, &mut m)
    }

    pub fn scalar_mul(&self, pt: PtFp2, mut k: u128) -> PtFp2 {
        let mut acc = PtFp2::Inf;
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

    /// Exhaustive exact point count on E(F_{p^2}) using precomputed F_p Legendre table.
    pub fn count_points_exhaustive(&self) -> u64 {
        let p = self.ctx.p;
        let mut leg = vec![0i8; p as usize];
        for (i, slot) in leg.iter_mut().enumerate().skip(1) {
            *slot = legendre(i as u64, p);
        }
        let mut cnt = 1u64;
        for c0 in 0..p {
            for c1 in 0..p {
                let x = Fp2 { c0, c1 };
                let r = self.rhs(x);
                if r.c0 == 0 && r.c1 == 0 {
                    cnt += 1;
                } else {
                    let n = self.ctx.norm(r);
                    if leg[n as usize] == 1 {
                        cnt += 2;
                    }
                }
            }
        }
        cnt
    }
}

/// Elliptic curve over F_{p^3}.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp3 {
    Inf,
    Aff(Fp3, Fp3),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp3 {
    pub ctx: Fp3Ctx,
    pub a: Fp3,
    pub b: Fp3,
}

impl CurveFp3 {
    pub fn base_change(c: &CurveFp, ctx: Fp3Ctx) -> Self {
        Self {
            ctx,
            a: ctx.from_fp(c.a),
            b: ctx.from_fp(c.b),
        }
    }

    pub fn is_smooth(&self) -> bool {
        let a3 = self.ctx.mul(self.ctx.mul(self.a, self.a), self.a);
        let b2 = self.ctx.mul(self.b, self.b);
        let disc = self
            .ctx
            .add(self.ctx.scale_fp(a3, 4), self.ctx.scale_fp(b2, 27));
        disc != self.ctx.zero()
    }

    pub fn j_invariant(&self) -> Option<Fp3> {
        let a3 = self.ctx.mul(self.ctx.mul(self.a, self.a), self.a);
        let b2 = self.ctx.mul(self.b, self.b);
        let four_a3 = self.ctx.scale_fp(a3, 4);
        let disc = self.ctx.add(four_a3, self.ctx.scale_fp(b2, 27));
        let inv_disc = self.ctx.inv(disc)?;
        let num = self.ctx.scale_fp(four_a3, 1728 % self.ctx.p);
        Some(self.ctx.mul(num, inv_disc))
    }

    pub fn rhs(&self, x: Fp3) -> Fp3 {
        let x2 = self.ctx.mul(x, x);
        let x3 = self.ctx.mul(x2, x);
        self.ctx.add(self.ctx.add(x3, self.ctx.mul(self.a, x)), self.b)
    }

    pub fn on_curve(&self, pt: PtFp3) -> bool {
        match pt {
            PtFp3::Inf => true,
            PtFp3::Aff(x, y) => self.ctx.mul(y, y) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: PtFp3) -> PtFp3 {
        match pt {
            PtFp3::Inf => PtFp3::Inf,
            PtFp3::Aff(x, y) => PtFp3::Aff(x, self.ctx.neg(y)),
        }
    }

    pub fn frob(&self, pt: PtFp3) -> PtFp3 {
        match pt {
            PtFp3::Inf => PtFp3::Inf,
            PtFp3::Aff(x, y) => PtFp3::Aff(self.ctx.frob(x), self.ctx.frob(y)),
        }
    }

    pub fn add_c(&self, p1: PtFp3, p2: PtFp3, gops: &mut u64, muls: &mut u64) -> PtFp3 {
        match (p1, p2) {
            (PtFp3::Inf, q) => q,
            (q, PtFp3::Inf) => q,
            (PtFp3::Aff(x1, y1), PtFp3::Aff(x2, y2)) => {
                *gops += 1;
                if x1 == x2 {
                    if self.ctx.add(y1, y2) == self.ctx.zero() {
                        return PtFp3::Inf;
                    }
                    let x1_sq = self.ctx.sqr_c(x1, muls);
                    let num = self
                        .ctx
                        .add(self.ctx.add(self.ctx.add(x1_sq, x1_sq), x1_sq), self.a);
                    let den = self.ctx.add(y1, y1);
                    let inv = match self.ctx.inv_c(den, muls) {
                        Some(v) => v,
                        None => return PtFp3::Inf,
                    };
                    let lam = self.ctx.mul_c(num, inv, muls);
                    let lam2 = self.ctx.sqr_c(lam, muls);
                    let x3 = self.ctx.sub(self.ctx.sub(lam2, x1), x2);
                    let y3 = self
                        .ctx
                        .sub(self.ctx.mul_c(lam, self.ctx.sub(x1, x3), muls), y1);
                    PtFp3::Aff(x3, y3)
                } else {
                    let num = self.ctx.sub(y2, y1);
                    let den = self.ctx.sub(x2, x1);
                    let inv = match self.ctx.inv_c(den, muls) {
                        Some(v) => v,
                        None => return PtFp3::Inf,
                    };
                    let lam = self.ctx.mul_c(num, inv, muls);
                    let lam2 = self.ctx.sqr_c(lam, muls);
                    let x3 = self.ctx.sub(self.ctx.sub(lam2, x1), x2);
                    let y3 = self
                        .ctx
                        .sub(self.ctx.mul_c(lam, self.ctx.sub(x1, x3), muls), y1);
                    PtFp3::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: PtFp3, p2: PtFp3) -> PtFp3 {
        let mut g = 0u64;
        let mut m = 0u64;
        self.add_c(p1, p2, &mut g, &mut m)
    }

    pub fn scalar_mul(&self, pt: PtFp3, mut k: u128) -> PtFp3 {
        let mut acc = PtFp3::Inf;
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

    /// Exhaustive exact point count on E(F_{p^3}) using fast 3x3 norm + precomputed F_p Legendre table.
    pub fn count_points_exhaustive(&self) -> u64 {
        let p = self.ctx.p;
        let mut leg = vec![0i8; p as usize];
        for (i, slot) in leg.iter_mut().enumerate().skip(1) {
            *slot = legendre(i as u64, p);
        }
        let mut cnt = 1u64;
        for c0 in 0..p {
            for c1 in 0..p {
                for c2 in 0..p {
                    let x = Fp3 { c: [c0, c1, c2] };
                    let r = self.rhs(x);
                    if r.c == [0, 0, 0] {
                        cnt += 1;
                    } else {
                        let n = self.ctx.norm_to_fp(r);
                        if leg[n as usize] == 1 {
                            cnt += 2;
                        }
                    }
                }
            }
        }
        cnt
    }

    /// Deterministically generate a native non-subfield prime-order curve E/F_{p^3} with j(E) not in F_p.
    pub fn gen_native_prime_order(p: u64, rng: &mut SplitMix64) -> (Self, u64) {
        let ctx = Fp3Ctx::new(p);
        loop {
            let a = Fp3 {
                c: [rng.gen_range(p), rng.gen_range(p - 1) + 1, rng.gen_range(p)],
            };
            let b = Fp3 {
                c: [rng.gen_range(p), rng.gen_range(p), rng.gen_range(p - 1) + 1],
            };
            let curve = Self { ctx, a, b };
            if !curve.is_smooth() {
                continue;
            }
            let j = match curve.j_invariant() {
                Some(jv) => jv,
                None => continue,
            };
            if ctx.is_in_fp(j) {
                continue;
            }
            // Also require at least 3 F_p-abscissa factor-base points (for S_4 triples).
            let mut fb_cnt = 0usize;
            for x in 0..p {
                let r = curve.rhs(ctx.from_fp(x));
                if r.c != [0, 0, 0] && ctx.is_square(r) {
                    fb_cnt += 1;
                }
            }
            if fb_cnt < 3 {
                continue;
            }
            let order = curve.count_points_exhaustive();
            if order > 7 && is_prime_u64(order) {
                return (curve, order);
            }
        }
    }
}

/// Elliptic curve over F_{p^4}.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp4 {
    Inf,
    Aff(Fp4, Fp4),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp4 {
    pub ctx: Fp4Ctx,
    pub a: Fp4,
    pub b: Fp4,
}

impl CurveFp4 {
    pub fn base_change(c: &CurveFp, ctx: Fp4Ctx) -> Self {
        Self {
            ctx,
            a: ctx.from_fp(c.a),
            b: ctx.from_fp(c.b),
        }
    }

    pub fn rhs(&self, x: Fp4) -> Fp4 {
        let x2 = self.ctx.mul(x, x);
        let x3 = self.ctx.mul(x2, x);
        self.ctx.add(self.ctx.add(x3, self.ctx.mul(self.a, x)), self.b)
    }

    pub fn on_curve(&self, pt: PtFp4) -> bool {
        match pt {
            PtFp4::Inf => true,
            PtFp4::Aff(x, y) => self.ctx.mul(y, y) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: PtFp4) -> PtFp4 {
        match pt {
            PtFp4::Inf => PtFp4::Inf,
            PtFp4::Aff(x, y) => PtFp4::Aff(x, self.ctx.neg(y)),
        }
    }

    pub fn frob(&self, pt: PtFp4) -> PtFp4 {
        match pt {
            PtFp4::Inf => PtFp4::Inf,
            PtFp4::Aff(x, y) => PtFp4::Aff(self.ctx.frob(x), self.ctx.frob(y)),
        }
    }

    pub fn add(&self, p1: PtFp4, p2: PtFp4) -> PtFp4 {
        match (p1, p2) {
            (PtFp4::Inf, q) => q,
            (q, PtFp4::Inf) => q,
            (PtFp4::Aff(x1, y1), PtFp4::Aff(x2, y2)) => {
                if x1 == x2 {
                    if self.ctx.add(y1, y2) == self.ctx.zero() {
                        return PtFp4::Inf;
                    }
                    let x1_sq = self.ctx.mul(x1, x1);
                    let num = self
                        .ctx
                        .add(self.ctx.add(self.ctx.add(x1_sq, x1_sq), x1_sq), self.a);
                    let den = self.ctx.add(y1, y1);
                    let inv = match self.ctx.inv(den) {
                        Some(v) => v,
                        None => return PtFp4::Inf,
                    };
                    let lam = self.ctx.mul(num, inv);
                    let x3 = self.ctx.sub(self.ctx.sub(self.ctx.mul(lam, lam), x1), x2);
                    let y3 = self
                        .ctx
                        .sub(self.ctx.mul(lam, self.ctx.sub(x1, x3)), y1);
                    PtFp4::Aff(x3, y3)
                } else {
                    let num = self.ctx.sub(y2, y1);
                    let den = self.ctx.sub(x2, x1);
                    let inv = match self.ctx.inv(den) {
                        Some(v) => v,
                        None => return PtFp4::Inf,
                    };
                    let lam = self.ctx.mul(num, inv);
                    let x3 = self.ctx.sub(self.ctx.sub(self.ctx.mul(lam, lam), x1), x2);
                    let y3 = self
                        .ctx
                        .sub(self.ctx.mul(lam, self.ctx.sub(x1, x3)), y1);
                    PtFp4::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, pt: PtFp4, mut k: u128) -> PtFp4 {
        let mut acc = PtFp4::Inf;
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
}
