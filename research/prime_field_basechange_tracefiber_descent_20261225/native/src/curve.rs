#![forbid(unsafe_code)]

use crate::field::{
    fp_add, fp_inv, fp_mul, fp_neg, fp_sqrt, fp_sub, is_prime, legendre, Fp2, Fp2Ctx, Fp3, Fp3Ctx,
    OpCounter,
};
use crate::prng::SplitMix64;
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum PtFp {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp2 {
    Inf,
    Aff(Fp2, Fp2),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp3 {
    Inf,
    Aff(Fp3, Fp3),
}

/// Prime-field elliptic curve E / F_p : y^2 = x^3 + a*x + b of prime order N.
#[derive(Clone, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order_n: u64,
    pub trace_t: i64,
    pub gen: PtFp,
    pub family: &'static str,
    pub bits: u32,
    pub fp2: Fp2Ctx,
    pub fp3: Fp3Ctx,
}

impl CurveFp {
    pub fn new(
        p: u64,
        a: u64,
        b: u64,
        order_n: u64,
        gen: PtFp,
        family: &'static str,
        bits: u32,
    ) -> Self {
        let trace_t = (p as i64) + 1 - (order_n as i64);
        Self {
            p,
            a: a % p,
            b: b % p,
            order_n,
            trace_t,
            gen,
            family,
            bits,
            fp2: Fp2Ctx::new(p),
            fp3: Fp3Ctx::new(p),
        }
    }

    /// Exact |T_2(E)| = #E^d(F_p) = p + 1 + t_E.
    pub fn t2_order(&self) -> u128 {
        ((self.p as i128) + 1 + (self.trace_t as i128)) as u128
    }

    /// Exact |T_3(E)| = p^2 - p + 1 + (p + 1)*t_E + t_E^2.
    pub fn t3_order(&self) -> u128 {
        let p = self.p as i128;
        let t = self.trace_t as i128;
        (p * p - p + 1 + (p + 1) * t + t * t) as u128
    }

    /// Exact #E(F_p) via Legendre sum over all x in F_p.
    pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
        let mut cnt: i64 = 1; // point at infinity
        for x in 0..p {
            let x2 = fp_mul(x, x, p);
            let rhs = fp_add(fp_add(fp_mul(x2, x, p), fp_mul(a, x, p), p), b, p);
            cnt += 1 + (legendre(rhs, p) as i64);
        }
        cnt as u64
    }

    /// Exact quadratic twist count #E^d(F_p) for d = self.fp2.d.
    pub fn count_twist_exact(&self) -> u64 {
        let p = self.p;
        let d = self.fp2.d;
        let mut cnt: i64 = 1;
        for x in 0..p {
            let x2 = fp_mul(x, x, p);
            let rhs = fp_add(
                fp_add(fp_mul(x2, x, p), fp_mul(self.a, x, p), p),
                self.b,
                p,
            );
            let drhs = fp_mul(d, rhs, p);
            cnt += 1 + (legendre(drhs, p) as i64);
        }
        cnt as u64
    }

    pub fn is_on_curve_fp(&self, pt: PtFp) -> bool {
        match pt {
            PtFp::Inf => true,
            PtFp::Aff(x, y) => {
                let p = self.p;
                let lhs = fp_mul(y, y, p);
                let rhs = fp_add(
                    fp_add(fp_mul(fp_mul(x, x, p), x, p), fp_mul(self.a, x, p), p),
                    self.b,
                    p,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg_fp(&self, pt: PtFp) -> PtFp {
        match pt {
            PtFp::Inf => PtFp::Inf,
            PtFp::Aff(x, y) => PtFp::Aff(x, fp_neg(y, self.p)),
        }
    }

    pub fn add_fp(&self, p1: PtFp, p2: PtFp, c: &mut OpCounter) -> PtFp {
        c.group_ops += 1;
        let p = self.p;
        match (p1, p2) {
            (PtFp::Inf, q) | (q, PtFp::Inf) => q,
            (PtFp::Aff(x1, y1), PtFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return PtFp::Inf;
                    }
                    // Double
                    let x1_sq = fp_mul(x1, x1, p);
                    let num = fp_add(fp_add(fp_add(x1_sq, x1_sq, p), x1_sq, p), self.a, p);
                    let den = fp_add(y1, y1, p);
                    let lam = fp_mul(num, fp_inv(den, p), p);
                    let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    c.fp_muls += 4;
                    c.fp_invs += 1;
                    c.fp_adds += 8;
                    PtFp::Aff(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, p);
                    let den = fp_sub(x2, x1, p);
                    let lam = fp_mul(num, fp_inv(den, p), p);
                    let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    c.fp_muls += 3;
                    c.fp_invs += 1;
                    c.fp_adds += 6;
                    PtFp::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_fp(&self, mut k: u64, mut base: PtFp, c: &mut OpCounter) -> PtFp {
        let mut acc = PtFp::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_fp(acc, base, c);
            }
            base = self.add_fp(base, base, c);
            k >>= 1;
        }
        acc
    }

    // ---- E(F_{p^2}) arithmetic ----

    pub fn lift_fp_to_fp2(&self, pt: PtFp) -> PtFp2 {
        match pt {
            PtFp::Inf => PtFp2::Inf,
            PtFp::Aff(x, y) => PtFp2::Aff([x, 0], [y, 0]),
        }
    }

    pub fn down_fp2_to_fp(&self, pt: PtFp2) -> Option<PtFp> {
        match pt {
            PtFp2::Inf => Some(PtFp::Inf),
            PtFp2::Aff(x, y) => {
                if self.fp2.is_base(x) && self.fp2.is_base(y) {
                    Some(PtFp::Aff(x[0], y[0]))
                } else {
                    None
                }
            }
        }
    }

    pub fn neg_fp2(&self, pt: PtFp2) -> PtFp2 {
        match pt {
            PtFp2::Inf => PtFp2::Inf,
            PtFp2::Aff(x, y) => PtFp2::Aff(x, self.fp2.neg(y)),
        }
    }

    pub fn frobenius_fp2(&self, pt: PtFp2) -> PtFp2 {
        match pt {
            PtFp2::Inf => PtFp2::Inf,
            PtFp2::Aff(x, y) => PtFp2::Aff(self.fp2.frobenius(x), self.fp2.frobenius(y)),
        }
    }

    pub fn add_fp2(&self, p1: PtFp2, p2: PtFp2, c: &mut OpCounter) -> PtFp2 {
        c.group_ops += 1;
        let f = &self.fp2;
        match (p1, p2) {
            (PtFp2::Inf, q) | (q, PtFp2::Inf) => q,
            (PtFp2::Aff(x1, y1), PtFp2::Aff(x2, y2)) => {
                if x1 == x2 {
                    if f.is_zero(f.add(y1, y2, c)) {
                        return PtFp2::Inf;
                    }
                    let x1_sq = f.sqr(x1, c);
                    let two_x1_sq = f.add(x1_sq, x1_sq, c);
                    let three_x1_sq = f.add(two_x1_sq, x1_sq, c);
                    let num = f.add(three_x1_sq, f.embed_fp(self.a), c);
                    let den = f.add(y1, y1, c);
                    let lam = f.mul(num, f.inv(den, c), c);
                    let x3 = f.sub(f.sub(f.sqr(lam, c), x1, c), x2, c);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3, c), c), y1, c);
                    PtFp2::Aff(x3, y3)
                } else {
                    let num = f.sub(y2, y1, c);
                    let den = f.sub(x2, x1, c);
                    let lam = f.mul(num, f.inv(den, c), c);
                    let x3 = f.sub(f.sub(f.sqr(lam, c), x1, c), x2, c);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3, c), c), y1, c);
                    PtFp2::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_fp2(&self, mut k: u128, mut base: PtFp2, c: &mut OpCounter) -> PtFp2 {
        let mut acc = PtFp2::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_fp2(acc, base, c);
            }
            base = self.add_fp2(base, base, c);
            k >>= 1;
        }
        acc
    }

    /// Exact trace Tr_2(R) = R + pi(R) in E(F_{p^2}).
    pub fn trace2(&self, r: PtFp2, c: &mut OpCounter) -> PtFp2 {
        let pi_r = self.frobenius_fp2(r);
        self.add_fp2(r, pi_r, c)
    }

    // ---- E(F_{p^3}) arithmetic ----

    pub fn lift_fp_to_fp3(&self, pt: PtFp) -> PtFp3 {
        match pt {
            PtFp::Inf => PtFp3::Inf,
            PtFp::Aff(x, y) => PtFp3::Aff([x, 0, 0], [y, 0, 0]),
        }
    }

    pub fn down_fp3_to_fp(&self, pt: PtFp3) -> Option<PtFp> {
        match pt {
            PtFp3::Inf => Some(PtFp::Inf),
            PtFp3::Aff(x, y) => {
                if self.fp3.is_base(x) && self.fp3.is_base(y) {
                    Some(PtFp::Aff(x[0], y[0]))
                } else {
                    None
                }
            }
        }
    }

    pub fn neg_fp3(&self, pt: PtFp3) -> PtFp3 {
        match pt {
            PtFp3::Inf => PtFp3::Inf,
            PtFp3::Aff(x, y) => PtFp3::Aff(x, self.fp3.neg(y)),
        }
    }

    pub fn frobenius_fp3(&self, pt: PtFp3, c: &mut OpCounter) -> PtFp3 {
        match pt {
            PtFp3::Inf => PtFp3::Inf,
            PtFp3::Aff(x, y) => PtFp3::Aff(self.fp3.frobenius(x, c), self.fp3.frobenius(y, c)),
        }
    }

    pub fn add_fp3(&self, p1: PtFp3, p2: PtFp3, c: &mut OpCounter) -> PtFp3 {
        c.group_ops += 1;
        let f = &self.fp3;
        match (p1, p2) {
            (PtFp3::Inf, q) | (q, PtFp3::Inf) => q,
            (PtFp3::Aff(x1, y1), PtFp3::Aff(x2, y2)) => {
                if x1 == x2 {
                    if f.is_zero(f.add(y1, y2, c)) {
                        return PtFp3::Inf;
                    }
                    let x1_sq = f.sqr(x1, c);
                    let two_x1_sq = f.add(x1_sq, x1_sq, c);
                    let three_x1_sq = f.add(two_x1_sq, x1_sq, c);
                    let num = f.add(three_x1_sq, f.embed_fp(self.a), c);
                    let den = f.add(y1, y1, c);
                    let lam = f.mul(num, f.inv(den, c), c);
                    let x3 = f.sub(f.sub(f.sqr(lam, c), x1, c), x2, c);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3, c), c), y1, c);
                    PtFp3::Aff(x3, y3)
                } else {
                    let num = f.sub(y2, y1, c);
                    let den = f.sub(x2, x1, c);
                    let lam = f.mul(num, f.inv(den, c), c);
                    let x3 = f.sub(f.sub(f.sqr(lam, c), x1, c), x2, c);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3, c), c), y1, c);
                    PtFp3::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_fp3(&self, mut k: u128, mut base: PtFp3, c: &mut OpCounter) -> PtFp3 {
        let mut acc = PtFp3::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_fp3(acc, base, c);
            }
            base = self.add_fp3(base, base, c);
            k >>= 1;
        }
        acc
    }

    /// Exact trace Tr_3(R) = R + pi(R) + pi^2(R) in E(F_{p^3}).
    pub fn trace3(&self, r: PtFp3, c: &mut OpCounter) -> PtFp3 {
        let p1 = self.frobenius_fp3(r, c);
        let p2 = self.frobenius_fp3(p1, c);
        let s = self.add_fp3(r, p1, c);
        self.add_fp3(s, p2, c)
    }

    /// Sample a deterministic random point on E(F_{p^2}) \ E(F_p).
    pub fn random_point_fp2(&self, rng: &mut SplitMix64) -> PtFp2 {
        let mut d = OpCounter::default();
        for _ in 0..10_000 {
            let x0 = rng.next_range(self.p);
            let x1 = 1 + rng.next_range(self.p - 1);
            let x = [x0, x1];
            let x2 = self.fp2.sqr(x, &mut d);
            let x3 = self.fp2.mul(x2, x, &mut d);
            let ax = self.fp2.mul(self.fp2.embed_fp(self.a), x, &mut d);
            let rhs = self.fp2.add(
                self.fp2.add(x3, ax, &mut d),
                self.fp2.embed_fp(self.b),
                &mut d,
            );
            if let Some(y) = self.fp2.sqrt(rhs) {
                let y = if rng.next_u64() & 1 == 0 {
                    y
                } else {
                    self.fp2.neg(y)
                };
                return PtFp2::Aff(x, y);
            }
        }
        panic!("failed to sample E(F_p2) point");
    }

    /// Sample a deterministic random point on E(F_{p^3}) \ E(F_p).
    pub fn random_point_fp3(&self, rng: &mut SplitMix64) -> PtFp3 {
        let mut d = OpCounter::default();
        for _ in 0..10_000 {
            let x0 = rng.next_range(self.p);
            let x1 = 1 + rng.next_range(self.p - 1);
            let x2 = rng.next_range(self.p);
            let x = [x0, x1, x2];
            let x2p = self.fp3.sqr(x, &mut d);
            let x3 = self.fp3.mul(x2p, x, &mut d);
            let ax = self.fp3.mul(self.fp3.embed_fp(self.a), x, &mut d);
            let rhs = self.fp3.add(
                self.fp3.add(x3, ax, &mut d),
                self.fp3.embed_fp(self.b),
                &mut d,
            );
            if let Some(y) = self.fp3.sqrt(rhs) {
                let y = if rng.next_u64() & 1 == 0 {
                    y
                } else {
                    self.fp3.neg(y)
                };
                return PtFp3::Aff(x, y);
            }
        }
        panic!("failed to sample E(F_p3) point");
    }

    /// Construct extension-field line factor base {(c_line + t*u, y_t)} in E(F_{p^2}) \ E(F_p).
    pub fn line_fb_fp2(&self, c_line: u64, target_size: usize) -> Vec<(u64, PtFp2)> {
        let mut out = Vec::with_capacity(target_size);
        let mut d = OpCounter::default();
        let half = (self.p - 1) / 2;
        for t in 1..=half {
            let x = [c_line % self.p, t];
            let x2 = self.fp2.sqr(x, &mut d);
            let x3 = self.fp2.mul(x2, x, &mut d);
            let ax = self.fp2.mul(self.fp2.embed_fp(self.a), x, &mut d);
            let rhs = self.fp2.add(
                self.fp2.add(x3, ax, &mut d),
                self.fp2.embed_fp(self.b),
                &mut d,
            );
            if let Some(y) = self.fp2.sqrt(rhs) {
                let yc = self.fp2.canonical_sign(y);
                out.push((t, PtFp2::Aff(x, yc)));
                if out.len() >= target_size {
                    break;
                }
            }
        }
        out
    }

    /// Construct extension-field line factor base {(c_line + t*v, y_t)} in E(F_{p^3}) \ E(F_p).
    pub fn line_fb_fp3(&self, c_line: u64, target_size: usize) -> Vec<(u64, PtFp3)> {
        let mut out = Vec::with_capacity(target_size);
        let mut d = OpCounter::default();
        for t in 1..self.p {
            let x = [c_line % self.p, t, 0];
            let x2 = self.fp3.sqr(x, &mut d);
            let x3 = self.fp3.mul(x2, x, &mut d);
            let ax = self.fp3.mul(self.fp3.embed_fp(self.a), x, &mut d);
            let rhs = self.fp3.add(
                self.fp3.add(x3, ax, &mut d),
                self.fp3.embed_fp(self.b),
                &mut d,
            );
            if let Some(y) = self.fp3.sqrt(rhs) {
                let yc = self.fp3.canonical_sign(y);
                out.push((t, PtFp3::Aff(x, yc)));
                if out.len() >= target_size {
                    break;
                }
            }
        }
        out
    }

    /// Plain E(F_p) x-interval factor base with canonical y <= (p-1)/2.
    pub fn fp_interval_fb(&self, target_size: usize) -> Vec<PtFp> {
        let mut out = Vec::with_capacity(target_size);
        let p = self.p;
        let half = (p - 1) / 2;
        for x in 0..p {
            let x2 = fp_mul(x, x, p);
            let rhs = fp_add(
                fp_add(fp_mul(x2, x, p), fp_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if let Some(y) = fp_sqrt(rhs, p) {
                if y == 0 {
                    continue;
                }
                let yc = if y <= half { y } else { p - y };
                out.push(PtFp::Aff(x, yc));
                if out.len() >= target_size {
                    break;
                }
            }
        }
        out
    }

    /// Plain E(F_p) uniform random factor base (distinct x-coordinates, canonical y).
    pub fn fp_random_fb(&self, target_size: usize, rng: &mut SplitMix64) -> Vec<PtFp> {
        let mut out = Vec::with_capacity(target_size);
        let mut seen = std::collections::HashSet::with_capacity(target_size * 2);
        let p = self.p;
        let half = (p - 1) / 2;
        for _ in 0..100_000 {
            let x = rng.next_range(p);
            if seen.contains(&x) {
                continue;
            }
            let x2 = fp_mul(x, x, p);
            let rhs = fp_add(
                fp_add(fp_mul(x2, x, p), fp_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if let Some(y) = fp_sqrt(rhs, p) {
                if y == 0 {
                    continue;
                }
                seen.insert(x);
                let yc = if y <= half { y } else { p - y };
                out.push(PtFp::Aff(x, yc));
                if out.len() >= target_size {
                    break;
                }
            }
        }
        out
    }
}

/// Fast BSGS point order in the Hasse interval [p+1-2sqrt(p), p+1+2sqrt(p)] for candidate screening.
fn hasse_order_bsgs(p: u64, a: u64, b: u64, pt: PtFp) -> Option<u64> {
    let dummy_curve = CurveFp {
        p,
        a,
        b,
        order_n: p + 1,
        trace_t: 0,
        gen: pt,
        family: "tmp",
        bits: 0,
        fp2: Fp2Ctx { p, d: 1 },
        fp3: Fp3Ctx {
            p,
            c0: 1,
            c1: 0,
            vp: [0, 1, 0],
            v2p: [0, 0, 1],
            omega: 1,
            omega2: 1,
        },
    };
    let mut c = OpCounter::default();
    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let m = ((2 * bound) as f64).sqrt().ceil() as u64 + 1;
    let mut baby: HashMap<PtFp, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = PtFp::Inf;
    for j in 0..=m {
        baby.entry(cur).or_insert(j);
        cur = dummy_curve.add_fp(cur, pt, &mut c);
    }
    let m_pt = dummy_curve.mul_fp(m, pt, &mut c);
    let base_k = (p + 1).saturating_sub(bound);
    let mut giant = dummy_curve.mul_fp(base_k, pt, &mut c);
    let steps = (2 * bound) / m + 3;
    let mut found: Vec<u64> = Vec::new();
    for i in 0..=steps {
        // giant = (base_k + i*m)*P. If giant == j*P => (base_k + i*m - j)*P = O.
        if let Some(&j) = baby.get(&giant) {
            if base_k + i * m >= j {
                let cand = base_k + i * m - j;
                if cand >= (p + 1).saturating_sub(bound) && cand <= p + 1 + bound {
                    found.push(cand);
                }
            }
        }
        // If giant == -j*P => (base_k + i*m + j)*P = O.
        let neg_g = dummy_curve.neg_fp(giant);
        if let Some(&j) = baby.get(&neg_g) {
            let cand = base_k + i * m + j;
            if cand >= (p + 1).saturating_sub(bound) && cand <= p + 1 + bound {
                found.push(cand);
            }
        }
        giant = dummy_curve.add_fp(giant, m_pt, &mut c);
    }
    found.sort_unstable();
    found.dedup();
    if found.len() == 1 {
        Some(found[0])
    } else {
        None
    }
}

/// Find a deterministic prime-order curve E / F_p with p == 1 (mod 3) of exact bit-length `bits`.
pub fn generate_prime_order_curve(
    bits: u32,
    is_j0: bool,
    rng: &mut SplitMix64,
    used_primes: &mut std::collections::HashSet<u64>,
) -> CurveFp {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    for _attempt in 0..200_000 {
        let mut p = lo + rng.next_range(span);
        // Align to p == 1 (mod 6)
        p |= 1;
        while p % 3 != 1 {
            p += 2;
        }
        if p > hi || used_primes.contains(&p) || !is_prime(p) {
            continue;
        }
        for _c_try in 0..64 {
            let a = if is_j0 { 0 } else { 1 + rng.next_range(p - 1) };
            let b = 1 + rng.next_range(p - 1);
            // Discriminant 4a^3 + 27b^2 != 0 mod p
            let a3 = fp_mul(fp_mul(a, a, p), a, p);
            let b2 = fp_mul(b, b, p);
            let disc = fp_add(fp_mul(4, a3, p), fp_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            if !is_j0 && (a == 0 || b == 0) {
                continue;
            }
            // Find an affine point P for fast BSGS screening
            let mut gen = PtFp::Inf;
            for x in 1..p.min(512) {
                let rhs = fp_add(
                    fp_add(fp_mul(fp_mul(x, x, p), x, p), fp_mul(a, x, p), p),
                    b,
                    p,
                );
                if let Some(y) = fp_sqrt(rhs, p) {
                    if y != 0 {
                        gen = PtFp::Aff(x, y);
                        break;
                    }
                }
            }
            if gen == PtFp::Inf {
                continue;
            }
            let Some(cand_n) = hasse_order_bsgs(p, a, b, gen) else {
                continue;
            };
            if !is_prime(cand_n) || cand_n <= 3 {
                continue;
            }
            // Cross-verify exact order by full Legendre sum!
            let exact_n = CurveFp::count_points_exact(p, a, b);
            if exact_n != cand_n {
                continue;
            }
            used_primes.insert(p);
            return CurveFp::new(p, a, b, exact_n, gen, if is_j0 { "j0" } else { "generic" }, bits);
        }
    }
    panic!("failed to generate prime-order curve at {bits}b (is_j0={is_j0})");
}

/// Find a deterministic prime-order curve E / F_p for a FIXED prime p (used in Panel 2B).
pub fn generate_prime_order_curve_for_prime(p: u64, rng: &mut SplitMix64) -> CurveFp {
    for _ in 0..10_000 {
        let a = 1 + rng.next_range(p - 1);
        let b = 1 + rng.next_range(p - 1);
        let disc = fp_add(
            fp_mul(4, fp_mul(fp_mul(a, a, p), a, p), p),
            fp_mul(27, fp_mul(b, b, p), p),
            p,
        );
        if disc == 0 {
            continue;
        }
        let n = CurveFp::count_points_exact(p, a, b);
        if !is_prime(n) || n <= 5 {
            continue;
        }
        let mut gen = PtFp::Inf;
        for x in 1..p {
            let rhs = fp_add(
                fp_add(fp_mul(fp_mul(x, x, p), x, p), fp_mul(a, x, p), p),
                b,
                p,
            );
            if let Some(y) = fp_sqrt(rhs, p) {
                if y != 0 {
                    gen = PtFp::Aff(x, y);
                    break;
                }
            }
        }
        if gen != PtFp::Inf {
            let bits = 64 - p.leading_zeros();
            return CurveFp::new(p, a, b, n, gen, "generic", bits);
        }
    }
    panic!("failed to find prime-order curve for fixed prime {p}");
}

/// Genuine non-subfield curve E_ext / F_{p^3} : y^2 = x^3 + A*x + B with j(E_ext) notin F_p.
#[derive(Clone, Debug)]
pub struct CurveFp3Ext {
    pub fp3: Fp3Ctx,
    pub a: Fp3,
    pub b: Fp3,
    pub j_inv: Fp3,
}

impl CurveFp3Ext {
    pub fn generate_non_subfield(p: u64, rng: &mut SplitMix64) -> Self {
        let fp3 = Fp3Ctx::new(p);
        let mut d = OpCounter::default();
        for _ in 0..10_000 {
            let a = [rng.next_range(p), 1 + rng.next_range(p - 1), rng.next_range(p)];
            let b = [rng.next_range(p), rng.next_range(p), 1 + rng.next_range(p - 1)];
            let a2 = fp3.sqr(a, &mut d);
            let a3 = fp3.mul(a2, a, &mut d);
            let b2 = fp3.sqr(b, &mut d);
            let four_a3 = fp3.mul(fp3.embed_fp(4 % p), a3, &mut d);
            let twsev_b2 = fp3.mul(fp3.embed_fp(27 % p), b2, &mut d);
            let disc = fp3.add(four_a3, twsev_b2, &mut d);
            if fp3.is_zero(disc) {
                continue;
            }
            let num = fp3.mul(fp3.embed_fp(1728 % p), four_a3, &mut d);
            let j_inv = fp3.mul(num, fp3.inv(disc, &mut d), &mut d);
            // Strictly non-subfield: j(E_ext) notin F_p
            if fp3.is_base(j_inv) {
                continue;
            }
            return Self { fp3, a, b, j_inv };
        }
        panic!("failed to generate non-subfield E_ext/F_p3 for p={p}");
    }

    pub fn neg(&self, pt: PtFp3) -> PtFp3 {
        match pt {
            PtFp3::Inf => PtFp3::Inf,
            PtFp3::Aff(x, y) => PtFp3::Aff(x, self.fp3.neg(y)),
        }
    }

    pub fn add(&self, p1: PtFp3, p2: PtFp3) -> PtFp3 {
        let mut c = OpCounter::default();
        let f = &self.fp3;
        match (p1, p2) {
            (PtFp3::Inf, q) | (q, PtFp3::Inf) => q,
            (PtFp3::Aff(x1, y1), PtFp3::Aff(x2, y2)) => {
                if x1 == x2 {
                    if f.is_zero(f.add(y1, y2, &mut c)) {
                        return PtFp3::Inf;
                    }
                    let x1_sq = f.sqr(x1, &mut c);
                    let three = f.add(f.add(x1_sq, x1_sq, &mut c), x1_sq, &mut c);
                    let num = f.add(three, self.a, &mut c);
                    let den = f.add(y1, y1, &mut c);
                    let lam = f.mul(num, f.inv(den, &mut c), &mut c);
                    let x3 = f.sub(f.sub(f.sqr(lam, &mut c), x1, &mut c), x2, &mut c);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3, &mut c), &mut c), y1, &mut c);
                    PtFp3::Aff(x3, y3)
                } else {
                    let num = f.sub(y2, y1, &mut c);
                    let den = f.sub(x2, x1, &mut c);
                    let lam = f.mul(num, f.inv(den, &mut c), &mut c);
                    let x3 = f.sub(f.sub(f.sqr(lam, &mut c), x1, &mut c), x2, &mut c);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3, &mut c), &mut c), y1, &mut c);
                    PtFp3::Aff(x3, y3)
                }
            }
        }
    }

    /// Enumerate V = { P = (x, y) in E_ext(F_{p^3}) : x in F_p } (canonical y).
    pub fn fp_abscissa_base(&self) -> Vec<(u64, PtFp3)> {
        let mut out = Vec::new();
        let mut d = OpCounter::default();
        for x0 in 0..self.fp3.p {
            let x = [x0, 0, 0];
            let x2 = self.fp3.sqr(x, &mut d);
            let x3 = self.fp3.mul(x2, x, &mut d);
            let ax = self.fp3.mul(self.a, x, &mut d);
            let rhs = self.fp3.add(self.fp3.add(x3, ax, &mut d), self.b, &mut d);
            if let Some(y) = self.fp3.sqrt(rhs) {
                if !self.fp3.is_zero(y) {
                    out.push((x0, PtFp3::Aff(x, self.fp3.canonical_sign(y))));
                }
            }
        }
        out
    }

    /// Exact group order #E_ext(F_{p^3}) by brute force over F_{p^3} (p <= 19 => p^3 <= 6859).
    pub fn count_points_exact(&self) -> u64 {
        let p = self.fp3.p;
        let ord = (p as u128).pow(3) - 1;
        let mut d = OpCounter::default();
        let mut cnt = 1u64;
        for x0 in 0..p {
            for x1 in 0..p {
                for x2 in 0..p {
                    let x = [x0, x1, x2];
                    let x2p = self.fp3.sqr(x, &mut d);
                    let x3 = self.fp3.mul(x2p, x, &mut d);
                    let ax = self.fp3.mul(self.a, x, &mut d);
                    let rhs = self.fp3.add(self.fp3.add(x3, ax, &mut d), self.b, &mut d);
                    if self.fp3.is_zero(rhs) {
                        cnt += 1;
                    } else if self.fp3.pow_u128(rhs, ord / 2) == self.fp3.one() {
                        cnt += 2;
                    }
                }
            }
        }
        cnt
    }
}
