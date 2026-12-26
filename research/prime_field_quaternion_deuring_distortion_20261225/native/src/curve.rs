//! Elliptic curves over F_p, F_{p^2}, and F_{p^3}, including E_0: y^2 = x^3 + x quaternion actions.

use std::collections::HashMap;

use crate::field::{
    add_mod, inv_mod, isqrt_u64, legendre, mul_mod, neg_mod, sqrt_mod, sub_mod, Fp2, Fp3,
    SplitMix64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct EcFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl EcFp {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        Self {
            p,
            a: a % p,
            b: b % p,
        }
    }

    pub fn discriminant_nonzero(&self) -> bool {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let t1 = mul_mod(4 % self.p, a3, self.p);
        let t2 = mul_mod(27 % self.p, b2, self.p);
        add_mod(t1, t2, self.p) != 0
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let denom = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        let num = mul_mod(1728 % self.p, mul_mod(4, a3, self.p), self.p);
        mul_mod(num, inv_mod(denom, self.p).unwrap_or(0), self.p)
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p)
    }

    #[inline]
    pub fn neg(&self, pt: PtFp) -> PtFp {
        match pt {
            PtFp::Inf => PtFp::Inf,
            PtFp::Aff(x, y) => PtFp::Aff(x, neg_mod(y, self.p)),
        }
    }

    pub fn add_counted(&self, p1: PtFp, p2: PtFp, fmuls: &mut u64) -> PtFp {
        match (p1, p2) {
            (PtFp::Inf, q) | (q, PtFp::Inf) => q,
            (PtFp::Aff(x1, y1), PtFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return PtFp::Inf;
                    }
                    // Double
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let inv = match inv_mod(den, self.p) {
                        Some(v) => v,
                        None => return PtFp::Inf,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x1, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    *fmuls += 6;
                    PtFp::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv = match inv_mod(den, self.p) {
                        Some(v) => v,
                        None => return PtFp::Inf,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    *fmuls += 5;
                    PtFp::Aff(x3, y3)
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: PtFp, p2: PtFp) -> PtFp {
        let mut dummy = 0u64;
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn mul(&self, mut pt: PtFp, mut k: u64) -> PtFp {
        let mut acc = PtFp::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PtFp {
        loop {
            let x = rng.gen_range(self.p);
            let r = self.rhs(x);
            if let Some(y) = sqrt_mod(r, self.p) {
                let yy = if rng.next_u64() & 1 == 0 {
                    y
                } else {
                    neg_mod(y, self.p)
                };
                return PtFp::Aff(x, yy);
            }
        }
    }

    /// Exact Semaev S_3(x1, x2, x3) mod p for y^2 = x^3 + a x + b:
    /// (x1*x2 + x2*x3 + x3*x1 - a)^2 - 4*(x1 + x2 + x3)*(x1*x2*x3 + b) - 4*a*(...) --
    /// Exact formula:
    /// S_3(x1, x2, x3) = (x1 - x2)^2 * x3^2
    ///   - 2*((x1 + x2)*(x1*x2 + a) + 2*b)*x3
    ///   + (x1*x2 - a)^2 - 4*b*(x1 + x2).
    pub fn eval_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let dx = sub_mod(x1, x2, p);
        let c2 = mul_mod(dx, dx, p);
        let s12 = add_mod(x1, x2, p);
        let p12 = mul_mod(x1, x2, p);
        let inner = add_mod(mul_mod(s12, add_mod(p12, self.a, p), p), mul_mod(2, self.b, p), p);
        let c1 = mul_mod(2, inner, p);
        let t_a = sub_mod(p12, self.a, p);
        let c0 = sub_mod(mul_mod(t_a, t_a, p), mul_mod(4, mul_mod(self.b, s12, p), p), p);
        let term2 = mul_mod(c2, mul_mod(x3, x3, p), p);
        let term1 = mul_mod(c1, x3, p);
        add_mod(sub_mod(term2, term1, p), c0, p)
    }

    /// Exact group order #E(F_p) via Legendre sum for small p <= 4096 or Hasse-interval BSGS.
    pub fn exact_order(&self, rng: &mut SplitMix64) -> u64 {
        if self.p <= 4096 {
            let mut cnt = 1i64 + self.p as i64;
            for x in 0..self.p {
                cnt += legendre(self.rhs(x), self.p) as i64;
            }
            return cnt as u64;
        }
        // Hasse interval: [p + 1 - 2*sqrt(p) - 2, p + 1 + 2*sqrt(p) + 2]
        let bound = 2 * isqrt_u64(self.p) + 2;
        let lo = (self.p + 1).saturating_sub(bound);
        let hi = self.p + 1 + bound;
        let span = hi - lo + 1;
        let m = isqrt_u64(span) + 1;
        let mut candidates: Vec<u64> = Vec::new();
        for trial in 0..8 {
            let pt = self.random_point(rng);
            if matches!(pt, PtFp::Inf) {
                continue;
            }
            if trial == 0 {
                // BSGS on [lo, hi]
                let mut table: HashMap<PtFp, u64> = HashMap::with_capacity(m as usize + 1);
                let mut cur = PtFp::Inf;
                for j in 0..m {
                    table.entry(cur).or_insert(j);
                    cur = self.add(cur, pt);
                }
                let step = cur; // +[m]pt
                let mut giant = self.mul(pt, lo);
                let mut found = Vec::new();
                for i in 0..=(m + 1) {
                    if let Some(&j) = table.get(&giant) {
                        let cand = (lo + i * m).saturating_sub(j);
                        if cand >= lo && cand <= hi && self.mul(pt, cand) == PtFp::Inf {
                            found.push(cand);
                        }
                    }
                    giant = self.add(giant, step);
                }
                candidates = found;
            } else {
                candidates.retain(|&cand| self.mul(pt, cand) == PtFp::Inf);
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback exact Legendre sum if order remained ambiguous (rare non-cyclic small-exp case)
        if candidates.len() == 1 {
            candidates[0]
        } else {
            let mut cnt = 1i64 + self.p as i64;
            for x in 0..self.p {
                cnt += legendre(self.rhs(x), self.p) as i64;
            }
            cnt as u64
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PtFp2 {
    Inf,
    Aff(Fp2, Fp2),
}

#[derive(Clone, Copy, Debug)]
pub struct EcFp2 {
    pub p: u64,
    pub qnr: u64,
    pub a: u64,
    pub b: u64,
}

impl EcFp2 {
    pub fn new(p: u64, qnr: u64, a: u64, b: u64) -> Self {
        Self {
            p,
            qnr,
            a: a % p,
            b: b % p,
        }
    }

    pub fn from_fp_pt(pt: PtFp) -> PtFp2 {
        match pt {
            PtFp::Inf => PtFp2::Inf,
            PtFp::Aff(x, y) => PtFp2::Aff(Fp2::from_fp(x), Fp2::from_fp(y)),
        }
    }

    pub fn rhs(&self, x: Fp2) -> Fp2 {
        let x2 = x.sq(self.p, self.qnr);
        let x3 = x2.mul(x, self.p, self.qnr);
        let ax = Fp2 {
            c0: mul_mod(self.a, x.c0, self.p),
            c1: mul_mod(self.a, x.c1, self.p),
        };
        x3.add(ax, self.p).add(Fp2::from_fp(self.b), self.p)
    }

    pub fn is_on_curve(&self, pt: PtFp2) -> bool {
        match pt {
            PtFp2::Inf => true,
            PtFp2::Aff(x, y) => y.sq(self.p, self.qnr) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: PtFp2) -> PtFp2 {
        match pt {
            PtFp2::Inf => PtFp2::Inf,
            PtFp2::Aff(x, y) => PtFp2::Aff(x, y.neg(self.p)),
        }
    }

    pub fn add(&self, p1: PtFp2, p2: PtFp2) -> PtFp2 {
        match (p1, p2) {
            (PtFp2::Inf, q) | (q, PtFp2::Inf) => q,
            (PtFp2::Aff(x1, y1), PtFp2::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1.add(y2, self.p).is_zero() {
                        return PtFp2::Inf;
                    }
                    let x1_sq = x1.sq(self.p, self.qnr);
                    let three_x1_sq = Fp2 {
                        c0: mul_mod(3, x1_sq.c0, self.p),
                        c1: mul_mod(3, x1_sq.c1, self.p),
                    };
                    let num = three_x1_sq.add(Fp2::from_fp(self.a), self.p);
                    let den = y1.add(y1, self.p);
                    let inv = match den.inv(self.p, self.qnr) {
                        Some(v) => v,
                        None => return PtFp2::Inf,
                    };
                    let lam = num.mul(inv, self.p, self.qnr);
                    let x3 = lam
                        .sq(self.p, self.qnr)
                        .sub(x1, self.p)
                        .sub(x1, self.p);
                    let y3 = lam
                        .mul(x1.sub(x3, self.p), self.p, self.qnr)
                        .sub(y1, self.p);
                    PtFp2::Aff(x3, y3)
                } else {
                    let num = y2.sub(y1, self.p);
                    let den = x2.sub(x1, self.p);
                    let inv = match den.inv(self.p, self.qnr) {
                        Some(v) => v,
                        None => return PtFp2::Inf,
                    };
                    let lam = num.mul(inv, self.p, self.qnr);
                    let x3 = lam
                        .sq(self.p, self.qnr)
                        .sub(x1, self.p)
                        .sub(x2, self.p);
                    let y3 = lam
                        .mul(x1.sub(x3, self.p), self.p, self.qnr)
                        .sub(y1, self.p);
                    PtFp2::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_u128(&self, mut pt: PtFp2, mut k: u128) -> PtFp2 {
        let mut acc = PtFp2::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn mul_i64(&self, pt: PtFp2, k: i64) -> PtFp2 {
        if k >= 0 {
            self.mul_u128(pt, k as u128)
        } else {
            self.neg(self.mul_u128(pt, k.unsigned_abs() as u128))
        }
    }

    /// Frobenius endomorphism pi(x, y) = (x^p, y^p) on E(F_{p^2}).
    pub fn frob(&self, pt: PtFp2) -> PtFp2 {
        match pt {
            PtFp2::Inf => PtFp2::Inf,
            PtFp2::Aff(x, y) => PtFp2::Aff(x.frob(self.p), y.frob(self.p)),
        }
    }

    /// Distortion endomorphism iota(x, y) = (-x, i_0 * y) on E_0: y^2 = x^3 + x (p == 3 mod 4).
    pub fn iota_e0(&self, pt: PtFp2) -> PtFp2 {
        match pt {
            PtFp2::Inf => PtFp2::Inf,
            PtFp2::Aff(x, y) => PtFp2::Aff(
                x.neg(self.p),
                y.mul(Fp2::IMAG, self.p, self.qnr),
            ),
        }
    }

    /// Apply quaternion alpha = a + b*iota + c*pi + d*(iota o pi) to P on E_0(F_{p^2}).
    pub fn apply_quat_e0(&self, a: i64, b: i64, c: i64, d: i64, pt: PtFp2) -> PtFp2 {
        let ip = self.iota_e0(pt);
        let pip = self.frob(pt);
        let ipip = self.iota_e0(pip);
        let t0 = self.mul_i64(pt, a);
        let t1 = self.mul_i64(ip, b);
        let t2 = self.mul_i64(pip, c);
        let t3 = self.mul_i64(ipip, d);
        self.add(self.add(t0, t1), self.add(t2, t3))
    }

    /// Apply conjugate alpha_bar = a - b*iota - c*pi - d*(iota o pi) to P on E_0(F_{p^2}).
    pub fn apply_quat_conj_e0(&self, a: i64, b: i64, c: i64, d: i64, pt: PtFp2) -> PtFp2 {
        self.apply_quat_e0(a, -b, -c, -d, pt)
    }

    /// Sample a random point on E(F_{p^2}) \ E(F_p) (for non-trivial Frobenius/pairing support).
    pub fn random_point_ext(&self, rng: &mut SplitMix64) -> PtFp2 {
        loop {
            let x = Fp2 {
                c0: rng.gen_range(self.p),
                c1: 1 + rng.gen_range(self.p - 1),
            };
            let r = self.rhs(x);
            if let Some(y) = r.sqrt(self.p, self.qnr) {
                let yy = if rng.next_u64() & 1 == 0 {
                    y
                } else {
                    y.neg(self.p)
                };
                return PtFp2::Aff(x, yy);
            }
        }
    }
}

/// E_0: y^2 = x^3 + x over F_{p^3} for non-vacuous pi^2(P) == [-p]P != P verification.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PtFp3 {
    Inf,
    Aff(Fp3, Fp3),
}

#[derive(Clone, Copy, Debug)]
pub struct EcFp3E0 {
    pub p: u64,
    pub c: u64,
}

impl EcFp3E0 {
    pub fn new(p: u64, c: u64) -> Self {
        Self { p, c }
    }

    pub fn rhs(&self, x: Fp3) -> Fp3 {
        let x2 = x.sq(self.p, self.c);
        x2.mul(x, self.p, self.c).add(x, self.p)
    }

    pub fn neg(&self, pt: PtFp3) -> PtFp3 {
        match pt {
            PtFp3::Inf => PtFp3::Inf,
            PtFp3::Aff(x, y) => PtFp3::Aff(x, y.neg(self.p)),
        }
    }

    pub fn add(&self, p1: PtFp3, p2: PtFp3) -> PtFp3 {
        match (p1, p2) {
            (PtFp3::Inf, q) | (q, PtFp3::Inf) => q,
            (PtFp3::Aff(x1, y1), PtFp3::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1.add(y2, self.p).is_zero() {
                        return PtFp3::Inf;
                    }
                    let x1_sq = x1.sq(self.p, self.c);
                    let three_x1_sq = Fp3 {
                        c0: mul_mod(3, x1_sq.c0, self.p),
                        c1: mul_mod(3, x1_sq.c1, self.p),
                        c2: mul_mod(3, x1_sq.c2, self.p),
                    };
                    let num = three_x1_sq.add(Fp3::ONE, self.p);
                    let den = y1.add(y1, self.p);
                    let inv = match den.inv(self.p, self.c) {
                        Some(v) => v,
                        None => return PtFp3::Inf,
                    };
                    let lam = num.mul(inv, self.p, self.c);
                    let x3 = lam.sq(self.p, self.c).sub(x1, self.p).sub(x1, self.p);
                    let y3 = lam
                        .mul(x1.sub(x3, self.p), self.p, self.c)
                        .sub(y1, self.p);
                    PtFp3::Aff(x3, y3)
                } else {
                    let num = y2.sub(y1, self.p);
                    let den = x2.sub(x1, self.p);
                    let inv = match den.inv(self.p, self.c) {
                        Some(v) => v,
                        None => return PtFp3::Inf,
                    };
                    let lam = num.mul(inv, self.p, self.c);
                    let x3 = lam.sq(self.p, self.c).sub(x1, self.p).sub(x2, self.p);
                    let y3 = lam
                        .mul(x1.sub(x3, self.p), self.p, self.c)
                        .sub(y1, self.p);
                    PtFp3::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut pt: PtFp3, mut k: u64) -> PtFp3 {
        let mut acc = PtFp3::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn frob(&self, pt: PtFp3) -> PtFp3 {
        match pt {
            PtFp3::Inf => PtFp3::Inf,
            PtFp3::Aff(x, y) => PtFp3::Aff(x.pow(self.p, self.p, self.c), y.pow(self.p, self.p, self.c)),
        }
    }

    pub fn random_point_ext(&self, rng: &mut SplitMix64) -> PtFp3 {
        loop {
            let x = Fp3 {
                c0: rng.gen_range(self.p),
                c1: 1 + rng.gen_range(self.p - 1),
                c2: rng.gen_range(self.p),
            };
            let r = self.rhs(x);
            if let Some(y) = r.sqrt(self.p, self.c) {
                return PtFp3::Aff(x, y);
            }
        }
    }
}
