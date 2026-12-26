use crate::arith::{add_mod, inv_mod, legendre, mul_mod, neg_mod, pow_mod, sub_mod, SplitMix64};

/// Binomial extension field F_{p^k} = F_p[u] / (u^k - beta), for k in {2, 3, 4, 6}.
/// Assumes k | (p - 1) so u^p = c1 * u where c1 = beta^((p - 1) / k) in F_p^*.
#[derive(Clone, Copy, Debug)]
pub struct ExtField {
    pub p: u64,
    pub k: usize,
    pub beta: u64,
    pub frob_pows: [u64; 6],
    pub order_q: u128,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct FpExt {
    pub c: [u64; 6],
}

impl FpExt {
    pub fn zero() -> Self {
        Self { c: [0; 6] }
    }

    pub fn one() -> Self {
        Self {
            c: [1, 0, 0, 0, 0, 0],
        }
    }

    pub fn from_fp(v: u64, p: u64) -> Self {
        Self {
            c: [v % p, 0, 0, 0, 0, 0],
        }
    }

    pub fn is_zero(&self, k: usize) -> bool {
        self.c[..k].iter().all(|&x| x == 0)
    }

    pub fn is_one(&self, k: usize) -> bool {
        self.c[0] == 1 && self.c[1..k].iter().all(|&x| x == 0)
    }

    pub fn is_in_base_field(&self, k: usize) -> bool {
        self.c[1..k].iter().all(|&x| x == 0)
    }
}

pub fn find_irreducible_beta(p: u64, k: usize) -> u64 {
    assert!(matches!(k, 2 | 3 | 4 | 6));
    assert!((p - 1).is_multiple_of(k as u64));
    // Special convenient choice for k = 2, p == 3 mod 4: beta = p - 1 (i^2 = -1)
    if k == 2 && p % 4 == 3 {
        return p - 1;
    }
    for cand in 2..p {
        let ok = match k {
            2 | 4 => legendre(cand, p) == -1,
            3 => pow_mod(cand, (p - 1) / 3, p) != 1,
            6 => legendre(cand, p) == -1 && pow_mod(cand, (p - 1) / 3, p) != 1,
            _ => unreachable!(),
        };
        if ok {
            return cand;
        }
    }
    panic!("no irreducible binomial u^{k} - beta over F_{p}");
}

impl ExtField {
    pub fn new(p: u64, k: usize) -> Self {
        let beta = find_irreducible_beta(p, k);
        Self::with_beta(p, k, beta)
    }

    pub fn with_beta(p: u64, k: usize, beta: u64) -> Self {
        assert!(matches!(k, 2 | 3 | 4 | 6));
        assert!((p - 1).is_multiple_of(k as u64));
        let c1 = pow_mod(beta, (p - 1) / (k as u64), p);
        let mut frob_pows = [1u64; 6];
        for j in 1..k {
            frob_pows[j] = mul_mod(frob_pows[j - 1], c1, p);
        }
        let mut order_q = 1u128;
        for _ in 0..k {
            order_q *= p as u128;
        }
        Self {
            p,
            k,
            beta,
            frob_pows,
            order_q,
        }
    }

    #[inline]
    pub fn add(&self, a: FpExt, b: FpExt) -> FpExt {
        let mut out = [0u64; 6];
        for (i, slot) in out.iter_mut().enumerate().take(self.k) {
            *slot = add_mod(a.c[i], b.c[i], self.p);
        }
        FpExt { c: out }
    }

    #[inline]
    pub fn sub(&self, a: FpExt, b: FpExt) -> FpExt {
        let mut out = [0u64; 6];
        for (i, slot) in out.iter_mut().enumerate().take(self.k) {
            *slot = sub_mod(a.c[i], b.c[i], self.p);
        }
        FpExt { c: out }
    }

    #[inline]
    pub fn neg(&self, a: FpExt) -> FpExt {
        let mut out = [0u64; 6];
        for (i, slot) in out.iter_mut().enumerate().take(self.k) {
            *slot = neg_mod(a.c[i], self.p);
        }
        FpExt { c: out }
    }

    #[inline]
    pub fn scale_fp(&self, a: FpExt, s: u64) -> FpExt {
        let mut out = [0u64; 6];
        for (i, slot) in out.iter_mut().enumerate().take(self.k) {
            *slot = mul_mod(a.c[i], s, self.p);
        }
        FpExt { c: out }
    }

    #[inline]
    pub fn mul(&self, a: FpExt, b: FpExt) -> FpExt {
        let mut acc = [0u128; 6];
        let p = self.p as u128;
        let beta = self.beta as u128;
        for i in 0..self.k {
            let ai = a.c[i] as u128;
            if ai == 0 {
                continue;
            }
            for j in 0..self.k {
                let bj = b.c[j] as u128;
                if bj == 0 {
                    continue;
                }
                let prod = (ai * bj) % p;
                if i + j < self.k {
                    acc[i + j] += prod;
                } else {
                    acc[i + j - self.k] += (prod * beta) % p;
                }
            }
        }
        let mut out = [0u64; 6];
        for i in 0..self.k {
            out[i] = (acc[i] % p) as u64;
        }
        FpExt { c: out }
    }

    #[inline]
    pub fn sq(&self, a: FpExt) -> FpExt {
        self.mul(a, a)
    }

    /// Frobenius endomorphism a -> a^p in F_{p^k}.
    #[inline]
    pub fn frob(&self, a: FpExt) -> FpExt {
        let mut out = [0u64; 6];
        for (i, slot) in out.iter_mut().enumerate().take(self.k) {
            *slot = mul_mod(a.c[i], self.frob_pows[i], self.p);
        }
        FpExt { c: out }
    }

    /// Exact multiplicative inverse via extended Euclidean algorithm in F_p[u] / (u^k - beta).
    pub fn inv(&self, a: FpExt) -> Option<FpExt> {
        if a.is_zero(self.k) {
            return None;
        }
        if a.is_in_base_field(self.k) {
            return inv_mod(a.c[0], self.p).map(|v| FpExt::from_fp(v, self.p));
        }
        let p = self.p;
        // Polynomials represented as Vec<u64> trimmed of trailing zeros
        let trim = |v: &mut Vec<u64>| {
            while v.last() == Some(&0) {
                v.pop();
            }
        };
        let mut r0 = vec![0u64; self.k + 1];
        r0[0] = neg_mod(self.beta, p);
        r0[self.k] = 1;
        let mut r1: Vec<u64> = a.c[..self.k].to_vec();
        trim(&mut r1);

        let mut t0: Vec<u64> = Vec::new();
        let mut t1: Vec<u64> = vec![1u64];

        while !r1.is_empty() {
            // Divide r0 by r1 -> (q, rem)
            let mut rem = r0.clone();
            let d1 = r1.len() - 1;
            let lc1_inv = inv_mod(r1[d1], p)?;
            let mut q = if rem.len() >= r1.len() {
                vec![0u64; rem.len() - r1.len() + 1]
            } else {
                Vec::new()
            };
            while rem.len() >= r1.len() {
                let shift = rem.len() - r1.len();
                let coef = mul_mod(*rem.last().unwrap(), lc1_inv, p);
                q[shift] = coef;
                for i in 0..r1.len() {
                    let sub = mul_mod(coef, r1[i], p);
                    rem[shift + i] = sub_mod(rem[shift + i], sub, p);
                }
                trim(&mut rem);
            }
            // t_next = t0 - q * t1
            let mut prod = vec![0u64; q.len() + t1.len()];
            for i in 0..q.len() {
                for j in 0..t1.len() {
                    prod[i + j] = add_mod(prod[i + j], mul_mod(q[i], t1[j], p), p);
                }
            }
            trim(&mut prod);
            let mlen = t0.len().max(prod.len());
            let mut t_next = vec![0u64; mlen];
            for i in 0..mlen {
                let v0 = if i < t0.len() { t0[i] } else { 0 };
                let vp = if i < prod.len() { prod[i] } else { 0 };
                t_next[i] = sub_mod(v0, vp, p);
            }
            trim(&mut t_next);

            r0 = r1;
            r1 = rem;
            t0 = t1;
            t1 = t_next;
        }
        if r0.len() != 1 {
            return None;
        }
        let scale = inv_mod(r0[0], p)?;
        let mut out = [0u64; 6];
        for (i, &coef) in t0.iter().enumerate() {
            if i < self.k {
                out[i] = mul_mod(coef, scale, p);
            }
        }
        Some(FpExt { c: out })
    }

    pub fn pow_u128(&self, mut base: FpExt, mut exp: u128) -> FpExt {
        let mut res = FpExt::one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        res
    }

    pub fn random_elem(&self, rng: &mut SplitMix64) -> FpExt {
        let mut c = [0u64; 6];
        for ci in c.iter_mut().take(self.k) {
            *ci = rng.gen_range(self.p);
        }
        FpExt { c }
    }

    pub fn sqrt(&self, a: FpExt, rng: &mut SplitMix64) -> Option<FpExt> {
        if a.is_zero(self.k) {
            return Some(FpExt::zero());
        }
        let half = (self.order_q - 1) / 2;
        if !self.pow_u128(a, half).is_one(self.k) {
            return None;
        }
        // Write order_q - 1 = 2^s * q_odd
        let mut q_odd = self.order_q - 1;
        let mut s = 0u32;
        while q_odd.is_multiple_of(2) {
            q_odd >>= 1;
            s += 1;
        }
        if s == 1 {
            return Some(self.pow_u128(a, (self.order_q + 1) / 4));
        }
        // Find non-square z
        let z = loop {
            let cand = self.random_elem(rng);
            if cand.is_zero(self.k) {
                continue;
            }
            let leg = self.pow_u128(cand, half);
            if !leg.is_one(self.k) {
                break cand;
            }
        };
        let mut m = s;
        let mut c = self.pow_u128(z, q_odd);
        let mut t = self.pow_u128(a, q_odd);
        let mut r = self.pow_u128(a, q_odd.div_ceil(2));
        while !t.is_one(self.k) {
            let mut i = 1u32;
            let mut tt = self.sq(t);
            while !tt.is_one(self.k) {
                tt = self.sq(tt);
                i += 1;
            }
            let exp_b = 1u128 << (m - i - 1);
            let b = self.pow_u128(c, exp_b);
            m = i;
            c = self.sq(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }
}
