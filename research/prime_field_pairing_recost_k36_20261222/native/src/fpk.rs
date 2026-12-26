#![forbid(unsafe_code)]

//! Extension-field arithmetic over F_{p^k} = F_p[x] / (x^k - c), k <= 6.

use crate::fp::{fp_add, fp_inv, fp_mul, fp_neg, fp_sub, OpCounter};

pub const MAX_K: usize = 6;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FpkParams {
    pub p: u64,
    pub k: usize,
    pub c: u64, // irreducible modulus is x^k - c
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fpk {
    pub c: [u64; MAX_K],
}

impl Fpk {
    pub fn zero() -> Self {
        Self { c: [0; MAX_K] }
    }

    pub fn one() -> Self {
        let mut c = [0; MAX_K];
        c[0] = 1;
        Self { c }
    }

    pub fn from_fp(v: u64, p: u64) -> Self {
        let mut c = [0; MAX_K];
        c[0] = v % p;
        Self { c }
    }

    pub fn is_zero(&self, k: usize) -> bool {
        self.c[..k].iter().all(|&x| x == 0)
    }

    pub fn is_one(&self, k: usize) -> bool {
        self.c[0] == 1 && self.c[1..k].iter().all(|&x| x == 0)
    }

    pub fn add(&self, other: &Self, params: &FpkParams, ops: &mut OpCounter) -> Self {
        let mut out = [0u64; MAX_K];
        for (i, dst) in out.iter_mut().enumerate().take(params.k) {
            *dst = fp_add(self.c[i], other.c[i], params.p, ops);
        }
        Self { c: out }
    }

    pub fn sub(&self, other: &Self, params: &FpkParams, ops: &mut OpCounter) -> Self {
        let mut out = [0u64; MAX_K];
        for (i, dst) in out.iter_mut().enumerate().take(params.k) {
            *dst = fp_sub(self.c[i], other.c[i], params.p, ops);
        }
        Self { c: out }
    }

    #[allow(dead_code)]
    pub fn neg(&self, params: &FpkParams) -> Self {
        let mut out = [0u64; MAX_K];
        for (i, dst) in out.iter_mut().enumerate().take(params.k) {
            *dst = fp_neg(self.c[i], params.p);
        }
        Self { c: out }
    }

    pub fn mul(&self, other: &Self, params: &FpkParams, ops: &mut OpCounter) -> Self {
        let k = params.k;
        let p = params.p;
        let mut prod = [0u64; 2 * MAX_K];
        for i in 0..k {
            if self.c[i] == 0 {
                continue;
            }
            for j in 0..k {
                if other.c[j] == 0 {
                    continue;
                }
                let t = fp_mul(self.c[i], other.c[j], p, ops);
                prod[i + j] = fp_add(prod[i + j], t, p, ops);
            }
        }
        for i in (k..(2 * k - 1)).rev() {
            if prod[i] != 0 {
                let t = fp_mul(prod[i], params.c, p, ops);
                prod[i - k] = fp_add(prod[i - k], t, p, ops);
                prod[i] = 0;
            }
        }
        let mut out = [0u64; MAX_K];
        out[..k].copy_from_slice(&prod[..k]);
        Self { c: out }
    }

    pub fn sqr(&self, params: &FpkParams, ops: &mut OpCounter) -> Self {
        self.mul(self, params, ops)
    }

    pub fn pow_u64(&self, mut exp: u64, params: &FpkParams, ops: &mut OpCounter) -> Self {
        let mut res = Self::one();
        let mut base = *self;
        while exp > 0 {
            if (exp & 1) == 1 {
                res = res.mul(&base, params, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.sqr(params, ops);
            }
        }
        res
    }

    #[allow(dead_code)]
    pub fn pow_u128(&self, mut exp: u128, params: &FpkParams, ops: &mut OpCounter) -> Self {
        let mut res = Self::one();
        let mut base = *self;
        while exp > 0 {
            if (exp & 1) == 1 {
                res = res.mul(&base, params, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.sqr(params, ops);
            }
        }
        res
    }

    /// Multiplicative inverse in F_p[x]/(x^k - c) via extended polynomial Euclidean algorithm.
    pub fn inv(&self, params: &FpkParams, ops: &mut OpCounter) -> Self {
        let k = params.k;
        let p = params.p;
        assert!(!self.is_zero(k), "attempted Fpk inversion of 0");
        let mut r0 = vec![0u64; k + 1];
        r0[0] = fp_neg(params.c % p, p);
        r0[k] = 1;
        let mut r1 = self.c[..k].to_vec();
        poly_trim(&mut r1);

        let mut t0 = vec![0u64];
        let mut t1 = vec![1u64];

        while !r1.is_empty() {
            let (q, rem) = poly_div_rem(&r0, &r1, p, ops);
            let q_t1 = poly_mul_vec(&q, &t1, p, ops);
            let t2 = poly_sub_vec(&t0, &q_t1, p, ops);
            r0 = r1;
            r1 = rem;
            t0 = t1;
            t1 = t2;
        }
        assert_eq!(r0.len(), 1, "modulus x^k - c is not irreducible mod p");
        let inv_lead = fp_inv(r0[0], p, ops);
        let mut out = [0u64; MAX_K];
        for (i, &val) in t0.iter().enumerate() {
            if i < k {
                out[i] = fp_mul(val, inv_lead, p, ops);
            }
        }
        Self { c: out }
    }
}

fn poly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

fn poly_sub_vec(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out[i] = fp_sub(av, bv, p, ops);
    }
    poly_trim(&mut out);
    out
}

fn poly_mul_vec(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            let t = fp_mul(ai, bj, p, ops);
            out[i + j] = fp_add(out[i + j], t, p, ops);
        }
    }
    poly_trim(&mut out);
    out
}

fn poly_div_rem(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounter) -> (Vec<u64>, Vec<u64>) {
    let mut rem = a.to_vec();
    poly_trim(&mut rem);
    let b_len = b.len();
    if rem.len() < b_len {
        return (Vec::new(), rem);
    }
    let inv_lead = fp_inv(b[b_len - 1], p, ops);
    let mut q = vec![0u64; rem.len() - b_len + 1];
    while rem.len() >= b_len {
        let shift = rem.len() - b_len;
        let coef = fp_mul(rem[rem.len() - 1], inv_lead, p, ops);
        q[shift] = coef;
        for (i, &bi) in b.iter().enumerate() {
            if bi != 0 {
                let t = fp_mul(coef, bi, p, ops);
                rem[shift + i] = fp_sub(rem[shift + i], t, p, ops);
            }
        }
        poly_trim(&mut rem);
    }
    poly_trim(&mut q);
    (q, rem)
}
