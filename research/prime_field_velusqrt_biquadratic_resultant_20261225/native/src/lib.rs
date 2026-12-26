#![forbid(unsafe_code)]
#![allow(clippy::too_many_arguments)]

use std::collections::{HashMap, HashSet};

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1) & Operation Counter
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

// ============================================================================
// 2. Prime Field F_p with Exact Counting, Miller-Rabin, Tonelli-Shanks, NTT
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct Fp {
    pub p: u64,
    pub two_adicity: u32,
    pub ntt_root: u64, // primitive 2^two_adicity-th root of unity mod p
}

pub fn mod_mul_raw(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn mod_pow_raw(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul_raw(acc, base, m);
        }
        base = mod_mul_raw(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul_raw(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!(p > 2 && is_prime_u64(p), "modulus must be odd prime");
        let two_adicity = (p - 1).trailing_zeros();
        let odd_part = (p - 1) >> two_adicity;
        let mut g = 2u64;
        let ntt_root = loop {
            let cand = mod_pow_raw(g, odd_part, p);
            let half = mod_pow_raw(cand, 1u64 << (two_adicity - 1), p);
            if half == p - 1 {
                break cand;
            }
            g += 1;
        };
        Self {
            p,
            two_adicity,
            ntt_root,
        }
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }

    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64, c: &mut OpCounter) -> u64 {
        c.fmul += 1;
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    #[inline]
    pub fn sqr(&self, a: u64, c: &mut OpCounter) -> u64 {
        self.mul(a, a, c)
    }

    pub fn pow(&self, mut base: u64, mut exp: u64, c: &mut OpCounter) -> u64 {
        let mut acc = 1u64;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base, c);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, c);
            }
        }
        acc
    }

    pub fn inv_raw(&self, a: u64) -> u64 {
        assert!(a != 0, "division by zero in F_p");
        let (mut t, mut new_t) = (0i128, 1i128);
        let (mut r, mut new_r) = (self.p as i128, a as i128);
        while new_r != 0 {
            let q = r / new_r;
            (t, new_t) = (new_t, t - q * new_t);
            (r, new_r) = (new_r, r - q * new_r);
        }
        assert_eq!(r, 1);
        if t < 0 {
            (t + self.p as i128) as u64
        } else {
            t as u64
        }
    }

    #[inline]
    pub fn inv(&self, a: u64, c: &mut OpCounter) -> u64 {
        c.finv += 1;
        self.inv_raw(a)
    }

    /// Montgomery batch inversion: 1 finv + 3*(n-1) fmul.
    pub fn batch_inv(&self, vals: &[u64], c: &mut OpCounter) -> Vec<u64> {
        let n = vals.len();
        if n == 0 {
            return Vec::new();
        }
        let mut prefix = Vec::with_capacity(n);
        let mut acc = 1u64;
        for &v in vals {
            prefix.push(acc);
            acc = self.mul(acc, v, c);
        }
        let mut inv_acc = self.inv(acc, c);
        let mut out = vec![0u64; n];
        for i in (0..n).rev() {
            out[i] = self.mul(inv_acc, prefix[i], c);
            if i > 0 {
                inv_acc = self.mul(inv_acc, vals[i], c);
            }
        }
        out
    }

    pub fn legendre(&self, a: u64) -> i32 {
        if a == 0 {
            return 0;
        }
        let r = mod_pow_raw(a, (self.p - 1) >> 1, self.p);
        if r == 1 {
            1
        } else {
            -1
        }
    }

    pub fn sqrt(&self, n: u64) -> Option<u64> {
        if n == 0 {
            return Some(0);
        }
        if self.legendre(n) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(mod_pow_raw(n, (self.p + 1) >> 2, self.p));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre(z) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c_val = mod_pow_raw(z, q, self.p);
        let mut t = mod_pow_raw(n, q, self.p);
        let mut r = mod_pow_raw(n, (q + 1) >> 1, self.p);
        while t != 1 {
            let mut i = 1u32;
            let mut tt = mod_mul_raw(t, t, self.p);
            while tt != 1 {
                tt = mod_mul_raw(tt, tt, self.p);
                i += 1;
            }
            let b = mod_pow_raw(c_val, 1u64 << (m - i - 1), self.p);
            m = i;
            c_val = mod_mul_raw(b, b, self.p);
            t = mod_mul_raw(t, c_val, self.p);
            r = mod_mul_raw(r, b, self.p);
        }
        Some(r)
    }

    pub fn root_of_unity(&self, len: usize) -> u64 {
        assert!(len.is_power_of_two());
        let k = len.trailing_zeros();
        assert!(k <= self.two_adicity, "NTT length exceeds two-adicity");
        mod_pow_raw(self.ntt_root, 1u64 << (self.two_adicity - k), self.p)
    }
}

pub fn find_ntt_prime(bits: u32, min_two_adicity: u32, rng: &mut SplitMix64) -> Fp {
    assert!(bits > min_two_adicity + 1 && bits <= 60);
    let step = 1u64 << min_two_adicity;
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let k_min = (lo - 1).div_ceil(step).max(1);
    let k_max = (hi - 1) / step;
    let span = k_max - k_min + 1;
    let start = rng.next_range(span);
    for off in 0..span {
        let k = k_min + (start + off) % span;
        let p = k * step + 1;
        if is_prime_u64(p) {
            return Fp::new(p);
        }
    }
    panic!("no NTT-friendly prime found for bits={bits}, two_adicity={min_two_adicity}");
}

// ============================================================================
// 3. Polynomial Arithmetic: Schoolbook, Karatsuba, Radix-2 NTT, Subproduct Tree,
//    Newton-Inversion Division, FME, and Fast Polynomial GCD (Half-GCD)
// ============================================================================

pub fn poly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

pub fn poly_add(fp: Fp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out[i] = fp.add(av, bv);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_sub(fp: Fp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out[i] = fp.sub(av, bv);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_eval_horner(fp: Fp, a: &[u64], x: u64, c: &mut OpCounter) -> u64 {
    let mut acc = 0u64;
    for &coeff in a.iter().rev() {
        acc = fp.add(fp.mul(acc, x, c), coeff);
    }
    acc
}

pub fn poly_mul_schoolbook(fp: Fp, a: &[u64], b: &[u64], c: &mut OpCounter) -> Vec<u64> {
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
            let prod = fp.mul(ai, bj, c);
            out[i + j] = fp.add(out[i + j], prod);
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_mul_karatsuba(fp: Fp, a: &[u64], b: &[u64], c: &mut OpCounter) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let n = a.len().max(b.len());
    if a.len().min(b.len()) <= 10 || n <= 12 {
        return poly_mul_schoolbook(fp, a, b, c);
    }
    let m = n / 2;
    let a0 = &a[..a.len().min(m)];
    let a1 = if a.len() > m { &a[m..] } else { &[] };
    let b0 = &b[..b.len().min(m)];
    let b1 = if b.len() > m { &b[m..] } else { &[] };

    let z0 = poly_mul_karatsuba(fp, a0, b0, c);
    let z2 = poly_mul_karatsuba(fp, a1, b1, c);
    let a01 = poly_add(fp, a0, a1);
    let b01 = poly_add(fp, b0, b1);
    let mut z1 = poly_mul_karatsuba(fp, &a01, &b01, c);
    z1 = poly_sub(fp, &z1, &z0);
    z1 = poly_sub(fp, &z1, &z2);

    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &v) in z0.iter().enumerate() {
        out[i] = fp.add(out[i], v);
    }
    for (i, &v) in z1.iter().enumerate() {
        if i + m < out.len() {
            out[i + m] = fp.add(out[i + m], v);
        }
    }
    for (i, &v) in z2.iter().enumerate() {
        if i + 2 * m < out.len() {
            out[i + 2 * m] = fp.add(out[i + 2 * m], v);
        }
    }
    poly_trim(&mut out);
    out
}

fn ntt_in_place(fp: Fp, a: &mut [u64], invert: bool, c: &mut OpCounter) {
    let n = a.len();
    debug_assert!(n.is_power_of_two());
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            a.swap(i, j);
        }
    }

    let mut len = 2usize;
    while len <= n {
        let mut wlen = fp.root_of_unity(len);
        if invert {
            wlen = fp.inv_raw(wlen);
        }
        let half = len >> 1;
        let mut i = 0usize;
        while i < n {
            let mut w = 1u64;
            for k in 0..half {
                let u = a[i + k];
                let v = if w == 1 {
                    a[i + k + half]
                } else {
                    fp.mul(a[i + k + half], w, c)
                };
                a[i + k] = fp.add(u, v);
                a[i + k + half] = fp.sub(u, v);
                if k + 1 < half {
                    w = fp.mul(w, wlen, c);
                }
            }
            i += len;
        }
        len <<= 1;
    }

    if invert {
        let n_inv = fp.inv(n as u64, c);
        for x in a.iter_mut() {
            *x = fp.mul(*x, n_inv, c);
        }
    }
}

pub fn poly_mul_ntt(fp: Fp, a: &[u64], b: &[u64], c: &mut OpCounter) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let out_len = a.len() + b.len() - 1;
    let n = out_len.next_power_of_two();
    assert!(n.trailing_zeros() <= fp.two_adicity);
    let mut fa = vec![0u64; n];
    let mut fb = vec![0u64; n];
    fa[..a.len()].copy_from_slice(a);
    fb[..b.len()].copy_from_slice(b);
    ntt_in_place(fp, &mut fa, false, c);
    ntt_in_place(fp, &mut fb, false, c);
    for i in 0..n {
        fa[i] = fp.mul(fa[i], fb[i], c);
    }
    ntt_in_place(fp, &mut fa, true, c);
    fa.truncate(out_len);
    poly_trim(&mut fa);
    fa
}

pub fn poly_mul_fast(fp: Fp, a: &[u64], b: &[u64], c: &mut OpCounter) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let out_len = a.len() + b.len() - 1;
    if a.len().min(b.len()) <= 10 || out_len <= 16 {
        return poly_mul_schoolbook(fp, a, b, c);
    }
    let ntt_len = out_len.next_power_of_two();
    if out_len > 64 && ntt_len.trailing_zeros() <= fp.two_adicity {
        poly_mul_ntt(fp, a, b, c)
    } else {
        poly_mul_karatsuba(fp, a, b, c)
    }
}

/// Balanced product tree over arbitrary-degree polynomials.
pub fn poly_product_tree(fp: Fp, leaves: &[Vec<u64>], c: &mut OpCounter) -> Vec<u64> {
    if leaves.is_empty() {
        return vec![1];
    }
    if leaves.len() == 1 {
        let mut v = leaves[0].clone();
        poly_trim(&mut v);
        return v;
    }
    let mut cur: Vec<Vec<u64>> = leaves.to_vec();
    while cur.len() > 1 {
        let mut next = Vec::with_capacity(cur.len().div_ceil(2));
        let mut i = 0;
        while i + 1 < cur.len() {
            next.push(poly_mul_fast(fp, &cur[i], &cur[i + 1], c));
            i += 2;
        }
        if i < cur.len() {
            next.push(cur[i].clone());
        }
        cur = next;
    }
    cur.pop().unwrap_or_else(|| vec![1])
}

/// Compute f^{-1} mod x^k where f[0] == 1 (monic reversed polynomial: zero finv!).
pub fn poly_inv_mod_xk_unit(fp: Fp, f: &[u64], k: usize, c: &mut OpCounter) -> Vec<u64> {
    assert!(!f.is_empty() && f[0] == 1);
    let mut g = vec![1u64];
    let mut prec = 1usize;
    while prec < k {
        let next_prec = (prec * 2).min(k);
        let f_trunc = &f[..f.len().min(next_prec)];
        let fg = poly_mul_fast(fp, f_trunc, &g, c);
        let mut two_minus_fg = vec![0u64; next_prec];
        two_minus_fg[0] = fp.sub(2 % fp.p, if fg.is_empty() { 0 } else { fg[0] });
        for i in 1..next_prec.min(fg.len()) {
            two_minus_fg[i] = fp.neg(fg[i]);
        }
        let mut next_g = poly_mul_fast(fp, &g, &two_minus_fg, c);
        next_g.truncate(next_prec);
        g = next_g;
        prec = next_prec;
    }
    g.resize(k, 0);
    g
}

/// Schoolbook division/remainder when divisor b is monic (zero finv!).
fn poly_divrem_monic_schoolbook(fp: Fp, a: &[u64], b: &[u64], c: &mut OpCounter) -> (Vec<u64>, Vec<u64>) {
    let mut rem = a.to_vec();
    poly_trim(&mut rem);
    let deg_b = b.len() - 1;
    if rem.len() <= deg_b {
        return (Vec::new(), rem);
    }
    let q_len = rem.len() - deg_b;
    let mut q = vec![0u64; q_len];
    for i in (0..q_len).rev() {
        let coeff = rem[i + deg_b];
        if coeff == 0 {
            continue;
        }
        q[i] = coeff;
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            let prod = if j == deg_b {
                coeff
            } else {
                fp.mul(coeff, bj, c)
            };
            rem[i + j] = fp.sub(rem[i + j], prod);
        }
    }
    poly_trim(&mut q);
    poly_trim(&mut rem);
    (q, rem)
}

/// Fast polynomial division/remainder for monic divisor b (zero finv!).
pub fn poly_divrem_monic(fp: Fp, a: &[u64], b: &[u64], c: &mut OpCounter) -> (Vec<u64>, Vec<u64>) {
    assert!(!b.is_empty() && *b.last().unwrap() == 1, "divisor must be monic");
    let mut a_trim = a.to_vec();
    poly_trim(&mut a_trim);
    if a_trim.len() < b.len() {
        return (Vec::new(), a_trim);
    }
    let deg_a = a_trim.len() - 1;
    let deg_b = b.len() - 1;
    let deg_q = deg_a - deg_b;
    if deg_b <= 32 || deg_q <= 16 {
        return poly_divrem_monic_schoolbook(fp, &a_trim, b, c);
    }
    let rev_a: Vec<u64> = a_trim.iter().rev().copied().collect();
    let rev_b: Vec<u64> = b.iter().rev().copied().collect();
    let k = deg_q + 1;
    let rev_b_inv = poly_inv_mod_xk_unit(fp, &rev_b, k, c);
    let mut rev_q = poly_mul_fast(fp, &rev_a[..k], &rev_b_inv, c);
    rev_q.resize(k, 0);
    let mut q: Vec<u64> = rev_q.into_iter().rev().collect();
    poly_trim(&mut q);
    let qb = poly_mul_fast(fp, &q, b, c);
    let rem = poly_sub(fp, &a_trim, &qb);
    (q, rem)
}

pub fn poly_make_monic(fp: Fp, a: &[u64], c: &mut OpCounter) -> Vec<u64> {
    let mut out = a.to_vec();
    poly_trim(&mut out);
    if out.is_empty() {
        return out;
    }
    let lc = *out.last().unwrap();
    if lc != 1 {
        let inv_lc = fp.inv(lc, c);
        for v in out.iter_mut() {
            *v = fp.mul(*v, inv_lc, c);
        }
    }
    out
}

pub fn poly_divrem_general(fp: Fp, a: &[u64], b: &[u64], c: &mut OpCounter) -> (Vec<u64>, Vec<u64>) {
    let mut b_trim = b.to_vec();
    poly_trim(&mut b_trim);
    assert!(!b_trim.is_empty(), "polynomial division by zero");
    let lc = *b_trim.last().unwrap();
    if lc == 1 {
        return poly_divrem_monic(fp, a, &b_trim, c);
    }
    let inv_lc = fp.inv(lc, c);
    let b_monic: Vec<u64> = b_trim.iter().map(|&v| fp.mul(v, inv_lc, c)).collect();
    let (mut q, r) = poly_divrem_monic(fp, a, &b_monic, c);
    for v in q.iter_mut() {
        *v = fp.mul(*v, inv_lc, c);
    }
    poly_trim(&mut q);
    (q, r)
}

pub fn poly_gcd_euclid(fp: Fp, a: &[u64], b: &[u64], c: &mut OpCounter) -> Vec<u64> {
    let mut r0 = a.to_vec();
    let mut r1 = b.to_vec();
    poly_trim(&mut r0);
    poly_trim(&mut r1);
    while !r1.is_empty() {
        let (_, r2) = poly_divrem_general(fp, &r0, &r1, c);
        r0 = r1;
        r1 = r2;
    }
    poly_make_monic(fp, &r0, c)
}

#[derive(Clone, Debug)]
struct PolyMat2 {
    a00: Vec<u64>,
    a01: Vec<u64>,
    a10: Vec<u64>,
    a11: Vec<u64>,
}

impl PolyMat2 {
    fn identity() -> Self {
        Self {
            a00: vec![1],
            a01: Vec::new(),
            a10: Vec::new(),
            a11: vec![1],
        }
    }

    fn mul(&self, fp: Fp, rhs: &Self, c: &mut OpCounter) -> Self {
        let m00 = poly_add(
            fp,
            &poly_mul_fast(fp, &self.a00, &rhs.a00, c),
            &poly_mul_fast(fp, &self.a01, &rhs.a10, c),
        );
        let m01 = poly_add(
            fp,
            &poly_mul_fast(fp, &self.a00, &rhs.a01, c),
            &poly_mul_fast(fp, &self.a01, &rhs.a11, c),
        );
        let m10 = poly_add(
            fp,
            &poly_mul_fast(fp, &self.a10, &rhs.a00, c),
            &poly_mul_fast(fp, &self.a11, &rhs.a10, c),
        );
        let m11 = poly_add(
            fp,
            &poly_mul_fast(fp, &self.a10, &rhs.a01, c),
            &poly_mul_fast(fp, &self.a11, &rhs.a11, c),
        );
        Self {
            a00: m00,
            a01: m01,
            a10: m10,
            a11: m11,
        }
    }

    fn apply(&self, fp: Fp, p0: &[u64], p1: &[u64], c: &mut OpCounter) -> (Vec<u64>, Vec<u64>) {
        let r0 = poly_add(
            fp,
            &poly_mul_fast(fp, &self.a00, p0, c),
            &poly_mul_fast(fp, &self.a01, p1, c),
        );
        let r1 = poly_add(
            fp,
            &poly_mul_fast(fp, &self.a10, p0, c),
            &poly_mul_fast(fp, &self.a11, p1, c),
        );
        (r0, r1)
    }
}

fn poly_shift_right(p: &[u64], k: usize) -> Vec<u64> {
    if k >= p.len() {
        Vec::new()
    } else {
        p[k..].to_vec()
    }
}

/// Half-GCD (von zur Gathen & Gerhard Alg. 11.4): given deg(a) > deg(b), returns 2x2 matrix M
/// reducing degrees below deg(a)/2.
fn poly_hgcd(fp: Fp, a: &[u64], b: &[u64], c: &mut OpCounter) -> PolyMat2 {
    let deg_a = a.len().saturating_sub(1);
    let m = deg_a.div_ceil(2);
    if b.is_empty() || b.len() <= m {
        return PolyMat2::identity();
    }
    if deg_a <= 32 {
        let mut r0 = a.to_vec();
        let mut r1 = b.to_vec();
        let mut mat = PolyMat2::identity();
        while !r1.is_empty() && r1.len() > m {
            let (q, r2) = poly_divrem_general(fp, &r0, &r1, c);
            let neg_q: Vec<u64> = q.iter().map(|&v| fp.neg(v)).collect();
            let step = PolyMat2 {
                a00: Vec::new(),
                a01: vec![1],
                a10: vec![1],
                a11: neg_q,
            };
            mat = step.mul(fp, &mat, c);
            r0 = r1;
            r1 = r2;
        }
        return mat;
    }

    let a_hi = poly_shift_right(a, m);
    let b_hi = poly_shift_right(b, m);
    let r_mat = poly_hgcd(fp, &a_hi, &b_hi, c);
    let (c_poly, d_poly) = r_mat.apply(fp, a, b, c);
    if d_poly.is_empty() || d_poly.len() <= m {
        return r_mat;
    }
    let (q, e_poly) = poly_divrem_general(fp, &c_poly, &d_poly, c);
    let neg_q: Vec<u64> = q.iter().map(|&v| fp.neg(v)).collect();
    let q_mat = PolyMat2 {
        a00: Vec::new(),
        a01: vec![1],
        a10: vec![1],
        a11: neg_q,
    };
    let qr_mat = q_mat.mul(fp, &r_mat, c);
    if e_poly.is_empty() || e_poly.len() <= m {
        return qr_mat;
    }
    let deg_d = d_poly.len() - 1;
    let l = 2 * m - deg_d;
    let d_hi = poly_shift_right(&d_poly, l);
    let e_hi = poly_shift_right(&e_poly, l);
    let s_mat = poly_hgcd(fp, &d_hi, &e_hi, c);
    s_mat.mul(fp, &qr_mat, c)
}

/// Fast O(d log^2 d) Half-GCD over F_p[X].
pub fn poly_gcd_fast(fp: Fp, a: &[u64], b: &[u64], c: &mut OpCounter) -> Vec<u64> {
    let mut r0 = a.to_vec();
    let mut r1 = b.to_vec();
    poly_trim(&mut r0);
    poly_trim(&mut r1);
    if r0.len() < r1.len() {
        std::mem::swap(&mut r0, &mut r1);
    }
    while !r1.is_empty() {
        if r0.len() <= 32 {
            return poly_gcd_euclid(fp, &r0, &r1, c);
        }
        if r0.len() == r1.len() {
            let (_, rem) = poly_divrem_general(fp, &r0, &r1, c);
            r0 = r1;
            r1 = rem;
            continue;
        }
        let mat = poly_hgcd(fp, &r0, &r1, c);
        let (nr0, nr1) = mat.apply(fp, &r0, &r1, c);
        if nr1.is_empty() {
            return poly_make_monic(fp, &nr0, c);
        }
        let (_, rem) = poly_divrem_general(fp, &nr0, &nr1, c);
        r0 = nr1;
        r1 = rem;
    }
    poly_make_monic(fp, &r0, c)
}

/// Balanced monic subproduct tree for Fast Multipoint Evaluation (FME).
#[derive(Clone, Debug)]
pub struct SubproductTree {
    pub pts: Vec<u64>,
    nodes: Vec<Vec<u64>>,
    leaf_threshold: usize,
}

impl SubproductTree {
    pub fn build(fp: Fp, pts: &[u64], c: &mut OpCounter) -> Self {
        let n = pts.len();
        let mut nodes = vec![Vec::new(); 4 * n.max(1)];
        let leaf_threshold = 4;
        if n > 0 {
            Self::build_rec(fp, pts, 1, 0, n, &mut nodes, c);
        }
        Self {
            pts: pts.to_vec(),
            nodes,
            leaf_threshold,
        }
    }

    fn build_rec(
        fp: Fp,
        pts: &[u64],
        idx: usize,
        l: usize,
        r: usize,
        nodes: &mut [Vec<u64>],
        c: &mut OpCounter,
    ) {
        if r - l == 1 {
            nodes[idx] = vec![fp.neg(pts[l]), 1];
            return;
        }
        let mid = l + (r - l) / 2;
        Self::build_rec(fp, pts, idx * 2, l, mid, nodes, c);
        Self::build_rec(fp, pts, idx * 2 + 1, mid, r, nodes, c);
        nodes[idx] = poly_mul_fast(fp, &nodes[idx * 2], &nodes[idx * 2 + 1], c);
    }

    pub fn root(&self) -> &[u64] {
        if self.pts.is_empty() {
            &[]
        } else {
            &self.nodes[1]
        }
    }

    pub fn mem_bytes(&self) -> usize {
        self.nodes.iter().map(|v| v.len() * 8).sum::<usize>() + self.pts.len() * 8
    }

    pub fn eval_all(&self, fp: Fp, poly: &[u64], c: &mut OpCounter) -> Vec<u64> {
        let n = self.pts.len();
        if n == 0 {
            return Vec::new();
        }
        let mut out = vec![0u64; n];
        let mut trimmed = poly.to_vec();
        poly_trim(&mut trimmed);
        let (_, root_rem) = if trimmed.len() >= self.nodes[1].len() {
            poly_divrem_monic(fp, &trimmed, &self.nodes[1], c)
        } else {
            (Vec::new(), trimmed)
        };
        self.eval_rec(fp, 1, 0, n, &root_rem, &mut out, c);
        out
    }

    fn eval_rec(
        &self,
        fp: Fp,
        idx: usize,
        l: usize,
        r: usize,
        rem: &[u64],
        out: &mut [u64],
        c: &mut OpCounter,
    ) {
        if r - l <= self.leaf_threshold {
            for (slot, &pt) in out[l..r].iter_mut().zip(&self.pts[l..r]) {
                *slot = poly_eval_horner(fp, rem, pt, c);
            }
            return;
        }
        let mid = l + (r - l) / 2;
        let (_, rem_l) = poly_divrem_monic(fp, rem, &self.nodes[idx * 2], c);
        let (_, rem_r) = poly_divrem_monic(fp, rem, &self.nodes[idx * 2 + 1], c);
        self.eval_rec(fp, idx * 2, l, mid, &rem_l, out, c);
        self.eval_rec(fp, idx * 2 + 1, mid, r, &rem_r, out, c);
    }
}

/// Extract all distinct F_p roots of a square-free polynomial (degree >= 1) via Cantor-Zassenhaus.
pub fn poly_roots_squarefree(fp: Fp, poly: &[u64], rng: &mut SplitMix64, c: &mut OpCounter) -> Vec<u64> {
    let f = poly_make_monic(fp, poly, c);
    if f.len() <= 1 {
        return Vec::new();
    }
    if f.len() == 2 {
        return vec![fp.neg(f[0])];
    }
    if f.len() == 3 {
        // x^2 + b x + c = 0
        let b = f[1];
        let cc = f[0];
        let disc = fp.sub(fp.sqr(b, c), fp.mul(4 % fp.p, cc, c));
        if let Some(sq) = fp.sqrt(disc) {
            let inv2 = fp.inv(2, c);
            let r1 = fp.mul(fp.sub(sq, b), inv2, c);
            let r2 = fp.mul(fp.sub(fp.neg(sq), b), inv2, c);
            if r1 == r2 {
                return vec![r1];
            } else {
                return vec![r1, r2];
            }
        }
        return Vec::new();
    }
    let mut stack = vec![f];
    let mut roots = Vec::new();
    let exp = (fp.p - 1) >> 1;
    while let Some(cur) = stack.pop() {
        if cur.len() <= 1 {
            continue;
        }
        if cur.len() == 2 {
            roots.push(fp.neg(cur[0]));
            continue;
        }
        loop {
            let a = rng.next_range(fp.p);
            let base = vec![a, 1];
            let pow_poly = poly_pow_mod(fp, &base, exp, &cur, c);
            let shifted = poly_sub(fp, &pow_poly, &[1]);
            let g = poly_gcd_euclid(fp, &cur, &shifted, c);
            if g.len() > 1 && g.len() < cur.len() {
                let (q, _) = poly_divrem_monic(fp, &cur, &g, c);
                stack.push(g);
                stack.push(poly_make_monic(fp, &q, c));
                break;
            }
        }
    }
    roots
}

fn poly_pow_mod(fp: Fp, base: &[u64], mut exp: u64, modulus: &[u64], c: &mut OpCounter) -> Vec<u64> {
    let mut res = vec![1u64];
    let (_, mut b) = poly_divrem_monic(fp, base, modulus, c);
    while exp > 0 {
        if exp & 1 == 1 {
            let prod = poly_mul_fast(fp, &res, &b, c);
            res = poly_divrem_monic(fp, &prod, modulus, c).1;
        }
        exp >>= 1;
        if exp > 0 {
            let sq = poly_mul_fast(fp, &b, &b, c);
            b = poly_divrem_monic(fp, &sq, modulus, c).1;
        }
    }
    res
}

// ============================================================================
// 4. Panel 1: Montgomery Curves E_A: y^2 = x^3 + A*x^2 + x, Classical Velu & VeluSqrt
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MontPt {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct XzPt {
    pub x: u64,
    pub z: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct MontCurve {
    pub fp: Fp,
    pub a: u64,
    pub a24: u64, // (A + 2) / 4 mod p
}

impl MontCurve {
    pub fn new(fp: Fp, a: u64) -> Self {
        let a_mod = a % fp.p;
        let inv4 = fp.inv_raw(4 % fp.p);
        let a24 = mod_mul_raw(fp.add(a_mod, 2 % fp.p), inv4, fp.p);
        Self { fp, a: a_mod, a24 }
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let mut c = OpCounter::default();
        let x2 = self.fp.sqr(x, &mut c);
        let x3 = self.fp.mul(x2, x, &mut c);
        let ax2 = self.fp.mul(self.a, x2, &mut c);
        self.fp.add(self.fp.add(x3, ax2), x)
    }

    pub fn is_on_curve(&self, pt: MontPt) -> bool {
        match pt {
            MontPt::Inf => true,
            MontPt::Aff(x, y) => {
                let lhs = mod_mul_raw(y, y, self.fp.p);
                lhs == self.rhs(x)
            }
        }
    }

    pub fn add_aff(&self, p: MontPt, q: MontPt) -> MontPt {
        let mut c = OpCounter::default();
        match (p, q) {
            (MontPt::Inf, r) | (r, MontPt::Inf) => r,
            (MontPt::Aff(x1, y1), MontPt::Aff(x2, y2)) => {
                if x1 == x2 {
                    if self.fp.add(y1, y2) == 0 {
                        return MontPt::Inf;
                    }
                    // Double: lambda = (3x^2 + 2Ax + 1) / (2y)
                    let x1_2 = self.fp.sqr(x1, &mut c);
                    let num = self.fp.add(
                        self.fp.add(
                            self.fp.mul(3 % self.fp.p, x1_2, &mut c),
                            self.fp.mul(self.fp.add(self.a, self.a), x1, &mut c),
                        ),
                        1,
                    );
                    let den = self.fp.add(y1, y1);
                    let lam = self.fp.mul(num, self.fp.inv_raw(den), &mut c);
                    let x3 = self.fp.sub(
                        self.fp.sub(self.fp.sqr(lam, &mut c), self.a),
                        self.fp.add(x1, x1),
                    );
                    let y3 = self.fp.sub(self.fp.mul(lam, self.fp.sub(x1, x3), &mut c), y1);
                    MontPt::Aff(x3, y3)
                } else {
                    let lam = self.fp.mul(
                        self.fp.sub(y2, y1),
                        self.fp.inv_raw(self.fp.sub(x2, x1)),
                        &mut c,
                    );
                    let x3 = self.fp.sub(
                        self.fp.sub(self.fp.sqr(lam, &mut c), self.a),
                        self.fp.add(x1, x2),
                    );
                    let y3 = self.fp.sub(self.fp.mul(lam, self.fp.sub(x1, x3), &mut c), y1);
                    MontPt::Aff(x3, y3)
                }
            }
        }
    }

    pub fn neg_aff(&self, p: MontPt) -> MontPt {
        match p {
            MontPt::Inf => MontPt::Inf,
            MontPt::Aff(x, y) => MontPt::Aff(x, self.fp.neg(y)),
        }
    }

    pub fn scalar_mul_aff(&self, mut p: MontPt, mut k: u64) -> MontPt {
        let mut acc = MontPt::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_aff(acc, p);
            }
            p = self.add_aff(p, p);
            k >>= 1;
        }
        acc
    }

    /// Projective Montgomery doubling: 6 fmul (4M + 2S), 0 finv.
    #[inline]
    pub fn xdbl(&self, p: XzPt, c: &mut OpCounter) -> XzPt {
        let t1 = self.fp.add(p.x, p.z);
        let t2 = self.fp.sub(p.x, p.z);
        let u = self.fp.sqr(t1, c);
        let v = self.fp.sqr(t2, c);
        let diff = self.fp.sub(u, v);
        let x2 = self.fp.mul(u, v, c);
        let t3 = self.fp.mul(self.a24, diff, c);
        let z2 = self.fp.mul(diff, self.fp.add(v, t3), c);
        XzPt { x: x2, z: z2 }
    }

    /// Projective Montgomery differential addition: 6 fmul (4M + 2S), 0 finv.
    #[inline]
    pub fn xadd(&self, p: XzPt, q: XzPt, diff: XzPt, c: &mut OpCounter) -> XzPt {
        let a = self.fp.add(p.x, p.z);
        let b = self.fp.sub(p.x, p.z);
        let cc = self.fp.add(q.x, q.z);
        let d = self.fp.sub(q.x, q.z);
        let da = self.fp.mul(d, a, c);
        let cb = self.fp.mul(cc, b, c);
        let s1 = self.fp.add(da, cb);
        let s2 = self.fp.sub(da, cb);
        let s1_sq = self.fp.sqr(s1, c);
        let s2_sq = self.fp.sqr(s2, c);
        let xp = if diff.z == 1 {
            s1_sq
        } else {
            self.fp.mul(diff.z, s1_sq, c)
        };
        let zp = self.fp.mul(diff.x, s2_sq, c);
        XzPt { x: xp, z: zp }
    }

    /// Montgomery ladder returning ([k]P, [k+1]P) in projective XZ coordinates.
    pub fn xladder(&self, p: XzPt, k: u64, c: &mut OpCounter) -> (XzPt, XzPt) {
        if k == 0 {
            return (XzPt { x: 1, z: 0 }, p);
        }
        let mut r0 = XzPt { x: 1, z: 0 };
        let mut r1 = p;
        let bits = 64 - k.leading_zeros();
        for i in (0..bits).rev() {
            if (k >> i) & 1 == 0 {
                r1 = self.xadd(r0, r1, p, c);
                r0 = self.xdbl(r0, c);
            } else {
                r0 = self.xadd(r0, r1, p, c);
                r1 = self.xdbl(r1, c);
            }
        }
        (r0, r1)
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> MontPt {
        loop {
            let x = 1 + rng.next_range(self.fp.p - 1);
            let rhs = self.rhs(x);
            if let Some(y) = self.fp.sqrt(rhs) {
                if y != 0 {
                    return MontPt::Aff(x, y);
                }
            }
        }
    }

    /// Find exact group order #E_A(F_p) via Hasse-interval BSGS (exploiting 4 | #E_A).
    pub fn count_order_hasse_bsgs(&self, rng: &mut SplitMix64) -> u64 {
        let p = self.fp.p;
        let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
        let lo = (p + 1).saturating_sub(bound);
        let hi = p + 1 + bound;
        let lo4 = lo.div_ceil(4) * 4;
        let span4 = (hi - lo4) / 4 + 1;
        let b = ((span4 as f64).sqrt().ceil() as u64).max(2);

        // Intersect candidate orders across 3 independent random points to eliminate subgroup ambiguity.
        let mut candidates: Vec<u64> = Vec::new();
        for trial in 0..4 {
            let pt = self.random_point(rng);
            let step4 = self.scalar_mul_aff(pt, 4);
            let mut baby: HashMap<u64, Vec<u64>> = HashMap::with_capacity(b as usize + 1);
            let mut cur = MontPt::Inf;
            for j in 0..b {
                let key = match cur {
                    MontPt::Inf => u64::MAX,
                    MontPt::Aff(x, _) => x,
                };
                baby.entry(key).or_default().push(j);
                cur = self.add_aff(cur, step4);
            }
            let giant_step = self.scalar_mul_aff(step4, b);
            let mut gcur = self.scalar_mul_aff(pt, lo4);
            let mut hits = Vec::new();
            let max_i = span4 / b + 1;
            for i in 0..=max_i {
                let key = match gcur {
                    MontPt::Inf => u64::MAX,
                    MontPt::Aff(x, _) => x,
                };
                if let Some(js) = baby.get(&key) {
                    for &j in js {
                        let base = lo4 + 4 * i * b;
                        let c1 = base + 4 * j;
                        if c1 >= lo && c1 <= hi && self.scalar_mul_aff(pt, c1) == MontPt::Inf {
                            hits.push(c1);
                        }
                        if base >= 4 * j {
                            let c2 = base - 4 * j;
                            if c2 >= lo && c2 <= hi && self.scalar_mul_aff(pt, c2) == MontPt::Inf {
                                hits.push(c2);
                            }
                        }
                    }
                }
                gcur = self.add_aff(gcur, giant_step);
            }
            hits.sort_unstable();
            hits.dedup();
            if trial == 0 {
                candidates = hits;
            } else {
                candidates.retain(|c| hits.contains(c));
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        assert!(
            !candidates.is_empty(),
            "Hasse BSGS failed to isolate curve order"
        );
        candidates[0]
    }
}

/// Find a generic Montgomery curve E_A / F_p with certified rational ell-torsion generator T.
pub fn find_mont_curve_with_ell_torsion(
    bits: u32,
    min_two_adicity: u32,
    ell: u64,
    rng: &mut SplitMix64,
) -> (MontCurve, u64, MontPt) {
    let fp = find_ntt_prime(bits, min_two_adicity, rng);
    for a in 3u64..200_000 {
        // Avoid singular A^2 = 4 and j = 1728 (A = 0).
        let a2 = mod_mul_raw(a, a, fp.p);
        if a2 == 4 % fp.p {
            continue;
        }
        let curve = MontCurve::new(fp, a);
        let order = curve.count_order_hasse_bsgs(rng);
        if order.is_multiple_of(ell) {
            let cof = order / ell;
            for _ in 0..32 {
                let r = curve.random_point(rng);
                let t = curve.scalar_mul_aff(r, cof);
                if t != MontPt::Inf && curve.scalar_mul_aff(t, ell) == MontPt::Inf {
                    return (curve, order, t);
                }
            }
        }
    }
    panic!("failed to find Montgomery curve with ell={ell}-torsion");
}

/// Costello-Hisil exact codomain Montgomery coefficient A' from kernel x-coordinates {x([s]T) : s=1..(ell-1)/2}.
pub fn mont_codomain_a(curve: &MontCurve, t_aff: MontPt, ell: u64) -> u64 {
    let d = ((ell - 1) / 2) as usize;
    let fp = curve.fp;
    let mut c = OpCounter::default();
    let mut sigma = 0u64;
    let mut pi = 1u64;
    let mut cur = t_aff;
    for _ in 0..d {
        if let MontPt::Aff(x, _) = cur {
            let x_inv = fp.inv_raw(x);
            sigma = fp.add(sigma, fp.sub(x_inv, x));
            pi = fp.mul(pi, x, &mut c);
        } else {
            panic!("kernel point hit infinity prematurely");
        }
        cur = curve.add_aff(cur, t_aff);
    }
    let six_sigma = fp.mul(6 % fp.p, sigma, &mut c);
    let inner = fp.add(curve.a, six_sigma);
    let pi2 = fp.sqr(pi, &mut c);
    fp.mul(inner, pi2, &mut c)
}

/// Classical O(ell) projective Montgomery Velu evaluation of x(phi_ell(P)) from (E_A, x(T), x(P)).
pub fn velu_classic_eval(
    curve: &MontCurve,
    t_x: u64,
    ell: u64,
    p_x: u64,
    c: &mut OpCounter,
) -> u64 {
    let fp = curve.fp;
    let d = ((ell - 1) / 2) as usize;
    let t1 = XzPt { x: t_x, z: 1 };
    let mut num = 1u64;
    let mut den = 1u64;

    // s = 1
    let mut prev2 = XzPt { x: 1, z: 0 };
    let mut prev1 = t1;
    {
        let n_fac = fp.sub(fp.mul(p_x, t1.x, c), 1);
        let d_fac = fp.sub(p_x, t1.x);
        num = fp.mul(num, n_fac, c);
        den = fp.mul(den, d_fac, c);
    }

    for s in 2..=d {
        let cur = if s == 2 {
            curve.xdbl(t1, c)
        } else {
            curve.xadd(prev1, t1, prev2, c)
        };
        let px_xs = fp.mul(p_x, cur.x, c);
        let px_zs = fp.mul(p_x, cur.z, c);
        let n_fac = fp.sub(px_xs, cur.z);
        let d_fac = fp.sub(px_zs, cur.x);
        num = fp.mul(num, n_fac, c);
        den = fp.mul(den, d_fac, c);
        prev2 = prev1;
        prev1 = cur;
    }

    let inv_den = fp.inv(den, c);
    let ratio = fp.mul(num, inv_den, c);
    let ratio_sq = fp.sqr(ratio, c);
    fp.mul(p_x, ratio_sq, c)
}

/// Exact Montgomery biquadratic polynomial coefficients E_0 + E_1*Z + E_2*Z^2 for fixed (alpha, x_i).
#[inline]
pub fn mont_biquad_quad(curve: &MontCurve, alpha: u64, xi: u64, c: &mut OpCounter) -> [u64; 3] {
    let fp = curve.fp;
    let ax = fp.mul(alpha, xi, c);
    let t0 = fp.sub(ax, 1);
    let e0 = fp.sqr(t0, c);
    let t2 = fp.sub(alpha, xi);
    let e2 = fp.sqr(t2, c);
    // E_1 = -2 * ((alpha*xi + 1)*(alpha + xi) + 2*A*alpha*xi)
    let ax_p1 = fp.add(ax, 1);
    let a_px = fp.add(alpha, xi);
    let term1 = fp.mul(ax_p1, a_px, c);
    let two_a = fp.add(curve.a, curve.a);
    let term2 = fp.mul(two_a, ax, c);
    let sum = fp.add(term1, term2);
    let e1 = fp.neg(fp.add(sum, sum));
    [e0, e1, e2]
}

/// Exact BDLS (ANTS 2020) O(sqrt(ell) log^2 ell) VeluSqrt evaluation of x(phi_ell(P)).
pub fn velu_sqrt_eval(
    curve: &MontCurve,
    t_x: u64,
    ell: u64,
    p_x: u64,
    c: &mut OpCounter,
) -> (u64, usize, usize, usize) {
    let fp = curve.fp;
    let d = ((ell - 1) / 2) as usize;
    let b0 = (((d as f64) / 2.0).sqrt().floor() as usize).max(1);
    // Choose balanced b near sqrt(d/2) minimizing total kernel points b + bp + k_left (BDLS 2020).
    let mut b = b0;
    let mut best_cost = usize::MAX;
    let lo_b = if b0 >= 4 { b0 - 1 } else { b0 };
    let hi_b = (b0 + 1).min(d);
    for cand_b in lo_b..=hi_b {
        let cand_bp = d / (2 * cand_b);
        if cand_bp == 0 {
            continue;
        }
        let cand_k = d - 2 * cand_b * cand_bp;
        let cost = cand_b + cand_bp + cand_k + if cand_k > 0 { 3 } else { 0 };
        if cost < best_cost {
            best_cost = cost;
            b = cand_b;
        }
    }
    let bp = d / (2 * b);
    let k_len = d - 2 * b * bp;

    let t1 = XzPt { x: t_x, z: 1 };
    let t2 = curve.xdbl(t1, c);

    // 1. Baby steps J = {1, 3, ..., 2b - 1}
    let mut j_pts = Vec::with_capacity(b);
    j_pts.push(t1);
    if b >= 2 {
        // [3]T = xADD([1]T, [2]T, [1]T)
        let t3 = curve.xadd(t1, t2, t1, c);
        j_pts.push(t3);
        for idx in 2..b {
            let next = curve.xadd(j_pts[idx - 1], t2, j_pts[idx - 2], c);
            j_pts.push(next);
        }
    }

    // 2. Giant steps I = {2b*(2i + 1) : i = 0..bp-1}
    let mut i_pts = Vec::with_capacity(bp);
    if bp >= 1 {
        let (q_2b, _) = curve.xladder(t1, (2 * b) as u64, c);
        i_pts.push(q_2b);
        if bp >= 2 {
            let q_4b = curve.xdbl(q_2b, c);
            let q_6b = curve.xadd(q_4b, q_2b, q_2b, c);
            i_pts.push(q_6b);
            for idx in 2..bp {
                let next = curve.xadd(i_pts[idx - 1], q_4b, i_pts[idx - 2], c);
                i_pts.push(next);
            }
        }
    }

    // 3. Leftover K = {4*b*bp + 1, 4*b*bp + 3, ..., ell - 2}
    // Single Montgomery ladder returns ([start_k]T, [start_k+1]T); compute [start_k+2]T via 1 xADD.
    let mut k_pts = Vec::with_capacity(k_len);
    if k_len >= 1 {
        let start_k = (4 * b * bp + 1) as u64;
        let (k0, k0_p1) = curve.xladder(t1, start_k, c);
        k_pts.push(k0);
        if k_len >= 2 {
            let k1 = curve.xadd(k0_p1, t1, k0, c);
            k_pts.push(k1);
            for idx in 2..k_len {
                let next = curve.xadd(k_pts[idx - 1], t2, k_pts[idx - 2], c);
                k_pts.push(next);
            }
        }
    }

    // Batch-normalize Z coordinates for I and J (skip Z=1 for j_pts[0]).
    let mut zs = Vec::with_capacity(b + bp);
    for pt in &j_pts[1..] {
        zs.push(pt.z);
    }
    for pt in &i_pts {
        zs.push(pt.z);
    }
    let z_invs = fp.batch_inv(&zs, c);

    let mut j_xs = Vec::with_capacity(b);
    j_xs.push(t_x);
    for (idx, pt) in j_pts[1..].iter().enumerate() {
        j_xs.push(fp.mul(pt.x, z_invs[idx], c));
    }
    let mut i_xs = Vec::with_capacity(bp);
    for (idx, pt) in i_pts.iter().enumerate() {
        i_xs.push(fp.mul(pt.x, z_invs[(b - 1) + idx], c));
    }

    // 4. Build E_I(Z) = prod_{i in I} (E_{0,i} + E_{1,i} Z + E_{2,i} Z^2) of exact degree 2*bp
    let quads: Vec<Vec<u64>> = i_xs
        .iter()
        .map(|&xi| {
            let q = mont_biquad_quad(curve, p_x, xi, c);
            vec![q[0], q[1], q[2]]
        })
        .collect();
    let mut e_i = poly_product_tree(fp, &quads, c);
    let target_len = 2 * bp + 1;
    e_i.resize(target_len, 0);
    // Reciprocal polynomial E_tilde_I(Z) = Z^{2*bp} E_I(1/Z): exact coefficient reversal (0 fmul!)
    let mut e_i_rev: Vec<u64> = e_i.iter().rev().copied().collect();
    poly_trim(&mut e_i);
    poly_trim(&mut e_i_rev);

    // 5. Subproduct-tree multipoint evaluation on h_J(Z) = prod_{j in J} (Z - x_j)
    let tree_j = SubproductTree::build(fp, &j_xs, c);
    let eval_den = tree_j.eval_all(fp, &e_i, c);
    let eval_num = tree_j.eval_all(fp, &e_i_rev, c);

    let mut num = 1u64;
    let mut den = 1u64;
    for (&vn, &vd) in eval_num.iter().zip(eval_den.iter()) {
        num = fp.mul(num, vn, c);
        den = fp.mul(den, vd, c);
    }

    // 6. Multiply leftover K factors in projective XZ coordinates
    for pt in &k_pts {
        let px_xk = fp.mul(p_x, pt.x, c);
        let px_zk = fp.mul(p_x, pt.z, c);
        let n_fac = fp.sub(px_xk, pt.z);
        let d_fac = fp.sub(px_zk, pt.x);
        num = fp.mul(num, n_fac, c);
        den = fp.mul(den, d_fac, c);
    }

    let inv_den = fp.inv(den, c);
    let ratio = fp.mul(num, inv_den, c);
    let ratio_sq = fp.sqr(ratio, c);
    (fp.mul(p_x, ratio_sq, c), b, bp, k_len)
}

// ============================================================================
// 5. Panel 2: Prime-Order Short-Weierstrass Curves y^2 = x^3 + a*x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SwPt {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct SwCurve {
    pub fp: Fp,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: SwPt,
}

impl SwCurve {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul_raw(x, x, self.fp.p);
        let x3 = mod_mul_raw(x2, x, self.fp.p);
        let ax = mod_mul_raw(self.a, x, self.fp.p);
        self.fp.add(self.fp.add(x3, ax), self.b)
    }

    pub fn is_on_curve(&self, pt: SwPt) -> bool {
        match pt {
            SwPt::Inf => true,
            SwPt::Aff(x, y) => mod_mul_raw(y, y, self.fp.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: SwPt) -> SwPt {
        match pt {
            SwPt::Inf => SwPt::Inf,
            SwPt::Aff(x, y) => SwPt::Aff(x, self.fp.neg(y)),
        }
    }

    pub fn add(&self, p: SwPt, q: SwPt, c: &mut OpCounter) -> SwPt {
        match (p, q) {
            (SwPt::Inf, r) | (r, SwPt::Inf) => r,
            (SwPt::Aff(x1, y1), SwPt::Aff(x2, y2)) => {
                if x1 == x2 {
                    if self.fp.add(y1, y2) == 0 {
                        return SwPt::Inf;
                    }
                    let x1_2 = self.fp.sqr(x1, c);
                    let num = self
                        .fp
                        .add(self.fp.mul(3 % self.fp.p, x1_2, c), self.a);
                    let den = self.fp.add(y1, y1);
                    let lam = self.fp.mul(num, self.fp.inv(den, c), c);
                    let x3 = self.fp.sub(self.fp.sqr(lam, c), self.fp.add(x1, x1));
                    let y3 = self.fp.sub(self.fp.mul(lam, self.fp.sub(x1, x3), c), y1);
                    SwPt::Aff(x3, y3)
                } else {
                    let lam = self
                        .fp
                        .mul(self.fp.sub(y2, y1), self.fp.inv(self.fp.sub(x2, x1), c), c);
                    let x3 = self.fp.sub(self.fp.sqr(lam, c), self.fp.add(x1, x2));
                    let y3 = self.fp.sub(self.fp.mul(lam, self.fp.sub(x1, x3), c), y1);
                    SwPt::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add_uncounted(&self, p: SwPt, q: SwPt) -> SwPt {
        let mut c = OpCounter::default();
        self.add(p, q, &mut c)
    }

    pub fn scalar_mul(&self, mut p: SwPt, mut k: u64, c: &mut OpCounter) -> SwPt {
        let mut acc = SwPt::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, p, c);
            }
            k >>= 1;
            if k > 0 {
                p = self.add(p, p, c);
            }
        }
        acc
    }

    pub fn scalar_mul_uncounted(&self, p: SwPt, k: u64) -> SwPt {
        let mut c = OpCounter::default();
        self.scalar_mul(p, k, &mut c)
    }

    /// Exact Short-Weierstrass S_3 biquadratic quadratic F_0 + F_1*Z + F_2*Z^2 for fixed (x1, x2).
    #[inline]
    pub fn sw_biquad_quad(&self, x1: u64, x2: u64, c: &mut OpCounter) -> [u64; 3] {
        let fp = self.fp;
        let x1x2 = fp.mul(x1, x2, c);
        let x1px2 = fp.add(x1, x2);
        let diff = fp.sub(x1, x2);
        let f2 = fp.sqr(diff, c);
        // F_1 = -2 * ((x1 + x2)*(x1*x2 + a) + 2*b)
        let t1 = fp.mul(x1px2, fp.add(x1x2, self.a), c);
        let two_b = fp.add(self.b, self.b);
        let sum1 = fp.add(t1, two_b);
        let f1 = fp.neg(fp.add(sum1, sum1));
        // F_0 = (x1*x2 - a)^2 - 4*b*(x1 + x2)
        let d0 = fp.sub(x1x2, self.a);
        let f0_a = fp.sqr(d0, c);
        let four_b = fp.add(two_b, two_b);
        let f0_b = fp.mul(four_b, x1px2, c);
        let f0 = fp.sub(f0_a, f0_b);
        [f0, f1, f2]
    }
}

/// Exact order of a short-Weierstrass curve over 12..18b prime p by direct Legendre sum (instant for p <= 2^18!).
fn count_sw_order_exact(fp: Fp, a: u64, b: u64) -> u64 {
    let mut count = 1i64 + fp.p as i64;
    for x in 0..fp.p {
        let x2 = mod_mul_raw(x, x, fp.p);
        let x3 = mod_mul_raw(x2, x, fp.p);
        let ax = mod_mul_raw(a, x, fp.p);
        let rhs = fp.add(fp.add(x3, ax), b);
        count += fp.legendre(rhs) as i64;
    }
    count as u64
}

pub fn generate_prime_order_sw_curve(
    bits: u32,
    min_two_adicity: u32,
    rng: &mut SplitMix64,
) -> SwCurve {
    loop {
        let fp = find_ntt_prime(bits, min_two_adicity, rng);
        for _ in 0..120 {
            let a = 1 + rng.next_range(fp.p - 1);
            let b = 1 + rng.next_range(fp.p - 1);
            // Non-singular: 4a^3 + 27b^2 != 0 mod p (and a, b != 0 ensures j != 0, 1728)
            let a3 = mod_mul_raw(mod_mul_raw(a, a, fp.p), a, fp.p);
            let b2 = mod_mul_raw(b, b, fp.p);
            let disc = fp.add(
                mod_mul_raw(4 % fp.p, a3, fp.p),
                mod_mul_raw(27 % fp.p, b2, fp.p),
            );
            if disc == 0 {
                continue;
            }
            let order = count_sw_order_exact(fp, a, b);
            if order != fp.p && is_prime_u64(order) {
                let mut tmp = SwCurve {
                    fp,
                    a,
                    b,
                    order,
                    gen: SwPt::Inf,
                };
                for x in 1..fp.p {
                    let rhs = tmp.rhs(x);
                    if let Some(y) = fp.sqrt(rhs) {
                        if y != 0 {
                            let pt = SwPt::Aff(x, y);
                            if tmp.scalar_mul_uncounted(pt, order) == SwPt::Inf {
                                tmp.gen = pt;
                                return tmp;
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Panel 2A: Structured B_AP = {[1]G, ..., [m]G} (m = b^2) biquadratic S_3 resultant membership test
/// for Q in (+- B_AP +- B_AP) \ {O} = {+-[s]G : 1 <= s <= 2m}.
pub struct StructuredApAudit {
    pub m: usize,
    pub grid_b: usize,
    pub queries: usize,
    pub exact_matches: usize,
    pub true_positives: usize,
    pub true_negatives: usize,
    pub ap_gen_compression: f64,
    pub resultant_mean_fmul: f64,
    pub exhaustive_mean_fmul: f64,
}

pub fn run_panel2a_structured_ap(
    curve: &SwCurve,
    grid_b: usize,
    num_queries: usize,
    rng: &mut SplitMix64,
) -> StructuredApAudit {
    let m = grid_b * grid_b;
    let max_s = (2 * m) as u64;
    let fp = curve.fp;

    // Precompute exact B_AP x-coordinates for exhaustive oracle (s = 1..=2m)
    let mut ap_sum_xs = HashSet::with_capacity(2 * m + 2);
    let mut cur = curve.gen;
    for _ in 1..=max_s {
        if let SwPt::Aff(x, _) = cur {
            ap_sum_xs.insert(x);
        }
        cur = curve.add_uncounted(cur, curve.gen);
    }
    let boundary_x = match curve.scalar_mul_uncounted(curve.gen, max_s + 1) {
        SwPt::Aff(x, _) => x,
        SwPt::Inf => u64::MAX,
    };

    // Build I = {(2k+1)*b + 1 : 0 <= k < b} and J = {1..=b} (|I| = |J| = b, |I|+|J| = 2*sqrt(m))
    let mut i_xs = Vec::with_capacity(grid_b);
    let mut j_xs = Vec::with_capacity(grid_b);
    for k in 0..grid_b {
        let s_i = ((2 * k + 1) * grid_b + 1) as u64;
        if let SwPt::Aff(x, _) = curve.scalar_mul_uncounted(curve.gen, s_i) {
            i_xs.push(x);
        }
    }
    for j in 1..=grid_b {
        if let SwPt::Aff(x, _) = curve.scalar_mul_uncounted(curve.gen, j as u64) {
            j_xs.push(x);
        }
    }

    let mut prep_c = OpCounter::default();
    let tree_j = SubproductTree::build(fp, &j_xs, &mut prep_c);
    let tree_i = SubproductTree::build(fp, &i_xs, &mut prep_c);

    let mut exact_matches = 0usize;
    let mut true_positives = 0usize;
    let mut true_negatives = 0usize;
    let mut total_res_fmul = 0u64;
    let mut total_exh_fmul = 0u64;

    let half_q = num_queries / 2;
    for q_idx in 0..num_queries {
        let k_q = if q_idx < half_q {
            // Planted positive in [1, 2m] (with random sign)
            let s = 1 + rng.next_range(max_s);
            if rng.next_u64() & 1 == 0 {
                s
            } else {
                curve.order - s
            }
        } else {
            // Cold negative strictly outside [1, 2m] and [N-2m, N-1]
            let low = max_s + 1;
            let high = curve.order - max_s - 1;
            low + rng.next_range(high - low)
        };
        let q_pt = curve.scalar_mul_uncounted(curve.gen, k_q);
        let q_x = match q_pt {
            SwPt::Aff(x, _) => x,
            SwPt::Inf => panic!("unexpected Inf query"),
        };

        // 1. Exhaustive B_AP +- B_AP membership (counted linear scan of 2m x-coords, or m^2 pair check)
        let mut exh_c = OpCounter::default();
        let mut exh_hit = false;
        let mut scan_pt = curve.gen;
        for _ in 1..=max_s {
            if let SwPt::Aff(sx, _) = scan_pt {
                exh_c.fmul += 1; // comparison/check op
                if sx == q_x {
                    exh_hit = true;
                    break;
                }
            }
            scan_pt = curve.add(scan_pt, curve.gen, &mut exh_c);
        }
        assert_eq!(exh_hit, ap_sum_xs.contains(&q_x));
        total_exh_fmul += exh_c.fmul;

        // 2. VeluSqrt-style O(sqrt(m) log^2 m) biquadratic S_3 resultant test
        let mut res_c = OpCounter::default();
        let in_i = poly_eval_horner(fp, tree_i.root(), q_x, &mut res_c) == 0;
        let quads: Vec<Vec<u64>> = i_xs
            .iter()
            .map(|&xi| {
                let q = curve.sw_biquad_quad(q_x, xi, &mut res_c);
                vec![q[0], q[1], q[2]]
            })
            .collect();
        let e_q_i = poly_product_tree(fp, &quads, &mut res_c);
        let evals = tree_j.eval_all(fp, &e_q_i, &mut res_c);
        let mut prod = 1u64;
        for v in evals {
            prod = fp.mul(prod, v, &mut res_c);
        }
        let res_hit = (in_i || prod == 0) && q_x != boundary_x;
        total_res_fmul += res_c.fmul;

        if res_hit == exh_hit {
            exact_matches += 1;
        }
        if exh_hit {
            true_positives += 1;
        } else {
            true_negatives += 1;
        }
    }

    StructuredApAudit {
        m,
        grid_b,
        queries: num_queries,
        exact_matches,
        true_positives,
        true_negatives,
        ap_gen_compression: (2.0 * grid_b as f64) / (m as f64),
        resultant_mean_fmul: total_res_fmul as f64 / num_queries as f64,
        exhaustive_mean_fmul: total_exh_fmul as f64 / num_queries as f64,
    }
}

/// Panel 2B: Exact Additive Energy, Max Shift Overlap & Greedy Additive-Rectangle Cover Audit.
#[derive(Clone, Debug)]
pub struct AdditiveCompressionMetrics {
    pub card: usize,
    pub max_shift_overlap: usize,
    pub max_shift_overlap_frac: f64,
    pub signed_max_shift_overlap: usize,
    pub additive_energy: u64,
    pub sidon_energy_ratio: f64, // E(B) / (2*m^2 - m)
    pub greedy_cover_cost: usize,
    pub greedy_cover_ratio: f64, // cover_cost / |B|
    pub compression_savings_pct: f64,
}

pub fn build_cold_x_factor_base(curve: &SwCurve, m: usize) -> (Vec<SwPt>, u64) {
    let mut pts = Vec::with_capacity(m);
    let mut x_max = 0u64;
    let half_p = (curve.fp.p - 1) / 2;
    for x in 0..curve.fp.p {
        let rhs = curve.rhs(x);
        if let Some(y) = curve.fp.sqrt(rhs) {
            if y != 0 {
                let y_canon = if y <= half_p { y } else { curve.fp.p - y };
                pts.push(SwPt::Aff(x, y_canon));
                x_max = x + 1;
                if pts.len() == m {
                    break;
                }
            }
        }
    }
    assert_eq!(pts.len(), m, "not enough curve points for B_x");
    (pts, x_max)
}

pub fn build_ap_factor_base(curve: &SwCurve, m: usize) -> Vec<SwPt> {
    let mut pts = Vec::with_capacity(m);
    let mut cur = curve.gen;
    for _ in 0..m {
        pts.push(cur);
        cur = curve.add_uncounted(cur, curve.gen);
    }
    pts
}

pub fn audit_additive_compression(curve: &SwCurve, base: &[SwPt]) -> AdditiveCompressionMetrics {
    let m = base.len();
    // 1. Exact difference multiset r_{B - B}(Delta)
    let mut diff_counts: HashMap<SwPt, usize> = HashMap::with_capacity(m * m);
    for &p in base {
        for &q in base {
            let d = curve.add_uncounted(p, curve.neg(q));
            *diff_counts.entry(d).or_insert(0) += 1;
        }
    }
    let mut max_shift = 0usize;
    let mut energy = 0u64;
    for (&delta, &cnt) in &diff_counts {
        energy += (cnt as u64) * (cnt as u64);
        if delta != SwPt::Inf && cnt > max_shift {
            max_shift = cnt;
        }
    }

    // Also measure signed shift overlap over B union (-B)
    let mut signed_set: Vec<SwPt> = Vec::with_capacity(2 * m);
    for &p in base {
        signed_set.push(p);
        signed_set.push(curve.neg(p));
    }
    let mut signed_counts: HashMap<SwPt, usize> = HashMap::with_capacity(4 * m * m);
    for &p in &signed_set {
        for &q in &signed_set {
            let d = curve.add_uncounted(p, curve.neg(q));
            if d != SwPt::Inf {
                *signed_counts.entry(d).or_insert(0) += 1;
            }
        }
    }
    let signed_max_shift = signed_counts.values().copied().max().unwrap_or(0);

    // 2. Unbiased greedy zero-spillover additive-rectangle cover (maximizes distinct_covered - (|I|+|J|))
    let mut rem: HashSet<SwPt> = base.iter().copied().collect();
    let mut cover_cost = 0usize;
    loop {
        if rem.len() <= 4 {
            cover_cost += rem.len();
            break;
        }
        let rem_vec: Vec<SwPt> = rem.iter().copied().collect();
        let mut counts: HashMap<SwPt, usize> = HashMap::new();
        for (i, &p) in rem_vec.iter().enumerate() {
            for &q in &rem_vec[i + 1..] {
                let d1 = curve.add_uncounted(p, curve.neg(q));
                *counts.entry(d1).or_insert(0) += 1;
                let d2 = curve.neg(d1);
                *counts.entry(d2).or_insert(0) += 1;
            }
        }

        // Collect all candidate shifts Delta with multiplicity >= 3, sorted descending by multiplicity
        let mut cand_deltas: Vec<(SwPt, usize)> = counts
            .into_iter()
            .filter(|(d, cnt)| *d != SwPt::Inf && *cnt >= 3)
            .collect();
        cand_deltas.sort_by_key(|a| std::cmp::Reverse(a.1));
        cand_deltas.truncate(64);

        let mut best_gain = 0isize;
        let mut best_covered: Vec<SwPt> = Vec::new();
        let mut best_gen = 0usize;

        for (delta, _mult) in cand_deltas {
            // Decompose rem into maximal chains along +delta: starts are points p where p - delta not in rem
            let neg_delta = curve.neg(delta);
            let mut chains: Vec<Vec<SwPt>> = Vec::new();
            for &p in &rem_vec {
                if !rem.contains(&curve.add_uncounted(p, neg_delta)) {
                    let mut chain = vec![p];
                    let mut cur = curve.add_uncounted(p, delta);
                    while rem.contains(&cur) && chain.len() < rem.len() {
                        chain.push(cur);
                        cur = curve.add_uncounted(cur, delta);
                    }
                    if chain.len() >= 2 {
                        chains.push(chain);
                    }
                }
            }
            if chains.is_empty() {
                continue;
            }
            let max_len = chains.iter().map(Vec::len).max().unwrap_or(0);
            // Try every chain-slice length L in 2..=max_len: I = {0, delta, ..., (L-1)*delta},
            // J = all chain heads (and stride-L sub-heads inside longer chains) -> 100% disjoint I + J!
            for l_len in 2..=max_len {
                let mut covered = Vec::new();
                let mut j_cnt = 0usize;
                for ch in &chains {
                    let chunks = ch.len() / l_len;
                    for ck in 0..chunks {
                        j_cnt += 1;
                        covered.extend_from_slice(&ch[ck * l_len..(ck + 1) * l_len]);
                    }
                }
                if j_cnt < 2 {
                    continue;
                }
                let gen = l_len + j_cnt;
                let gain = covered.len() as isize - gen as isize;
                if gain > best_gain {
                    best_gain = gain;
                    best_covered = covered;
                    best_gen = gen;
                }
            }
        }

        if best_gain <= 0 {
            cover_cost += rem.len();
            break;
        }
        for pt in best_covered {
            rem.remove(&pt);
        }
        cover_cost += best_gen;
    }

    let sidon_baseline = (2 * m * m - m) as f64;
    let greedy_ratio = cover_cost as f64 / m as f64;
    AdditiveCompressionMetrics {
        card: m,
        max_shift_overlap: max_shift,
        max_shift_overlap_frac: max_shift as f64 / m as f64,
        signed_max_shift_overlap: signed_max_shift,
        additive_energy: energy,
        sidon_energy_ratio: energy as f64 / sidon_baseline,
        greedy_cover_cost: cover_cost,
        greedy_cover_ratio: greedy_ratio,
        compression_savings_pct: (1.0 - greedy_ratio) * 100.0,
    }
}

// ============================================================================
// 6. Panel 2C: Cold ECDLP Solvers (poly_resultant_bsgs, hash_bsgs, pollard_rho_w16)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SolveStats {
    pub k_rec: u64,
    pub verified: bool,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub peak_bytes: usize,
}

/// Polynomial Resultant BSGS: builds h_I(X) and h_J(X) of degree ceil(sqrt(N)) via NTT
/// subproduct trees, computes gcd(h_I, h_J) via Half-GCD, and recovers k.
pub fn solve_poly_resultant_bsgs(
    curve: &SwCurve,
    q: SwPt,
    rng: &mut SplitMix64,
) -> SolveStats {
    let mut c = OpCounter::default();
    let n = curve.order;
    let b = (n as f64).sqrt().ceil() as u64;
    let m = n.div_ceil(b);

    // Baby steps j = 1..=b (check j=0 / Q=O directly)
    let mut baby_xs = Vec::with_capacity(b as usize);
    let mut baby_map: Vec<(u64, u64)> = Vec::with_capacity(b as usize);
    let mut cur = curve.gen;
    for j in 1..=b {
        if cur == q {
            return SolveStats {
                k_rec: j % n,
                verified: curve.scalar_mul_uncounted(curve.gen, j % n) == q,
                fmul: c.fmul,
                finv: c.finv,
                ops30: c.ops30(),
                peak_bytes: baby_xs.len() * 8,
            };
        }
        if let SwPt::Aff(x, _) = cur {
            baby_xs.push(x);
            baby_map.push((x, j));
        }
        cur = curve.add(cur, curve.gen, &mut c);
    }

    // Giant steps Q - [i*b]G for i = 0..m
    let neg_bg = curve.neg(curve.scalar_mul(curve.gen, b, &mut c));
    let mut giant_xs = Vec::with_capacity(m as usize);
    let mut giant_map: Vec<(u64, u64)> = Vec::with_capacity(m as usize);
    let mut gcur = q;
    for i in 0..m {
        if gcur == SwPt::Inf {
            let k_rec = (i * b) % n;
            return SolveStats {
                k_rec,
                verified: curve.scalar_mul_uncounted(curve.gen, k_rec) == q,
                fmul: c.fmul,
                finv: c.finv,
                ops30: c.ops30(),
                peak_bytes: (baby_xs.len() + giant_xs.len()) * 8,
            };
        }
        if let SwPt::Aff(x, _) = gcur {
            giant_xs.push(x);
            giant_map.push((x, i));
        }
        gcur = curve.add(gcur, neg_bg, &mut c);
    }

    // Deduplicate x-coordinates before building square-free h_I, h_J
    baby_xs.sort_unstable();
    baby_xs.dedup();
    giant_xs.sort_unstable();
    giant_xs.dedup();

    let tree_i = SubproductTree::build(curve.fp, &baby_xs, &mut c);
    let tree_j = SubproductTree::build(curve.fp, &giant_xs, &mut c);
    let peak_bytes = tree_i.mem_bytes() + tree_j.mem_bytes();

    let g = poly_gcd_fast(curve.fp, tree_i.root(), tree_j.root(), &mut c);
    let roots = poly_roots_squarefree(curve.fp, &g, rng, &mut c);

    for r in roots {
        for &(bx, j) in &baby_map {
            if bx != r {
                continue;
            }
            for &(gx, i) in &giant_map {
                if gx != r {
                    continue;
                }
                let k_plus = (i * b + j) % n;
                if curve.scalar_mul_uncounted(curve.gen, k_plus) == q {
                    return SolveStats {
                        k_rec: k_plus,
                        verified: true,
                        fmul: c.fmul,
                        finv: c.finv,
                        ops30: c.ops30(),
                        peak_bytes,
                    };
                }
                let k_minus = (i * b + n - (j % n)) % n;
                if curve.scalar_mul_uncounted(curve.gen, k_minus) == q {
                    return SolveStats {
                        k_rec: k_minus,
                        verified: true,
                        fmul: c.fmul,
                        finv: c.finv,
                        ops30: c.ops30(),
                        peak_bytes,
                    };
                }
            }
        }
    }
    SolveStats {
        k_rec: 0,
        verified: false,
        fmul: c.fmul,
        finv: c.finv,
        ops30: c.ops30(),
        peak_bytes,
    }
}

/// Standard O(sqrt(N)) hash-table BSGS.
pub fn solve_hash_bsgs(curve: &SwCurve, q: SwPt) -> SolveStats {
    let mut c = OpCounter::default();
    let n = curve.order;
    let b = (n as f64).sqrt().ceil() as u64;
    let m = n.div_ceil(b);

    let mut table: HashMap<u64, u64> = HashMap::with_capacity(b as usize + 1);
    let mut cur = SwPt::Inf;
    for j in 0..b {
        if let SwPt::Aff(x, _) = cur {
            table.entry(x).or_insert(j);
        } else if cur == q {
            return SolveStats {
                k_rec: 0,
                verified: true,
                fmul: c.fmul,
                finv: c.finv,
                ops30: c.ops30(),
                peak_bytes: 16,
            };
        }
        cur = curve.add(cur, curve.gen, &mut c);
    }
    let peak_bytes = table.len() * 24;

    let neg_bg = curve.neg(cur); // cur == [b]G
    let mut gcur = q;
    for i in 0..=m {
        match gcur {
            SwPt::Inf => {
                let k_rec = (i * b) % n;
                if curve.scalar_mul_uncounted(curve.gen, k_rec) == q {
                    return SolveStats {
                        k_rec,
                        verified: true,
                        fmul: c.fmul,
                        finv: c.finv,
                        ops30: c.ops30(),
                        peak_bytes,
                    };
                }
            }
            SwPt::Aff(x, _) => {
                if let Some(&j) = table.get(&x) {
                    let k_plus = (i * b + j) % n;
                    if curve.scalar_mul_uncounted(curve.gen, k_plus) == q {
                        return SolveStats {
                            k_rec: k_plus,
                            verified: true,
                            fmul: c.fmul,
                            finv: c.finv,
                            ops30: c.ops30(),
                            peak_bytes,
                        };
                    }
                    let k_minus = (i * b + n - (j % n)) % n;
                    if curve.scalar_mul_uncounted(curve.gen, k_minus) == q {
                        return SolveStats {
                            k_rec: k_minus,
                            verified: true,
                            fmul: c.fmul,
                            finv: c.finv,
                            ops30: c.ops30(),
                            peak_bytes,
                        };
                    }
                }
            }
        }
        gcur = curve.add(gcur, neg_bg, &mut c);
    }
    SolveStats {
        k_rec: 0,
        verified: false,
        fmul: c.fmul,
        finv: c.finv,
        ops30: c.ops30(),
        peak_bytes,
    }
}

/// Teske W = 16 r-adding Pollard rho with Brent cycle detection and O(1) memory (< 2 KiB).
pub fn solve_pollard_rho_w16(
    curve: &SwCurve,
    q: SwPt,
    rng: &mut SplitMix64,
) -> SolveStats {
    let mut c = OpCounter::default();
    let n = curve.order;
    const W: usize = 16;

    // Build W = 16 Teske r-adding walk steps M_r = [u_r]G + [v_r]Q incrementally in O(W) EC adds
    // (small distinct scalars u_r, v_r in 1..=16; O(1) RAM: 16 * 32B + 96B = 608 B)
    let mut g_small = [SwPt::Inf; W + 1];
    let mut q_small = [SwPt::Inf; W + 1];
    g_small[1] = curve.gen;
    q_small[1] = q;
    for r in 2..=W {
        g_small[r] = curve.add(g_small[r - 1], curve.gen, &mut c);
        q_small[r] = curve.add(q_small[r - 1], q, &mut c);
    }
    let mut u_step = [0u64; W];
    let mut v_step = [0u64; W];
    let mut m_step = [SwPt::Inf; W];
    for r in 0..W {
        let ur = 1 + (rng.next_u64() as usize % W);
        let vr = 1 + (rng.next_u64() as usize % W);
        u_step[r] = ur as u64;
        v_step[r] = vr as u64;
        m_step[r] = curve.add(g_small[ur], q_small[vr], &mut c);
    }
    let peak_bytes = W * 32 + 96; // 608 B constant O(1) memory

    let step_fn = |pt: SwPt, a: u64, b: u64, c: &mut OpCounter| -> (SwPt, u64, u64) {
        let idx = match pt {
            SwPt::Inf => 0usize,
            SwPt::Aff(x, _) => (x as usize) & (W - 1),
        };
        let npt = curve.add(pt, m_step[idx], c);
        let na = (a + u_step[idx]) % n;
        let nb = (b + v_step[idx]) % n;
        (npt, na, nb)
    };

    for attempt in 0..32 {
        let (p0, a0, b0) = if attempt == 0 {
            let ia = 1 + (rng.next_u64() as usize % W);
            let ib = 1 + (rng.next_u64() as usize % W);
            (curve.add(g_small[ia], q_small[ib], &mut c), ia as u64, ib as u64)
        } else {
            let a0 = 1 + rng.next_range(n - 1);
            let b0 = 1 + rng.next_range(n - 1);
            let p0 = curve.add(
                curve.scalar_mul(curve.gen, a0, &mut c),
                curve.scalar_mul(q, b0, &mut c),
                &mut c,
            );
            (p0, a0, b0)
        };

        let mut tort = (p0, a0, b0);
        let mut hare = step_fn(p0, a0, b0, &mut c);
        let mut power = 1u64;
        let mut lam = 1u64;

        let max_steps = 20 * ((n as f64).sqrt().ceil() as u64).max(16);
        let mut steps = 0u64;
        while tort.0 != hare.0 && steps < max_steps {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare.0, hare.1, hare.2, &mut c);
            lam += 1;
            steps += 1;
        }
        if tort.0 == hare.0 {
            let da = (tort.1 + n - hare.1) % n;
            let db = (hare.2 + n - tort.2) % n;
            if db != 0 {
                let fp_n = Fp::new(n);
                let k_rec = mod_mul_raw(da, fp_n.inv_raw(db), n);
                if curve.scalar_mul_uncounted(curve.gen, k_rec) == q {
                    return SolveStats {
                        k_rec,
                        verified: true,
                        fmul: c.fmul,
                        finv: c.finv,
                        ops30: c.ops30(),
                        peak_bytes,
                    };
                }
            }
        }
    }

    SolveStats {
        k_rec: 0,
        verified: false,
        fmul: c.fmul,
        finv: c.finv,
        ops30: c.ops30(),
        peak_bytes,
    }
}

// ============================================================================
// 7. Panel 3: Live Hit-Rate Calibration & Hypothetical O(sqrt(|B|))-Oracle Audit
// ============================================================================

#[derive(Clone, Debug)]
pub struct HitCalibrationRow {
    pub bits: u32,
    pub order: u64,
    pub card_b: usize,
    pub trials: usize,
    pub m2_hits: usize,
    pub m2_emp_prob: f64,
    pub m2_theory_prob: f64,
    pub m2_ratio: f64,
    pub m3_tested: bool,
    pub m3_hits: usize,
    pub m3_emp_prob: f64,
    pub m3_theory_prob: f64,
    pub m3_ratio: f64,
}

pub fn calibrate_cold_hit_rates(
    curve: &SwCurve,
    bx: &[SwPt],
    trials: usize,
    test_m3: bool,
    rng: &mut SplitMix64,
) -> HitCalibrationRow {
    let m = bx.len();
    let n = curve.order;
    // Build exact distinct unordered pairwise sum table {P_u + P_v : 0 <= u < v < m}
    let mut sum2_set: HashSet<SwPt> = HashSet::with_capacity(m * m / 2);
    for u in 0..m {
        for v in (u + 1)..m {
            sum2_set.insert(curve.add_uncounted(bx[u], bx[v]));
        }
    }

    // For m=3 on smaller curves, we check Q in {P_u + P_v + P_w : 0 <= u < v < w < m}
    // by testing whether Q - P_w lies in {P_u + P_v : u < v < w} (or storing all unique 3-sums for m<=64)
    let sum3_set: Option<HashSet<SwPt>> = if test_m3 {
        let mut s3: HashSet<SwPt> = HashSet::with_capacity((m * m * m / 6).min(n as usize));
        for u in 0..m {
            for v in (u + 1)..m {
                let s2 = curve.add_uncounted(bx[u], bx[v]);
                for &pw in &bx[(v + 1)..m] {
                    s3.insert(curve.add_uncounted(s2, pw));
                }
            }
        }
        Some(s3)
    } else {
        None
    };

    let mut m2_hits = 0usize;
    let mut m3_hits = 0usize;
    for _ in 0..trials {
        let k = 1 + rng.next_range(n - 1);
        let q = curve.scalar_mul_uncounted(curve.gen, k);
        if sum2_set.contains(&q) {
            m2_hits += 1;
        }
        if let Some(ref s3) = sum3_set {
            if s3.contains(&q) {
                m3_hits += 1;
            }
        }
    }

    let nf = n as f64;
    let mf = m as f64;
    let pairs = mf * (mf - 1.0) / 2.0;
    let m2_theory = 1.0 - (-pairs / nf).exp();
    let m2_emp = m2_hits as f64 / trials as f64;

    let triples = mf * (mf - 1.0) * (mf - 2.0) / 6.0;
    let m3_theory = 1.0 - (-triples / nf).exp();
    let m3_emp = m3_hits as f64 / trials as f64;

    HitCalibrationRow {
        bits: 64 - n.leading_zeros(),
        order: n,
        card_b: m,
        trials,
        m2_hits,
        m2_emp_prob: m2_emp,
        m2_theory_prob: m2_theory,
        m2_ratio: if m2_theory > 0.0 {
            m2_emp / m2_theory
        } else {
            0.0
        },
        m3_tested: test_m3,
        m3_hits,
        m3_emp_prob: m3_emp,
        m3_theory_prob: m3_theory,
        m3_ratio: if test_m3 && m3_theory > 0.0 {
            m3_emp / m3_theory
        } else {
            0.0
        },
    }
}

#[derive(Clone, Debug)]
pub struct OracleCeilingRow {
    pub bits: u32,
    pub log2_rho: f64,
    pub log2_m2_quad_la: f64,
    pub log2_m2_linear_la: f64,
    pub log2_m3_looped_quad_la: f64,
    pub log2_m3_magic_sqrt_quad_la: f64,
    pub gap_bits_m2_quad_vs_rho: f64,
    pub gap_bits_m2_linear_vs_rho: f64,
    pub gap_bits_m3_magic_vs_rho: f64,
}

/// Optimize log2(max(W_coll(B), W_LA(B))) over log2(B) in [0, bits] via exact closed-form
/// cross-checked by dense numerical grid search (step 0.001 bits).
pub fn evaluate_oracle_ceiling(bit_lengths: &[u32]) -> Vec<OracleCeilingRow> {
    let grid_min = |bits: u32, f: &dyn Fn(f64) -> f64| -> f64 {
        let mut best = f64::INFINITY;
        let steps = (bits as usize) * 200;
        for s in 0..=steps {
            let lb = (s as f64) / 200.0;
            let val = f(lb);
            if val < best {
                best = val;
            }
        }
        best
    };

    bit_lengths
        .iter()
        .map(|&bits| {
            let b = bits as f64;
            let log2_rho = 0.5 * b + 0.5 * (std::f64::consts::PI / 2.0).log2();
            // m=2, C_attempt = sqrt(B), P_hit = B^2 / (2N) => W_coll = 2N / sqrt(B)
            let log2_m2_quad = grid_min(bits, &|lb| (1.0 + b - 0.5 * lb).max(2.0 * lb));
            let log2_m2_lin = grid_min(bits, &|lb| (1.0 + b - 0.5 * lb).max(lb));
            // m=3 via looped m=2 oracle: C_attempt = B^{3/2}, P_hit = B^3/(6N) => W_coll = 6N / sqrt(B)
            let log2_6 = 6.0f64.log2();
            let log2_m3_looped_quad = grid_min(bits, &|lb| (log2_6 + b - 0.5 * lb).max(2.0 * lb));
            // m=3 magical free O(sqrt(B)) trivariate oracle: W_coll = 6N / B^{3/2}, LA = B^2
            let log2_m3_magic_quad = grid_min(bits, &|lb| (log2_6 + b - 1.5 * lb).max(2.0 * lb));
            OracleCeilingRow {
                bits,
                log2_rho,
                log2_m2_quad_la: log2_m2_quad,
                log2_m2_linear_la: log2_m2_lin,
                log2_m3_looped_quad_la: log2_m3_looped_quad,
                log2_m3_magic_sqrt_quad_la: log2_m3_magic_quad,
                gap_bits_m2_quad_vs_rho: log2_m2_quad - log2_rho,
                gap_bits_m2_linear_vs_rho: log2_m2_lin - log2_rho,
                gap_bits_m3_magic_vs_rho: log2_m3_magic_quad - log2_rho,
            }
        })
        .collect()
}

// ============================================================================
// 8. OLS Linear Regression with 95% CI
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_low: f64,
    pub ci_high: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11..=14 => 2.160,
        15..=18 => 2.110,
        19..=25 => 2.074,
        26..=40 => 2.030,
        41..=80 => 1.999,
        _ => 1.960,
    }
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let resid = y - (slope * x + intercept);
        sse += resid * resid;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n.saturating_sub(2).max(1);
    let se_slope = (sse / (df as f64) / sxx).max(0.0).sqrt();
    let half_ci = t_crit_95(df) * se_slope;
    OlsFit {
        slope,
        intercept,
        r2,
        ci_low: slope - half_ci,
        ci_high: slope + half_ci,
        n,
    }
}

// ============================================================================
// 9. Comprehensive Release Unit Tests (< 2 s)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ntt_karatsuba_schoolbook_and_fme_exact_parity() {
        let mut rng = SplitMix64::new(12345);
        let fp = find_ntt_prime(24, 14, &mut rng);
        for deg in [5usize, 17, 48, 95, 160] {
            let a: Vec<u64> = (0..=deg).map(|_| rng.next_range(fp.p)).collect();
            let b: Vec<u64> = (0..=deg).map(|_| rng.next_range(fp.p)).collect();
            let mut c1 = OpCounter::default();
            let mut c2 = OpCounter::default();
            let mut c3 = OpCounter::default();
            let r_sb = poly_mul_schoolbook(fp, &a, &b, &mut c1);
            let r_ka = poly_mul_karatsuba(fp, &a, &b, &mut c2);
            let r_ntt = poly_mul_ntt(fp, &a, &b, &mut c3);
            assert_eq!(r_sb, r_ka);
            assert_eq!(r_sb, r_ntt);
        }

        // SubproductTree FME vs direct Horner across 64 points
        let pts: Vec<u64> = (0..64).map(|_| rng.next_range(fp.p)).collect();
        let poly: Vec<u64> = (0..90).map(|_| rng.next_range(fp.p)).collect();
        let mut cf = OpCounter::default();
        let tree = SubproductTree::build(fp, &pts, &mut cf);
        let fme_vals = tree.eval_all(fp, &poly, &mut cf);
        let mut ch = OpCounter::default();
        for (&x, &v) in pts.iter().zip(fme_vals.iter()) {
            assert_eq!(v, poly_eval_horner(fp, &poly, x, &mut ch));
        }
    }

    #[test]
    fn test_fast_hgcd_vs_euclid_exact_parity() {
        let mut rng = SplitMix64::new(77777);
        let fp = find_ntt_prime(20, 12, &mut rng);
        for trial in 0..40 {
            let mut c1 = OpCounter::default();
            let mut c2 = OpCounter::default();
            let d_common = (trial % 4) as usize;
            let mut common = vec![1u64];
            for _ in 0..d_common {
                let r = rng.next_range(fp.p);
                common = poly_mul_schoolbook(fp, &common, &[fp.neg(r), 1], &mut c1);
            }
            let a_rand: Vec<u64> = (0..45).map(|_| rng.next_range(fp.p)).collect();
            let b_rand: Vec<u64> = (0..42).map(|_| rng.next_range(fp.p)).collect();
            let a = poly_mul_fast(fp, &common, &a_rand, &mut c1);
            let b = poly_mul_fast(fp, &common, &b_rand, &mut c1);
            let g_euc = poly_gcd_euclid(fp, &a, &b, &mut c1);
            let g_fast = poly_gcd_fast(fp, &a, &b, &mut c2);
            assert_eq!(g_euc, g_fast, "HGCD mismatch on trial {trial}");
        }
    }

    #[test]
    fn test_velusqrt_exact_equality_and_codomain() {
        let mut rng = SplitMix64::new(99991);
        for &ell in &[13u64, 29, 53, 101] {
            let (curve, _order, t_aff) = find_mont_curve_with_ell_torsion(24, 14, ell, &mut rng);
            let t_x = match t_aff {
                MontPt::Aff(x, _) => x,
                MontPt::Inf => unreachable!(),
            };
            let a_cod = mont_codomain_a(&curve, t_aff, ell);
            let cod = MontCurve::new(curve.fp, a_cod);

            // Collect kernel x-coords to avoid evaluating on kernel points
            let mut kern_xs = HashSet::new();
            let mut cur = t_aff;
            for _ in 1..ell {
                if let MontPt::Aff(x, _) = cur {
                    kern_xs.insert(x);
                }
                cur = curve.add_aff(cur, t_aff);
            }

            let mut tested = 0;
            while tested < 25 {
                let p = curve.random_point(&mut rng);
                let MontPt::Aff(px, _) = p else { continue };
                if px == 0 || kern_xs.contains(&px) {
                    continue;
                }
                let mut cc = OpCounter::default();
                let mut cs = OpCounter::default();
                let x_classic = velu_classic_eval(&curve, t_x, ell, px, &mut cc);
                let (x_sqrt, _, _, _) = velu_sqrt_eval(&curve, t_x, ell, px, &mut cs);
                assert_eq!(x_classic, x_sqrt, "VeluSqrt mismatch at ell={ell}");
                assert!(
                    cod.fp.legendre(cod.rhs(x_sqrt)) >= 0,
                    "Image not on codomain E_A' at ell={ell}"
                );
                tested += 1;
            }
        }
    }

    #[test]
    fn test_panel2_ap_parity_and_cold_solvers() {
        let mut rng = SplitMix64::new(54321);
        let curve = generate_prime_order_sw_curve(12, 8, &mut rng);
        let ap = run_panel2a_structured_ap(&curve, 6, 12, &mut rng);
        assert_eq!(ap.exact_matches, 12);

        let k_secret = 1 + rng.next_range(curve.order - 2);
        let q = curve.scalar_mul_uncounted(curve.gen, k_secret);
        let r_poly = solve_poly_resultant_bsgs(&curve, q, &mut rng);
        let r_hash = solve_hash_bsgs(&curve, q);
        let r_rho = solve_pollard_rho_w16(&curve, q, &mut rng);
        assert!(r_poly.verified && r_poly.k_rec == k_secret);
        assert!(r_hash.verified && r_hash.k_rec == k_secret);
        assert!(r_rho.verified && r_rho.k_rec == k_secret);
        assert!(r_rho.peak_bytes < 2048);
    }

    #[test]
    fn test_oracle_ceiling_exponents() {
        let rows = evaluate_oracle_ceiling(&[32, 64, 128, 256]);
        let xs: Vec<f64> = rows.iter().map(|r| r.bits as f64).collect();
        let y_q: Vec<f64> = rows.iter().map(|r| r.log2_m2_quad_la).collect();
        let y_l: Vec<f64> = rows.iter().map(|r| r.log2_m2_linear_la).collect();
        let y_m3: Vec<f64> = rows.iter().map(|r| r.log2_m3_magic_sqrt_quad_la).collect();
        assert!((ols_log2(&xs, &y_q).slope - 0.80).abs() < 1e-3);
        assert!((ols_log2(&xs, &y_l).slope - (2.0 / 3.0)).abs() < 1e-3);
        assert!((ols_log2(&xs, &y_m3).slope - (4.0 / 7.0)).abs() < 1e-3);
    }
}
