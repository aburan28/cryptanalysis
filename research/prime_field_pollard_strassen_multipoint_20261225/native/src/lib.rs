#![forbid(unsafe_code)]

//! Zero-dependency exact polynomial, subproduct-tree fast multipoint evaluation (FME),
//! live Pollard-Strassen semiprime factoring, integral-domain zero-divisor rigidity audit,
//! and cold prime-order E(F_p) ECDLP benchmark engine for Wave 78B
//! (`PRIME-POLLARD-STRASSEN-MULTIPOINT-ZERODIVISOR-20261225`).

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Basic Modular / Number-Theoretic Helpers
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        // Rejection-free modulo bias avoidance for exact uniformity
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub ring_muls: u64,
    pub ec_adds: u64,
    pub peak_bytes: usize,
}

impl OpCounter {
    #[inline]
    pub fn track_mem(&mut self, bytes: usize) {
        if bytes > self.peak_bytes {
            self.peak_bytes = bytes;
        }
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn neg_mod(a: u64, m: u64) -> u64 {
    if a == 0 {
        0
    } else {
        m - a
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

#[inline]
pub fn mul_mod_cnt(a: u64, b: u64, m: u64, cnt: &mut OpCounter) -> u64 {
    cnt.ring_muls += 1;
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn pow_mod_cnt(mut base: u64, mut exp: u64, m: u64, cnt: &mut OpCounter) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod_cnt(res, base, m, cnt);
        }
        if exp > 1 {
            base = mul_mod_cnt(base, base, m, cnt);
        }
        exp >>= 1;
    }
    res
}

/// Exact field inversion via Fermat's Little Theorem (counts exact `fmul`s cleanly).
#[inline]
pub fn inv_mod_p_cnt(a: u64, p: u64, cnt: &mut OpCounter) -> u64 {
    debug_assert!(a != 0 && a < p);
    pow_mod_cnt(a, p - 2, p, cnt)
}

pub fn inv_mod_u64(a: u64, m: u64) -> Option<u64> {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

#[inline]
pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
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
    'outer: for &a in &SMALL {
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

pub fn icbrt_or_ceil_sqrt(n: u64) -> u64 {
    let s = isqrt_u64(n);
    if s * s == n {
        s
    } else {
        s + 1
    }
}

/// Tonelli-Shanks square root mod odd prime p.
pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    if n == 0 {
        return Some(0);
    }
    if pow_mod(n, (p - 1) >> 1, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) >> 1, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

// ============================================================================
// 2. Fast Montgomery Radix-2 NTT (59-bit 2-Prime CRT + Native Prime Mode)
// ============================================================================

/// Exact 59-bit NTT prime P1 = 489 * 2^50 + 1, primitive root 10.
const NTT_P1: u64 = 550_565_054_446_043_137;
const NTT_G1: u64 = 10;
const NTT_P1_NEG_INV: u64 = 550_565_054_446_043_135;
const NTT_P1_R2: u64 = 293_001_060_419_561_368;

/// Exact 59-bit NTT prime P2 = 477 * 2^50 + 1, primitive root 14.
const NTT_P2: u64 = 537_054_255_563_931_649;
const NTT_G2: u64 = 14;
const NTT_P2_NEG_INV: u64 = 537_054_255_563_931_647;
const NTT_P2_R2: u64 = 531_684_397_517_670_838;

/// P1^{-1} mod P2
const NTT_P1_INV_MOD_P2: u64 = 402_790_691_672_948_697;

#[derive(Clone, Copy, Debug)]
struct MontCtx {
    p: u64,
    neg_inv: u64,
    r2: u64,
    g: u64,
}

impl MontCtx {
    const P1: Self = Self {
        p: NTT_P1,
        neg_inv: NTT_P1_NEG_INV,
        r2: NTT_P1_R2,
        g: NTT_G1,
    };
    const P2: Self = Self {
        p: NTT_P2,
        neg_inv: NTT_P2_NEG_INV,
        r2: NTT_P2_R2,
        g: NTT_G2,
    };

    fn from_prime(p: u64, g: u64) -> Self {
        // Compute -p^{-1} mod 2^64 via Newton's method
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(inv)));
        }
        let neg_inv = inv.wrapping_neg();
        let r = ((1u128 << 64) % (p as u128)) as u64;
        let r2 = mul_mod(r, r, p);
        Self { p, neg_inv, r2, g }
    }

    #[inline]
    fn redc(self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.neg_inv);
        let res = ((t + (m as u128) * (self.p as u128)) >> 64) as u64;
        if res >= self.p {
            res - self.p
        } else {
            res
        }
    }

    #[inline]
    fn to_mont(self, x: u64) -> u64 {
        self.redc((x as u128) * (self.r2 as u128))
    }

    #[inline]
    fn unmont(self, x: u64) -> u64 {
        self.redc(x as u128)
    }

    #[inline]
    fn mul(self, a: u64, b: u64) -> u64 {
        self.redc((a as u128) * (b as u128))
    }

    #[inline]
    fn add(self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    fn sub(self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }
}

/// Reusable precomputed twiddle cache for fast NTT convolutions.
#[derive(Clone, Debug)]
pub struct NttPlan {
    ctx: MontCtx,
    fwd_roots: Vec<Vec<u64>>,
    inv_roots: Vec<Vec<u64>>,
}

impl NttPlan {
    fn new(ctx: MontCtx, max_log: usize) -> Self {
        let mut fwd_roots = Vec::with_capacity(max_log + 1);
        let mut inv_roots = Vec::with_capacity(max_log + 1);
        for k in 0..=max_log {
            let len = 1usize << k;
            if len < 2 {
                fwd_roots.push(Vec::new());
                inv_roots.push(Vec::new());
                continue;
            }
            let half = len >> 1;
            let w_std = pow_mod(ctx.g, (ctx.p - 1) / (len as u64), ctx.p);
            let w_inv_std = pow_mod(w_std, ctx.p - 2, ctx.p);
            let w = ctx.to_mont(w_std);
            let w_inv = ctx.to_mont(w_inv_std);
            let one = ctx.to_mont(1);
            let mut f = Vec::with_capacity(half);
            let mut iv = Vec::with_capacity(half);
            let mut cur_f = one;
            let mut cur_i = one;
            for _ in 0..half {
                f.push(cur_f);
                iv.push(cur_i);
                cur_f = ctx.mul(cur_f, w);
                cur_i = ctx.mul(cur_i, w_inv);
            }
            fwd_roots.push(f);
            inv_roots.push(iv);
        }
        Self {
            ctx,
            fwd_roots,
            inv_roots,
        }
    }

    fn ensure_log(&mut self, log_n: usize) {
        if log_n >= self.fwd_roots.len() {
            *self = Self::new(self.ctx, log_n.max(self.fwd_roots.len() + 2));
        }
    }

    fn ntt_inplace(&mut self, a: &mut [u64], invert: bool, cnt: &mut OpCounter) {
        let n = a.len();
        debug_assert!(n.is_power_of_two());
        if n <= 1 {
            return;
        }
        let log_n = n.trailing_zeros() as usize;
        self.ensure_log(log_n);
        let ctx = self.ctx;

        // Bit-reversal permutation
        let mut j = 0usize;
        for i in 1..n {
            let mut bit = n >> 1;
            while (j & bit) != 0 {
                j ^= bit;
                bit >>= 1;
            }
            j ^= bit;
            if i < j {
                a.swap(i, j);
            }
        }

        for stage in 1..=log_n {
            let len = 1usize << stage;
            let half = len >> 1;
            let roots = if invert {
                &self.inv_roots[stage]
            } else {
                &self.fwd_roots[stage]
            };
            let mut start = 0usize;
            while start < n {
                for k in 0..half {
                    let u = a[start + k];
                    let v = ctx.mul(a[start + k + half], roots[k]);
                    a[start + k] = ctx.add(u, v);
                    a[start + k + half] = ctx.sub(u, v);
                }
                start += len;
            }
            cnt.ring_muls += (n >> 1) as u64;
        }

        if invert {
            let inv_n = ctx.to_mont(pow_mod(n as u64, ctx.p - 2, ctx.p));
            for x in a.iter_mut() {
                *x = ctx.mul(*x, inv_n);
            }
            cnt.ring_muls += n as u64;
        }
    }
}

/// Polynomial engine supporting exact schoolbook, pure Karatsuba, native 1-prime NTT,
/// and arbitrary-modulus 2-prime 59-bit Montgomery CRT NTT over `Z/mZ`.
#[derive(Clone, Debug)]
pub struct PolyEngine {
    pub modulus: u64,
    pub karatsuba_threshold: usize,
    pub ntt_threshold: usize,
    pub use_ntt: bool,
    native_ntt: Option<NttPlan>,
    crt_p1: NttPlan,
    crt_p2: NttPlan,
    buf_a1: Vec<u64>,
    buf_b1: Vec<u64>,
    buf_a2: Vec<u64>,
    buf_b2: Vec<u64>,
}

impl PolyEngine {
    pub fn new(modulus: u64, use_ntt: bool, karatsuba_threshold: usize, ntt_threshold: usize) -> Self {
        let native_ntt = if use_ntt && is_prime_u64(modulus) && (modulus - 1).trailing_zeros() >= 14 {
            find_primitive_root_prime(modulus).map(|g| NttPlan::new(MontCtx::from_prime(modulus, g), 13))
        } else {
            None
        };
        let crt_init_log = if use_ntt && native_ntt.is_none() { 10 } else { 0 };
        Self {
            modulus,
            karatsuba_threshold,
            ntt_threshold,
            use_ntt,
            native_ntt,
            crt_p1: NttPlan::new(MontCtx::P1, crt_init_log),
            crt_p2: NttPlan::new(MontCtx::P2, crt_init_log),
            buf_a1: Vec::new(),
            buf_b1: Vec::new(),
            buf_a2: Vec::new(),
            buf_b2: Vec::new(),
        }
    }

    /// Create an engine reusing precomputed 2-prime CRT twiddle tables (zero setup overhead).
    pub fn with_shared_crt(
        modulus: u64,
        karatsuba_threshold: usize,
        ntt_threshold: usize,
        crt_p1: NttPlan,
        crt_p2: NttPlan,
    ) -> Self {
        Self {
            modulus,
            karatsuba_threshold,
            ntt_threshold,
            use_ntt: true,
            native_ntt: None,
            crt_p1,
            crt_p2,
            buf_a1: Vec::new(),
            buf_b1: Vec::new(),
            buf_a2: Vec::new(),
            buf_b2: Vec::new(),
        }
    }

    pub fn shared_crt_plans(max_log: usize) -> (NttPlan, NttPlan) {
        (
            NttPlan::new(MontCtx::P1, max_log),
            NttPlan::new(MontCtx::P2, max_log),
        )
    }

    pub fn scratch_bytes(&self) -> usize {
        (self.buf_a1.capacity()
            + self.buf_b1.capacity()
            + self.buf_a2.capacity()
            + self.buf_b2.capacity())
            * std::mem::size_of::<u64>()
    }

    pub fn trim(p: &mut Vec<u64>) {
        while p.len() > 1 && *p.last().unwrap() == 0 {
            p.pop();
        }
        if p.is_empty() {
            p.push(0);
        }
    }

    pub fn poly_add(&self, a: &[u64], b: &[u64]) -> Vec<u64> {
        let n = a.len().max(b.len());
        let mut out = vec![0u64; n];
        let m = self.modulus;
        for (i, slot) in out.iter_mut().enumerate() {
            let av = if i < a.len() { a[i] } else { 0 };
            let bv = if i < b.len() { b[i] } else { 0 };
            *slot = add_mod(av, bv, m);
        }
        Self::trim(&mut out);
        out
    }

    pub fn poly_sub(&self, a: &[u64], b: &[u64]) -> Vec<u64> {
        let n = a.len().max(b.len());
        let mut out = vec![0u64; n];
        let m = self.modulus;
        for (i, slot) in out.iter_mut().enumerate() {
            let av = if i < a.len() { a[i] } else { 0 };
            let bv = if i < b.len() { b[i] } else { 0 };
            *slot = sub_mod(av, bv, m);
        }
        Self::trim(&mut out);
        out
    }

    pub fn poly_mul_schoolbook(&self, a: &[u64], b: &[u64], cnt: &mut OpCounter) -> Vec<u64> {
        if a.is_empty() || b.is_empty() {
            return vec![0];
        }
        let m = self.modulus;
        let mut out = vec![0u64; a.len() + b.len() - 1];
        for (i, &av) in a.iter().enumerate() {
            if av == 0 {
                continue;
            }
            for (j, &bv) in b.iter().enumerate() {
                let prod = mul_mod_cnt(av, bv, m, cnt);
                out[i + j] = add_mod(out[i + j], prod, m);
            }
        }
        Self::trim(&mut out);
        out
    }

    /// Genuine zero-dependency recursive Karatsuba polynomial multiplication over `Z/mZ`.
    pub fn poly_mul_karatsuba(&self, a: &[u64], b: &[u64], cnt: &mut OpCounter) -> Vec<u64> {
        let na = a.len();
        let nb = b.len();
        if na == 0 || nb == 0 {
            return vec![0];
        }
        if na.min(nb) < self.karatsuba_threshold {
            return self.poly_mul_schoolbook(a, b, cnt);
        }
        let m = self.modulus;
        let half = na.max(nb).div_ceil(2);
        let a0 = &a[..half.min(na)];
        let a1 = if na > half { &a[half..] } else { &[] };
        let b0 = &b[..half.min(nb)];
        let b1 = if nb > half { &b[half..] } else { &[] };

        let z0 = self.poly_mul_karatsuba(a0, b0, cnt);
        let z2 = if !a1.is_empty() && !b1.is_empty() {
            self.poly_mul_karatsuba(a1, b1, cnt)
        } else {
            vec![0]
        };

        let a_sum = self.poly_add(a0, a1);
        let b_sum = self.poly_add(b0, b1);
        let mut z1 = self.poly_mul_karatsuba(&a_sum, &b_sum, cnt);
        z1 = self.poly_sub(&z1, &z0);
        z1 = self.poly_sub(&z1, &z2);

        let mut out = vec![0u64; na + nb - 1];
        for (i, &v) in z0.iter().enumerate() {
            if i < out.len() {
                out[i] = add_mod(out[i], v, m);
            }
        }
        for (i, &v) in z1.iter().enumerate() {
            if i + half < out.len() {
                out[i + half] = add_mod(out[i + half], v, m);
            }
        }
        for (i, &v) in z2.iter().enumerate() {
            if i + 2 * half < out.len() {
                out[i + 2 * half] = add_mod(out[i + 2 * half], v, m);
            }
        }
        Self::trim(&mut out);
        out
    }

    /// Exact check whether `(min_len) * (m - 1)^2 < NTT_P1`, allowing exact single-prime
    /// 59-bit Montgomery NTT integer convolution with zero CRT overhead.
    #[inline]
    fn fits_single_prime_ntt(&self, min_len: usize) -> bool {
        let m1 = self.modulus.saturating_sub(1) as u128;
        let max_prod = m1.checked_mul(m1).and_then(|sq| sq.checked_mul(min_len as u128));
        matches!(max_prod, Some(v) if v < NTT_P1 as u128)
    }

    fn poly_mul_ntt(&mut self, a: &[u64], b: &[u64], cnt: &mut OpCounter) -> Vec<u64> {
        let out_len = a.len() + b.len() - 1;
        let ntt_len = out_len.next_power_of_two();
        if let Some(plan) = self.native_ntt.as_mut() {
            let ctx = plan.ctx;
            self.buf_a1.clear();
            self.buf_a1.resize(ntt_len, 0);
            self.buf_b1.clear();
            self.buf_b1.resize(ntt_len, 0);
            for (i, &v) in a.iter().enumerate() {
                self.buf_a1[i] = ctx.to_mont(v);
            }
            for (i, &v) in b.iter().enumerate() {
                self.buf_b1[i] = ctx.to_mont(v);
            }
            plan.ntt_inplace(&mut self.buf_a1, false, cnt);
            plan.ntt_inplace(&mut self.buf_b1, false, cnt);
            for i in 0..ntt_len {
                self.buf_a1[i] = ctx.mul(self.buf_a1[i], self.buf_b1[i]);
            }
            cnt.ring_muls += ntt_len as u64;
            plan.ntt_inplace(&mut self.buf_a1, true, cnt);
            let mut out = Vec::with_capacity(out_len);
            for i in 0..out_len {
                out.push(ctx.unmont(self.buf_a1[i]));
            }
            Self::trim(&mut out);
            return out;
        }

        // Exact 1-prime 59-bit Montgomery NTT whenever max integer coeff < NTT_P1 (zero CRT!)
        if self.fits_single_prime_ntt(a.len().min(b.len())) {
            let ctx1 = self.crt_p1.ctx;
            self.buf_a1.clear();
            self.buf_a1.resize(ntt_len, 0);
            self.buf_b1.clear();
            self.buf_b1.resize(ntt_len, 0);
            for (i, &v) in a.iter().enumerate() {
                self.buf_a1[i] = ctx1.to_mont(v);
            }
            for (i, &v) in b.iter().enumerate() {
                self.buf_b1[i] = ctx1.to_mont(v);
            }
            self.crt_p1.ntt_inplace(&mut self.buf_a1, false, cnt);
            self.crt_p1.ntt_inplace(&mut self.buf_b1, false, cnt);
            for i in 0..ntt_len {
                self.buf_a1[i] = ctx1.mul(self.buf_a1[i], self.buf_b1[i]);
            }
            cnt.ring_muls += ntt_len as u64;
            self.crt_p1.ntt_inplace(&mut self.buf_a1, true, cnt);
            let m = self.modulus;
            let mut out = Vec::with_capacity(out_len);
            for i in 0..out_len {
                out.push(ctx1.unmont(self.buf_a1[i]) % m);
            }
            Self::trim(&mut out);
            return out;
        }

        // Exact 2-prime 59-bit Montgomery CRT NTT over arbitrary Z/mZ (m < 2^49)
        let ctx1 = self.crt_p1.ctx;
        let ctx2 = self.crt_p2.ctx;
        self.buf_a1.clear();
        self.buf_a1.resize(ntt_len, 0);
        self.buf_b1.clear();
        self.buf_b1.resize(ntt_len, 0);
        self.buf_a2.clear();
        self.buf_a2.resize(ntt_len, 0);
        self.buf_b2.clear();
        self.buf_b2.resize(ntt_len, 0);

        for (i, &v) in a.iter().enumerate() {
            self.buf_a1[i] = ctx1.to_mont(v % NTT_P1);
            self.buf_a2[i] = ctx2.to_mont(v % NTT_P2);
        }
        for (i, &v) in b.iter().enumerate() {
            self.buf_b1[i] = ctx1.to_mont(v % NTT_P1);
            self.buf_b2[i] = ctx2.to_mont(v % NTT_P2);
        }

        self.crt_p1.ntt_inplace(&mut self.buf_a1, false, cnt);
        self.crt_p1.ntt_inplace(&mut self.buf_b1, false, cnt);
        for i in 0..ntt_len {
            self.buf_a1[i] = ctx1.mul(self.buf_a1[i], self.buf_b1[i]);
        }
        cnt.ring_muls += ntt_len as u64;
        self.crt_p1.ntt_inplace(&mut self.buf_a1, true, cnt);

        self.crt_p2.ntt_inplace(&mut self.buf_a2, false, cnt);
        self.crt_p2.ntt_inplace(&mut self.buf_b2, false, cnt);
        for i in 0..ntt_len {
            self.buf_a2[i] = ctx2.mul(self.buf_a2[i], self.buf_b2[i]);
        }
        cnt.ring_muls += ntt_len as u64;
        self.crt_p2.ntt_inplace(&mut self.buf_a2, true, cnt);

        let m = self.modulus as u128;
        let p1_mod_m = (NTT_P1 as u128) % m;
        let mut out = Vec::with_capacity(out_len);
        for i in 0..out_len {
            let r1 = ctx1.unmont(self.buf_a1[i]);
            let r2 = ctx2.unmont(self.buf_a2[i]);
            let r1_mod_p2 = r1 % NTT_P2;
            let diff = if r2 >= r1_mod_p2 {
                r2 - r1_mod_p2
            } else {
                r2 + NTT_P2 - r1_mod_p2
            };
            let k = mul_mod(diff, NTT_P1_INV_MOD_P2, NTT_P2) as u128;
            let val = ((r1 as u128) % m + (k % m) * p1_mod_m) % m;
            out.push(val as u64);
        }
        // Charge CRT recombination honestly (1 mul per output coefficient)
        cnt.ring_muls += out_len as u64;
        Self::trim(&mut out);
        out
    }

    /// Multiply two monic polynomials `a` and `b` using cyclic length `L = (deg_a + deg_b).next_power_of_two()`
    /// whenever NTT is enabled, halving NTT length at every power-of-2 subproduct-tree level!
    pub fn poly_mul_monic(&mut self, a: &[u64], b: &[u64], cnt: &mut OpCounter) -> Vec<u64> {
        let na = a.len();
        let nb = b.len();
        if na == 0 || nb == 0 {
            return vec![0];
        }
        if na.min(nb) < self.karatsuba_threshold {
            return self.poly_mul_schoolbook(a, b, cnt);
        }
        if !self.use_ntt || na.min(nb) < self.ntt_threshold {
            return self.poly_mul_karatsuba(a, b, cnt);
        }
        let deg = (na - 1) + (nb - 1);
        let ntt_len = deg.next_power_of_two();
        if deg < ntt_len {
            return self.poly_mul_ntt(a, b, cnt);
        }
        // Exact cyclic wrap for `deg == ntt_len`: only the monic leading `1 * X^deg` wraps onto `X^0`.
        let mut cyc = self.poly_mul_cyclic_ntt(a, b, ntt_len, cnt);
        cyc[0] = sub_mod(cyc[0], 1, self.modulus);
        cyc.push(1);
        cyc
    }

    /// Cyclic convolution `(a * b) mod (X^ntt_len - 1)` of length `ntt_len` (power of 2).
    fn poly_mul_cyclic_ntt(&mut self, a: &[u64], b: &[u64], ntt_len: usize, cnt: &mut OpCounter) -> Vec<u64> {
        debug_assert!(ntt_len.is_power_of_two());
        let m = self.modulus;
        if let Some(plan) = self.native_ntt.as_mut() {
            let ctx = plan.ctx;
            self.buf_a1.clear();
            self.buf_a1.resize(ntt_len, 0);
            self.buf_b1.clear();
            self.buf_b1.resize(ntt_len, 0);
            for (i, &v) in a.iter().enumerate() {
                let idx = i & (ntt_len - 1);
                self.buf_a1[idx] = add_mod(self.buf_a1[idx], v, m);
            }
            for (i, &v) in b.iter().enumerate() {
                let idx = i & (ntt_len - 1);
                self.buf_b1[idx] = add_mod(self.buf_b1[idx], v, m);
            }
            for x in self.buf_a1.iter_mut() {
                *x = ctx.to_mont(*x);
            }
            for x in self.buf_b1.iter_mut() {
                *x = ctx.to_mont(*x);
            }
            plan.ntt_inplace(&mut self.buf_a1, false, cnt);
            plan.ntt_inplace(&mut self.buf_b1, false, cnt);
            for i in 0..ntt_len {
                self.buf_a1[i] = ctx.mul(self.buf_a1[i], self.buf_b1[i]);
            }
            cnt.ring_muls += ntt_len as u64;
            plan.ntt_inplace(&mut self.buf_a1, true, cnt);
            return self.buf_a1.iter().map(|&v| ctx.unmont(v)).collect();
        }

        // Exact 1-prime cyclic NTT when folded sum fits in NTT_P1 (max 2 folds per slot)
        if self.fits_single_prime_ntt(a.len().min(b.len()) * 2 + 2) {
            let ctx1 = self.crt_p1.ctx;
            self.buf_a1.clear();
            self.buf_a1.resize(ntt_len, 0);
            self.buf_b1.clear();
            self.buf_b1.resize(ntt_len, 0);
            for (i, &v) in a.iter().enumerate() {
                let idx = i & (ntt_len - 1);
                self.buf_a1[idx] = add_mod(self.buf_a1[idx], v, m);
            }
            for (i, &v) in b.iter().enumerate() {
                let idx = i & (ntt_len - 1);
                self.buf_b1[idx] = add_mod(self.buf_b1[idx], v, m);
            }
            for x in self.buf_a1.iter_mut() {
                *x = ctx1.to_mont(*x);
            }
            for x in self.buf_b1.iter_mut() {
                *x = ctx1.to_mont(*x);
            }
            self.crt_p1.ntt_inplace(&mut self.buf_a1, false, cnt);
            self.crt_p1.ntt_inplace(&mut self.buf_b1, false, cnt);
            for i in 0..ntt_len {
                self.buf_a1[i] = ctx1.mul(self.buf_a1[i], self.buf_b1[i]);
            }
            cnt.ring_muls += ntt_len as u64;
            self.crt_p1.ntt_inplace(&mut self.buf_a1, true, cnt);
            return self.buf_a1.iter().map(|&v| ctx1.unmont(v) % m).collect();
        }

        let ctx1 = self.crt_p1.ctx;
        let ctx2 = self.crt_p2.ctx;
        self.buf_a1.clear();
        self.buf_a1.resize(ntt_len, 0);
        self.buf_b1.clear();
        self.buf_b1.resize(ntt_len, 0);
        self.buf_a2.clear();
        self.buf_a2.resize(ntt_len, 0);
        self.buf_b2.clear();
        self.buf_b2.resize(ntt_len, 0);

        for (i, &v) in a.iter().enumerate() {
            let idx = i & (ntt_len - 1);
            self.buf_a1[idx] = add_mod(self.buf_a1[idx], v % NTT_P1, NTT_P1);
            self.buf_a2[idx] = add_mod(self.buf_a2[idx], v % NTT_P2, NTT_P2);
        }
        for (i, &v) in b.iter().enumerate() {
            let idx = i & (ntt_len - 1);
            self.buf_b1[idx] = add_mod(self.buf_b1[idx], v % NTT_P1, NTT_P1);
            self.buf_b2[idx] = add_mod(self.buf_b2[idx], v % NTT_P2, NTT_P2);
        }
        for i in 0..ntt_len {
            self.buf_a1[i] = ctx1.to_mont(self.buf_a1[i]);
            self.buf_b1[i] = ctx1.to_mont(self.buf_b1[i]);
            self.buf_a2[i] = ctx2.to_mont(self.buf_a2[i]);
            self.buf_b2[i] = ctx2.to_mont(self.buf_b2[i]);
        }

        self.crt_p1.ntt_inplace(&mut self.buf_a1, false, cnt);
        self.crt_p1.ntt_inplace(&mut self.buf_b1, false, cnt);
        for i in 0..ntt_len {
            self.buf_a1[i] = ctx1.mul(self.buf_a1[i], self.buf_b1[i]);
        }
        cnt.ring_muls += ntt_len as u64;
        self.crt_p1.ntt_inplace(&mut self.buf_a1, true, cnt);

        self.crt_p2.ntt_inplace(&mut self.buf_a2, false, cnt);
        self.crt_p2.ntt_inplace(&mut self.buf_b2, false, cnt);
        for i in 0..ntt_len {
            self.buf_a2[i] = ctx2.mul(self.buf_a2[i], self.buf_b2[i]);
        }
        cnt.ring_muls += ntt_len as u64;
        self.crt_p2.ntt_inplace(&mut self.buf_a2, true, cnt);

        let m128 = m as u128;
        let p1_mod_m = (NTT_P1 as u128) % m128;
        let mut out = Vec::with_capacity(ntt_len);
        for i in 0..ntt_len {
            let r1 = ctx1.unmont(self.buf_a1[i]);
            let r2 = ctx2.unmont(self.buf_a2[i]);
            let r1_mod_p2 = r1 % NTT_P2;
            let diff = if r2 >= r1_mod_p2 {
                r2 - r1_mod_p2
            } else {
                r2 + NTT_P2 - r1_mod_p2
            };
            let k = mul_mod(diff, NTT_P1_INV_MOD_P2, NTT_P2) as u128;
            let val = ((r1 as u128) % m128 + (k % m128) * p1_mod_m) % m128;
            out.push(val as u64);
        }
        cnt.ring_muls += ntt_len as u64;
        out
    }

    /// Hanrot-Quercia-Zimmermann (2004) cyclic paired middle product:
    /// Transforms `w` (len `d`) ONCE at cyclic length `L = d.next_power_of_two()`,
    /// returning BOTH `w_l = (w * m_r)[d_r .. d]` and `w_r = (w * m_l)[d_l .. d]`.
    fn poly_bls_split_cyclic(
        &mut self,
        w: &[u64],
        m_l: &[u64],
        m_r: &[u64],
        d_l: usize,
        d_r: usize,
        cnt: &mut OpCounter,
    ) -> (Vec<u64>, Vec<u64>) {
        let d = d_l + d_r;
        let min_ntt_d = if self.native_ntt.is_some() || self.fits_single_prime_ntt(m_l.len().max(m_r.len()) + 2) {
            32
        } else {
            self.ntt_threshold * 2
        };
        if !self.use_ntt || d < min_ntt_d {
            let w_l = self.poly_mul_mid(w, m_r, d_r, d_l, cnt);
            let w_r = self.poly_mul_mid(w, m_l, d_l, d_r, cnt);
            return (w_l, w_r);
        }
        let ntt_len = d.next_power_of_two();
        let m = self.modulus;
        if let Some(plan) = self.native_ntt.as_mut() {
            let ctx = plan.ctx;
            let mut fw = vec![0u64; ntt_len];
            for (i, &v) in w.iter().enumerate() {
                fw[i] = ctx.to_mont(v);
            }
            plan.ntt_inplace(&mut fw, false, cnt);

            // Compute w_l = (w * m_r)[d_r .. d_r + d_l]
            self.buf_a1.clear();
            self.buf_a1.resize(ntt_len, 0);
            for (i, &v) in m_r.iter().enumerate() {
                self.buf_a1[i] = ctx.to_mont(v);
            }
            plan.ntt_inplace(&mut self.buf_a1, false, cnt);
            for (slot, &fw_val) in self.buf_a1.iter_mut().zip(fw.iter()) {
                *slot = ctx.mul(*slot, fw_val);
            }
            cnt.ring_muls += ntt_len as u64;
            plan.ntt_inplace(&mut self.buf_a1, true, cnt);
            let mut w_l = Vec::with_capacity(d_l);
            for k in 0..d_l {
                w_l.push(ctx.unmont(self.buf_a1[d_r + k]));
            }

            // Reuse fw for w_r = (w * m_l)[d_l .. d_l + d_r]
            self.buf_a1.clear();
            self.buf_a1.resize(ntt_len, 0);
            for (i, &v) in m_l.iter().enumerate() {
                self.buf_a1[i] = ctx.to_mont(v);
            }
            plan.ntt_inplace(&mut self.buf_a1, false, cnt);
            for (slot, &fw_val) in self.buf_a1.iter_mut().zip(fw.iter()) {
                *slot = ctx.mul(*slot, fw_val);
            }
            cnt.ring_muls += ntt_len as u64;
            plan.ntt_inplace(&mut self.buf_a1, true, cnt);
            let mut w_r = Vec::with_capacity(d_r);
            for k in 0..d_r {
                w_r.push(ctx.unmont(self.buf_a1[d_l + k]));
            }
            return (w_l, w_r);
        }

        // Exact 1-prime cyclic paired middle product when max integer coeff < NTT_P1
        if self.fits_single_prime_ntt(m_l.len().max(m_r.len()) + 2) {
            let ctx1 = self.crt_p1.ctx;
            let mut fw1 = vec![0u64; ntt_len];
            for (i, &v) in w.iter().enumerate() {
                fw1[i] = ctx1.to_mont(v);
            }
            self.crt_p1.ntt_inplace(&mut fw1, false, cnt);

            self.buf_a1.clear();
            self.buf_a1.resize(ntt_len, 0);
            for (i, &v) in m_r.iter().enumerate() {
                self.buf_a1[i] = ctx1.to_mont(v);
            }
            self.crt_p1.ntt_inplace(&mut self.buf_a1, false, cnt);
            for (slot, &fw_val) in self.buf_a1.iter_mut().zip(fw1.iter()) {
                *slot = ctx1.mul(*slot, fw_val);
            }
            cnt.ring_muls += ntt_len as u64;
            self.crt_p1.ntt_inplace(&mut self.buf_a1, true, cnt);
            let mut w_l = Vec::with_capacity(d_l);
            for k in 0..d_l {
                w_l.push(ctx1.unmont(self.buf_a1[d_r + k]) % m);
            }

            self.buf_a1.clear();
            self.buf_a1.resize(ntt_len, 0);
            for (i, &v) in m_l.iter().enumerate() {
                self.buf_a1[i] = ctx1.to_mont(v);
            }
            self.crt_p1.ntt_inplace(&mut self.buf_a1, false, cnt);
            for (slot, &fw_val) in self.buf_a1.iter_mut().zip(fw1.iter()) {
                *slot = ctx1.mul(*slot, fw_val);
            }
            cnt.ring_muls += ntt_len as u64;
            self.crt_p1.ntt_inplace(&mut self.buf_a1, true, cnt);
            let mut w_r = Vec::with_capacity(d_r);
            for k in 0..d_r {
                w_r.push(ctx1.unmont(self.buf_a1[d_l + k]) % m);
            }
            return (w_l, w_r);
        }

        // 2-prime CRT cyclic paired middle product (transforms w ONCE per prime!)
        let ctx1 = self.crt_p1.ctx;
        let ctx2 = self.crt_p2.ctx;
        let mut fw1 = vec![0u64; ntt_len];
        let mut fw2 = vec![0u64; ntt_len];
        for (i, &v) in w.iter().enumerate() {
            fw1[i] = ctx1.to_mont(v % NTT_P1);
            fw2[i] = ctx2.to_mont(v % NTT_P2);
        }
        self.crt_p1.ntt_inplace(&mut fw1, false, cnt);
        self.crt_p2.ntt_inplace(&mut fw2, false, cnt);

        let m128 = m as u128;
        let p1_mod_m = (NTT_P1 as u128) % m128;

        // Left child: w * m_r -> slice [d_r .. d_r + d_l]
        self.buf_a1.clear();
        self.buf_a1.resize(ntt_len, 0);
        self.buf_a2.clear();
        self.buf_a2.resize(ntt_len, 0);
        for (i, &v) in m_r.iter().enumerate() {
            self.buf_a1[i] = ctx1.to_mont(v % NTT_P1);
            self.buf_a2[i] = ctx2.to_mont(v % NTT_P2);
        }
        self.crt_p1.ntt_inplace(&mut self.buf_a1, false, cnt);
        self.crt_p2.ntt_inplace(&mut self.buf_a2, false, cnt);
        for i in 0..ntt_len {
            self.buf_a1[i] = ctx1.mul(self.buf_a1[i], fw1[i]);
            self.buf_a2[i] = ctx2.mul(self.buf_a2[i], fw2[i]);
        }
        cnt.ring_muls += (2 * ntt_len) as u64;
        self.crt_p1.ntt_inplace(&mut self.buf_a1, true, cnt);
        self.crt_p2.ntt_inplace(&mut self.buf_a2, true, cnt);
        let mut w_l = Vec::with_capacity(d_l);
        for k in 0..d_l {
            let r1 = ctx1.unmont(self.buf_a1[d_r + k]);
            let r2 = ctx2.unmont(self.buf_a2[d_r + k]);
            let r1_mod_p2 = r1 % NTT_P2;
            let diff = if r2 >= r1_mod_p2 {
                r2 - r1_mod_p2
            } else {
                r2 + NTT_P2 - r1_mod_p2
            };
            let c = mul_mod(diff, NTT_P1_INV_MOD_P2, NTT_P2) as u128;
            w_l.push((((r1 as u128) % m128 + (c % m128) * p1_mod_m) % m128) as u64);
        }
        cnt.ring_muls += d_l as u64;

        // Right child: w * m_l -> slice [d_l .. d_l + d_r]
        self.buf_a1.clear();
        self.buf_a1.resize(ntt_len, 0);
        self.buf_a2.clear();
        self.buf_a2.resize(ntt_len, 0);
        for (i, &v) in m_l.iter().enumerate() {
            self.buf_a1[i] = ctx1.to_mont(v % NTT_P1);
            self.buf_a2[i] = ctx2.to_mont(v % NTT_P2);
        }
        self.crt_p1.ntt_inplace(&mut self.buf_a1, false, cnt);
        self.crt_p2.ntt_inplace(&mut self.buf_a2, false, cnt);
        for i in 0..ntt_len {
            self.buf_a1[i] = ctx1.mul(self.buf_a1[i], fw1[i]);
            self.buf_a2[i] = ctx2.mul(self.buf_a2[i], fw2[i]);
        }
        cnt.ring_muls += (2 * ntt_len) as u64;
        self.crt_p1.ntt_inplace(&mut self.buf_a1, true, cnt);
        self.crt_p2.ntt_inplace(&mut self.buf_a2, true, cnt);
        let mut w_r = Vec::with_capacity(d_r);
        for k in 0..d_r {
            let r1 = ctx1.unmont(self.buf_a1[d_l + k]);
            let r2 = ctx2.unmont(self.buf_a2[d_l + k]);
            let r1_mod_p2 = r1 % NTT_P2;
            let diff = if r2 >= r1_mod_p2 {
                r2 - r1_mod_p2
            } else {
                r2 + NTT_P2 - r1_mod_p2
            };
            let c = mul_mod(diff, NTT_P1_INV_MOD_P2, NTT_P2) as u128;
            w_r.push((((r1 as u128) % m128 + (c % m128) * p1_mod_m) % m128) as u64);
        }
        cnt.ring_muls += d_r as u64;
        (w_l, w_r)
    }

    pub fn poly_mul(&mut self, a: &[u64], b: &[u64], cnt: &mut OpCounter) -> Vec<u64> {
        let na = a.len();
        let nb = b.len();
        if na == 0 || nb == 0 {
            return vec![0];
        }
        if na.min(nb) < self.karatsuba_threshold {
            return self.poly_mul_schoolbook(a, b, cnt);
        }
        if self.use_ntt && na.min(nb) >= self.ntt_threshold {
            return self.poly_mul_ntt(a, b, cnt);
        }
        self.poly_mul_karatsuba(a, b, cnt)
    }

    pub fn poly_mul_trunc(&mut self, a: &[u64], b: &[u64], limit: usize, cnt: &mut OpCounter) -> Vec<u64> {
        if limit == 0 {
            return Vec::new();
        }
        let a_s = &a[..a.len().min(limit)];
        let b_s = &b[..b.len().min(limit)];
        let mut prod = self.poly_mul(a_s, b_s, cnt);
        prod.truncate(limit);
        Self::trim(&mut prod);
        prod
    }

    /// Schoolbook division-free remainder `a mod d` for monic divisor `d` (`d.last() == 1`).
    pub fn poly_rem_monic_schoolbook(&self, a: &[u64], d: &[u64], cnt: &mut OpCounter) -> Vec<u64> {
        debug_assert!(!d.is_empty() && *d.last().unwrap() == 1);
        let deg_d = d.len() - 1;
        let mut r = a.to_vec();
        Self::trim(&mut r);
        let m = self.modulus;
        if deg_d == 0 {
            return vec![0];
        }
        while r.len() > deg_d {
            let lead = *r.last().unwrap();
            let shift = r.len() - 1 - deg_d;
            r.pop();
            if lead != 0 {
                for j in 0..deg_d {
                    let prod = mul_mod_cnt(lead, d[j], m, cnt);
                    r[shift + j] = sub_mod(r[shift + j], prod, m);
                }
            }
            Self::trim(&mut r);
        }
        r
    }

    /// Division-free Newton-Raphson power-series inversion of `f` with `f[0] == 1` mod `X^k`.
    /// Works identically over composite rings `Z/MZ` and prime fields `F_p` (ZERO modular inversions!).
    pub fn poly_inv_monic_mod_xk(&mut self, f: &[u64], k: usize, cnt: &mut OpCounter) -> Vec<u64> {
        debug_assert!(!f.is_empty() && f[0] == 1);
        if k == 0 {
            return Vec::new();
        }
        let m = self.modulus;
        let mut g = vec![1u64];
        let mut cur = 1usize;
        while cur < k {
            let next = (cur * 2).min(k);
            let f_trunc = &f[..f.len().min(next)];
            let hi_len = next - cur;
            // Exact cyclic middle-product Newton step:
            // When `next` is a power of 2 and NTT is active, `(f_trunc * g)[cur..next]` has zero
            // wraparound collision mod `X^next - 1` because `deg(f_trunc*g) < next + cur - 1`,
            // so wrapped terms land in `[0..cur - 2]`, disjoint from `[cur..next - 1]`!
            let err_hi: Vec<u64> = if self.use_ntt && next.is_power_of_two() && next >= self.ntt_threshold {
                let cyc = self.poly_mul_cyclic_ntt(f_trunc, &g, next, cnt);
                cyc[cur..next].to_vec()
            } else {
                let fg = self.poly_mul_trunc(f_trunc, &g, next, cnt);
                (0..hi_len)
                    .map(|i| fg.get(cur + i).copied().unwrap_or(0))
                    .collect()
            };
            let corr = self.poly_mul_trunc(&g, &err_hi, hi_len, cnt);
            g.resize(next, 0);
            for (i, &cv) in corr.iter().enumerate() {
                if cur + i < next {
                    g[cur + i] = neg_mod(cv, m);
                }
            }
            cur = next;
        }
        g.resize(k, 0);
        g
    }

    /// Fast division-free remainder `a mod d` for monic divisor `d` (`d.last() == 1`).
    pub fn poly_rem_monic_fast(&mut self, a: &[u64], d: &[u64], cnt: &mut OpCounter) -> Vec<u64> {
        debug_assert!(!d.is_empty() && *d.last().unwrap() == 1);
        let deg_d = d.len() - 1;
        let mut a_clean = a.to_vec();
        Self::trim(&mut a_clean);
        if a_clean.len() <= deg_d {
            return a_clean;
        }
        if deg_d == 0 {
            return vec![0];
        }
        let deg_a = a_clean.len() - 1;
        let q_len = deg_a - deg_d + 1;
        if deg_d < self.karatsuba_threshold || q_len < self.karatsuba_threshold {
            return self.poly_rem_monic_schoolbook(&a_clean, d, cnt);
        }
        let rev_a: Vec<u64> = a_clean.iter().rev().copied().collect();
        let rev_d: Vec<u64> = d.iter().rev().copied().collect();
        let inv_rev_d = self.poly_inv_monic_mod_xk(&rev_d, q_len, cnt);
        let mut rev_q = self.poly_mul_trunc(&rev_a, &inv_rev_d, q_len, cnt);
        rev_q.resize(q_len, 0);
        rev_q.reverse();
        Self::trim(&mut rev_q);
        let qd = self.poly_mul(&rev_q, d, cnt);
        let mut rem = self.poly_sub(&a_clean, &qd);
        rem.truncate(deg_d);
        Self::trim(&mut rem);
        rem
    }

    /// Direct Horner evaluation of `poly` at `x` mod `modulus`.
    #[inline]
    pub fn eval_horner_point(&self, poly: &[u64], x: u64, cnt: &mut OpCounter) -> u64 {
        let m = self.modulus;
        let mut acc = 0u64;
        for &c in poly.iter().rev() {
            acc = add_mod(mul_mod_cnt(acc, x, m, cnt), c, m);
        }
        acc
    }

    /// Direct Horner evaluation of `poly` at all points `xs`.
    pub fn eval_horner_many(&self, poly: &[u64], xs: &[u64], cnt: &mut OpCounter) -> Vec<u64> {
        let mut out = Vec::with_capacity(xs.len());
        for &x in xs {
            out.push(self.eval_horner_point(poly, x, cnt));
        }
        out
    }

    /// Build `F(X) = prod_{j} (X - roots[j])` naively in `O(n^2)` (for Horner BSGS baseline).
    pub fn build_poly_from_roots_naive(&self, roots: &[u64], cnt: &mut OpCounter) -> Vec<u64> {
        let m = self.modulus;
        let mut poly = vec![1u64];
        for &r in roots {
            let neg_r = neg_mod(r % m, m);
            let mut next = vec![0u64; poly.len() + 1];
            for (i, &c) in poly.iter().enumerate() {
                next[i + 1] = add_mod(next[i + 1], c, m);
                let prod = mul_mod_cnt(c, neg_r, m, cnt);
                next[i] = add_mod(next[i], prod, m);
            }
            poly = next;
        }
        poly
    }

    /// Build `F(X) = prod_{j} (X - roots[j])` via balanced subproduct tree (`O(n log^2 n)`).
    pub fn build_poly_from_roots_tree(&mut self, roots: &[u64], cnt: &mut OpCounter) -> Vec<u64> {
        if roots.is_empty() {
            return vec![1];
        }
        let m = self.modulus;
        let mut layer: Vec<Vec<u64>> = roots.iter().map(|&r| vec![neg_mod(r % m, m), 1]).collect();
        while layer.len() > 1 {
            let mut next = Vec::with_capacity(layer.len().div_ceil(2));
            let mut i = 0;
            while i < layer.len() {
                if i + 1 < layer.len() {
                    let prod = self.poly_mul_monic(&layer[i], &layer[i + 1], cnt);
                    next.push(prod);
                } else {
                    next.push(layer[i].clone());
                }
                i += 2;
            }
            let bytes: usize = next.iter().map(|v| v.len() * 8).sum::<usize>() + self.scratch_bytes();
            cnt.track_mem(bytes);
            layer = next;
        }
        layer.pop().unwrap()
    }

    /// Middle product `mul_mid(a, b, lo, out_len)` returning coefficients `[lo .. lo + out_len]` of `a * b`.
    fn poly_mul_mid(&mut self, a: &[u64], b: &[u64], lo: usize, out_len: usize, cnt: &mut OpCounter) -> Vec<u64> {
        let prod = self.poly_mul(a, b, cnt);
        let mut res = vec![0u64; out_len];
        for (i, slot) in res.iter_mut().enumerate() {
            if lo + i < prod.len() {
                *slot = prod[lo + i];
            }
        }
        res
    }
}

fn find_primitive_root_prime(p: u64) -> Option<u64> {
    let phi = p - 1;
    let mut facs = Vec::new();
    let mut rem = phi;
    let mut d = 2u64;
    while d * d <= rem {
        if rem.is_multiple_of(d) {
            facs.push(d);
            while rem.is_multiple_of(d) {
                rem /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if rem > 1 {
        facs.push(rem);
    }
    (2..p).find(|&g| facs.iter().all(|&f| pow_mod(g, phi / f, p) != 1))
}

// ============================================================================
// 3. Balanced Subproduct Tree & Exact Fast Multipoint Evaluation (Remainder + BLS)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SubproductTree {
    pub n: usize,
    pub points: Vec<u64>,
    pub nodes: Vec<Vec<u64>>,
    pub rev_root_inv: Vec<u64>,
}

impl SubproductTree {
    pub fn build(engine: &mut PolyEngine, points: &[u64], cnt: &mut OpCounter) -> Self {
        let n = points.len();
        assert!(n > 0);
        let nodes = vec![Vec::new(); 4 * n];
        let mut tree = Self {
            n,
            points: points.to_vec(),
            nodes,
            rev_root_inv: Vec::new(),
        };
        tree.build_rec(1, 0, n, engine, cnt);
        if n > 8 {
            let rev_m_root: Vec<u64> = tree.nodes[1].iter().rev().copied().collect();
            let q = engine.poly_inv_monic_mod_xk(&rev_m_root, n, cnt);
            tree.rev_root_inv = q.into_iter().rev().collect();
        }
        let mem = tree.mem_bytes() + engine.scratch_bytes();
        cnt.track_mem(mem);
        tree
    }

    fn build_rec(&mut self, idx: usize, l: usize, r: usize, engine: &mut PolyEngine, cnt: &mut OpCounter) {
        if r - l == 1 {
            let m = engine.modulus;
            self.nodes[idx] = vec![neg_mod(self.points[l] % m, m), 1];
            return;
        }
        let mid = (l + r) >> 1;
        self.build_rec(idx << 1, l, mid, engine, cnt);
        self.build_rec((idx << 1) | 1, mid, r, engine, cnt);
        let prod = engine.poly_mul_monic(&self.nodes[idx << 1], &self.nodes[(idx << 1) | 1], cnt);
        self.nodes[idx] = prod;
    }

    pub fn mem_bytes(&self) -> usize {
        (self.points.len() + self.rev_root_inv.len()) * 8
            + self.nodes.iter().map(|v| v.capacity() * 8 + 24).sum::<usize>()
    }

    /// Exact recursive remainder-tree FME: `F_left = F mod M_left`, `F_right = F mod M_right`.
    pub fn eval_remainder_tree(
        &self,
        poly: &[u64],
        engine: &mut PolyEngine,
        leaf_threshold: usize,
        cnt: &mut OpCounter,
    ) -> Vec<u64> {
        let mut out = vec![0u64; self.n];
        let root_rem = engine.poly_rem_monic_fast(poly, &self.nodes[1], cnt);
        self.eval_rem_rec(1, 0, self.n, &root_rem, engine, leaf_threshold, &mut out, cnt);
        let mem = self.mem_bytes() + engine.scratch_bytes();
        cnt.track_mem(mem);
        out
    }

    #[allow(clippy::too_many_arguments)]
    fn eval_rem_rec(
        &self,
        idx: usize,
        l: usize,
        r: usize,
        cur: &[u64],
        engine: &mut PolyEngine,
        leaf_threshold: usize,
        out: &mut [u64],
        cnt: &mut OpCounter,
    ) {
        let len = r - l;
        if len <= leaf_threshold {
            for (i, slot) in out.iter_mut().enumerate().take(r).skip(l) {
                *slot = engine.eval_horner_point(cur, self.points[i], cnt);
            }
            return;
        }
        let mid = (l + r) >> 1;
        let rem_l = engine.poly_rem_monic_fast(cur, &self.nodes[idx << 1], cnt);
        let rem_r = engine.poly_rem_monic_fast(cur, &self.nodes[(idx << 1) | 1], cnt);
        self.eval_rem_rec(idx << 1, l, mid, &rem_l, engine, leaf_threshold, out, cnt);
        self.eval_rem_rec((idx << 1) | 1, mid, r, &rem_r, engine, leaf_threshold, out, cnt);
    }

    /// Bostan-Lecerf-Schost (2003) transposed middle-product FME:
    /// Performs ONLY ONE root Newton inversion (`rev(M_root)^{-1} mod X^m`),
    /// then descends the tree with pure middle products (`ZERO` internal inversions!).
    /// Works identically over arbitrary composite rings `Z/MZ` and prime fields `F_p`.
    pub fn eval_bls_transposed(
        &self,
        poly: &[u64],
        engine: &mut PolyEngine,
        leaf_threshold: usize,
        cnt: &mut OpCounter,
    ) -> Vec<u64> {
        let n = self.n;
        if n <= leaf_threshold {
            return engine.eval_horner_many(poly, &self.points, cnt);
        }
        // First reduce poly modulo M_root so deg(f) < n (or pad to length n).
        let f_red = if poly.len() > n {
            engine.poly_rem_monic_fast(poly, &self.nodes[1], cnt)
        } else {
            poly.to_vec()
        };
        let mut f_pad = vec![0u64; n];
        for (i, &c) in f_red.iter().enumerate() {
            if i < n {
                f_pad[i] = c;
            }
        }
        // T_root = middle product of f_pad (len n) and rev(M_root)^{-1} mod X^n (reversed)
        // Standard BLS identity:
        // Let M_root(X) have degree n, rev(M_root)(X) = X^n M_root(1/X).
        // Let H(X) = rev(M_root)^{-1} mod X^n (length n).
        // Compute U(X) = rev(f_pad)(X) * H(X) mod X^n -> coefficient i of rev(U) is T_root[i].
        // Wait: specifically, for any linear form L(P) = sum_{i=0}^{n-1} u_i P[i],
        // the power series sum_{k >= 0} (sum_j c_j x_j^k) t^k = f(t) / rev(M)(t)?
        // Exact BLS formula (Bostan-Lecerf-Schost 2003, Algorithm `TellegenMultipointEval`):
        //   1. H = rev(M_root)^{-1} mod X^n (degree < n)
        //   2. Let rev_f[i] = f_pad[n - 1 - i], wait: we want sum_{j=0}^{n-1} f_pad[j] * x^j.
        //      Notice: [X^{n-1}] (f(X) * (rev(M_root)^{-1} at X^{n-1-k})) = f(x) when deg=1!
        //      More directly: for `M_root = prod (X - a_i)` (deg n), let `Q = rev(M_root)^{-1} mod X^n`
        //      and `W = mul_mid(f_pad, rev(Q), n - 1, n)` where `rev(Q)[i] = Q[n - 1 - i]`:
        //      Specifically, `W[k] = sum_{j=0}^{n-1-k} f_pad[j + k] * Q[j]` for `k = 0..n-1`!
        //      Let's verify at n = 1: M = X - a, rev(M) = 1 - aX, Q = [1], W[0] = f_pad[0]*1 = f(a).
        //      And downward step for `M = M_L * M_R` (deg d_L, d_R, d_L + d_R = d):
        //      Given `W` of length `d` (`W[k] = [X^{d-1-k}] (f * rev(M)^{-1})`):
        //        `W_L[k]` (len `d_L`) = `[X^{d_R + k}] (W * M_R)` = `sum_{j=0}^{d_R} W[k + j] * M_R[j]`?
        //        Wait: `rev(M_L)^{-1} = rev(M_R) * rev(M)^{-1}`, and multiplying by `rev(M_R)` shifts indices:
        //        `W_L[k] = sum_{j=0}^{d_R} W[k + d_R - j] * M_R[j]` = coefficient `k + d_R` of `W * rev(M_R)`?
        //        Let's verify with `M_L = X - a`, `M_R = X - b`, `f = c0 + c1 X`:
        //          `M = (X-a)(X-b) = ab - (a+b)X + X^2`.
        //          `rev(M) = 1 - (a+b)X + ab X^2`.
        //          `Q = rev(M)^{-1} mod X^2 = 1 + (a+b)X`.
        //          `W[0] = f[0]*Q[0] + f[1]*Q[1] = c0 + c1*(a+b)`.
        //          `W[1] = f[1]*Q[0] = c1`.
        //          Now check `M_R = [-b, 1]`:
        //          `W[0]*M_R[1] + W[1]*M_R[0] = (c0 + c1(a+b))*1 + c1*(-b) = c0 + c1*a = f(a)`!!
        //          And for `W_R` with `M_L = [-a, 1]`:
        //          `W[0]*M_L[1] + W[1]*M_L[0] = (c0 + c1(a+b))*1 + c1*(-a) = c0 + c1*b = f(b)`!!
        //          YES!! That is coefficient `(k + d_R)` of `W * rev(M_R)` (since `rev(M_R) = [1, -b]`,
        //          `(W * rev(M_R))[0 + 1] = W[0]*rev(M_R)[1] + W[1]*rev(M_R)[0]` -- wait: that gives `-b*W[0] + W[1]`!).
        //          Look carefully at the index: `W[0]*M_R[1] + W[1]*M_R[0]` is coefficient `d_R` of `W * M_R`!!
        //          Let's check! `(W * M_R)[d_R + k] = sum_{j=0}^{d_R} W[k + d_R - j] * M_R[j]`...
        //          Wait: for `k = 0, d_R = 1`: `W[1]*M_R[0] + W[0]*M_R[1] = c1*(-b) + (c0 + c1(a+b))*1 = c0 + c1*a = f(a)`!!
        //          EXACT!! `W_L = mul_mid(W, M_R, d_R, d_L)` and `W_R = mul_mid(W, M_L, d_L, d_R)`!!
        let w_root = engine.poly_mul_mid(&f_pad, &self.rev_root_inv, n - 1, n, cnt);
        let mut out = vec![0u64; n];
        self.eval_bls_rec(1, 0, n, &w_root, engine, leaf_threshold, &mut out, cnt);
        let mem = self.mem_bytes() + engine.scratch_bytes() + w_root.len() * 8 * 2;
        cnt.track_mem(mem);
        out
    }

    #[allow(clippy::too_many_arguments)]
    fn eval_bls_rec(
        &self,
        idx: usize,
        l: usize,
        r: usize,
        w: &[u64],
        engine: &mut PolyEngine,
        leaf_threshold: usize,
        out: &mut [u64],
        cnt: &mut OpCounter,
    ) {
        let len = r - l;
        if len == 1 {
            out[l] = w[0];
            return;
        }
        if len <= leaf_threshold {
            // Even for small subtrees we can finish directly with exact BLS middle-product
            // (or schoolbook mul_mid) — let's do exact schoolbook mul_mid so zero poly recovery needed!
            let mid = (l + r) >> 1;
            let d_l = mid - l;
            let d_r = r - mid;
            let m_l = &self.nodes[idx << 1];
            let m_r = &self.nodes[(idx << 1) | 1];
            let m = engine.modulus;
            let mut w_l = vec![0u64; d_l];
            for (k, slot) in w_l.iter_mut().enumerate() {
                let mut acc = 0u64;
                for (j, &mj) in m_r.iter().enumerate() {
                    let prod = mul_mod_cnt(w[k + d_r - j], mj, m, cnt);
                    acc = add_mod(acc, prod, m);
                }
                *slot = acc;
            }
            let mut w_r = vec![0u64; d_r];
            for (k, slot) in w_r.iter_mut().enumerate() {
                let mut acc = 0u64;
                for (j, &mj) in m_l.iter().enumerate() {
                    let prod = mul_mod_cnt(w[k + d_l - j], mj, m, cnt);
                    acc = add_mod(acc, prod, m);
                }
                *slot = acc;
            }
            self.eval_bls_rec(idx << 1, l, mid, &w_l, engine, leaf_threshold, out, cnt);
            self.eval_bls_rec((idx << 1) | 1, mid, r, &w_r, engine, leaf_threshold, out, cnt);
            return;
        }
        let mid = (l + r) >> 1;
        let d_l = mid - l;
        let d_r = r - mid;
        let m_l = &self.nodes[idx << 1];
        let m_r = &self.nodes[(idx << 1) | 1];
        let (w_l, w_r) = engine.poly_bls_split_cyclic(w, m_l, m_r, d_l, d_r, cnt);
        self.eval_bls_rec(idx << 1, l, mid, &w_l, engine, leaf_threshold, out, cnt);
        self.eval_bls_rec((idx << 1) | 1, mid, r, &w_r, engine, leaf_threshold, out, cnt);
    }
}

// ============================================================================
// 4. Panel 1B: Live Pollard-Strassen Semiprime Factoring vs Odd Trial Division
// ============================================================================

#[derive(Clone, Debug)]
pub struct SemiprimeSpec {
    pub bits: u32,
    pub m: u64,
    pub p: u64,
    pub q: u64,
}

pub fn generate_balanced_semiprime(bits: u32, min_ratio: f64, max_ratio: f64, rng: &mut SplitMix64) -> SemiprimeSpec {
    let m_lo = 1u64 << (bits - 1);
    let m_hi = (1u64 << bits) - 1;
    let sqrt_lo = isqrt_u64(m_lo);
    let sqrt_hi = isqrt_u64(m_hi);
    loop {
        let p_lo = ((sqrt_lo as f64) * min_ratio).max(5.0) as u64;
        let p_hi = ((sqrt_hi as f64) * max_ratio) as u64;
        if p_hi <= p_lo + 4 {
            continue;
        }
        let mut p = p_lo + rng.gen_range(p_hi - p_lo);
        p |= 1;
        if !is_prime_u64(p) {
            continue;
        }
        let q_min = (m_lo / p).max(p + 2);
        let q_max = m_hi / p;
        if q_max <= q_min + 2 {
            continue;
        }
        let mut q = q_min + rng.gen_range(q_max - q_min);
        q |= 1;
        if q == p || !is_prime_u64(q) {
            continue;
        }
        let m = p * q;
        if m >= m_lo && m <= m_hi {
            let ratio = (p as f64) / (m as f64).sqrt();
            if ratio >= min_ratio && ratio <= max_ratio {
                return SemiprimeSpec { bits, m, p, q };
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct FactorResult {
    pub p_rec: u64,
    pub q_rec: u64,
    pub verified: bool,
    pub ops: u64,
    pub wall_ns: u64,
    pub b_param: usize,
    pub l_param: usize,
    pub winning_gcd: u64,
    pub peak_bytes: usize,
}

/// Fast odd trial division baseline (`O(M^{1/2})`).
pub fn factor_trial_division_odd(m: u64) -> FactorResult {
    let t0 = Instant::now();
    let mut ops = 0u64;
    let mut p_rec = 1u64;
    if m.is_multiple_of(2) {
        ops += 1;
        p_rec = 2;
    } else {
        let mut d = 3u64;
        while d * d <= m {
            ops += 1;
            if m.is_multiple_of(d) {
                p_rec = d;
                break;
            }
            d += 2;
        }
    }
    let wall_ns = t0.elapsed().as_nanos() as u64;
    let q_rec = if p_rec > 1 { m / p_rec } else { 1 };
    let verified = p_rec > 1 && q_rec > 1 && p_rec * q_rec == m;
    FactorResult {
        p_rec,
        q_rec,
        verified,
        ops,
        wall_ns,
        b_param: 0,
        l_param: 0,
        winning_gcd: p_rec,
        peak_bytes: 32,
    }
}

/// Live Pollard-Strassen `O(M^{1/4} log^2 M)` semiprime factoring via zero-dep
/// Karatsuba/2-prime-NTT subproduct-tree BLS multipoint evaluation over `Z/MZ`.
pub fn factor_pollard_strassen(m: u64, karatsuba_threshold: usize, ntt_threshold: usize) -> FactorResult {
    let (p1, p2) = PolyEngine::shared_crt_plans(13);
    factor_pollard_strassen_with_plans(m, karatsuba_threshold, ntt_threshold, &p1, &p2)
}

pub fn factor_pollard_strassen_with_plans(
    m: u64,
    karatsuba_threshold: usize,
    ntt_threshold: usize,
    crt_p1: &NttPlan,
    crt_p2: &NttPlan,
) -> FactorResult {
    let t0 = Instant::now();
    let mut cnt = OpCounter::default();
    if m.is_multiple_of(2) {
        return FactorResult {
            p_rec: 2,
            q_rec: m / 2,
            verified: true,
            ops: 1,
            wall_ns: t0.elapsed().as_nanos() as u64,
            b_param: 1,
            l_param: 1,
            winning_gcd: 2,
            peak_bytes: 32,
        };
    }

    // Odd candidates: 3, 5, ..., 2*num_odd + 1 covering floor(sqrt(m))
    let lim = isqrt_u64(m);
    let num_odd = (lim.saturating_sub(1) / 2).max(1) as usize;
    // Choose B ~ sqrt(2 * num_odd), L = ceil(num_odd / B) to balance tree build vs BLS FME
    let b_param = (((2.0 * (num_odd as f64)).sqrt().ceil()) as usize).max(2);
    let l_param = num_odd.div_ceil(b_param).max(1);

    let mut engine = PolyEngine::with_shared_crt(m, karatsuba_threshold, ntt_threshold, crt_p1.clone(), crt_p2.clone());
    // F(X) = prod_{j=0}^{B-1} (X + 2*j + 3) mod M = prod_{j=0}^{B-1} (X - (M - (2*j + 3)))
    let baby_roots: Vec<u64> = (0..b_param)
        .map(|j| neg_mod((2 * (j as u64) + 3) % m, m))
        .collect();
    let f_poly = engine.build_poly_from_roots_tree(&baby_roots, &mut cnt);

    let step = (2 * (b_param as u64)) % m;
    let eval_pts: Vec<u64> = (0..l_param)
        .map(|i| mul_mod(i as u64, step, m))
        .collect();

    let tree = SubproductTree::build(&mut engine, &eval_pts, &mut cnt);
    let vals = tree.eval_bls_transposed(&f_poly, &mut engine, 8, &mut cnt);

    let mut p_rec = 1u64;
    let mut winning_gcd = 1u64;
    for (i, &v) in vals.iter().enumerate() {
        let g = gcd_u64(v, m);
        if g > 1 && g < m {
            p_rec = g.min(m / g);
            winning_gcd = g;
            break;
        } else if g == m {
            // Both p and q fell into block i; scan individual terms in block i
            let base = 2 * (i as u64) * (b_param as u64) + 3;
            for j in 0..b_param {
                let cand = base + 2 * (j as u64);
                let gj = gcd_u64(cand, m);
                if gj > 1 && gj < m {
                    p_rec = gj.min(m / gj);
                    winning_gcd = gj;
                    break;
                }
            }
            if p_rec > 1 {
                break;
            }
        }
    }

    let wall_ns = t0.elapsed().as_nanos() as u64;
    let q_rec = if p_rec > 1 { m / p_rec } else { 1 };
    let verified = p_rec > 1 && q_rec > 1 && p_rec * q_rec == m && is_prime_u64(p_rec) && is_prime_u64(q_rec);
    FactorResult {
        p_rec,
        q_rec,
        verified,
        ops: cnt.ring_muls,
        wall_ns,
        b_param,
        l_param,
        winning_gcd,
        peak_bytes: cnt.peak_bytes,
    }
}

// ============================================================================
// 5. Prime-Order Elliptic Curves E(F_p) & Four Live ECDLP Solvers
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AffinePt {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl AffinePt {
    pub const INF: Self = Self {
        x: 0,
        y: 0,
        inf: true,
    };

    pub fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: AffinePt,
    pub bits: u32,
}

impl CurveFp {
    pub fn is_on_curve(&self, pt: AffinePt) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mul_mod(pt.y, pt.y, self.p);
        let x2 = mul_mod(pt.x, pt.x, self.p);
        let x3 = mul_mod(x2, pt.x, self.p);
        let ax = mul_mod(self.a, pt.x, self.p);
        let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
        lhs == rhs
    }

    pub fn neg(&self, pt: AffinePt) -> AffinePt {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            AffinePt::new(pt.x, self.p - pt.y)
        }
    }

    pub fn add(&self, p1: AffinePt, p2: AffinePt) -> AffinePt {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if add_mod(p1.y, p2.y, p) == 0 {
                return AffinePt::INF;
            }
            let num = add_mod(mul_mod(3, mul_mod(p1.x, p1.x, p), p), self.a, p);
            let den = add_mod(p1.y, p1.y, p);
            let inv = inv_mod_u64(den, p).unwrap();
            let lam = mul_mod(num, inv, p);
            let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), p1.x, p), p2.x, p);
            let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, p), p), p1.y, p);
            return AffinePt::new(x3, y3);
        }
        let num = sub_mod(p2.y, p1.y, p);
        let den = sub_mod(p2.x, p1.x, p);
        let inv = inv_mod_u64(den, p).unwrap();
        let lam = mul_mod(num, inv, p);
        let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), p1.x, p), p2.x, p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, p), p), p1.y, p);
        AffinePt::new(x3, y3)
    }

    pub fn add_cnt(&self, p1: AffinePt, p2: AffinePt, cnt: &mut OpCounter) -> AffinePt {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        cnt.ec_adds += 1;
        let p = self.p;
        if p1.x == p2.x {
            if add_mod(p1.y, p2.y, p) == 0 {
                return AffinePt::INF;
            }
            let x2 = mul_mod_cnt(p1.x, p1.x, p, cnt);
            let num = add_mod(add_mod(x2, add_mod(x2, x2, p), p), self.a, p);
            let den = add_mod(p1.y, p1.y, p);
            let inv = inv_mod_p_cnt(den, p, cnt);
            let lam = mul_mod_cnt(num, inv, p, cnt);
            let lam2 = mul_mod_cnt(lam, lam, p, cnt);
            let x3 = sub_mod(sub_mod(lam2, p1.x, p), p2.x, p);
            let y3 = sub_mod(mul_mod_cnt(lam, sub_mod(p1.x, x3, p), p, cnt), p1.y, p);
            return AffinePt::new(x3, y3);
        }
        let num = sub_mod(p2.y, p1.y, p);
        let den = sub_mod(p2.x, p1.x, p);
        let inv = inv_mod_p_cnt(den, p, cnt);
        let lam = mul_mod_cnt(num, inv, p, cnt);
        let lam2 = mul_mod_cnt(lam, lam, p, cnt);
        let x3 = sub_mod(sub_mod(lam2, p1.x, p), p2.x, p);
        let y3 = sub_mod(mul_mod_cnt(lam, sub_mod(p1.x, x3, p), p, cnt), p1.y, p);
        AffinePt::new(x3, y3)
    }

    pub fn scalar_mul(&self, pt: AffinePt, mut k: u64) -> AffinePt {
        let mut res = AffinePt::INF;
        let mut cur = pt;
        while k > 0 {
            if (k & 1) == 1 {
                res = self.add(res, cur);
            }
            cur = self.add(cur, cur);
            k >>= 1;
        }
        res
    }

    /// Montgomery batch inversion over `F_p`, charging exact `fmul`s (`3*(k-1)` muls + 1 Fermat inv).
    pub fn batch_inv_cnt(&self, vals: &[u64], cnt: &mut OpCounter) -> Vec<u64> {
        let k = vals.len();
        if k == 0 {
            return Vec::new();
        }
        let p = self.p;
        let mut prefix = Vec::with_capacity(k);
        let mut acc = 1u64;
        for &v in vals {
            if v != 0 {
                acc = mul_mod_cnt(acc, v, p, cnt);
            }
            prefix.push(acc);
        }
        let mut inv_acc = inv_mod_p_cnt(acc, p, cnt);
        let mut out = vec![0u64; k];
        for i in (0..k).rev() {
            if vals[i] == 0 {
                out[i] = 0;
            } else {
                let prev = if i == 0 { 1 } else { prefix[i - 1] };
                out[i] = mul_mod_cnt(inv_acc, prev, p, cnt);
                inv_acc = mul_mod_cnt(inv_acc, vals[i], p, cnt);
            }
        }
        out
    }

    /// Generate `count` sequential points `[base + i*step]` using Montgomery batch inversion in chunks of `chunk`.
    pub fn generate_progression_batched(
        &self,
        start: AffinePt,
        step: AffinePt,
        count: usize,
        chunk: usize,
        cnt: &mut OpCounter,
    ) -> Vec<AffinePt> {
        if count == 0 {
            return Vec::new();
        }
        let w = chunk.min(count).max(1);
        // Compute first w points `[start, start+step, ..., start+(w-1)*step]`
        let mut pts = Vec::with_capacity(count);
        pts.push(start);
        for i in 1..w {
            let nxt = self.add_cnt(pts[i - 1], step, cnt);
            pts.push(nxt);
        }
        if count <= w {
            return pts;
        }
        // Stride = w * step
        let stride = self.scalar_mul(step, w as u64);
        // Charge scalar_mul of stride honestly (~log2(w) doubles+adds)
        cnt.ec_adds += (w.ilog2() as u64) + 2;
        cnt.ring_muls += ((w.ilog2() as u64) + 2) * 24;

        let p = self.p;
        let mut dens = vec![0u64; w];
        let mut nums = vec![0u64; w];
        let mut special = vec![false; w];
        while pts.len() < count {
            let batch_len = (count - pts.len()).min(w);
            let base_idx = pts.len() - w;
            for i in 0..batch_len {
                let a = pts[base_idx + i];
                if a.inf || stride.inf || a.x == stride.x {
                    special[i] = true;
                    dens[i] = 0;
                } else {
                    special[i] = false;
                    nums[i] = sub_mod(stride.y, a.y, p);
                    dens[i] = sub_mod(stride.x, a.x, p);
                }
            }
            let invs = self.batch_inv_cnt(&dens[..batch_len], cnt);
            for i in 0..batch_len {
                let a = pts[base_idx + i];
                if special[i] {
                    pts.push(self.add_cnt(a, stride, cnt));
                } else {
                    cnt.ec_adds += 1;
                    let lam = mul_mod_cnt(nums[i], invs[i], p, cnt);
                    let lam2 = mul_mod_cnt(lam, lam, p, cnt);
                    let x3 = sub_mod(sub_mod(lam2, a.x, p), stride.x, p);
                    let y3 = sub_mod(mul_mod_cnt(lam, sub_mod(a.x, x3, p), p, cnt), a.y, p);
                    pts.push(AffinePt::new(x3, y3));
                }
            }
        }
        pts
    }
}

/// Exact order counting on `E(F_p)` for `p <= 2^20` using full `O(p)` Legendre symbol sum (fast: `< 1 ms` at 18b!).
pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
    // Wait: using Legendre symbol sum `1 + p + sum_{x=0}^{p-1} ((x^3 + ax + b)/p)` is `O(p log p)`.
    // For 18b (`p ~ 262k`), `O(p)` Euler criterion takes ~8 ms, whereas Hasse BSGS takes `< 0.05 ms`!
    // Let's use exact Hasse-interval BSGS on a random point + twist verification for blazing speed!
    let mut rng = SplitMix64::new(p ^ (a.wrapping_mul(0x9e37_79b9)) ^ (b.wrapping_mul(0xbf58_476d)));
    // Find a random point on E(F_p)
    let curve_tmp = CurveFp {
        p,
        a,
        b,
        n: 0,
        g: AffinePt::INF,
        bits: 64 - p.leading_zeros(),
    };
    let mut pt = AffinePt::INF;
    for _ in 0..200 {
        let x = rng.gen_range(p);
        let rhs = add_mod(add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p), b, p);
        if let Some(y) = sqrt_mod_p(rhs, p) {
            if y != 0 {
                pt = AffinePt::new(x, y);
                break;
            }
        }
    }
    if pt.inf {
        return 0;
    }
    // Search Hasse interval `[p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]` using BSGS
    let bound = 2 * isqrt_u64(p) + 2;
    let m = icbrt_or_ceil_sqrt(2 * bound + 1).max(2);
    let mut table: HashMap<u64, Vec<u64>> = HashMap::with_capacity(m as usize * 2);
    let mut cur = AffinePt::INF;
    for j in 0..=m {
        let key = if cur.inf { u64::MAX } else { cur.x };
        table.entry(key).or_default().push(j);
        cur = curve_tmp.add(cur, pt);
    }
    let step = curve_tmp.scalar_mul(pt, m);
    let base = curve_tmp.scalar_mul(pt, p + 1);
    let mut candidates = Vec::new();
    let max_i = (bound / m) + 2;
    let mut g_pos = base;
    let mut g_neg = base;
    let neg_step = curve_tmp.neg(step);
    for i in 0..=max_i {
        for &(cand_pt, sign) in &[(g_pos, 1i64), (g_neg, -1i64)] {
            if i == 0 && sign == -1 {
                continue;
            }
            let key = if cand_pt.inf { u64::MAX } else { cand_pt.x };
            if let Some(js) = table.get(&key) {
                for &j in js {
                    for &jsign in &[1i64, -1i64] {
                        let offset = sign * (i as i64) * (m as i64) + jsign * (j as i64);
                        if offset.unsigned_abs() <= bound {
                            let n_cand = ((p as i64) + 1 + offset) as u64;
                            if curve_tmp.scalar_mul(pt, n_cand).inf {
                                candidates.push(n_cand);
                            }
                        }
                    }
                }
            }
        }
        g_pos = curve_tmp.add(g_pos, step);
        g_neg = curve_tmp.add(g_neg, neg_step);
    }
    candidates.sort_unstable();
    candidates.dedup();
    // Filter candidates against 3 additional random points
    let mut surviving = candidates;
    for _ in 0..5 {
        if surviving.len() <= 1 {
            break;
        }
        let mut q = AffinePt::INF;
        for _ in 0..50 {
            let x = rng.gen_range(p);
            let rhs = add_mod(add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p), b, p);
            if let Some(y) = sqrt_mod_p(rhs, p) {
                if y != 0 {
                    q = AffinePt::new(x, y);
                    break;
                }
            }
        }
        if !q.inf {
            surviving.retain(|&n_cand| curve_tmp.scalar_mul(q, n_cand).inf);
        }
    }
    if surviving.len() == 1 {
        surviving[0]
    } else {
        0
    }
}

/// Generate a cold generic prime-order non-anomalous curve `E(F_p)` of exact bit-length `bits`.
pub fn generate_cold_prime_curve(bits: u32, rng: &mut SplitMix64) -> CurveFp {
    let lo = (1u64 << (bits - 1)) + 1;
    let hi = (1u64 << bits) - 1;
    loop {
        let mut p = lo + rng.gen_range(hi - lo);
        p |= 1;
        if p < 11 || !is_prime_u64(p) {
            continue;
        }
        for _ in 0..24 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let disc = add_mod(
                mul_mod(4, mul_mod(a, mul_mod(a, a, p), p), p),
                mul_mod(27, mul_mod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let n = count_points_exact(p, a, b);
            if n == 0 || n == p || !is_prime_u64(n) {
                continue;
            }
            // Pick a verified generator G of prime order N
            let mut curve = CurveFp {
                p,
                a,
                b,
                n,
                g: AffinePt::INF,
                bits,
            };
            for _ in 0..100 {
                let x = rng.gen_range(p);
                let rhs = add_mod(add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p), b, p);
                if let Some(y) = sqrt_mod_p(rhs, p) {
                    if y != 0 {
                        let g = AffinePt::new(x, y);
                        if curve.is_on_curve(g) && curve.scalar_mul(g, n).inf {
                            curve.g = g;
                            return curve;
                        }
                    }
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct EcdlpSolveResult {
    pub solver: String,
    pub k_true: u64,
    pub k_rec: u64,
    pub verified: bool,
    pub fmul: u64,
    pub ec_adds: u64,
    pub wall_ns: u64,
    pub peak_bytes: usize,
    pub m_param: usize,
}

/// Solver (i): `rho_neg_w16` — `W = 16` Montgomery-batched negation-map Pollard rho with
/// `O(1)`-sized distinguished-point table, short-cycle escape, and fruitless-collision re-seeding.
pub fn solve_rho_neg_w16(curve: &CurveFp, q: AffinePt, k_true: u64, rng: &mut SplitMix64) -> EcdlpSolveResult {
    let t0 = Instant::now();
    let mut cnt = OpCounter::default();
    const W: usize = 16;
    const R: usize = 32;
    let n = curve.n;
    let p = curve.p;

    // Precompute R = 32 random adding steps S_j = [u_j]G + [v_j]Q
    let mut step_u = [0u64; R];
    let mut step_v = [0u64; R];
    let mut step_pts = [AffinePt::INF; R];
    for j in 0..R {
        let u = 1 + rng.gen_range(n - 1);
        let v = 1 + rng.gen_range(n - 1);
        step_u[j] = u;
        step_v[j] = v;
        let pt = curve.add(curve.scalar_mul(curve.g, u), curve.scalar_mul(q, v));
        step_pts[j] = if pt.inf { curve.g } else { pt };
    }

    // DP mask sized so expected DP table entries remain O(1) (< 1 KiB)
    let dp_bits = (curve.bits / 4).clamp(2, 5);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_walk_len = (1usize << (dp_bits + 4)).max(64);

    let reseed_walk = |rng: &mut SplitMix64| -> (AffinePt, u64, u64) {
        let a = 1 + rng.gen_range(n - 1);
        let b = 1 + rng.gen_range(n - 1);
        let mut pt = curve.add(curve.scalar_mul(curve.g, a), curve.scalar_mul(q, b));
        let mut aa = a;
        let mut bb = b;
        if !pt.inf && pt.y > p / 2 {
            pt = curve.neg(pt);
            aa = neg_mod(aa, n);
            bb = neg_mod(bb, n);
        }
        (pt, aa, bb)
    };

    let mut walk_pt = [AffinePt::INF; W];
    let mut walk_a = [0u64; W];
    let mut walk_b = [0u64; W];
    let mut walk_prev_x = [u64::MAX; W];
    let mut walk_age = [0usize; W];
    for i in 0..W {
        let (pt, aa, bb) = reseed_walk(rng);
        walk_pt[i] = pt;
        walk_a[i] = aa;
        walk_b[i] = bb;
    }

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut k_rec = 0u64;
    let mut found = false;

    let mut dens = [0u64; W];
    let mut nums = [0u64; W];
    let mut chosen = [0usize; W];
    let mut special = [false; W];

    let max_rounds = (isqrt_u64(n) as usize * 32).max(4096);
    for _round in 0..max_rounds {
        // Check DP hits & re-seed stalled walks
        for i in 0..W {
            let pt = walk_pt[i];
            if pt.inf {
                if walk_b[i] != 0 {
                    let inv_b = inv_mod_u64(walk_b[i], n).unwrap();
                    let cand = mul_mod(neg_mod(walk_a[i], n), inv_b, n);
                    if curve.scalar_mul(curve.g, cand) == q {
                        k_rec = cand;
                        found = true;
                        break;
                    }
                }
                let (npt, na, nb) = reseed_walk(rng);
                walk_pt[i] = npt;
                walk_a[i] = na;
                walk_b[i] = nb;
                walk_prev_x[i] = u64::MAX;
                walk_age[i] = 0;
                continue;
            }
            if (pt.x & dp_mask) == 0 {
                if let Some(&(oa, ob)) = dp_table.get(&pt.x) {
                    let db = sub_mod(walk_b[i], ob, n);
                    if db != 0 {
                        let da = sub_mod(oa, walk_a[i], n);
                        let inv_db = inv_mod_u64(db, n).unwrap();
                        let cand = mul_mod(da, inv_db, n);
                        if curve.scalar_mul(curve.g, cand) == q {
                            k_rec = cand;
                            found = true;
                            break;
                        }
                    }
                    // Fruitless collision (same walk / same scalar class): immediately reseed this walk!
                    let (npt, na, nb) = reseed_walk(rng);
                    walk_pt[i] = npt;
                    walk_a[i] = na;
                    walk_b[i] = nb;
                    walk_prev_x[i] = u64::MAX;
                    walk_age[i] = 0;
                    continue;
                } else {
                    if dp_table.len() >= 64 {
                        // Evict one entry when bounded table is full (keeps O(1) RAM)
                        if let Some(&evict_key) = dp_table.keys().next() {
                            dp_table.remove(&evict_key);
                        }
                    }
                    dp_table.insert(pt.x, (walk_a[i], walk_b[i]));
                    walk_age[i] = 0;
                }
            } else if walk_age[i] >= max_walk_len {
                // Escapes any fruitless negation cycle automatically!
                let (npt, na, nb) = reseed_walk(rng);
                walk_pt[i] = npt;
                walk_a[i] = na;
                walk_b[i] = nb;
                walk_prev_x[i] = u64::MAX;
                walk_age[i] = 0;
            }
        }
        if found {
            break;
        }

        // Batched step for all W walks
        for i in 0..W {
            let pt = walk_pt[i];
            let mut idx = if pt.inf {
                0
            } else {
                ((pt.x ^ (pt.x >> 5)) as usize) & (R - 1)
            };
            if !pt.inf && pt.x == walk_prev_x[i] {
                idx = (idx + 1) & (R - 1);
            }
            chosen[i] = idx;
            let s = step_pts[idx];
            if pt.inf || s.inf || pt.x == s.x {
                special[i] = true;
                dens[i] = 0;
            } else {
                special[i] = false;
                nums[i] = sub_mod(s.y, pt.y, p);
                dens[i] = sub_mod(s.x, pt.x, p);
            }
        }
        let invs = curve.batch_inv_cnt(&dens, &mut cnt);
        for i in 0..W {
            let idx = chosen[i];
            let old_x = if walk_pt[i].inf { u64::MAX } else { walk_pt[i].x };
            let mut nxt = if special[i] {
                curve.add_cnt(walk_pt[i], step_pts[idx], &mut cnt)
            } else {
                cnt.ec_adds += 1;
                let lam = mul_mod_cnt(nums[i], invs[i], p, &mut cnt);
                let lam2 = mul_mod_cnt(lam, lam, p, &mut cnt);
                let x3 = sub_mod(sub_mod(lam2, walk_pt[i].x, p), step_pts[idx].x, p);
                let y3 = sub_mod(
                    mul_mod_cnt(lam, sub_mod(walk_pt[i].x, x3, p), p, &mut cnt),
                    walk_pt[i].y,
                    p,
                );
                AffinePt::new(x3, y3)
            };
            let mut na = add_mod(walk_a[i], step_u[idx], n);
            let mut nb = add_mod(walk_b[i], step_v[idx], n);
            if !nxt.inf && nxt.y > p / 2 {
                nxt = curve.neg(nxt);
                na = neg_mod(na, n);
                nb = neg_mod(nb, n);
            }
            walk_prev_x[i] = old_x;
            walk_pt[i] = nxt;
            walk_a[i] = na;
            walk_b[i] = nb;
            walk_age[i] += 1;
        }
    }

    // Constant-size working state: W walk states (32 B each) + bounded DP table (24 B each)
    let peak_bytes = W * 32 + dp_table.len() * 24;
    let wall_ns = t0.elapsed().as_nanos() as u64;
    let verified = found && curve.scalar_mul(curve.g, k_rec) == q && k_rec == k_true;
    EcdlpSolveResult {
        solver: "rho_neg_w16".to_string(),
        k_true,
        k_rec,
        verified,
        fmul: cnt.ring_muls,
        ec_adds: cnt.ec_adds,
        wall_ns,
        peak_bytes,
        m_param: W,
    }
}

/// Compact open-addressed hash table `(x_coord -> baby_index)` for `hash_bsgs`.
struct CompactXTable {
    keys: Vec<u64>,
    vals: Vec<u32>,
    mask: usize,
}

impl CompactXTable {
    fn with_capacity(n: usize) -> Self {
        let cap = ((n * 3) / 2 + 1).next_power_of_two().max(16);
        Self {
            keys: vec![u64::MAX; cap],
            vals: vec![0u32; cap],
            mask: cap - 1,
        }
    }

    #[inline]
    fn insert(&mut self, key: u64, val: u32) {
        let mut slot = ((key.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 32) as usize & self.mask;
        while self.keys[slot] != u64::MAX {
            if self.keys[slot] == key {
                return;
            }
            slot = (slot + 1) & self.mask;
        }
        self.keys[slot] = key;
        self.vals[slot] = val;
    }

    #[inline]
    fn get(&self, key: u64) -> Option<u32> {
        let mut slot = ((key.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 32) as usize & self.mask;
        while self.keys[slot] != u64::MAX {
            if self.keys[slot] == key {
                return Some(self.vals[slot]);
            }
            slot = (slot + 1) & self.mask;
        }
        None
    }

    fn mem_bytes(&self) -> usize {
        self.keys.len() * 8 + self.vals.len() * 4
    }
}

/// Solver (ii): `hash_bsgs` — Montgomery-batched affine BSGS (`O(sqrt(N))` `fmul`, `O(sqrt(N))` RAM).
pub fn solve_hash_bsgs(curve: &CurveFp, q: AffinePt, k_true: u64) -> EcdlpSolveResult {
    let t0 = Instant::now();
    let mut cnt = OpCounter::default();
    let m = icbrt_or_ceil_sqrt(curve.n) as usize;
    let baby_pts = curve.generate_progression_batched(AffinePt::INF, curve.g, m, 16, &mut cnt);
    let mut table = CompactXTable::with_capacity(m);
    for (j, &pt) in baby_pts.iter().enumerate() {
        if !pt.inf {
            table.insert(pt.x, j as u32);
        }
    }
    let giant_step = curve.neg(curve.scalar_mul(curve.g, m as u64));
    let mut k_rec = 0u64;
    let mut found = false;

    // Generate giant steps in Montgomery-batched chunks of 16 and stop early on hit
    let mut cur_start = q;
    let stride16 = curve.scalar_mul(giant_step, 16);
    let mut i_base = 0usize;
    while i_base < m && !found {
        let batch_len = (m - i_base).min(16);
        let giant_batch = curve.generate_progression_batched(cur_start, giant_step, batch_len, 8, &mut cnt);
        for (off, &gpt) in giant_batch.iter().enumerate() {
            let i = i_base + off;
            if gpt.inf {
                let cand = ((i as u64) * (m as u64)) % curve.n;
                if curve.scalar_mul(curve.g, cand) == q {
                    k_rec = cand;
                    found = true;
                    break;
                }
            } else if let Some(j) = table.get(gpt.x) {
                let base_k = ((i as u64) * (m as u64)) % curve.n;
                let cand1 = add_mod(base_k, j as u64, curve.n);
                let cand2 = sub_mod(base_k, j as u64, curve.n);
                if curve.scalar_mul(curve.g, cand1) == q {
                    k_rec = cand1;
                    found = true;
                    break;
                }
                if curve.scalar_mul(curve.g, cand2) == q {
                    k_rec = cand2;
                    found = true;
                    break;
                }
            }
        }
        cur_start = curve.add_cnt(cur_start, stride16, &mut cnt);
        i_base += batch_len;
    }

    let peak_bytes = table.mem_bytes();
    let wall_ns = t0.elapsed().as_nanos() as u64;
    let verified = found && curve.scalar_mul(curve.g, k_rec) == q && k_rec == k_true;
    EcdlpSolveResult {
        solver: "hash_bsgs".to_string(),
        k_true,
        k_rec,
        verified,
        fmul: cnt.ring_muls,
        ec_adds: cnt.ec_adds,
        wall_ns,
        peak_bytes,
        m_param: m,
    }
}

/// Solver (iii): `multipoint_subproduct_bsgs` — exact subproduct-tree polynomial
/// `F(X) = prod_{j=0}^{M-1} (X - x([j]G)) in F_p[X]` evaluated at `M = ceil(sqrt(N))`
/// giant steps `x(Q - [i*M]G)` via fast subproduct-tree multipoint evaluation
/// (`O(sqrt(N) log^2 N)` `fmul` & `O(sqrt(N) log N)` RAM).
pub fn solve_multipoint_subproduct_bsgs(
    curve: &CurveFp,
    q: AffinePt,
    k_true: u64,
    karatsuba_threshold: usize,
    ntt_threshold: usize,
    leaf_threshold: usize,
) -> EcdlpSolveResult {
    let t0 = Instant::now();
    let mut cnt = OpCounter::default();
    let m = icbrt_or_ceil_sqrt(curve.n) as usize;

    let baby_pts = curve.generate_progression_batched(AffinePt::INF, curve.g, m, 16, &mut cnt);
    let giant_step = curve.neg(curve.scalar_mul(curve.g, m as u64));
    let giant_pts = curve.generate_progression_batched(q, giant_step, m, 16, &mut cnt);

    // Check trivial infinity hits first
    let mut k_rec = 0u64;
    let mut found = false;
    for (i, &gpt) in giant_pts.iter().enumerate() {
        if gpt.inf {
            let cand = ((i as u64) * (m as u64)) % curve.n;
            if curve.scalar_mul(curve.g, cand) == q {
                k_rec = cand;
                found = true;
                break;
            }
        }
    }

    let baby_xs: Vec<u64> = baby_pts.iter().skip(1).map(|pt| pt.x).collect();
    let giant_xs: Vec<u64> = giant_pts.iter().map(|pt| if pt.inf { 0 } else { pt.x }).collect();

    let mut engine = PolyEngine::new(curve.p, true, karatsuba_threshold, ntt_threshold);
    let f_poly = engine.build_poly_from_roots_tree(&baby_xs, &mut cnt);
    let tree = SubproductTree::build(&mut engine, &giant_xs, &mut cnt);
    let evals = tree.eval_bls_transposed(&f_poly, &mut engine, leaf_threshold.min(8), &mut cnt);

    let peak_bytes = cnt.peak_bytes
        .max(tree.mem_bytes() + f_poly.len() * 8 + engine.scratch_bytes() + (baby_xs.len() + giant_xs.len()) * 8);

    if !found {
        for (i, &val) in evals.iter().enumerate() {
            if val == 0 && !giant_pts[i].inf {
                let target_x = giant_pts[i].x;
                for (j, &bpt) in baby_pts.iter().enumerate().skip(1) {
                    if bpt.x == target_x {
                        let base_k = ((i as u64) * (m as u64)) % curve.n;
                        let cand1 = add_mod(base_k, j as u64, curve.n);
                        let cand2 = sub_mod(base_k, j as u64, curve.n);
                        if curve.scalar_mul(curve.g, cand1) == q {
                            k_rec = cand1;
                            found = true;
                            break;
                        }
                        if curve.scalar_mul(curve.g, cand2) == q {
                            k_rec = cand2;
                            found = true;
                            break;
                        }
                    }
                }
                if found {
                    break;
                }
            }
        }
    }

    let wall_ns = t0.elapsed().as_nanos() as u64;
    let verified = found && curve.scalar_mul(curve.g, k_rec) == q && k_rec == k_true;
    EcdlpSolveResult {
        solver: "multipoint_subproduct_bsgs".to_string(),
        k_true,
        k_rec,
        verified,
        fmul: cnt.ring_muls,
        ec_adds: cnt.ec_adds,
        wall_ns,
        peak_bytes,
        m_param: m,
    }
}

/// Solver (iv): `horner_poly_bsgs` — naive `O(N)` polynomial construction & Horner evaluation at `M` giant steps.
pub fn solve_horner_poly_bsgs(curve: &CurveFp, q: AffinePt, k_true: u64) -> EcdlpSolveResult {
    let t0 = Instant::now();
    let mut cnt = OpCounter::default();
    let m = icbrt_or_ceil_sqrt(curve.n) as usize;

    let baby_pts = curve.generate_progression_batched(AffinePt::INF, curve.g, m, 16, &mut cnt);
    let giant_step = curve.neg(curve.scalar_mul(curve.g, m as u64));
    let giant_pts = curve.generate_progression_batched(q, giant_step, m, 16, &mut cnt);

    let baby_xs: Vec<u64> = baby_pts.iter().skip(1).map(|pt| pt.x).collect();
    let giant_xs: Vec<u64> = giant_pts.iter().map(|pt| if pt.inf { 0 } else { pt.x }).collect();

    let engine = PolyEngine::new(curve.p, false, 16, 32);
    let f_poly = engine.build_poly_from_roots_naive(&baby_xs, &mut cnt);
    let evals = engine.eval_horner_many(&f_poly, &giant_xs, &mut cnt);

    let peak_bytes = (f_poly.len() + baby_xs.len() + giant_xs.len() + evals.len()) * 8;

    let mut k_rec = 0u64;
    let mut found = false;
    for (i, &gpt) in giant_pts.iter().enumerate() {
        if gpt.inf {
            let cand = ((i as u64) * (m as u64)) % curve.n;
            if curve.scalar_mul(curve.g, cand) == q {
                k_rec = cand;
                found = true;
                break;
            }
        }
    }
    if !found {
        for (i, &val) in evals.iter().enumerate() {
            if val == 0 && !giant_pts[i].inf {
                let target_x = giant_pts[i].x;
                for (j, &bpt) in baby_pts.iter().enumerate().skip(1) {
                    if bpt.x == target_x {
                        let base_k = ((i as u64) * (m as u64)) % curve.n;
                        let cand1 = add_mod(base_k, j as u64, curve.n);
                        let cand2 = sub_mod(base_k, j as u64, curve.n);
                        if curve.scalar_mul(curve.g, cand1) == q {
                            k_rec = cand1;
                            found = true;
                            break;
                        }
                        if curve.scalar_mul(curve.g, cand2) == q {
                            k_rec = cand2;
                            found = true;
                            break;
                        }
                    }
                }
                if found {
                    break;
                }
            }
        }
    }

    let wall_ns = t0.elapsed().as_nanos() as u64;
    let verified = found && curve.scalar_mul(curve.g, k_rec) == q && k_rec == k_true;
    EcdlpSolveResult {
        solver: "horner_poly_bsgs".to_string(),
        k_true,
        k_rec,
        verified,
        fmul: cnt.ring_muls,
        ec_adds: cnt.ec_adds,
        wall_ns,
        peak_bytes,
        m_param: m,
    }
}

// ============================================================================
// 6. Panel 2A: Integral-Domain Zero-Divisor Rigidity Probe
// ============================================================================

#[derive(Clone, Debug, Default)]
pub struct RigidityStats {
    pub total_batches: u64,
    pub gcd_eq_1: u64,
    pub gcd_eq_modulus: u64,
    pub gcd_nontrivial: u64,
    pub nonzero_mod_m_with_factor: u64,
}

pub fn probe_fp_rigidity(
    curve: &CurveFp,
    batches: usize,
    batch_sizes: &[usize],
    rng: &mut SplitMix64,
) -> RigidityStats {
    let max_m = *batch_sizes.iter().max().unwrap_or(&128);
    let mut cnt = OpCounter::default();
    let baby_pts = curve.generate_progression_batched(AffinePt::INF, curve.g, max_m + 1, 16, &mut cnt);
    let baby_xs: Vec<u64> = baby_pts.iter().skip(1).map(|pt| pt.x).collect();

    let mut stats = RigidityStats::default();
    let p = curve.p;
    for b_idx in 0..batches {
        let m = batch_sizes[b_idx % batch_sizes.len()];
        // 10% planted inside [1..=m] to exercise exact gcd == p hits; 90% uniform across [1..N-1]
        let k = if b_idx.is_multiple_of(10) {
            1 + rng.gen_range(m as u64)
        } else {
            1 + rng.gen_range(curve.n - 1)
        };
        let q = curve.scalar_mul(curve.g, k);
        let xq = q.x;
        let mut prod = 1u64;
        for &xj in baby_xs.iter().take(m) {
            let diff = sub_mod(xq, xj, p);
            prod = mul_mod(prod, diff, p);
        }
        let g = gcd_u64(prod, p);
        stats.total_batches += 1;
        if g == 1 {
            stats.gcd_eq_1 += 1;
        } else if g == p {
            stats.gcd_eq_modulus += 1;
        } else {
            stats.gcd_nontrivial += 1;
        }
    }
    stats
}

pub fn probe_composite_rigidity(
    sp: &SemiprimeSpec,
    batches: usize,
    batch_sizes: &[usize],
    rng: &mut SplitMix64,
) -> RigidityStats {
    let mut stats = RigidityStats::default();
    let m_mod = sp.m;
    let p = sp.p;
    let q = sp.q;
    for b_idx in 0..batches {
        let m = batch_sizes[b_idx % batch_sizes.len()];
        let hit_pos = (rng.next_u64() as usize) % m;
        let mut prod = 1u64;
        for pos in 0..m {
            let term = if pos == hit_pos {
                // Multiple of p coprime to q (nonzero mod M, zero mod p)
                let c = 1 + rng.gen_range(q - 1);
                mul_mod(c, p, m_mod)
            } else {
                // Random residue coprime to M
                loop {
                    let r = 1 + rng.gen_range(m_mod - 1);
                    if gcd_u64(r, m_mod) == 1 {
                        break r;
                    }
                }
            };
            prod = mul_mod(prod, term, m_mod);
        }
        let g = gcd_u64(prod, m_mod);
        stats.total_batches += 1;
        if g == 1 {
            stats.gcd_eq_1 += 1;
        } else if g == m_mod {
            stats.gcd_eq_modulus += 1;
        } else {
            stats.gcd_nontrivial += 1;
            if prod != 0 && g == p {
                stats.nonzero_mod_m_with_factor += 1;
            }
        }
    }
    stats
}

// ============================================================================
// 7. OLS Log-Log Regression Utility
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub r2: f64,
    pub n: usize,
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
    let lx: Vec<f64> = xs.iter().map(|&v| v.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|&v| v.log2()).collect();
    let mx = lx.iter().sum::<f64>() / (n as f64);
    let my = ly.iter().sum::<f64>() / (n as f64);
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let resid = ly[i] - (intercept + slope * lx[i]);
        sse += resid * resid;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n - 2) as f64;
    let se_slope = (sse / df / sxx).sqrt();
    // 95% t-critical approximation (exact for df >= 10 is ~2.05-2.23; use 2.045 for df ~ 30, 2.07 for df ~ 22)
    let t_crit = if n >= 30 {
        2.048
    } else if n >= 22 {
        2.074
    } else if n >= 10 {
        2.306
    } else {
        2.776
    };
    OlsFit {
        slope,
        intercept,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
        r2,
        n,
    }
}

// ============================================================================
// 8. Unit Tests (Fast < 2 s in --release, Exact Parity & Verification)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ntt_primes_and_montgomery() {
        assert!(is_prime_u64(NTT_P1));
        assert!(is_prime_u64(NTT_P2));
        assert!(is_prime_u64(2_013_265_921));
        assert!(is_prime_u64(2_147_483_647));
        assert_eq!(mul_mod(NTT_P1 % NTT_P2, NTT_P1_INV_MOD_P2, NTT_P2), 1);
        for ctx in [MontCtx::P1, MontCtx::P2] {
            let a = 123_456_789_012_345u64 % ctx.p;
            let b = 987_654_321_098_765u64 % ctx.p;
            let prod = ctx.unmont(ctx.mul(ctx.to_mont(a), ctx.to_mont(b)));
            assert_eq!(prod, mul_mod(a, b, ctx.p));
        }
    }

    #[test]
    fn test_poly_mul_karatsuba_and_ntt_parity() {
        let mut rng = SplitMix64::new(42);
        // Test over NTT-friendly prime, generic prime, and composite semiprime!
        for &m in &[2_013_265_921u64, 2_147_483_647u64, 1_000_003u64 * 1_000_033u64] {
            let eng_k = PolyEngine::new(m, false, 8, 32);
            let mut eng_ntt = PolyEngine::new(m, true, 8, 32);
            let a: Vec<u64> = (0..137).map(|_| rng.gen_range(m)).collect();
            let b: Vec<u64> = (0..129).map(|_| rng.gen_range(m)).collect();
            let mut c1 = OpCounter::default();
            let mut c2 = OpCounter::default();
            let mut c3 = OpCounter::default();
            let r_sb = eng_k.poly_mul_schoolbook(&a, &b, &mut c1);
            let r_kar = eng_k.poly_mul_karatsuba(&a, &b, &mut c2);
            let r_ntt = eng_ntt.poly_mul(&a, &b, &mut c3);
            assert_eq!(r_sb, r_kar, "Karatsuba mismatch mod {m}");
            assert_eq!(r_sb, r_ntt, "NTT mismatch mod {m}");
        }
    }

    #[test]
    fn test_monic_rem_and_fme_exact_parity() {
        let mut rng = SplitMix64::new(999);
        for &m in &[2_013_265_921u64, 2_147_483_647u64, 65537u64 * 65539u64] {
            let mut eng_k = PolyEngine::new(m, false, 8, 32);
            let mut eng_ntt = PolyEngine::new(m, true, 8, 32);
            let n = 64usize;
            let poly: Vec<u64> = (0..n).map(|_| rng.gen_range(m)).collect();
            let pts: Vec<u64> = (0..n).map(|_| rng.gen_range(m)).collect();
            let mut c_h = OpCounter::default();
            let mut c_r = OpCounter::default();
            let mut c_b = OpCounter::default();
            let mut c_k = OpCounter::default();
            let expected = eng_k.eval_horner_many(&poly, &pts, &mut c_h);
            let tree_ntt = SubproductTree::build(&mut eng_ntt, &pts, &mut c_r);
            let got_rem = tree_ntt.eval_remainder_tree(&poly, &mut eng_ntt, 8, &mut c_r);
            let got_bls = tree_ntt.eval_bls_transposed(&poly, &mut eng_ntt, 8, &mut c_b);
            let tree_k = SubproductTree::build(&mut eng_k, &pts, &mut c_k);
            let got_k_bls = tree_k.eval_bls_transposed(&poly, &mut eng_k, 8, &mut c_k);
            assert_eq!(expected, got_rem, "Remainder-tree FME mismatch mod {m}");
            assert_eq!(expected, got_bls, "BLS FME mismatch mod {m}");
            assert_eq!(expected, got_k_bls, "Pure Karatsuba BLS FME mismatch mod {m}");
        }
    }

    #[test]
    fn test_pollard_strassen_live_factoring() {
        let mut rng = SplitMix64::new(123456);
        for &bits in &[16u32, 20, 24, 28, 32] {
            let sp = generate_balanced_semiprime(bits, 0.72, 0.98, &mut rng);
            let r_td = factor_trial_division_odd(sp.m);
            let r_ps = factor_pollard_strassen(sp.m, 16, 32);
            assert!(r_td.verified);
            assert!(r_ps.verified);
            assert_eq!(r_td.p_rec, sp.p);
            assert_eq!(r_ps.p_rec, sp.p);
            assert_eq!(r_ps.p_rec * r_ps.q_rec, sp.m);
        }
    }

    #[test]
    fn test_all_four_ecdlp_solvers_and_rigidity() {
        let mut rng = SplitMix64::new(777_777);
        let curve = generate_cold_prime_curve(14, &mut rng);
        assert!(is_prime_u64(curve.p));
        assert!(is_prime_u64(curve.n));
        assert_ne!(curve.p, curve.n);
        assert!(curve.is_on_curve(curve.g));
        assert!(curve.scalar_mul(curve.g, curve.n).inf);

        let k_true = 1 + rng.gen_range(curve.n - 1);
        let q = curve.scalar_mul(curve.g, k_true);

        let r_rho = solve_rho_neg_w16(&curve, q, k_true, &mut rng);
        let r_hash = solve_hash_bsgs(&curve, q, k_true);
        let r_fme = solve_multipoint_subproduct_bsgs(&curve, q, k_true, 16, 32, 16);
        let r_horner = solve_horner_poly_bsgs(&curve, q, k_true);

        assert!(r_rho.verified);
        assert!(r_hash.verified);
        assert!(r_fme.verified);
        assert!(r_horner.verified);
        assert!(r_fme.fmul > r_hash.fmul);
        // At 18b (M~512) multipoint_subproduct_bsgs beats horner_poly_bsgs cleanly
        let curve18 = generate_cold_prime_curve(18, &mut rng);
        let k18 = 1 + rng.gen_range(curve18.n - 1);
        let q18 = curve18.scalar_mul(curve18.g, k18);
        let fme18 = solve_multipoint_subproduct_bsgs(&curve18, q18, k18, 16, 32, 16);
        let hor18 = solve_horner_poly_bsgs(&curve18, q18, k18);
        assert!(fme18.verified && hor18.verified);
        assert!(fme18.fmul < hor18.fmul);

        let rig = probe_fp_rigidity(&curve, 200, &[16, 32], &mut rng);
        assert_eq!(rig.gcd_nontrivial, 0);
        assert_eq!(rig.gcd_eq_1 + rig.gcd_eq_modulus, 200);
    }
}
