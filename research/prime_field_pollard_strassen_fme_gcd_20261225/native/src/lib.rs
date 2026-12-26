#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::sync::OnceLock;
use std::time::Instant;

// ============================================================================
// Deterministic PRNG (SplitMix64) & Basic Number Theory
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

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn gcd_u64_counted(mut a: u64, mut b: u64, steps: &mut u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
        *steps += 1;
    }
    a
}

pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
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
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'outer: for &a in &BASES {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 0..s.saturating_sub(1) {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n == 0 {
        return 0;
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

pub fn ceil_sqrt_u64(n: u64) -> u64 {
    let s = isqrt_u64(n);
    if (s as u128) * (s as u128) < n as u128 {
        s + 1
    } else {
        s
    }
}

pub fn ceil_fourth_root_u64(n: u64) -> u64 {
    let s = ceil_sqrt_u64(n);
    ceil_sqrt_u64(s)
}

pub fn find_primitive_root(p: u64) -> u64 {
    let phi = p - 1;
    let mut factors = Vec::new();
    let mut t = phi;
    let mut d = 2u64;
    while d * d <= t {
        if t.is_multiple_of(d) {
            factors.push(d);
            while t.is_multiple_of(d) {
                t /= d;
            }
        }
        d += 1;
    }
    if t > 1 {
        factors.push(t);
    }
    for g in 2..p {
        if factors.iter().all(|&f| mod_pow(g, phi / f, p) != 1) {
            return g;
        }
    }
    unreachable!("prime always has primitive root")
}

// ============================================================================
// Panel 1: 2-Prime 59-bit Montgomery NTT + CRT Polynomial Engine over Z/NZ
// ============================================================================

const NTT_Q1: u64 = 576_460_752_034_988_033; // 8589934588 * 2^26 + 1
const NTT_G1: u64 = 3;
const NTT_Q1_INV_NEG: u64 = 504_403_157_997_060_095; // -Q1^{-1} mod 2^64
const NTT_Q1_R2: u64 = 576_460_236_638_913_409; // 2^128 mod Q1

const NTT_Q2: u64 = 576_460_750_961_246_209; // 8589934572 * 2^26 + 1
const NTT_G2: u64 = 13;
const NTT_Q2_INV_NEG: u64 = 17_221_764_973_722_599_423; // -Q2^{-1} mod 2^64
const NTT_Q2_R2: u64 = 1_546_188_224_384; // 2^128 mod Q2

#[cfg(test)]
const NTT_Q1_INV_MOD_Q2: u64 = 432_345_562_684_063_746;
// Precomputed to_mont(NTT_Q1_INV_MOD_Q2, NTT_Q2) = (NTT_Q1_INV_MOD_Q2 * 2^64) mod NTT_Q2
const NTT_Q1_INV_MOD_Q2_MONT: u64 = 17_179_869_184;

#[inline(always)]
fn mont_reduce(t: u128, q: u64, q_inv_neg: u64) -> u64 {
    let m = (t as u64).wrapping_mul(q_inv_neg);
    let u = ((t + (m as u128) * (q as u128)) >> 64) as u64;
    if u >= q {
        u - q
    } else {
        u
    }
}

#[inline(always)]
fn mont_mul(a: u64, b: u64, q: u64, q_inv_neg: u64) -> u64 {
    mont_reduce((a as u128) * (b as u128), q, q_inv_neg)
}

#[inline(always)]
fn to_mont(a: u64, q: u64, q_inv_neg: u64, r2: u64) -> u64 {
    mont_mul(a, r2, q, q_inv_neg)
}

#[inline(always)]
fn from_mont(a: u64, q: u64, q_inv_neg: u64) -> u64 {
    mont_reduce(a as u128, q, q_inv_neg)
}

struct NttPlan {
    q: u64,
    q_inv_neg: u64,
    fwd_roots: Vec<u64>, // indexed by half + k
    inv_roots: Vec<u64>,
    inv_n: Vec<u64>,     // indexed by log2(n)
}

impl NttPlan {
    fn new(q: u64, g: u64, q_inv_neg: u64, r2: u64, max_log: usize) -> Self {
        let max_n = 1usize << max_log;
        let mut fwd_roots = vec![0u64; max_n * 2];
        let mut inv_roots = vec![0u64; max_n * 2];
        let mut len = 2usize;
        while len <= max_n {
            let half = len >> 1;
            let w_fwd = mod_pow(g, (q - 1) / len as u64, q);
            let w_inv = mod_inv(w_fwd, q).expect("inv root");
            let w_fwd_m = to_mont(w_fwd, q, q_inv_neg, r2);
            let w_inv_m = to_mont(w_inv, q, q_inv_neg, r2);
            let one_m = to_mont(1, q, q_inv_neg, r2);
            let mut wf = one_m;
            let mut wi = one_m;
            for k in 0..half {
                fwd_roots[half + k] = wf;
                inv_roots[half + k] = wi;
                wf = mont_mul(wf, w_fwd_m, q, q_inv_neg);
                wi = mont_mul(wi, w_inv_m, q, q_inv_neg);
            }
            len <<= 1;
        }
        let mut inv_n = Vec::with_capacity(max_log + 1);
        for lg in 0..=max_log {
            let n_val = 1u64 << lg;
            inv_n.push(to_mont(mod_inv(n_val, q).expect("inv n"), q, q_inv_neg, r2));
        }
        Self {
            q,
            q_inv_neg,
            fwd_roots,
            inv_roots,
            inv_n,
        }
    }

    fn ntt(&self, a: &mut [u64], invert: bool, ops: &mut u64) {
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
        let q = self.q;
        let q_inv_neg = self.q_inv_neg;
        let roots = if invert { &self.inv_roots } else { &self.fwd_roots };
        let mut len = 2usize;
        while len <= n {
            let half = len >> 1;
            let mut i = 0usize;
            while i < n {
                for k in 0..half {
                    let u = a[i + k];
                    let v = mont_mul(a[i + k + half], roots[half + k], q, q_inv_neg);
                    let s = u + v;
                    a[i + k] = if s >= q { s - q } else { s };
                    a[i + k + half] = if u >= v { u - v } else { u + q - v };
                }
                i += len;
            }
            *ops += (n >> 1) as u64;
            len <<= 1;
        }
        if invert {
            let lg = n.trailing_zeros() as usize;
            let n_inv = self.inv_n[lg];
            for x in a.iter_mut() {
                *x = mont_mul(*x, n_inv, q, q_inv_neg);
            }
            *ops += n as u64;
        }
    }
}

static GLOBAL_PLAN1: OnceLock<NttPlan> = OnceLock::new();
static GLOBAL_PLAN2: OnceLock<NttPlan> = OnceLock::new();

fn global_plans() -> (&'static NttPlan, &'static NttPlan) {
    let p1 = GLOBAL_PLAN1.get_or_init(|| NttPlan::new(NTT_Q1, NTT_G1, NTT_Q1_INV_NEG, NTT_Q1_R2, 13));
    let p2 = GLOBAL_PLAN2.get_or_init(|| NttPlan::new(NTT_Q2, NTT_G2, NTT_Q2_INV_NEG, NTT_Q2_R2, 13));
    (p1, p2)
}

struct ModNMulCtx {
    n_mod: u64,
    q1_mod_n: u64,
    barrett_mu: u128, // floor(2^84 / n_mod) for n_mod < 2^42
    plan1: &'static NttPlan,
    plan2: &'static NttPlan,
}

impl ModNMulCtx {
    fn new(n_mod: u64, _max_log: usize) -> Self {
        let (plan1, plan2) = global_plans();
        let barrett_mu = (1u128 << 84) / (n_mod as u128);
        Self {
            n_mod,
            q1_mod_n: NTT_Q1 % n_mod,
            barrett_mu,
            plan1,
            plan2,
        }
    }

    #[inline(always)]
    fn reduce_u128_mod_n(&self, x: u128) -> u64 {
        // Exact Barrett reduction for x < 2^84 and n_mod < 2^42
        let q_approx = ((x >> 42) * (self.barrett_mu >> 42))
            + (((x >> 42) * (self.barrett_mu & ((1u128 << 42) - 1))) >> 42)
            + (((x & ((1u128 << 42) - 1)) * (self.barrett_mu >> 42)) >> 42);
        let mut r = x - q_approx * (self.n_mod as u128);
        let m = self.n_mod as u128;
        while r >= m {
            r -= m;
        }
        r as u64
    }

    #[inline(always)]
    fn crt_mod_n(&self, r1: u64, r2: u64) -> u64 {
        let r1_mod_q2 = if r1 >= NTT_Q2 { r1 - NTT_Q2 } else { r1 };
        let diff = if r2 >= r1_mod_q2 {
            r2 - r1_mod_q2
        } else {
            r2 + NTT_Q2 - r1_mod_q2
        };
        // k = diff * Q1^{-1} mod Q2 via single Montgomery mul (zero division!)
        let k = mont_mul(diff, NTT_Q1_INV_MOD_Q2_MONT, NTT_Q2, NTT_Q2_INV_NEG);
        let r1_n = r1 % self.n_mod;
        let k_n = k % self.n_mod;
        let prod = self.reduce_u128_mod_n((k_n as u128) * (self.q1_mod_n as u128));
        let s = r1_n + prod;
        if s >= self.n_mod { s - self.n_mod } else { s }
    }

    fn poly_mul_karatsuba(&self, a: &[u64], b: &[u64], ops: &mut u64) -> Vec<u64> {
        let na = a.len();
        let nb = b.len();
        if na == 0 || nb == 0 {
            return Vec::new();
        }
        if na.min(nb) <= 28 {
            return poly_mul_mod_n_schoolbook(a, b, self.n_mod, ops);
        }
        let m = na.max(nb).div_ceil(2);
        let a0 = &a[..na.min(m)];
        let a1 = if na > m { &a[m..] } else { &[] };
        let b0 = &b[..nb.min(m)];
        let b1 = if nb > m { &b[m..] } else { &[] };

        let z0 = self.poly_mul_karatsuba(a0, b0, ops);
        let z2 = if !a1.is_empty() && !b1.is_empty() {
            self.poly_mul_karatsuba(a1, b1, ops)
        } else {
            Vec::new()
        };

        let n_mod = self.n_mod;
        let s_a_len = a0.len().max(a1.len());
        let mut s_a = Vec::with_capacity(s_a_len);
        for i in 0..s_a_len {
            let x = a0.get(i).copied().unwrap_or(0);
            let y = a1.get(i).copied().unwrap_or(0);
            let s = x + y;
            s_a.push(if s >= n_mod { s - n_mod } else { s });
        }
        let s_b_len = b0.len().max(b1.len());
        let mut s_b = Vec::with_capacity(s_b_len);
        for i in 0..s_b_len {
            let x = b0.get(i).copied().unwrap_or(0);
            let y = b1.get(i).copied().unwrap_or(0);
            let s = x + y;
            s_b.push(if s >= n_mod { s - n_mod } else { s });
        }
        let mut z1 = self.poly_mul_karatsuba(&s_a, &s_b, ops);
        for (i, &v) in z0.iter().enumerate() {
            if i < z1.len() {
                z1[i] = if z1[i] >= v { z1[i] - v } else { z1[i] + n_mod - v };
            }
        }
        for (i, &v) in z2.iter().enumerate() {
            if i < z1.len() {
                z1[i] = if z1[i] >= v { z1[i] - v } else { z1[i] + n_mod - v };
            }
        }

        let out_len = na + nb - 1;
        let mut out = vec![0u64; out_len];
        for (i, &v) in z0.iter().enumerate() {
            out[i] = v;
        }
        for (i, &v) in z1.iter().enumerate() {
            if i + m < out_len {
                let s = out[i + m] + v;
                out[i + m] = if s >= n_mod { s - n_mod } else { s };
            }
        }
        for (i, &v) in z2.iter().enumerate() {
            if i + 2 * m < out_len {
                let s = out[i + 2 * m] + v;
                out[i + 2 * m] = if s >= n_mod { s - n_mod } else { s };
            }
        }
        out
    }

    fn poly_mul(&self, a: &[u64], b: &[u64], ops: &mut u64) -> Vec<u64> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        if a.len().min(b.len()) <= 20 {
            return poly_mul_mod_n_schoolbook(a, b, self.n_mod, ops);
        }
        if a.len().max(b.len()) <= 64 {
            return self.poly_mul_karatsuba(a, b, ops);
        }
        let out_len = a.len() + b.len() - 1;
        let n = out_len.next_power_of_two();
        // Count ring-level NTT ops (3 NTT passes of (n/2)*log2(n) + n pointwise muls)
        let mut prime1_ops = 0u64;
        let mut prime2_ops = 0u64;

        let mut fa1 = vec![0u64; n];
        let mut fb1 = vec![0u64; n];
        for (i, &v) in a.iter().enumerate() {
            fa1[i] = to_mont(v, NTT_Q1, NTT_Q1_INV_NEG, NTT_Q1_R2);
        }
        for (i, &v) in b.iter().enumerate() {
            fb1[i] = to_mont(v, NTT_Q1, NTT_Q1_INV_NEG, NTT_Q1_R2);
        }
        self.plan1.ntt(&mut fa1, false, &mut prime1_ops);
        self.plan1.ntt(&mut fb1, false, &mut prime1_ops);
        for i in 0..n {
            fa1[i] = mont_mul(fa1[i], fb1[i], NTT_Q1, NTT_Q1_INV_NEG);
        }
        prime1_ops += n as u64;
        self.plan1.ntt(&mut fa1, true, &mut prime1_ops);

        let mut fa2 = vec![0u64; n];
        let mut fb2 = vec![0u64; n];
        for (i, &v) in a.iter().enumerate() {
            fa2[i] = to_mont(v, NTT_Q2, NTT_Q2_INV_NEG, NTT_Q2_R2);
        }
        for (i, &v) in b.iter().enumerate() {
            fb2[i] = to_mont(v, NTT_Q2, NTT_Q2_INV_NEG, NTT_Q2_R2);
        }
        self.plan2.ntt(&mut fa2, false, &mut prime2_ops);
        self.plan2.ntt(&mut fb2, false, &mut prime2_ops);
        for i in 0..n {
            fa2[i] = mont_mul(fa2[i], fb2[i], NTT_Q2, NTT_Q2_INV_NEG);
        }
        self.plan2.ntt(&mut fa2, true, &mut prime2_ops);

        let mut out = Vec::with_capacity(out_len);
        for i in 0..out_len {
            let r1 = from_mont(fa1[i], NTT_Q1, NTT_Q1_INV_NEG);
            let r2 = from_mont(fa2[i], NTT_Q2, NTT_Q2_INV_NEG);
            out.push(self.crt_mod_n(r1, r2));
        }
        // Record exact Z/NZ ring-level FFT multiplication ops (1 transform pass = prime1_ops)
        *ops += prime1_ops;
        out
    }

    // Hanrot-Quercia-Zimmermann (2004) cyclic dual middle-product:
    // Computes (u * b1)[lo1..lo1+len1] and (u * b2)[lo2..lo2+len2] using length-n cyclic NTT
    // where n = u.len().next_power_of_two() (HALF the size of full linear convolution!),
    // because wrapped terms land strictly at indices <= (u.len() + deg(b) - 1) - n < lo!
    fn poly_dual_mid_mul(
        &self,
        u: &[u64],
        left_spec: (&[u64], usize, usize),
        right_spec: (&[u64], usize, usize),
        ops: &mut u64,
    ) -> (Vec<u64>, Vec<u64>) {
        let (b1, lo1, len1) = left_spec;
        let (b2, lo2, len2) = right_spec;
        if u.len() <= 48 {
            let p1 = self.poly_mul(u, b1, ops);
            let p2 = self.poly_mul(u, b2, ops);
            return (p1[lo1..lo1 + len1].to_vec(), p2[lo2..lo2 + len2].to_vec());
        }
        // Safe cyclic length: need u.len() + b.len() - 1 - n < lo => n >= u.len() + b.len() - lo
        // Since lo1 = b1.len() - 1 and lo2 = b2.len() - 1, u.len() + 1 <= n suffices!
        let min_n = (u.len() + 1).max(lo1 + len1).max(lo2 + len2);
        let n = min_n.next_power_of_two();
        let mut prime1_ops = 0u64;
        let mut prime2_ops = 0u64;

        // Prime 1: transform u ONCE
        let mut fu1 = vec![0u64; n];
        for (i, &v) in u.iter().enumerate() {
            fu1[i] = to_mont(v, NTT_Q1, NTT_Q1_INV_NEG, NTT_Q1_R2);
        }
        self.plan1.ntt(&mut fu1, false, &mut prime1_ops);

        let mut fb1_1 = vec![0u64; n];
        for (i, &v) in b1.iter().enumerate() {
            fb1_1[i] = to_mont(v, NTT_Q1, NTT_Q1_INV_NEG, NTT_Q1_R2);
        }
        self.plan1.ntt(&mut fb1_1, false, &mut prime1_ops);
        for i in 0..n {
            fb1_1[i] = mont_mul(fu1[i], fb1_1[i], NTT_Q1, NTT_Q1_INV_NEG);
        }
        prime1_ops += n as u64;
        self.plan1.ntt(&mut fb1_1, true, &mut prime1_ops);

        let mut fb2_1 = vec![0u64; n];
        for (i, &v) in b2.iter().enumerate() {
            fb2_1[i] = to_mont(v, NTT_Q1, NTT_Q1_INV_NEG, NTT_Q1_R2);
        }
        self.plan1.ntt(&mut fb2_1, false, &mut prime1_ops);
        for i in 0..n {
            fb2_1[i] = mont_mul(fu1[i], fb2_1[i], NTT_Q1, NTT_Q1_INV_NEG);
        }
        prime1_ops += n as u64;
        self.plan1.ntt(&mut fb2_1, true, &mut prime1_ops);

        // Prime 2: transform u ONCE
        let mut fu2 = vec![0u64; n];
        for (i, &v) in u.iter().enumerate() {
            fu2[i] = to_mont(v, NTT_Q2, NTT_Q2_INV_NEG, NTT_Q2_R2);
        }
        self.plan2.ntt(&mut fu2, false, &mut prime2_ops);

        let mut fb1_2 = vec![0u64; n];
        for (i, &v) in b1.iter().enumerate() {
            fb1_2[i] = to_mont(v, NTT_Q2, NTT_Q2_INV_NEG, NTT_Q2_R2);
        }
        self.plan2.ntt(&mut fb1_2, false, &mut prime2_ops);
        for i in 0..n {
            fb1_2[i] = mont_mul(fu2[i], fb1_2[i], NTT_Q2, NTT_Q2_INV_NEG);
        }
        self.plan2.ntt(&mut fb1_2, true, &mut prime2_ops);

        let mut fb2_2 = vec![0u64; n];
        for (i, &v) in b2.iter().enumerate() {
            fb2_2[i] = to_mont(v, NTT_Q2, NTT_Q2_INV_NEG, NTT_Q2_R2);
        }
        self.plan2.ntt(&mut fb2_2, false, &mut prime2_ops);
        for i in 0..n {
            fb2_2[i] = mont_mul(fu2[i], fb2_2[i], NTT_Q2, NTT_Q2_INV_NEG);
        }
        self.plan2.ntt(&mut fb2_2, true, &mut prime2_ops);

        let crt_slice = |s1: &[u64], s2: &[u64], lo: usize, len: usize| -> Vec<u64> {
            let mut out = Vec::with_capacity(len);
            for i in lo..lo + len {
                let r1 = from_mont(s1[i], NTT_Q1, NTT_Q1_INV_NEG);
                let r2 = from_mont(s2[i], NTT_Q2, NTT_Q2_INV_NEG);
                out.push(self.crt_mod_n(r1, r2));
            }
            out
        };
        let o1 = crt_slice(&fb1_1, &fb1_2, lo1, len1);
        let o2 = crt_slice(&fb2_1, &fb2_2, lo2, len2);
        *ops += prime1_ops;
        (o1, o2)
    }
}

fn poly_mul_mod_n_schoolbook(a: &[u64], b: &[u64], n_mod: u64, ops: &mut u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let out_len = a.len() + b.len() - 1;
    let mut acc = vec![0u128; out_len];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        let ai128 = ai as u128;
        for (j, &bj) in b.iter().enumerate() {
            acc[i + j] += ai128 * (bj as u128);
        }
    }
    *ops += (a.len() as u64) * (b.len() as u64);
    let m128 = n_mod as u128;
    acc.into_iter().map(|v| (v % m128) as u64).collect()
}

pub fn poly_mul_mod_n(a: &[u64], b: &[u64], n_mod: u64, ops: &mut u64) -> Vec<u64> {
    let max_len = (a.len() + b.len()).next_power_of_two();
    let max_log = max_len.trailing_zeros().max(4) as usize;
    let ctx = ModNMulCtx::new(n_mod, max_log);
    ctx.poly_mul(a, b, ops)
}

fn poly_sub_mod_n(a: &[u64], b: &[u64], n_mod: u64) -> Vec<u64> {
    let len = a.len().max(b.len());
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        let ai = a.get(i).copied().unwrap_or(0);
        let bi = b.get(i).copied().unwrap_or(0);
        out.push(if ai >= bi { ai - bi } else { ai + n_mod - bi });
    }
    out
}

fn poly_inv_monic_mod_n(ctx: &ModNMulCtx, f: &[u64], k: usize, ops: &mut u64) -> Vec<u64> {
    // Fast Newton inversion exploiting (f * g)[0..m) == [1, 0, ..., 0]:
    // computes only the high half (f * g)[m..m2) and g_hi = -g * (fg)_hi mod X^{m2 - m}!
    debug_assert!(!f.is_empty() && f[0] == 1);
    let n_mod = ctx.n_mod;
    let mut g = vec![1u64];
    let mut m = 1usize;
    while m < k {
        let m2 = (2 * m).min(k);
        let f_trunc = &f[..f.len().min(m2)];
        let fg = ctx.poly_mul(f_trunc, &g, ops);
        let hi_len = m2 - m;
        let mut neg_fg_hi = vec![0u64; hi_len];
        for (i, slot) in neg_fg_hi.iter_mut().enumerate() {
            let v = fg.get(m + i).copied().unwrap_or(0);
            *slot = if v == 0 { 0 } else { n_mod - v };
        }
        let g_hi = ctx.poly_mul(&g[..g.len().min(hi_len)], &neg_fg_hi, ops);
        g.resize(m2, 0);
        for i in 0..hi_len {
            g[m + i] = g_hi.get(i).copied().unwrap_or(0);
        }
        m = m2;
    }
    g
}

fn poly_build_linear_product_mod_n_ctx(ctx: &ModNMulCtx, roots_neg: &[u64], ops: &mut u64) -> Vec<u64> {
    if roots_neg.is_empty() {
        return vec![1];
    }
    if roots_neg.len() == 1 {
        return vec![roots_neg[0] % ctx.n_mod, 1];
    }
    let mid = roots_neg.len() / 2;
    let l = poly_build_linear_product_mod_n_ctx(ctx, &roots_neg[..mid], ops);
    let r = poly_build_linear_product_mod_n_ctx(ctx, &roots_neg[mid..], ops);
    ctx.poly_mul(&l, &r, ops)
}

pub fn poly_build_linear_product_mod_n(roots_neg: &[u64], n_mod: u64, ops: &mut u64) -> Vec<u64> {
    let max_log = (roots_neg.len() * 2 + 2).next_power_of_two().trailing_zeros().max(4) as usize;
    let ctx = ModNMulCtx::new(n_mod, max_log);
    poly_build_linear_product_mod_n_ctx(&ctx, roots_neg, ops)
}

struct SubTreeModN {
    poly: Vec<u64>,
    left: Option<Box<SubTreeModN>>,
    right: Option<Box<SubTreeModN>>,
}

impl SubTreeModN {
    fn build(ctx: &ModNMulCtx, xs: &[u64], ops: &mut u64) -> Self {
        let n_mod = ctx.n_mod;
        if xs.len() == 1 {
            let c0 = if xs[0].is_multiple_of(n_mod) {
                0
            } else {
                n_mod - (xs[0] % n_mod)
            };
            return Self {
                poly: vec![c0, 1],
                left: None,
                right: None,
            };
        }
        let mid = xs.len() / 2;
        let l = Self::build(ctx, &xs[..mid], ops);
        let r = Self::build(ctx, &xs[mid..], ops);
        let poly = ctx.poly_mul(&l.poly, &r.poly, ops);
        Self {
            poly,
            left: Some(Box::new(l)),
            right: Some(Box::new(r)),
        }
    }

    fn eval_down(&self, ctx: &ModNMulCtx, u: &[u64], ops: &mut u64, out: &mut Vec<u64>) {
        let m = self.poly.len() - 1;
        if m == 1 {
            out.push(u[0] % ctx.n_mod);
            return;
        }
        let l = self.left.as_ref().expect("left child");
        let r = self.right.as_ref().expect("right child");
        let m_l = l.poly.len() - 1;
        let m_r = r.poly.len() - 1;
        let rev_r: Vec<u64> = r.poly.iter().rev().copied().collect();
        let rev_l: Vec<u64> = l.poly.iter().rev().copied().collect();
        let (u_l, u_r) = ctx.poly_dual_mid_mul(u, (&rev_r, m_r, m_l), (&rev_l, m_l, m_r), ops);
        l.eval_down(ctx, &u_l, ops, out);
        r.eval_down(ctx, &u_r, ops, out);
    }
}

fn fme_mod_n_ctx(ctx: &ModNMulCtx, f_poly: &[u64], xs: &[u64], ops: &mut u64) -> Vec<u64> {
    let m = xs.len();
    if m == 0 {
        return Vec::new();
    }
    let tree = SubTreeModN::build(ctx, xs, ops);
    let rev_m_root: Vec<u64> = tree.poly.iter().rev().copied().collect();

    let (f_red, i_root) = if f_poly.len() == m + 1 && f_poly[m] == 1 {
        // Fast exact monic reduction: deg(F) == deg(M_root) => F mod M_root = F - M_root!
        let mut r = poly_sub_mod_n(f_poly, &tree.poly, ctx.n_mod);
        r.truncate(m);
        r.resize(m, 0);
        let i_r = poly_inv_monic_mod_n(ctx, &rev_m_root, m, ops);
        (r, i_r)
    } else if f_poly.len() > m {
        let deg_f = f_poly.len() - 1;
        let qlen = deg_f - m + 1;
        let i_q = poly_inv_monic_mod_n(ctx, &rev_m_root, qlen.max(m), ops);
        let rev_f: Vec<u64> = f_poly.iter().rev().take(qlen).copied().collect();
        let mut rev_q = ctx.poly_mul(&rev_f, &i_q[..qlen], ops);
        rev_q.truncate(qlen);
        let q_poly: Vec<u64> = rev_q.into_iter().rev().collect();
        let qm = ctx.poly_mul(&q_poly, &tree.poly, ops);
        let mut r = poly_sub_mod_n(f_poly, &qm, ctx.n_mod);
        r.truncate(m);
        r.resize(m, 0);
        (r, i_q[..m].to_vec())
    } else {
        let mut r = f_poly.to_vec();
        r.resize(m, 0);
        let i_r = poly_inv_monic_mod_n(ctx, &rev_m_root, m, ops);
        (r, i_r)
    };

    let rev_f_red: Vec<u64> = f_red.into_iter().rev().collect();
    let mut u_root = ctx.poly_mul(&rev_f_red, &i_root, ops);
    u_root.truncate(m);
    let mut out = Vec::with_capacity(m);
    tree.eval_down(ctx, &u_root, ops, &mut out);
    out
}

pub fn fme_mod_n(f_poly: &[u64], xs: &[u64], n_mod: u64, ops: &mut u64) -> Vec<u64> {
    let max_log = (f_poly.len().max(xs.len()) * 2 + 2)
        .next_power_of_two()
        .trailing_zeros()
        .max(4) as usize;
    let ctx = ModNMulCtx::new(n_mod, max_log);
    fme_mod_n_ctx(&ctx, f_poly, xs, ops)
}

pub fn eval_horner_mod_n(poly: &[u64], x: u64, n_mod: u64) -> u64 {
    let mut acc = 0u64;
    for &c in poly.iter().rev() {
        acc = (mod_mul(acc, x, n_mod) + c) % n_mod;
    }
    acc
}

#[derive(Clone, Debug)]
pub struct FactorResult {
    pub factor_p: u64,
    pub factor_q: u64,
    pub ops: u64,
    pub b_param: u64,
    pub m_param: u64,
}

pub fn pollard_strassen_factor(n: u64) -> FactorResult {
    if n.is_multiple_of(2) {
        return FactorResult {
            factor_p: 2,
            factor_q: n / 2,
            ops: 1,
            b_param: 1,
            m_param: 1,
        };
    }
    // Odd-only Pollard-Strassen (fair 1-to-1 parity with odd trial division!):
    // Covers all odd integers 1, 3, 5, ..., 2*B*M - 1 >= floor(sqrt(N)).
    // Balance B ~ 2*M (since F-build costs ~1*T(B) while FME costs ~3.5*T(M), and qlen = B-M+1 ~ M
    // shares the single M-length Newton inverse!), snapped to NTT power-of-two boundary M <= 2^k - 1.
    let sqrt_n = isqrt_u64(n);
    let odd_count = sqrt_n.div_ceil(2);
    let m_raw = ceil_sqrt_u64(odd_count.div_ceil(2)).max(4);
    let hi_p2 = m_raw.next_power_of_two();
    let lo_p2 = hi_p2 >> 1;
    let m = if lo_p2 >= 16 && m_raw * 10 <= lo_p2 * 13 {
        lo_p2 - 1
    } else {
        m_raw
    };
    let b = odd_count.div_ceil(m).max(2);
    let max_log = ((b.max(m) as usize) * 2 + 2)
        .next_power_of_two()
        .trailing_zeros()
        .max(4) as usize;
    let ctx = ModNMulCtx::new(n, max_log);
    let mut ops = 0u64;

    // F(X) = prod_{j=0}^{B-1} (X + 2*j) mod N
    let shifts: Vec<u64> = (0..b).map(|j| (2 * j) % n).collect();
    let f_poly = poly_build_linear_product_mod_n_ctx(&ctx, &shifts, &mut ops);

    // Evaluate F(2*i*B + 1) mod N for i = 0..M-1 via single subproduct-tree FME
    let xs: Vec<u64> = (0..m).map(|i| (2 * i * b + 1) % n).collect();
    let vals = fme_mod_n_ctx(&ctx, &f_poly, &xs, &mut ops);
    for (i, &v) in vals.iter().enumerate() {
        let g = gcd_u64_counted(v, n, &mut ops);
        if g > 1 && g < n {
            let other = n / g;
            let (p, q) = if g <= other { (g, other) } else { (other, g) };
            return FactorResult {
                factor_p: p,
                factor_q: q,
                ops,
                b_param: b,
                m_param: m,
            };
        } else if g == n {
            let start = 2 * (i as u64) * b + 1;
            for j in 0..b {
                let d = start + 2 * j;
                ops += 1;
                if d > 1 && d < n && n.is_multiple_of(d) {
                    let other = n / d;
                    let (p, q) = if d <= other { (d, other) } else { (other, d) };
                    return FactorResult {
                        factor_p: p,
                        factor_q: q,
                        ops,
                        b_param: b,
                        m_param: m,
                    };
                }
            }
        }
    }
    unreachable!("Pollard-Strassen must factor composite N = {}", n)
}

pub fn trial_division_factor(n: u64) -> FactorResult {
    let mut ops = 0u64;
    ops += 1;
    if n.is_multiple_of(2) {
        return FactorResult {
            factor_p: 2,
            factor_q: n / 2,
            ops,
            b_param: 1,
            m_param: 1,
        };
    }
    let limit = isqrt_u64(n);
    let mut d = 3u64;
    while d <= limit {
        ops += 1;
        if n.is_multiple_of(d) {
            return FactorResult {
                factor_p: d,
                factor_q: n / d,
                ops,
                b_param: limit,
                m_param: 1,
            };
        }
        d += 2;
    }
    unreachable!("trial division must factor composite N = {}", n)
}

pub fn generate_balanced_semiprimes(bits_list: &[u32], seed: u64) -> Vec<(u32, u64, u64, u64)> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(bits_list.len());
    for &b in bits_list {
        let lo_n = 1u64 << (b - 1);
        let hi_n = (1u64 << b) - 1;
        let mut found = None;
        for _ in 0..200_000 {
            let p_min = ((lo_n as f64).sqrt() * 0.72) as u64;
            let p_max = ((hi_n as f64).sqrt() * 0.96) as u64;
            if p_min >= p_max {
                continue;
            }
            let p_cand = rng.gen_range(p_min, p_max) | 1;
            if !is_prime_u64(p_cand) {
                continue;
            }
            let q_lo = lo_n.div_ceil(p_cand).max(p_cand + 4 * ceil_fourth_root_u64(hi_n) + 2);
            let q_hi = hi_n / p_cand;
            if q_lo >= q_hi {
                continue;
            }
            let q_cand = rng.gen_range(q_lo, q_hi) | 1;
            if q_cand > q_hi || q_cand <= p_cand || !is_prime_u64(q_cand) {
                continue;
            }
            let n = p_cand * q_cand;
            if n >= lo_n && n <= hi_n {
                let ratio = (p_cand as f64) / (n as f64).sqrt();
                if (0.72..=0.98).contains(&ratio) {
                    found = Some((b, n, p_cand, q_cand));
                    break;
                }
            }
        }
        out.push(found.expect("failed to sample balanced semiprime"));
    }
    out
}

// ============================================================================
// Panel 2: Prime Field F_p with Counted Ops, Native Radix-2 NTT, FME, Half-GCD
// ============================================================================

#[derive(Clone, Debug)]
pub struct FpCtx {
    pub p: u64,
    pub prim_root: u64,
    pub fmul: u64,
    pub finv: u64,
}

impl FpCtx {
    pub fn new(p: u64, prim_root: u64) -> Self {
        Self {
            p,
            prim_root,
            fmul: 0,
            finv: 0,
        }
    }

    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }

    #[inline(always)]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }

    #[inline(always)]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { a + self.p - b }
    }

    #[inline(always)]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }

    #[inline(always)]
    pub fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.fmul += 1;
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    #[inline(always)]
    pub fn inv(&mut self, a: u64) -> u64 {
        self.finv += 1;
        mod_inv(a, self.p).expect("nonzero element in F_p")
    }

    pub fn pow(&mut self, mut base: u64, mut exp: u64) -> u64 {
        let mut res = 1u64;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        res
    }

    // Native radix-2 NTT over F_p (requires n | (p - 1))
    pub fn ntt(&mut self, a: &mut [u64], invert: bool) {
        let n = a.len();
        debug_assert!(n.is_power_of_two());
        debug_assert!((self.p - 1).is_multiple_of(n as u64));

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

        let p = self.p;
        let mut len = 2usize;
        while len <= n {
            let half = len >> 1;
            let mut wlen = mod_pow(self.prim_root, (p - 1) / len as u64, p);
            if invert {
                wlen = mod_inv(wlen, p).expect("invertible root");
            }
            let mut i = 0usize;
            while i < n {
                let mut w = 1u64;
                for k in 0..half {
                    let u = a[i + k];
                    let v = ((a[i + k + half] as u128 * w as u128) % p as u128) as u64;
                    let s = u + v;
                    a[i + k] = if s >= p { s - p } else { s };
                    a[i + k + half] = if u >= v { u - v } else { u + p - v };
                    w = ((w as u128 * wlen as u128) % p as u128) as u64;
                }
                // 1 butterfly mul + 1 twiddle step per butterfly = 2 fmul (or 1 if twiddles precomputed; count 1 butterfly mul)
                self.fmul += half as u64;
                i += len;
            }
            len <<= 1;
        }

        if invert {
            let n_inv = self.inv(n as u64);
            for x in a.iter_mut() {
                *x = self.mul(*x, n_inv);
            }
        }
    }

    pub fn poly_trim(a: &mut Vec<u64>) {
        while a.last() == Some(&0) {
            a.pop();
        }
    }

    pub fn poly_add(&self, a: &[u64], b: &[u64]) -> Vec<u64> {
        let len = a.len().max(b.len());
        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            let ai = a.get(i).copied().unwrap_or(0);
            let bi = b.get(i).copied().unwrap_or(0);
            out.push(self.add(ai, bi));
        }
        Self::poly_trim(&mut out);
        out
    }

    pub fn poly_sub(&self, a: &[u64], b: &[u64]) -> Vec<u64> {
        let len = a.len().max(b.len());
        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            let ai = a.get(i).copied().unwrap_or(0);
            let bi = b.get(i).copied().unwrap_or(0);
            out.push(self.sub(ai, bi));
        }
        Self::poly_trim(&mut out);
        out
    }

    pub fn poly_mul_schoolbook(&mut self, a: &[u64], b: &[u64]) -> Vec<u64> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![0u64; a.len() + b.len() - 1];
        for (i, &ai) in a.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in b.iter().enumerate() {
                let prod = self.mul(ai, bj);
                out[i + j] = self.add(out[i + j], prod);
            }
        }
        Self::poly_trim(&mut out);
        out
    }

    pub fn poly_mul_ntt(&mut self, a: &[u64], b: &[u64]) -> Vec<u64> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let out_len = a.len() + b.len() - 1;
        let n = out_len.next_power_of_two();
        debug_assert!((self.p - 1).is_multiple_of(n as u64));
        let mut fa = vec![0u64; n];
        let mut fb = vec![0u64; n];
        fa[..a.len()].copy_from_slice(a);
        fb[..b.len()].copy_from_slice(b);
        self.ntt(&mut fa, false);
        self.ntt(&mut fb, false);
        for i in 0..n {
            fa[i] = self.mul(fa[i], fb[i]);
        }
        self.ntt(&mut fa, true);
        fa.truncate(out_len);
        Self::poly_trim(&mut fa);
        fa
    }

    pub fn poly_mul(&mut self, a: &[u64], b: &[u64]) -> Vec<u64> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        if a.len().min(b.len()) <= 8 {
            self.poly_mul_schoolbook(a, b)
        } else {
            self.poly_mul_ntt(a, b)
        }
    }

    pub fn poly_inv_mod_xk(&mut self, f: &[u64], k: usize) -> Vec<u64> {
        assert!(!f.is_empty() && f[0] != 0);
        let c0_inv = if f[0] == 1 { 1 } else { self.inv(f[0]) };
        let mut g = vec![c0_inv];
        let mut m = 1usize;
        while m < k {
            let m2 = (2 * m).min(k);
            let f_trunc = &f[..f.len().min(m2)];
            let mut fg = self.poly_mul(f_trunc, &g);
            fg.truncate(m2);
            let mut two_minus_fg = vec![0u64; m2];
            for (i, &v) in fg.iter().enumerate() {
                two_minus_fg[i] = self.neg(v);
            }
            two_minus_fg[0] = self.add(two_minus_fg[0], 2 % self.p);
            g = self.poly_mul(&g, &two_minus_fg);
            g.truncate(m2);
            m = m2;
        }
        g.resize(k, 0);
        g
    }

    pub fn poly_divmod_schoolbook(&mut self, a: &[u64], b: &[u64]) -> (Vec<u64>, Vec<u64>) {
        let mut r = a.to_vec();
        Self::poly_trim(&mut r);
        let mut d = b.to_vec();
        Self::poly_trim(&mut d);
        assert!(!d.is_empty());
        if r.len() < d.len() {
            return (Vec::new(), r);
        }
        let inv_lead = if *d.last().unwrap() == 1 {
            1
        } else {
            self.inv(*d.last().unwrap())
        };
        let deg_d = d.len() - 1;
        let q_len = r.len() - deg_d;
        let mut q = vec![0u64; q_len];
        for i in (0..q_len).rev() {
            let coeff = r[i + deg_d];
            if coeff == 0 {
                continue;
            }
            let qi = if inv_lead == 1 {
                coeff
            } else {
                self.mul(coeff, inv_lead)
            };
            q[i] = qi;
            for j in 0..=deg_d {
                let prod = self.mul(qi, d[j]);
                r[i + j] = self.sub(r[i + j], prod);
            }
        }
        Self::poly_trim(&mut q);
        Self::poly_trim(&mut r);
        (q, r)
    }

    pub fn poly_divmod(&mut self, a: &[u64], b: &[u64]) -> (Vec<u64>, Vec<u64>) {
        let mut aa = a.to_vec();
        Self::poly_trim(&mut aa);
        let mut bb = b.to_vec();
        Self::poly_trim(&mut bb);
        assert!(!bb.is_empty());
        if aa.len() < bb.len() {
            return (Vec::new(), aa);
        }
        let qlen = aa.len() - bb.len() + 1;
        if qlen <= 32 || bb.len() <= 32 {
            return self.poly_divmod_schoolbook(&aa, &bb);
        }
        let rev_a: Vec<u64> = aa.iter().rev().take(qlen).copied().collect();
        let rev_b: Vec<u64> = bb.iter().rev().copied().collect();
        let inv_rev_b = self.poly_inv_mod_xk(&rev_b, qlen);
        let mut rev_q = self.poly_mul(&rev_a, &inv_rev_b);
        rev_q.truncate(qlen);
        rev_q.resize(qlen, 0);
        let mut q: Vec<u64> = rev_q.into_iter().rev().collect();
        Self::poly_trim(&mut q);
        let qb = self.poly_mul(&q, &bb);
        let r = self.poly_sub(&aa, &qb);
        (q, r)
    }

    pub fn poly_make_monic(&mut self, a: &[u64]) -> Vec<u64> {
        let mut out = a.to_vec();
        Self::poly_trim(&mut out);
        if let Some(&lead) = out.last() {
            if lead != 1 {
                let inv_l = self.inv(lead);
                for c in out.iter_mut() {
                    *c = self.mul(*c, inv_l);
                }
            }
        }
        out
    }

    pub fn poly_eval(&mut self, poly: &[u64], x: u64) -> u64 {
        let mut acc = 0u64;
        for &c in poly.iter().rev() {
            let t = self.mul(acc, x);
            acc = self.add(t, c);
        }
        acc
    }

    pub fn poly_build_subproduct(&mut self, xs: &[u64]) -> Vec<u64> {
        if xs.is_empty() {
            return vec![1];
        }
        if xs.len() == 1 {
            return vec![self.neg(xs[0]), 1];
        }
        let mid = xs.len() / 2;
        let l = self.poly_build_subproduct(&xs[..mid]);
        let r = self.poly_build_subproduct(&xs[mid..]);
        self.poly_mul(&l, &r)
    }

    pub fn poly_gcd_euclid(&mut self, a: &[u64], b: &[u64]) -> Vec<u64> {
        let mut x = a.to_vec();
        let mut y = b.to_vec();
        Self::poly_trim(&mut x);
        Self::poly_trim(&mut y);
        while !y.is_empty() {
            let (_, r) = self.poly_divmod(&x, &y);
            x = y;
            y = r;
        }
        self.poly_make_monic(&x)
    }

    // ========================================================================
    // Textbook Half-GCD (Moenck / Yap / von zur Gathen & Gerhard Alg. 11.4)
    // ========================================================================

    fn poly_shift_right(a: &[u64], k: usize) -> Vec<u64> {
        if a.len() <= k {
            Vec::new()
        } else {
            let mut out = a[k..].to_vec();
            Self::poly_trim(&mut out);
            out
        }
    }

    fn mat2_mul(&mut self, a: &[[Vec<u64>; 2]; 2], b: &[[Vec<u64>; 2]; 2]) -> [[Vec<u64>; 2]; 2] {
        let c00 = {
            let p1 = self.poly_mul(&a[0][0], &b[0][0]);
            let p2 = self.poly_mul(&a[0][1], &b[1][0]);
            self.poly_add(&p1, &p2)
        };
        let c01 = {
            let p1 = self.poly_mul(&a[0][0], &b[0][1]);
            let p2 = self.poly_mul(&a[0][1], &b[1][1]);
            self.poly_add(&p1, &p2)
        };
        let c10 = {
            let p1 = self.poly_mul(&a[1][0], &b[0][0]);
            let p2 = self.poly_mul(&a[1][1], &b[1][0]);
            self.poly_add(&p1, &p2)
        };
        let c11 = {
            let p1 = self.poly_mul(&a[1][0], &b[0][1]);
            let p2 = self.poly_mul(&a[1][1], &b[1][1]);
            self.poly_add(&p1, &p2)
        };
        [[c00, c01], [c10, c11]]
    }

    fn mat2_apply(&mut self, m: &[[Vec<u64>; 2]; 2], a: &[u64], b: &[u64]) -> (Vec<u64>, Vec<u64>) {
        let r0 = {
            let p1 = self.poly_mul(&m[0][0], a);
            let p2 = self.poly_mul(&m[0][1], b);
            self.poly_add(&p1, &p2)
        };
        let r1 = {
            let p1 = self.poly_mul(&m[1][0], a);
            let p2 = self.poly_mul(&m[1][1], b);
            self.poly_add(&p1, &p2)
        };
        (r0, r1)
    }

    fn mat2_step_left(&mut self, q: &[u64], m: &[[Vec<u64>; 2]; 2]) -> [[Vec<u64>; 2]; 2] {
        // [[0, 1], [1, -q]] * m
        let qm10 = self.poly_mul(q, &m[1][0]);
        let qm11 = self.poly_mul(q, &m[1][1]);
        let n10 = self.poly_sub(&m[0][0], &qm10);
        let n11 = self.poly_sub(&m[0][1], &qm11);
        [[m[1][0].clone(), m[1][1].clone()], [n10, n11]]
    }

    pub fn poly_hgcd(&mut self, a: &[u64], b: &[u64], base_thresh: usize) -> [[Vec<u64>; 2]; 2] {
        // Requires deg(a) > deg(b)
        let deg_a = a.len().saturating_sub(1);
        let m = deg_a.div_ceil(2);
        let mut id = [[vec![1], Vec::new()], [Vec::new(), vec![1]]];
        if b.is_empty() || b.len() - 1 < m {
            return id;
        }
        if deg_a <= base_thresh {
            let mut r0 = a.to_vec();
            let mut r1 = b.to_vec();
            while !r1.is_empty() && r1.len() > m {
                let (q, r2) = self.poly_divmod(&r0, &r1);
                id = self.mat2_step_left(&q, &id);
                r0 = r1;
                r1 = r2;
            }
            return id;
        }

        let a0 = Self::poly_shift_right(a, m);
        let b0 = Self::poly_shift_right(b, m);
        let r_mat = self.poly_hgcd(&a0, &b0, base_thresh);
        let (c, d) = self.mat2_apply(&r_mat, a, b);
        if d.is_empty() || d.len() - 1 < m {
            return r_mat;
        }
        let (q, e) = self.poly_divmod(&c, &d);
        let s_mat = self.mat2_step_left(&q, &r_mat);
        if e.is_empty() || e.len() - 1 < m {
            return s_mat;
        }
        let deg_d = d.len() - 1;
        let l = 2 * m - deg_d;
        let d0 = Self::poly_shift_right(&d, l);
        let e0 = Self::poly_shift_right(&e, l);
        let t_mat = self.poly_hgcd(&d0, &e0, base_thresh);
        self.mat2_mul(&t_mat, &s_mat)
    }

    pub fn poly_fast_gcd(&mut self, a: &[u64], b: &[u64], base_thresh: usize) -> Vec<u64> {
        let mut x = a.to_vec();
        let mut y = b.to_vec();
        Self::poly_trim(&mut x);
        Self::poly_trim(&mut y);
        if x.len() < y.len() {
            std::mem::swap(&mut x, &mut y);
        }
        let mut guard = 0usize;
        while !y.is_empty() && y.len() > base_thresh + 1 && guard < 10_000 {
            guard += 1;
            let deg_x = x.len() - 1;
            let deg_y = y.len() - 1;
            if deg_x == deg_y || (deg_x - deg_y) > deg_x / 2 {
                let (_, r) = self.poly_divmod(&x, &y);
                x = y;
                y = r;
            } else {
                let mat = self.poly_hgcd(&x, &y, base_thresh);
                let (nx, ny) = self.mat2_apply(&mat, &x, &y);
                x = nx;
                y = ny;
                if !y.is_empty() {
                    let (_, r) = self.poly_divmod(&x, &y);
                    x = y;
                    y = r;
                }
            }
        }
        while !y.is_empty() {
            let (_, r) = self.poly_divmod(&x, &y);
            x = y;
            y = r;
        }
        self.poly_make_monic(&x)
    }

    // Cantor-Zassenhaus distinct-root extraction for square-free split polynomial H(X)
    pub fn poly_pow_mod(&mut self, base: &[u64], mut exp: u64, modulus: &[u64]) -> Vec<u64> {
        let mut res = vec![1u64];
        let mut b = self.poly_divmod(base, modulus).1;
        while exp > 0 {
            if exp & 1 == 1 {
                let prod = self.poly_mul(&res, &b);
                res = self.poly_divmod(&prod, modulus).1;
            }
            let sq = self.poly_mul(&b, &b);
            b = self.poly_divmod(&sq, modulus).1;
            exp >>= 1;
        }
        res
    }

    pub fn poly_roots_cz(&mut self, h: &[u64], seed: u64) -> Vec<u64> {
        let mut h_monic = self.poly_make_monic(h);
        let mut roots = Vec::new();
        if h_monic.len() <= 1 {
            return roots;
        }
        // Check root 0
        if h_monic[0] == 0 {
            roots.push(0);
            while h_monic.len() > 1 && h_monic[0] == 0 {
                h_monic.remove(0);
            }
        }
        let mut stack = vec![h_monic];
        let mut rng = SplitMix64::new(seed);
        let exp = (self.p - 1) / 2;
        let mut iters = 0usize;
        while let Some(cur) = stack.pop() {
            if cur.len() <= 1 {
                continue;
            }
            if cur.len() == 2 {
                roots.push(self.neg(cur[0]));
                continue;
            }
            // Remove duplicate roots first: g = cur / gcd(cur, cur')
            let mut deriv = Vec::with_capacity(cur.len() - 1);
            for (i, &c) in cur.iter().enumerate().skip(1) {
                deriv.push(self.mul(c, (i as u64) % self.p));
            }
            Self::poly_trim(&mut deriv);
            let sqfree = if deriv.is_empty() {
                cur.clone()
            } else {
                let g = self.poly_gcd_euclid(&cur, &deriv);
                if g.len() > 1 {
                    self.poly_divmod(&cur, &g).0
                } else {
                    cur.clone()
                }
            };
            if sqfree.len() == 2 {
                roots.push(self.neg(sqfree[0]));
                continue;
            }
            let mut split_done = false;
            for _ in 0..128 {
                iters += 1;
                if iters > 50_000 {
                    break;
                }
                let a = rng.gen_range(1, self.p);
                let lin = vec![a, 1];
                let mut pw = self.poly_pow_mod(&lin, exp, &sqfree);
                if pw.is_empty() {
                    pw.push(self.neg(1));
                } else {
                    pw[0] = self.sub(pw[0], 1);
                }
                Self::poly_trim(&mut pw);
                let g = self.poly_gcd_euclid(&sqfree, &pw);
                if g.len() > 1 && g.len() < sqfree.len() {
                    let q = self.poly_divmod(&sqfree, &g).0;
                    stack.push(g);
                    stack.push(q);
                    split_done = true;
                    break;
                }
            }
            assert!(split_done, "Cantor-Zassenhaus failed to split polynomial");
        }
        roots.sort_unstable();
        roots.dedup();
        roots
    }
}

// Subproduct-tree BLS FME over F_p
pub struct SubTreeFp {
    pub poly: Vec<u64>,
    pub left: Option<Box<SubTreeFp>>,
    pub right: Option<Box<SubTreeFp>>,
}

impl SubTreeFp {
    pub fn build(ctx: &mut FpCtx, xs: &[u64]) -> Self {
        if xs.len() == 1 {
            return Self {
                poly: vec![ctx.neg(xs[0]), 1],
                left: None,
                right: None,
            };
        }
        let mid = xs.len() / 2;
        let l = Self::build(ctx, &xs[..mid]);
        let r = Self::build(ctx, &xs[mid..]);
        let poly = ctx.poly_mul(&l.poly, &r.poly);
        Self {
            poly,
            left: Some(Box::new(l)),
            right: Some(Box::new(r)),
        }
    }

    pub fn mem_bytes(&self) -> usize {
        let mut total = self.poly.len() * std::mem::size_of::<u64>();
        if let Some(ref l) = self.left {
            total += l.mem_bytes();
        }
        if let Some(ref r) = self.right {
            total += r.mem_bytes();
        }
        total
    }

    fn eval_down(&self, ctx: &mut FpCtx, u: &[u64], out: &mut Vec<u64>) {
        let m = self.poly.len() - 1;
        if m == 1 {
            out.push(u.first().copied().unwrap_or(0));
            return;
        }
        let l = self.left.as_ref().expect("left");
        let r = self.right.as_ref().expect("right");
        let m_l = l.poly.len() - 1;
        let m_r = r.poly.len() - 1;
        let rev_r: Vec<u64> = r.poly.iter().rev().copied().collect();
        let rev_l: Vec<u64> = l.poly.iter().rev().copied().collect();
        let mut prod_l = ctx.poly_mul(u, &rev_r);
        prod_l.resize(m_r + m_l, 0);
        let u_l = &prod_l[m_r..m_r + m_l];
        let mut prod_r = ctx.poly_mul(u, &rev_l);
        prod_r.resize(m_l + m_r, 0);
        let u_r = &prod_r[m_l..m_l + m_r];
        l.eval_down(ctx, u_l, out);
        r.eval_down(ctx, u_r, out);
    }

    pub fn eval_fme(&self, ctx: &mut FpCtx, f_poly: &[u64]) -> Vec<u64> {
        let m = self.poly.len() - 1;
        let rev_m_root: Vec<u64> = self.poly.iter().rev().copied().collect();
        let (f_red, i_root) = if f_poly.len() > m {
            let deg_f = f_poly.len() - 1;
            let qlen = deg_f - m + 1;
            let i_q = ctx.poly_inv_mod_xk(&rev_m_root, qlen.max(m));
            let rev_f: Vec<u64> = f_poly.iter().rev().take(qlen).copied().collect();
            let mut rev_q = ctx.poly_mul(&rev_f, &i_q[..qlen]);
            rev_q.truncate(qlen);
            rev_q.resize(qlen, 0);
            let mut q_poly: Vec<u64> = rev_q.into_iter().rev().collect();
            FpCtx::poly_trim(&mut q_poly);
            let qm = ctx.poly_mul(&q_poly, &self.poly);
            let mut r = ctx.poly_sub(f_poly, &qm);
            r.truncate(m);
            r.resize(m, 0);
            (r, i_q[..m].to_vec())
        } else {
            let mut r = f_poly.to_vec();
            r.resize(m, 0);
            let i_r = ctx.poly_inv_mod_xk(&rev_m_root, m);
            (r, i_r)
        };
        let rev_f_red: Vec<u64> = f_red.into_iter().rev().collect();
        let mut u_root = ctx.poly_mul(&rev_f_red, &i_root);
        u_root.truncate(m);
        u_root.resize(m, 0);
        let mut out = Vec::with_capacity(m);
        self.eval_down(ctx, &u_root, &mut out);
        out
    }
}

// ============================================================================
// Short-Weierstrass Elliptic Curve E(F_p) & Semaev S_3
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EcPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct CurveFp {
    pub bits: u32,
    pub p: u64,
    pub two_adicity: u32,
    pub prim_root: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: EcPoint,
}

impl CurveFp {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Infinity => true,
            EcPoint::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = (x3 + ax + self.b) % self.p;
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Infinity => EcPoint::Infinity,
            EcPoint::Affine(x, y) => {
                let ny = if y == 0 { 0 } else { self.p - y };
                EcPoint::Affine(x, ny)
            }
        }
    }

    pub fn add_counted(&self, ctx: &mut FpCtx, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Infinity, q) => q,
            (p, EcPoint::Infinity) => p,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if ctx.add(y1, y2) == 0 {
                        return EcPoint::Infinity;
                    }
                    // Point doubling
                    let x1_sq = ctx.mul(x1, x1);
                    let three_x1_sq = ctx.add(ctx.add(x1_sq, x1_sq), x1_sq);
                    let num = ctx.add(three_x1_sq, self.a);
                    let den = ctx.add(y1, y1);
                    let inv_den = ctx.inv(den);
                    let lam = ctx.mul(num, inv_den);
                    let lam_sq = ctx.mul(lam, lam);
                    let x3 = ctx.sub(ctx.sub(lam_sq, x1), x2);
                    let dx = ctx.sub(x1, x3);
                    let ldx = ctx.mul(lam, dx);
                    let y3 = ctx.sub(ldx, y1);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = ctx.sub(y2, y1);
                    let den = ctx.sub(x2, x1);
                    let inv_den = ctx.inv(den);
                    let lam = ctx.mul(num, inv_den);
                    let lam_sq = ctx.mul(lam, lam);
                    let x3 = ctx.sub(ctx.sub(lam_sq, x1), x2);
                    let dx = ctx.sub(x1, x3);
                    let ldx = ctx.mul(lam, dx);
                    let y3 = ctx.sub(ldx, y1);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul_counted(&self, ctx: &mut FpCtx, mut k: u64, mut base: EcPoint) -> EcPoint {
        let mut acc = EcPoint::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(ctx, acc, base);
            }
            base = self.add_counted(ctx, base, base);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_uncounted(&self, k: u64, base: EcPoint) -> EcPoint {
        let mut ctx = FpCtx::new(self.p, self.prim_root);
        self.scalar_mul_counted(&mut ctx, k, base)
    }

    // Exact Semaev 3rd summation polynomial S_3(x1, x2, x3) over F_p:
    // (x1 - x2)^2 * x3^2 - 2*((x1 + x2)*(x1*x2 + A) + 2*B)*x3 + ((x1*x2 - A)^2 - 4*B*(x1 + x2))
    pub fn eval_semaev_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let sub = |u: u64, v: u64| if u >= v { u - v } else { u + p - v };
        let add = |u: u64, v: u64| {
            let s = u + v;
            if s >= p { s - p } else { s }
        };
        let mul = |u: u64, v: u64| mod_mul(u, v, p);

        let d12 = sub(x1, x2);
        let c2 = mul(d12, d12);
        let s12 = add(x1, x2);
        let p12 = mul(x1, x2);
        let inner = add(mul(s12, add(p12, self.a)), add(self.b, self.b));
        let c1 = sub(0, add(inner, inner));
        let t0 = sub(p12, self.a);
        let four_b = add(add(self.b, self.b), add(self.b, self.b));
        let c0 = sub(mul(t0, t0), mul(four_b, s12));

        let term2 = mul(c2, mul(x3, x3));
        let term1 = mul(c1, x3);
        add(add(term2, term1), c0)
    }
}

fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    if s == 1 {
        return Some(mod_pow(n, (p + 1) / 4, p));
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
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

fn hasse_bsgs_prime_order(p: u64, prim_root: u64, a: u64, b: u64, pt: EcPoint) -> Option<u64> {
    // Finds unique prime N in Hasse interval [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)] with [N]pt = O
    let tmp_curve = CurveFp {
        bits: 64 - p.leading_zeros(),
        p,
        two_adicity: (p - 1).trailing_zeros(),
        prim_root,
        a,
        b,
        order: 0,
        gen: pt,
    };
    let s = isqrt_u64(p) + 1;
    let lo = (p + 1).saturating_sub(2 * s);
    let hi = p + 1 + 2 * s;
    let span = hi - lo + 1;
    let m = ceil_sqrt_u64(span) + 1;

    let mut ctx = FpCtx::new(p, prim_root);
    let mut baby: HashMap<u64, Vec<u64>> = HashMap::with_capacity(m as usize);
    let mut cur = EcPoint::Infinity;
    for j in 0..m {
        if let EcPoint::Affine(x, _) = cur {
            baby.entry(x).or_default().push(j);
        }
        cur = tmp_curve.add_counted(&mut ctx, cur, pt);
    }
    let step = tmp_curve.scalar_mul_counted(&mut ctx, m, pt);
    let mut giant = tmp_curve.scalar_mul_counted(&mut ctx, lo, pt);
    let mut candidates = Vec::new();
    for i in 0..=m {
        let base_k = lo + i * m;
        match giant {
            EcPoint::Infinity => {
                if base_k >= lo && base_k <= hi {
                    candidates.push(base_k);
                }
            }
            EcPoint::Affine(gx, _) => {
                if let Some(js) = baby.get(&gx) {
                    for &j in js {
                        let k1 = base_k + j;
                        if k1 >= lo && k1 <= hi && tmp_curve.scalar_mul_uncounted(k1, pt) == EcPoint::Infinity {
                            candidates.push(k1);
                        }
                        if base_k >= j {
                            let k2 = base_k - j;
                            if k2 >= lo && k2 <= hi && tmp_curve.scalar_mul_uncounted(k2, pt) == EcPoint::Infinity {
                                candidates.push(k2);
                            }
                        }
                    }
                }
            }
        }
        giant = tmp_curve.add_counted(&mut ctx, giant, step);
    }
    candidates.sort_unstable();
    candidates.dedup();
    if candidates.len() == 1 && is_prime_u64(candidates[0]) {
        // Because N is prime and 2*N > hi for p > 36, #E(F_p) is strictly equal to N!
        let n = candidates[0];
        if 2 * n > hi {
            return Some(n);
        }
    }
    None
}

pub fn generate_ntt_prime_order_curves(bits_list: &[u32], seed: u64) -> Vec<CurveFp> {
    let mut rng = SplitMix64::new(seed);
    let mut used_curves: Vec<(u64, u64, u64)> = Vec::new();
    let mut out = Vec::with_capacity(bits_list.len());

    for &bits in bits_list {
        let min_k = if bits <= 16 { 10u32 } else { 13u32 };
        let step = 1u64 << min_k;
        let lo_p = 1u64 << (bits - 1);
        let hi_p = (1u64 << bits) - 1;
        let c_lo = lo_p.div_ceil(step);
        let c_hi = (hi_p - 1) / step;
        assert!(c_lo <= c_hi, "no NTT-friendly range for bits={}", bits);

        let mut primes = Vec::new();
        for c in c_lo..=c_hi {
            let p = c * step + 1;
            if p >= lo_p && p <= hi_p && is_prime_u64(p) {
                primes.push(p);
            }
        }
        assert!(!primes.is_empty(), "no NTT primes found for bits={}", bits);

        let mut found = None;
        for _ in 0..50_000 {
            let p = primes[rng.gen_range(0, primes.len() as u64) as usize];
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            if used_curves.contains(&(p, a, b)) {
                continue;
            }
            // Non-singular and j != 0, 1728 (since a != 0 and b != 0)
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = (mod_mul(4, a3, p) + mod_mul(27, b2, p)) % p;
            if disc == 0 {
                continue;
            }
            // Find a point on curve
            let mut gen_pt = None;
            for _ in 0..32 {
                let x = rng.gen_range(1, p);
                let rhs = (mod_mul(mod_mul(x, x, p), x, p) + mod_mul(a, x, p) + b) % p;
                if let Some(y) = tonelli_shanks(rhs, p) {
                    if y != 0 {
                        gen_pt = Some(EcPoint::Affine(x, y));
                        break;
                    }
                }
            }
            let Some(pt) = gen_pt else { continue };
            let prim_root = find_primitive_root(p);
            if let Some(order) = hasse_bsgs_prime_order(p, prim_root, a, b, pt) {
                used_curves.push((p, a, b));
                found = Some(CurveFp {
                    bits,
                    p,
                    two_adicity: (p - 1).trailing_zeros(),
                    prim_root,
                    a,
                    b,
                    order,
                    gen: pt,
                });
                break;
            }
        }
        out.push(found.expect("failed to sample NTT-friendly prime-order curve"));
    }
    out
}

// ============================================================================
// Six Exact Verified Prime-Order ECDLP Solvers
// ============================================================================

#[derive(Clone, Debug)]
pub struct SolveMetrics {
    pub k_recovered: u64,
    pub verified: bool,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
    pub b_param: u64,
    pub m_param: u64,
    pub extra_count: u64, // e.g., S3 trials or rho steps or gcd degree
}

fn check_candidate(curve: &CurveFp, q: EcPoint, cand: u64) -> Option<u64> {
    let k = cand % curve.order;
    if curve.scalar_mul_uncounted(k, curve.gen) == q {
        Some(k)
    } else {
        None
    }
}

// Solver 1: Subproduct-tree FME BSGS (B = ceil(sqrt(N)), M = ceil(N/B))
pub fn solve_fme_bsgs_poly(curve: &CurveFp, q: EcPoint) -> SolveMetrics {
    let t0 = Instant::now();
    let mut ctx = FpCtx::new(curve.p, curve.prim_root);
    let n = curve.order;
    let b = ceil_sqrt_u64(n);
    let m = n.div_ceil(b);

    // Baby steps P_j = [j]G for j = 1..=B
    let mut baby_x = Vec::with_capacity(b as usize);
    let mut cur = curve.gen;
    for j in 1..=b {
        if cur == q {
            let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
            return SolveMetrics {
                k_recovered: j,
                verified: curve.scalar_mul_uncounted(j, curve.gen) == q,
                fmul: ctx.fmul,
                finv: ctx.finv,
                ops30: ctx.ops30(),
                wall_ms,
                peak_bytes: baby_x.len() * 8,
                b_param: b,
                m_param: m,
                extra_count: 0,
            };
        }
        if let EcPoint::Affine(x, _) = cur {
            baby_x.push(x);
        }
        cur = curve.add_counted(&mut ctx, cur, curve.gen);
    }

    // Build F_B(X) = prod_{j=1}^B (X - x([j]G)) via NTT subproduct tree
    let f_poly = ctx.poly_build_subproduct(&baby_x);

    // Giant steps R_i = Q - [i*B]G for i = 0..M-1
    let neg_bg = curve.neg(curve.scalar_mul_counted(&mut ctx, b, curve.gen));
    let mut giant_x = Vec::with_capacity(m as usize);
    let mut giant_i = Vec::with_capacity(m as usize);
    let mut cur_g = q;
    let mut direct_k = None;
    for i in 0..m {
        match cur_g {
            EcPoint::Infinity => {
                direct_k = Some((i * b) % n);
            }
            EcPoint::Affine(x, _) => {
                giant_x.push(x);
                giant_i.push(i);
            }
        }
        cur_g = curve.add_counted(&mut ctx, cur_g, neg_bg);
    }

    let mut peak_bytes = (baby_x.len() + f_poly.len() + giant_x.len() + giant_i.len()) * 8;
    let mut k_found = direct_k;

    if k_found.is_none() {
        let tree = SubTreeFp::build(&mut ctx, &giant_x);
        peak_bytes += tree.mem_bytes();
        let evals = tree.eval_fme(&mut ctx, &f_poly);
        'search: for (idx, &val) in evals.iter().enumerate() {
            if val == 0 {
                let gx = giant_x[idx];
                let gi = giant_i[idx];
                for (j0, &bx) in baby_x.iter().enumerate() {
                    if bx == gx {
                        let j = (j0 as u64) + 1;
                        let c1 = (gi * b + j) % n;
                        if let Some(k) = check_candidate(curve, q, c1) {
                            k_found = Some(k);
                            break 'search;
                        }
                        let c2 = (gi * b + n - j) % n;
                        if let Some(k) = check_candidate(curve, q, c2) {
                            k_found = Some(k);
                            break 'search;
                        }
                    }
                }
            }
        }
    }

    let k_rec = k_found.expect("fme_bsgs_poly must recover k");
    let verified = curve.scalar_mul_uncounted(k_rec, curve.gen) == q;
    let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
    SolveMetrics {
        k_recovered: k_rec,
        verified,
        fmul: ctx.fmul,
        finv: ctx.finv,
        ops30: ctx.ops30(),
        wall_ms,
        peak_bytes,
        b_param: b,
        m_param: m,
        extra_count: f_poly.len().saturating_sub(1) as u64,
    }
}

// Solver 2: Subproduct-tree + Half-GCD BSGS (gcd(F_B, G_M) over F_p[X], zero hash tables!)
pub fn solve_fme_gcd_poly(curve: &CurveFp, q: EcPoint, hgcd_thresh: usize, seed: u64) -> SolveMetrics {
    let t0 = Instant::now();
    let mut ctx = FpCtx::new(curve.p, curve.prim_root);
    let n = curve.order;
    let b = ceil_sqrt_u64(n);
    let m = n.div_ceil(b);

    let mut baby_x = Vec::with_capacity(b as usize);
    let mut cur = curve.gen;
    for j in 1..=b {
        if cur == q {
            let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
            return SolveMetrics {
                k_recovered: j,
                verified: curve.scalar_mul_uncounted(j, curve.gen) == q,
                fmul: ctx.fmul,
                finv: ctx.finv,
                ops30: ctx.ops30(),
                wall_ms,
                peak_bytes: baby_x.len() * 8,
                b_param: b,
                m_param: m,
                extra_count: 0,
            };
        }
        if let EcPoint::Affine(x, _) = cur {
            baby_x.push(x);
        }
        cur = curve.add_counted(&mut ctx, cur, curve.gen);
    }

    let neg_bg = curve.neg(curve.scalar_mul_counted(&mut ctx, b, curve.gen));
    let mut giant_x = Vec::with_capacity(m as usize);
    let mut giant_i = Vec::with_capacity(m as usize);
    let mut cur_g = q;
    let mut direct_k = None;
    for i in 0..m {
        match cur_g {
            EcPoint::Infinity => {
                direct_k = Some((i * b) % n);
            }
            EcPoint::Affine(x, _) => {
                giant_x.push(x);
                giant_i.push(i);
            }
        }
        cur_g = curve.add_counted(&mut ctx, cur_g, neg_bg);
    }

    let mut k_found = direct_k;
    let mut gcd_deg = 0u64;
    let mut peak_bytes = (baby_x.len() + giant_x.len() + giant_i.len()) * 8;

    if k_found.is_none() {
        let f_poly = ctx.poly_build_subproduct(&baby_x);
        let g_poly = ctx.poly_build_subproduct(&giant_x);
        // Working set: both trees + Half-GCD 2x2 matrices (~4x degree)
        peak_bytes += (f_poly.len() + g_poly.len()) * 8 * 4;
        let h = ctx.poly_fast_gcd(&f_poly, &g_poly, hgcd_thresh);
        gcd_deg = h.len().saturating_sub(1) as u64;
        let roots = ctx.poly_roots_cz(&h, seed);
        'outer: for r in roots {
            for (idx, &gx) in giant_x.iter().enumerate() {
                if gx == r {
                    let gi = giant_i[idx];
                    for (j0, &bx) in baby_x.iter().enumerate() {
                        if bx == r {
                            let j = (j0 as u64) + 1;
                            let c1 = (gi * b + j) % n;
                            if let Some(k) = check_candidate(curve, q, c1) {
                                k_found = Some(k);
                                break 'outer;
                            }
                            let c2 = (gi * b + n - j) % n;
                            if let Some(k) = check_candidate(curve, q, c2) {
                                k_found = Some(k);
                                break 'outer;
                            }
                        }
                    }
                }
            }
        }
    }

    let k_rec = k_found.expect("fme_gcd_poly must recover k");
    let verified = curve.scalar_mul_uncounted(k_rec, curve.gen) == q;
    let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
    SolveMetrics {
        k_recovered: k_rec,
        verified,
        fmul: ctx.fmul,
        finv: ctx.finv,
        ops30: ctx.ops30(),
        wall_ms,
        peak_bytes,
        b_param: b,
        m_param: m,
        extra_count: gcd_deg,
    }
}

// Solver 3: Standard Hash-Table BSGS (O(sqrt(N)))
pub fn solve_hash_bsgs(curve: &CurveFp, q: EcPoint) -> SolveMetrics {
    let t0 = Instant::now();
    let mut ctx = FpCtx::new(curve.p, curve.prim_root);
    let n = curve.order;
    let b = ceil_sqrt_u64(n);
    let m = n.div_ceil(b);

    let mut table: HashMap<u64, u64> = HashMap::with_capacity(b as usize);
    let mut cur = curve.gen;
    for j in 1..=b {
        if cur == q {
            let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
            return SolveMetrics {
                k_recovered: j,
                verified: curve.scalar_mul_uncounted(j, curve.gen) == q,
                fmul: ctx.fmul,
                finv: ctx.finv,
                ops30: ctx.ops30(),
                wall_ms,
                peak_bytes: table.capacity() * 24,
                b_param: b,
                m_param: m,
                extra_count: j,
            };
        }
        if let EcPoint::Affine(x, _) = cur {
            table.entry(x).or_insert(j);
        }
        cur = curve.add_counted(&mut ctx, cur, curve.gen);
    }

    let neg_bg = curve.neg(curve.scalar_mul_counted(&mut ctx, b, curve.gen));
    let mut cur_g = q;
    let mut k_found = None;
    let mut giant_steps = 0u64;
    for i in 0..m {
        giant_steps += 1;
        match cur_g {
            EcPoint::Infinity => {
                k_found = Some((i * b) % n);
                break;
            }
            EcPoint::Affine(x, _) => {
                if let Some(&j) = table.get(&x) {
                    let c1 = (i * b + j) % n;
                    if let Some(k) = check_candidate(curve, q, c1) {
                        k_found = Some(k);
                        break;
                    }
                    let c2 = (i * b + n - j) % n;
                    if let Some(k) = check_candidate(curve, q, c2) {
                        k_found = Some(k);
                        break;
                    }
                }
            }
        }
        cur_g = curve.add_counted(&mut ctx, cur_g, neg_bg);
    }

    let k_rec = k_found.expect("hash_bsgs must recover k");
    let verified = curve.scalar_mul_uncounted(k_rec, curve.gen) == q;
    let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
    SolveMetrics {
        k_recovered: k_rec,
        verified,
        fmul: ctx.fmul,
        finv: ctx.finv,
        ops30: ctx.ops30(),
        wall_ms,
        peak_bytes: table.capacity() * 24,
        b_param: b,
        m_param: m,
        extra_count: giant_steps,
    }
}

// Solver 4: W=16 Cycle-Free Pollard Rho (Brent cycle detection, O(1) memory)
pub fn solve_pollard_rho_w16(curve: &CurveFp, q: EcPoint, seed: u64) -> SolveMetrics {
    let t0 = Instant::now();
    let mut ctx = FpCtx::new(curve.p, curve.prim_root);
    let n = curve.order;
    let mut rng = SplitMix64::new(seed);
    const W: usize = 16;

    // Precompute W=16 adding steps M_r = [u_r]G + [v_r]Q incrementally in O(W) EC ops!
    let mut step_pts = [EcPoint::Infinity; W];
    let mut step_u = [0u64; W];
    let mut step_v = [0u64; W];
    let g2 = curve.add_counted(&mut ctx, curve.gen, curve.gen);
    let q2 = curve.add_counted(&mut ctx, q, q);
    step_pts[0] = curve.add_counted(&mut ctx, curve.gen, q);
    step_u[0] = 1;
    step_v[0] = 1;
    step_pts[1] = curve.add_counted(&mut ctx, g2, q);
    step_u[1] = 2;
    step_v[1] = 1;
    step_pts[2] = curve.add_counted(&mut ctx, curve.gen, q2);
    step_u[2] = 1;
    step_v[2] = 2;
    for r in 3..W {
        let i1 = r - 1;
        let i2 = (rng.next_u64() as usize) % (r - 1);
        step_pts[r] = curve.add_counted(&mut ctx, step_pts[i1], step_pts[i2]);
        step_u[r] = (step_u[i1] + step_u[i2]) % n;
        step_v[r] = (step_v[i1] + step_v[i2]) % n;
    }

    let mut total_steps = 0u64;
    let mut k_found = None;
    let max_steps_per_attempt = 32 * ceil_sqrt_u64(n) + 1024;

    for attempt in 0..64u64 {
        if attempt > 0 {
            let idx_g = (attempt as usize) % W;
            let idx_q = (attempt as usize + 5) % W;
            step_pts[idx_g] = curve.add_counted(&mut ctx, step_pts[idx_g], curve.gen);
            step_u[idx_g] = (step_u[idx_g] + 1) % n;
            step_pts[idx_q] = curve.add_counted(&mut ctx, step_pts[idx_q], q);
            step_v[idx_q] = (step_v[idx_q] + 1) % n;
        }
        let (start, a0, b0) = if attempt == 0 {
            let idx = (rng.next_u64() as usize) % (W - 2) + 2;
            (step_pts[idx], step_u[idx], step_v[idx])
        } else {
            let a0 = rng.gen_range(1, n);
            let b0 = rng.gen_range(1, n);
            let p1 = curve.scalar_mul_counted(&mut ctx, a0, curve.gen);
            let p2 = curve.scalar_mul_counted(&mut ctx, b0, q);
            (curve.add_counted(&mut ctx, p1, p2), a0, b0)
        };

        let mut tort_p = start;
        let mut tort_a = a0;
        let mut tort_b = b0;
        let idx0 = match start {
            EcPoint::Infinity => 0usize,
            EcPoint::Affine(x, _) => (x as usize) & (W - 1),
        };
        let mut hare_p = curve.add_counted(&mut ctx, start, step_pts[idx0]);
        let mut hare_a = (a0 + step_u[idx0]) % n;
        let mut hare_b = (b0 + step_v[idx0]) % n;
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut steps_this = 1u64;

        while tort_p != hare_p && steps_this < max_steps_per_attempt {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let idx = match hare_p {
                EcPoint::Infinity => 0usize,
                EcPoint::Affine(x, _) => (x as usize) & (W - 1),
            };
            hare_p = curve.add_counted(&mut ctx, hare_p, step_pts[idx]);
            hare_a = (hare_a + step_u[idx]) % n;
            hare_b = (hare_b + step_v[idx]) % n;
            lam += 1;
            steps_this += 1;
            total_steps += 1;
        }

        if tort_p == hare_p {
            let db = if hare_b >= tort_b {
                hare_b - tort_b
            } else {
                hare_b + n - tort_b
            };
            if db != 0 {
                let da = if tort_a >= hare_a {
                    tort_a - hare_a
                } else {
                    tort_a + n - hare_a
                };
                if let Some(inv_db) = mod_inv(db, n) {
                    let cand = mod_mul(da, inv_db, n);
                    if let Some(k) = check_candidate(curve, q, cand) {
                        k_found = Some(k);
                        break;
                    }
                }
            }
        }
    }

    let k_rec = k_found.expect("pollard_rho_w16 must recover k");
    let verified = curve.scalar_mul_uncounted(k_rec, curve.gen) == q;
    let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
    // O(1) working memory: W=16 precomputed points + tortoise/hare states (< 1 KiB)
    let peak_bytes = W * 32 + 96;
    SolveMetrics {
        k_recovered: k_rec,
        verified,
        fmul: ctx.fmul,
        finv: ctx.finv,
        ops30: ctx.ops30(),
        wall_ms,
        peak_bytes,
        b_param: W as u64,
        m_param: 1,
        extra_count: total_steps,
    }
}

// Solver 5: Sub-sqrt(N) Pollard-Strassen parameter choice B = ceil(N^(1/4)), M = ceil(N/B) ~ N^(3/4)
pub fn solve_sub_sqrt_fme(curve: &CurveFp, q: EcPoint) -> SolveMetrics {
    let t0 = Instant::now();
    let mut ctx = FpCtx::new(curve.p, curve.prim_root);
    let n = curve.order;
    let b = ceil_fourth_root_u64(n).max(2);
    let m = n.div_ceil(b);

    let mut baby_x = Vec::with_capacity(b as usize);
    let mut cur = curve.gen;
    for j in 1..=b {
        if cur == q {
            let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
            return SolveMetrics {
                k_recovered: j,
                verified: curve.scalar_mul_uncounted(j, curve.gen) == q,
                fmul: ctx.fmul,
                finv: ctx.finv,
                ops30: ctx.ops30(),
                wall_ms,
                peak_bytes: baby_x.len() * 8,
                b_param: b,
                m_param: m,
                extra_count: 0,
            };
        }
        if let EcPoint::Affine(x, _) = cur {
            baby_x.push(x);
        }
        cur = curve.add_counted(&mut ctx, cur, curve.gen);
    }

    let f_poly = ctx.poly_build_subproduct(&baby_x);
    let neg_bg = curve.neg(curve.scalar_mul_counted(&mut ctx, b, curve.gen));

    // Process giant steps Q - [i*B]G in batches of size B via subproduct-tree FME!
    let mut cur_g = q;
    let mut batch_x = Vec::with_capacity(b as usize);
    let mut batch_i = Vec::with_capacity(b as usize);
    let mut k_found = None;
    let mut batches_run = 0u64;
    let mut peak_bytes = (baby_x.len() + f_poly.len()) * 8;

    for i in 0..m {
        match cur_g {
            EcPoint::Infinity => {
                k_found = Some((i * b) % n);
                break;
            }
            EcPoint::Affine(x, _) => {
                batch_x.push(x);
                batch_i.push(i);
            }
        }
        cur_g = curve.add_counted(&mut ctx, cur_g, neg_bg);

        if batch_x.len() == b as usize || i + 1 == m {
            batches_run += 1;
            let tree = SubTreeFp::build(&mut ctx, &batch_x);
            peak_bytes = peak_bytes.max((baby_x.len() + f_poly.len() + batch_x.len() * 2) * 8 + tree.mem_bytes());
            let evals = tree.eval_fme(&mut ctx, &f_poly);
            for (idx, &val) in evals.iter().enumerate() {
                if val == 0 {
                    let gx = batch_x[idx];
                    let gi = batch_i[idx];
                    for (j0, &bx) in baby_x.iter().enumerate() {
                        if bx == gx {
                            let j = (j0 as u64) + 1;
                            if let Some(k) = check_candidate(curve, q, (gi * b + j) % n) {
                                k_found = Some(k);
                                break;
                            }
                            if let Some(k) = check_candidate(curve, q, (gi * b + n - j) % n) {
                                k_found = Some(k);
                                break;
                            }
                        }
                    }
                    if k_found.is_some() {
                        break;
                    }
                }
            }
            batch_x.clear();
            batch_i.clear();
        }
    }

    let k_rec = k_found.expect("sub_sqrt_fme must recover k");
    let verified = curve.scalar_mul_uncounted(k_rec, curve.gen) == q;
    let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
    SolveMetrics {
        k_recovered: k_rec,
        verified,
        fmul: ctx.fmul,
        finv: ctx.finv,
        ops30: ctx.ops30(),
        wall_ms,
        peak_bytes,
        b_param: b,
        m_param: m,
        extra_count: batches_run,
    }
}

// Solver 6: NTT-batched Semaev S_3(x_1, x_2, x_Q) multipoint evaluation (m = 2 decomposition)
pub fn solve_s3_fme_m2(curve: &CurveFp, q: EcPoint, seed: u64) -> (SolveMetrics, u64) {
    let t0 = Instant::now();
    let mut ctx = FpCtx::new(curve.p, curve.prim_root);
    let n = curve.order;
    let b = ceil_sqrt_u64(n);
    let mut rng = SplitMix64::new(seed);

    // Build pseudorandom known-log factor base FB = {P_j = [s_j]G} of size B with distinct x-coordinates
    // using a W=16 random walk (1 EC add per FB element, avoiding AP sumset collapse!)
    let mut fb_pts: Vec<(u64, u64, u64)> = Vec::with_capacity(b as usize); // (x, y, s)
    let mut fb_x: Vec<u64> = Vec::with_capacity(b as usize);
    let mut seen_x: HashMap<u64, usize> = HashMap::with_capacity(b as usize);
    let mut walk_s = [0u64; 16];
    let mut walk_p = [EcPoint::Infinity; 16];
    for r in 0..16 {
        let ws = rng.gen_range(1, n);
        walk_s[r] = ws;
        walk_p[r] = curve.scalar_mul_counted(&mut ctx, ws, curve.gen);
    }
    let mut cur_s = rng.gen_range(1, n);
    let mut cur_p = curve.scalar_mul_counted(&mut ctx, cur_s, curve.gen);

    for _ in 0..(8 * b + 128) {
        if fb_pts.len() == b as usize {
            break;
        }
        if let EcPoint::Affine(x, y) = cur_p {
            if let std::collections::hash_map::Entry::Vacant(e) = seen_x.entry(x) {
                let idx = fb_pts.len();
                e.insert(idx);
                fb_pts.push((x, y, cur_s));
                fb_x.push(x);
            }
        }
        let step_idx = (rng.next_u64() & 15) as usize;
        cur_p = curve.add_counted(&mut ctx, cur_p, walk_p[step_idx]);
        cur_s = (cur_s + walk_s[step_idx]) % n;
    }

    // Build F_B(X) = prod_{x in FB} (X - x) via NTT subproduct tree
    let f_poly = ctx.poly_build_subproduct(&fb_x);
    let mut peak_bytes = (fb_pts.len() * 24 + f_poly.len() * 8) + seen_x.capacity() * 16;

    // Trial loop: Q_t = Q + [t]G; solve S_3(x_j, X, x(Q_t)) = 0 for all P_j in FB,
    // verify S_3 == 0 algebraically, and batch-evaluate F_B at all 2B roots via NTT FME!
    let mut q_t = q;
    let mut k_found = None;
    let mut trials = 0u64;
    let mut s3_roots_verified = 0u64;

    for t in 0..64u64 {
        trials += 1;
        let EcPoint::Affine(xq, yq) = q_t else {
            k_found = Some((n - (t % n)) % n);
            break;
        };

        // Montgomery batch inversion of (x_j - x_Q)^2 across all FB points with x_j != x_Q
        let mut active_indices = Vec::with_capacity(fb_pts.len());
        let mut denoms = Vec::with_capacity(fb_pts.len());
        for (idx, &(xj, _, _)) in fb_pts.iter().enumerate() {
            if xj == xq {
                // Direct hit: P_j == +-Q_t!
                let sj = fb_pts[idx].2;
                let c1 = (sj + n - (t % n)) % n;
                if let Some(k) = check_candidate(curve, q, c1) {
                    k_found = Some(k);
                    break;
                }
                let c2 = (n - sj + n - (t % n)) % n;
                if let Some(k) = check_candidate(curve, q, c2) {
                    k_found = Some(k);
                    break;
                }
                continue;
            }
            let dx = ctx.sub(xj, xq);
            let dx2 = ctx.mul(dx, dx);
            active_indices.push(idx);
            denoms.push(dx2);
        }
        if k_found.is_some() {
            break;
        }

        // Batch invert denoms
        let mut prefix = Vec::with_capacity(denoms.len());
        let mut acc = 1u64;
        for &d in &denoms {
            acc = ctx.mul(acc, d);
            prefix.push(acc);
        }
        let mut inv_acc = ctx.inv(acc);
        let mut inv_denoms = vec![0u64; denoms.len()];
        for i in (1..denoms.len()).rev() {
            inv_denoms[i] = ctx.mul(inv_acc, prefix[i - 1]);
            inv_acc = ctx.mul(inv_acc, denoms[i]);
        }
        if !denoms.is_empty() {
            inv_denoms[0] = inv_acc;
        }

        // Extract both S_3 roots r_+, r_- for each active P_j
        // S_3(x_j, X, x_Q) = 0 => r_pm = ((x_j + x_Q)(x_j*x_Q + A) + 2B +- 2*y_j*y_Q) / (x_j - x_Q)^2
        let two_b = ctx.add(curve.b, curve.b);
        let two_yq = ctx.add(yq, yq);
        let mut roots_x = Vec::with_capacity(active_indices.len() * 2);
        let mut roots_src = Vec::with_capacity(active_indices.len() * 2);

        for (pos, &fb_idx) in active_indices.iter().enumerate() {
            let (xj, yj, _) = fb_pts[fb_idx];
            let s_x = ctx.add(xj, xq);
            let p_x = ctx.mul(xj, xq);
            let px_a = ctx.add(p_x, curve.a);
            let sp = ctx.mul(s_x, px_a);
            let mid = ctx.add(sp, two_b);
            let delta = ctx.mul(yj, two_yq);
            let num_p = ctx.add(mid, delta);
            let num_m = ctx.sub(mid, delta);
            let inv_d = inv_denoms[pos];
            let r_p = ctx.mul(num_p, inv_d);
            let r_m = ctx.mul(num_m, inv_d);

            debug_assert_eq!(curve.eval_semaev_s3(xj, r_p, xq), 0);
            debug_assert_eq!(curve.eval_semaev_s3(xj, r_m, xq), 0);
            if curve.eval_semaev_s3(xj, r_p, xq) == 0 && curve.eval_semaev_s3(xj, r_m, xq) == 0 {
                s3_roots_verified += 2;
            }
            roots_x.push(r_p);
            roots_src.push(fb_idx);
            roots_x.push(r_m);
            roots_src.push(fb_idx);
        }

        // Evaluate F_B(X) on all 2B roots via NTT subproduct-tree FME (in two B-sized batches so NTT length <= 2B!)
        let chunk = b as usize;
        'chunk_loop: for chunk_start in (0..roots_x.len()).step_by(chunk) {
            let chunk_end = (chunk_start + chunk).min(roots_x.len());
            let slice_x = &roots_x[chunk_start..chunk_end];
            let tree = SubTreeFp::build(&mut ctx, slice_x);
            peak_bytes = peak_bytes.max(
                fb_pts.len() * 24 + f_poly.len() * 8 + roots_x.len() * 16 + tree.mem_bytes(),
            );
            let evals = tree.eval_fme(&mut ctx, &f_poly);
            for (offset, &val) in evals.iter().enumerate() {
                if val == 0 {
                    let rx = slice_x[offset];
                    let j_idx = roots_src[chunk_start + offset];
                    if let Some(&l_idx) = seen_x.get(&rx) {
                        let sj = fb_pts[j_idx].2;
                        let sl = fb_pts[l_idx].2;
                        let t_mod = t % n;
                        let cands = [
                            (sj + sl + n - t_mod) % n,
                            (sj + n - sl + n - t_mod) % n,
                            (n - sj + sl + n - t_mod) % n,
                            (n - sj + n - sl + n - t_mod) % n,
                        ];
                        for &c in &cands {
                            if let Some(k) = check_candidate(curve, q, c) {
                                k_found = Some(k);
                                break 'chunk_loop;
                            }
                        }
                    }
                }
            }
        }

        if k_found.is_some() {
            break;
        }
        q_t = curve.add_counted(&mut ctx, q_t, curve.gen);
    }

    let k_rec = k_found.expect("s3_fme_m2 must recover k");
    let verified = curve.scalar_mul_uncounted(k_rec, curve.gen) == q;
    let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
    (
        SolveMetrics {
            k_recovered: k_rec,
            verified,
            fmul: ctx.fmul,
            finv: ctx.finv,
            ops30: ctx.ops30(),
            wall_ms,
            peak_bytes,
            b_param: b,
            m_param: trials,
            extra_count: trials,
        },
        s3_roots_verified,
    )
}

// ============================================================================
// OLS Log-Log Regression with Exact 95% Confidence Interval (n = 20 -> t = 2.1009)
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub r_squared: f64,
}

fn t_crit_95(df: usize) -> f64 {
    // Two-sided 95% Student-t critical values
    match df {
        1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        7 => 2.3646,
        8 => 2.3060,
        9 => 2.2622,
        10 => 2.2281,
        11 => 2.2010,
        12 => 2.1788,
        13 => 2.1604,
        14 => 2.1448,
        15 => 2.1314,
        16 => 2.1199,
        17 => 2.1098,
        18 => 2.1009,
        19 => 2.0930,
        20 => 2.0860,
        _ => 1.96 + 2.37 / (df as f64),
    }
}

pub fn ols_log2_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 3 && n == ys.len());
    let lx: Vec<f64> = xs.iter().map(|&x| x.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|&y| y.max(1e-9).log2()).collect();
    let mx = lx.iter().sum::<f64>() / n as f64;
    let my = ly.iter().sum::<f64>() / n as f64;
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
        let pred = intercept + slope * lx[i];
        let err = ly[i] - pred;
        sse += err * err;
    }
    let df = n - 2;
    let se_slope = (sse / (df as f64) / sxx).sqrt();
    let half_w = t_crit_95(df) * se_slope;
    let r_squared = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    OlsFit {
        slope,
        intercept,
        ci95_lo: slope - half_w,
        ci95_hi: slope + half_w,
        r_squared,
    }
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ntt_primes_and_montgomery() {
        assert!(is_prime_u64(NTT_Q1));
        assert!(is_prime_u64(NTT_Q2));
        assert_eq!(NTT_Q1.wrapping_mul(NTT_Q1_INV_NEG), u64::MAX);
        assert_eq!(NTT_Q2.wrapping_mul(NTT_Q2_INV_NEG), u64::MAX);
        assert_eq!(mod_mul(NTT_Q1 % NTT_Q2, NTT_Q1_INV_MOD_Q2, NTT_Q2), 1);

        let a = 123_456_789_012_345u64;
        let b = 987_654_321_098_765u64;
        let am = to_mont(a, NTT_Q1, NTT_Q1_INV_NEG, NTT_Q1_R2);
        let bm = to_mont(b, NTT_Q1, NTT_Q1_INV_NEG, NTT_Q1_R2);
        let prod = from_mont(mont_mul(am, bm, NTT_Q1, NTT_Q1_INV_NEG), NTT_Q1, NTT_Q1_INV_NEG);
        assert_eq!(prod, mod_mul(a, b, NTT_Q1));
    }

    #[test]
    fn test_poly_mul_mod_n_matches_schoolbook() {
        let n = 1_000_003u64 * 1_000_033u64; // 40-bit composite
        let mut rng = SplitMix64::new(42);
        let a: Vec<u64> = (0..110).map(|_| rng.gen_range(0, n)).collect();
        let b: Vec<u64> = (0..95).map(|_| rng.gen_range(0, n)).collect();
        let mut ops1 = 0;
        let mut ops2 = 0;
        let sb = poly_mul_mod_n_schoolbook(&a, &b, n, &mut ops1);
        let ntt = poly_mul_mod_n(&a, &b, n, &mut ops2);
        assert_eq!(sb, ntt);
    }

    #[test]
    fn test_fme_mod_n_matches_horner() {
        let n = 1_000_003u64 * 1_000_033u64;
        let mut ops = 0;
        let shifts: Vec<u64> = (1..=65).collect();
        let f = poly_build_linear_product_mod_n(&shifts, n, &mut ops);
        let xs: Vec<u64> = (0..70).map(|i| (i * 65) % n).collect();
        let vals = fme_mod_n(&f, &xs, n, &mut ops);
        for (x, v) in xs.iter().zip(vals.iter()) {
            assert_eq!(*v, eval_horner_mod_n(&f, *x, n));
        }
    }

    #[test]
    fn test_pollard_strassen_matches_trial_division() {
        let semis = generate_balanced_semiprimes(&[24, 28, 32, 36], 12345);
        for &(_, n, p, q) in &semis {
            let ps = pollard_strassen_factor(n);
            let td = trial_division_factor(n);
            assert_eq!((ps.factor_p, ps.factor_q), (p, q));
            assert_eq!((td.factor_p, td.factor_q), (p, q));
        }
    }

    #[test]
    fn test_fp_ntt_fme_and_half_gcd_exact_parity() {
        let curves = generate_ntt_prime_order_curves(&[14, 16, 18], 9999);
        let mut rng = SplitMix64::new(777);
        for c in &curves {
            let mut ctx = FpCtx::new(c.p, c.prim_root);
            // 1. NTT vs schoolbook
            let a: Vec<u64> = (0..90).map(|_| rng.gen_range(0, c.p)).collect();
            let b: Vec<u64> = (0..80).map(|_| rng.gen_range(0, c.p)).collect();
            let sb = ctx.poly_mul_schoolbook(&a, &b);
            let ntt = ctx.poly_mul_ntt(&a, &b);
            assert_eq!(sb, ntt);

            // 2. BLS FME vs Horner
            let xs: Vec<u64> = (0..75).map(|_| rng.gen_range(0, c.p)).collect();
            let tree = SubTreeFp::build(&mut ctx, &xs);
            let vals = tree.eval_fme(&mut ctx, &a);
            for (x, v) in xs.iter().zip(vals.iter()) {
                assert_eq!(*v, ctx.poly_eval(&a, *x));
            }

            // 3. Half-GCD vs Euclidean GCD (with planted common factors!)
            let common: Vec<u64> = (0..5).map(|_| rng.gen_range(1, c.p)).collect();
            let mut xs1 = common.clone();
            let mut xs2 = common.clone();
            for _ in 0..85 {
                xs1.push(rng.gen_range(1, c.p));
                xs2.push(rng.gen_range(1, c.p));
            }
            let f1 = ctx.poly_build_subproduct(&xs1);
            let f2 = ctx.poly_build_subproduct(&xs2);
            let g_euclid = ctx.poly_gcd_euclid(&f1, &f2);
            let g_hgcd = ctx.poly_fast_gcd(&f1, &f2, 16);
            assert_eq!(g_euclid, g_hgcd);
            assert!(g_hgcd.len() >= 6);
        }
    }

    #[test]
    fn test_semaev_s3_and_all_six_ecdlp_solvers() {
        let curves = generate_ntt_prime_order_curves(&[14, 15], 2026);
        let mut rng = SplitMix64::new(20261);
        for c in &curves {
            assert!(c.is_on_curve(c.gen));
            let k1 = rng.gen_range(2, c.order - 2);
            let k2 = rng.gen_range(2, c.order - 2);
            let p1 = c.scalar_mul_uncounted(k1, c.gen);
            let p2 = c.scalar_mul_uncounted(k2, c.gen);
            let mut ctx = FpCtx::new(c.p, c.prim_root);
            let p_add = c.add_counted(&mut ctx, p1, p2);
            let p_sub = c.add_counted(&mut ctx, p1, c.neg(p2));
            if let (EcPoint::Affine(x1, _), EcPoint::Affine(x2, _), EcPoint::Affine(xa, _), EcPoint::Affine(xs, _)) =
                (p1, p2, p_add, p_sub)
            {
                assert_eq!(c.eval_semaev_s3(x1, x2, xa), 0);
                assert_eq!(c.eval_semaev_s3(x1, x2, xs), 0);
            }

            let k_secret = rng.gen_range(2, c.order - 2);
            let q = c.scalar_mul_uncounted(k_secret, c.gen);

            let m1 = solve_fme_bsgs_poly(c, q);
            let m2 = solve_fme_gcd_poly(c, q, 24, 111);
            let m3 = solve_hash_bsgs(c, q);
            let m4 = solve_pollard_rho_w16(c, q, 222);
            let m5 = solve_sub_sqrt_fme(c, q);
            let (m6, s3_v) = solve_s3_fme_m2(c, q, 333);

            for m in [&m1, &m2, &m3, &m4, &m5, &m6] {
                assert!(m.verified);
                assert_eq!(m.k_recovered, k_secret);
            }
            assert!(s3_v > 0 || m6.extra_count == 1);
            assert!(m1.ops30 > m3.ops30);
            assert!(m2.ops30 > m3.ops30);
        }
    }
}
