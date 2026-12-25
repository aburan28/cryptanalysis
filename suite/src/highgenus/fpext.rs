//! Kernels for the extension fields behind [`super::fp::Fp`]: binary fields
//! `F_{2^k}` (`2 ≤ k ≤ 256`) and odd `F_{p^k}` (`p < 2^64`, `k ≥ 2`,
//! `k·⌈log₂ p⌉ ≤ 256`), both in a polynomial basis over the prime field.
//!
//! An element is an [`Fe`] holding its coefficients `c_0 … c_{k−1}` of
//! `t^0 … t^{k−1}` packed in `w`-bit slots, slot `i` at bits `[i·w, i·w + w)`
//! (`w = 1` for `F_{2^k}`, so an element is its bit string; `w` is the bit
//! length of `p` otherwise). The modulus is monic of degree `k` and stored as
//! its reduction rule `t^k = r(t)`, `r` packed the same way.
//!
//! Binary products are carry-less (`pclmulqdq` when the CPU has it, a bit
//! loop otherwise) and reduced by folding the part above degree `k` with
//! `r`; the modulus found by [`binary_modulus`] is the lowest-weight one
//! (a trinomial `t^k + t^a + 1` with the smallest `a ≤ k/2`, else a
//! pentanomial), which makes two folds enough. Odd extension products are
//! schoolbook over `F_p` with 128-bit accumulators. Inversion is
//! Itoh–Tsujii in `F_{2^k}` and the extended Euclidean algorithm over `F_p`
//! in `F_{p^k}`.

use std::sync::atomic::{AtomicBool, Ordering};

use super::fp::Fe;

/// Largest extension degree of an odd field (`p = 3`, two bits a slot).
pub const MAX_K: usize = 128;

/// `--fast-fq-mul`: take the specialised small-`k` product path in
/// [`OddExt::mul`]. Off by default; the generic path is unchanged. The fast
/// path returns the **same field element** as the generic one (it is the same
/// schoolbook product and the same reduction rule, only without scratch sized
/// for [`MAX_K`] and without re-deriving the modulus taps per product), so the
/// flag changes time and nothing else. Process-global because an `OddExt` is
/// rebuilt from [`super::fp::Fp`] on every operation; runs are single
/// threaded and the flag is set once before a run starts.
static FAST_SMALL_K: AtomicBool = AtomicBool::new(false);

/// Turn the specialised small-`k` product path on or off (default off).
pub fn set_fast_small_k(on: bool) {
    FAST_SMALL_K.store(on, Ordering::Relaxed);
}

/// Whether the specialised small-`k` product path is on.
#[inline(always)]
pub fn fast_small_k() -> bool {
    FAST_SMALL_K.load(Ordering::Relaxed)
}

// ── slots ───────────────────────────────────────────────────────────────

/// Bits `[off, off + w)` of `a`, `1 ≤ w ≤ 64`.
#[inline(always)]
pub fn get_slot(a: &Fe, off: u32, w: u32) -> u64 {
    let (li, b) = ((off / 64) as usize, off % 64);
    let mut v = a.0[li] >> b;
    if b + w > 64 && li + 1 < 4 {
        v |= a.0[li + 1] << (64 - b);
    }
    if w == 64 {
        v
    } else {
        v & ((1u64 << w) - 1)
    }
}

/// OR `v` (below `2^w`) into bits `[off, off + w)` of `a`.
#[inline(always)]
pub fn put_slot(a: &mut Fe, off: u32, w: u32, v: u64) {
    let (li, b) = ((off / 64) as usize, off % 64);
    a.0[li] |= v << b;
    if b + w > 64 && li + 1 < 4 {
        a.0[li + 1] |= v >> (64 - b);
    }
}

pub fn unpack(a: Fe, k: u32, w: u32, out: &mut [u64]) {
    for i in 0..k {
        out[i as usize] = get_slot(&a, i * w, w);
    }
}

pub fn pack(c: &[u64], w: u32) -> Fe {
    let mut a = Fe::ZERO;
    for (i, &v) in c.iter().enumerate() {
        if v != 0 {
            put_slot(&mut a, i as u32 * w, w, v);
        }
    }
    a
}

// ── carry-less multiplication ───────────────────────────────────────────

#[inline(always)]
fn clmul64(a: u64, b: u64) -> (u64, u64) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("pclmulqdq") {
            // SAFETY: the feature was detected at run time.
            return unsafe { clmul64_hw(a, b) };
        }
    }
    clmul64_sw(a, b)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "pclmulqdq", enable = "sse2")]
unsafe fn clmul64_hw(a: u64, b: u64) -> (u64, u64) {
    use std::arch::x86_64::*;
    let x = _mm_set_epi64x(0, a as i64);
    let y = _mm_set_epi64x(0, b as i64);
    let r = _mm_clmulepi64_si128(x, y, 0);
    let lo = _mm_cvtsi128_si64(r) as u64;
    let hi = _mm_cvtsi128_si64(_mm_unpackhi_epi64(r, r)) as u64;
    (lo, hi)
}

pub(crate) fn clmul64_sw(a: u64, b: u64) -> (u64, u64) {
    let (mut lo, mut hi) = (0u64, 0u64);
    for i in 0..64 {
        if (b >> i) & 1 == 1 {
            lo ^= a << i;
            if i > 0 {
                hi ^= a >> (64 - i);
            }
        }
    }
    (lo, hi)
}

fn clmul_limbs(a: &[u64], b: &[u64], out: &mut [u64; 8]) {
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            if y == 0 {
                continue;
            }
            let (lo, hi) = clmul64(x, y);
            out[i + j] ^= lo;
            out[i + j + 1] ^= hi;
        }
    }
}

fn bit_len(t: &[u64]) -> u32 {
    for i in (0..t.len()).rev() {
        if t[i] != 0 {
            return 64 * i as u32 + 64 - t[i].leading_zeros();
        }
    }
    0
}

fn shr8(t: &[u64; 8], n: u32) -> [u64; 8] {
    let mut out = [0u64; 8];
    let (w, b) = ((n / 64) as usize, n % 64);
    for i in 0..8 {
        if i + w >= 8 {
            break;
        }
        let mut v = t[i + w] >> b;
        if b > 0 && i + w + 1 < 8 {
            v |= t[i + w + 1] << (64 - b);
        }
        out[i] = v;
    }
    out
}

// ── F_{2^k} ─────────────────────────────────────────────────────────────

/// `t mod (x^k + r)` for an 8-limb `t`.
fn binary_reduce(mut t: [u64; 8], k: u32, r: &Fe) -> Fe {
    let rl = (bit_len(&r.0) as usize).div_ceil(64).max(1);
    let w = (k / 64) as usize;
    loop {
        let hi = shr8(&t, k);
        if hi.iter().all(|&v| v == 0) {
            break;
        }
        let mut lo = [0u64; 8];
        lo[..w].copy_from_slice(&t[..w]);
        if !k.is_multiple_of(64) {
            lo[w] = t[w] & ((1u64 << (k % 64)) - 1);
        }
        let hl = (bit_len(&hi) as usize).div_ceil(64);
        let mut prod = [0u64; 8];
        clmul_limbs(&hi[..hl], &r.0[..rl], &mut prod);
        for i in 0..8 {
            t[i] = lo[i] ^ prod[i];
        }
    }
    Fe([t[0], t[1], t[2], t[3]])
}

#[inline]
pub fn binary_mul(a: Fe, b: Fe, k: u32, r: &Fe) -> Fe {
    let l = (k as usize).div_ceil(64);
    let mut t = [0u64; 8];
    clmul_limbs(&a.0[..l], &b.0[..l], &mut t);
    binary_reduce(t, k, r)
}

pub fn binary_pow2k(mut a: Fe, n: u32, k: u32, r: &Fe) -> Fe {
    for _ in 0..n {
        a = binary_mul(a, a, k, r);
    }
    a
}

/// `a^{2^k − 2}` by Itoh–Tsujii (`β_j = a^{2^j − 1}`).
pub fn binary_inv(a: Fe, k: u32, r: &Fe) -> Option<Fe> {
    if a.is_zero() {
        return None;
    }
    let m = k - 1;
    let mut beta = a;
    let mut j = 1u32;
    for i in (0..(31 - m.leading_zeros())).rev() {
        beta = binary_mul(binary_pow2k(beta, j, k, r), beta, k, r);
        j *= 2;
        if (m >> i) & 1 == 1 {
            beta = binary_mul(binary_mul(beta, beta, k, r), a, k, r);
            j += 1;
        }
    }
    debug_assert_eq!(j, m);
    Some(binary_mul(beta, beta, k, r))
}

/// `Tr(a) = Σ_{i<k} a^{2^i}`, which is `0` or `1`.
pub fn binary_trace(a: Fe, k: u32, r: &Fe) -> Fe {
    let mut acc = Fe::ZERO;
    let mut cur = a;
    for _ in 0..k {
        for l in 0..4 {
            acc.0[l] ^= cur.0[l];
        }
        cur = binary_mul(cur, cur, k, r);
    }
    acc
}

// GF(2)[x] helpers for the modulus search.

fn poly2_deg(a: &[u64]) -> i32 {
    bit_len(a) as i32 - 1
}

fn poly2_rem(a: &[u64], m: &[u64]) -> Vec<u64> {
    let mut r = a.to_vec();
    let dm = poly2_deg(m);
    loop {
        let dr = poly2_deg(&r);
        if dr < dm {
            break;
        }
        let s = (dr - dm) as u32;
        let (w, b) = ((s / 64) as usize, s % 64);
        for i in 0..m.len() {
            if m[i] == 0 {
                continue;
            }
            if i + w < r.len() {
                r[i + w] ^= m[i] << b;
            }
            if b > 0 && i + w + 1 < r.len() {
                r[i + w + 1] ^= m[i] >> (64 - b);
            }
        }
    }
    r
}

fn poly2_gcd(a: &[u64], b: &[u64]) -> Vec<u64> {
    let (mut a, mut b) = (a.to_vec(), b.to_vec());
    while poly2_deg(&b) >= 0 {
        let r = poly2_rem(&a, &b);
        a = b;
        b = r;
    }
    a
}

fn prime_factors_u32(mut n: u32) -> Vec<u32> {
    let mut out = Vec::new();
    let mut q = 2;
    while q * q <= n {
        if n.is_multiple_of(q) {
            out.push(q);
            while n.is_multiple_of(q) {
                n /= q;
            }
        }
        q += 1;
    }
    if n > 1 {
        out.push(n);
    }
    out
}

/// Rabin's test for `x^k + r(x)` over `F_2`.
pub fn binary_is_irreducible(k: u32, r: &Fe) -> bool {
    if k < 2 || r.0[0] & 1 == 0 {
        return k == 1;
    }
    let mut f = vec![0u64; 5];
    f[..4].copy_from_slice(&r.0);
    f[(k / 64) as usize] ^= 1u64 << (k % 64);
    let checks: Vec<u32> = prime_factors_u32(k).into_iter().map(|q| k / q).collect();
    let x = Fe::from_u64(2);
    let mut h = x;
    for j in 1..=k {
        h = binary_mul(h, h, k, r);
        if j == k {
            return h == x;
        }
        if checks.contains(&j) {
            let mut d = h.0.to_vec();
            d[0] ^= 2;
            if poly2_deg(&poly2_gcd(&f, &d)) != 0 {
                return false;
            }
        }
    }
    unreachable!()
}

/// The lowest-weight irreducible `x^k + r(x)` over `F_2`, `2 ≤ k ≤ 256`:
/// a trinomial `x^k + x^a + 1` with the smallest `a ≤ k/2`, else the
/// pentanomial `x^k + x^a + x^b + x^c + 1` with the smallest `(a, b, c)`.
pub fn binary_modulus(k: u32) -> Fe {
    assert!((2..=256).contains(&k), "binary fields need 2 <= k <= 256");
    let taps = |bits: &[u32]| {
        let mut r = Fe::ZERO;
        for &b in bits {
            r.0[(b / 64) as usize] |= 1u64 << (b % 64);
        }
        r
    };
    for a in 1..=(k / 2).max(1) {
        let r = taps(&[a, 0]);
        if a < k && binary_is_irreducible(k, &r) {
            return r;
        }
    }
    for a in 3..k {
        for b in 2..a {
            for c in 1..b {
                let r = taps(&[a, b, c, 0]);
                if binary_is_irreducible(k, &r) {
                    return r;
                }
            }
        }
    }
    unreachable!("every degree has an irreducible pentanomial below 2^256")
}

// ── odd F_{p^k} ─────────────────────────────────────────────────────────

/// Arithmetic in `F_p` for `p < 2^64` (`m` = Barrett constant when
/// `p < 2^32`, else 0).
#[derive(Clone, Copy, Debug)]
pub struct SmallPrime {
    pub p: u64,
    pub m: u64,
}

impl SmallPrime {
    pub fn new(p: u64) -> Self {
        let m = if p < (1 << 32) {
            ((1u128 << 64) / p as u128) as u64
        } else {
            0
        };
        SmallPrime { p, m }
    }
    #[inline(always)]
    pub fn red(&self, x: u128) -> u64 {
        if self.m != 0 && x < (1u128 << 64) {
            let x = x as u64;
            let q = ((x as u128 * self.m as u128) >> 64) as u64;
            let r = x - q * self.p;
            if r >= self.p {
                r - self.p
            } else {
                r
            }
        } else {
            (x % self.p as u128) as u64
        }
    }
    #[inline(always)]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        self.red(a as u128 * b as u128)
    }
    #[inline(always)]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let (s, o) = a.overflowing_add(b);
        if o || s >= self.p {
            s.wrapping_sub(self.p)
        } else {
            s
        }
    }
    #[inline(always)]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a.wrapping_sub(b).wrapping_add(self.p)
        }
    }
    #[inline(always)]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }
    pub fn pow(&self, mut a: u64, mut e: u64) -> u64 {
        let mut r = 1 % self.p;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        r
    }
    pub fn inv(&self, a: u64) -> u64 {
        self.pow(a, self.p - 2)
    }
}

/// An odd extension field `F_p[t]/(t^k − r(t))`.
#[derive(Clone, Copy, Debug)]
pub struct OddExt {
    pub sp: SmallPrime,
    pub k: u32,
    pub w: u32,
    pub r: Fe,
}

impl OddExt {
    /// The nonzero coefficients `(j, r_j)` of the reduction rule
    /// `t^k = Σ r_j t^j` (sparse moduli have two or three).
    fn taps(&self) -> ([(usize, u64); MAX_K], usize) {
        let mut taps = [(0usize, 0u64); MAX_K];
        let mut n = 0;
        for j in 0..self.k {
            let v = get_slot(&self.r, j * self.w, self.w);
            if v != 0 {
                taps[n] = (j as usize, v);
                n += 1;
            }
        }
        (taps, n)
    }

    pub fn add(&self, a: Fe, b: Fe) -> Fe {
        if self.sp.p == 3 {
            return f3_add(a, b);
        }
        let mut out = Fe::ZERO;
        for i in 0..self.k {
            let off = i * self.w;
            let s = self
                .sp
                .add(get_slot(&a, off, self.w), get_slot(&b, off, self.w));
            if s != 0 {
                put_slot(&mut out, off, self.w, s);
            }
        }
        out
    }

    pub fn sub(&self, a: Fe, b: Fe) -> Fe {
        if self.sp.p == 3 {
            return f3_add(a, f3_neg(b));
        }
        let mut out = Fe::ZERO;
        for i in 0..self.k {
            let off = i * self.w;
            let s = self
                .sp
                .sub(get_slot(&a, off, self.w), get_slot(&b, off, self.w));
            if s != 0 {
                put_slot(&mut out, off, self.w, s);
            }
        }
        out
    }

    pub fn neg(&self, a: Fe) -> Fe {
        if self.sp.p == 3 {
            return f3_neg(a);
        }
        self.sub(Fe::ZERO, a)
    }

    /// Multiply coefficient arrays and reduce.
    pub fn mul_slices(&self, a: &[u64], b: &[u64], out: &mut [u64]) {
        let k = self.k as usize;
        let p = self.sp.p;
        // Lazy path: every accumulator stays below 2k·(p−1)² < 2^63, so
        // products add up raw and each coefficient is reduced once.
        if ((p - 1) as u128).pow(2) * (2 * k as u128) < (1u128 << 63) {
            let mut c = [0u64; 2 * MAX_K];
            for (i, &x) in a[..k].iter().enumerate() {
                if x == 0 {
                    continue;
                }
                for (j, &y) in b[..k].iter().enumerate() {
                    c[i + j] += x * y;
                }
            }
            let (taps, nt) = self.taps();
            for i in (k..2 * k - 1).rev() {
                let top = self.sp.red(c[i] as u128);
                if top == 0 {
                    continue;
                }
                for &(j, rj) in &taps[..nt] {
                    c[i - k + j] += top * rj;
                }
            }
            for i in 0..k {
                out[i] = self.sp.red(c[i] as u128);
            }
            return;
        }
        let mut t = [0u128; 2 * MAX_K];
        for (i, &x) in a[..k].iter().enumerate() {
            if x == 0 {
                continue;
            }
            for (j, &y) in b[..k].iter().enumerate() {
                if y != 0 {
                    t[i + j] += self.sp.mul(x, y) as u128;
                }
            }
        }
        let mut c = [0u64; 2 * MAX_K];
        for i in 0..2 * k - 1 {
            c[i] = self.sp.red(t[i]);
        }
        let (taps, nt) = self.taps();
        for i in (k..2 * k - 1).rev() {
            let top = c[i];
            if top == 0 {
                continue;
            }
            for &(j, rj) in &taps[..nt] {
                c[i - k + j] = self.sp.add(c[i - k + j], self.sp.mul(top, rj));
            }
        }
        out[..k].copy_from_slice(&c[..k]);
    }

    /// Specialised `k = 2` product (`--fast-fq-mul`, [`fast_small_k`]): the
    /// same field element as the generic path, computed without the
    /// [`MAX_K`]-sized scratch arrays and without re-deriving the modulus taps
    /// on every product.
    ///
    /// With `a = a0 + a1 t`, `b = b0 + b1 t` and the reduction rule
    /// `t² = r0 + r1 t`, the product is
    /// `(a0 b0 + r0 a1 b1) + (a0 b1 + a1 b0 + r1 a1 b1) t`. The coefficient
    /// sums are accumulated raw and reduced once each, exactly as the generic
    /// lazy path does. Only called under the guard in [`OddExt::mul`]
    /// (`k = 2`, odd `p < 2^31`), which keeps every accumulator at most
    /// `3 (p − 1)² < 2^64` and keeps `red` on its Barrett path.
    #[inline]
    fn mul_k2(&self, a: Fe, b: Fe) -> Fe {
        let w = self.w;
        let (a0, a1) = (get_slot(&a, 0, w), get_slot(&a, w, w));
        let (b0, b1) = (get_slot(&b, 0, w), get_slot(&b, w, w));
        let (r0, r1) = (get_slot(&self.r, 0, w), get_slot(&self.r, w, w));
        let c0 = a0 * b0;
        let c1 = a0 * b1 + a1 * b0;
        let top = self.sp.red((a1 * b1) as u128);
        let lo = self.sp.red((c0 + top * r0) as u128);
        let hi = self.sp.red((c1 + top * r1) as u128);
        let mut out = Fe::ZERO;
        put_slot(&mut out, 0, w, lo);
        put_slot(&mut out, w, w, hi);
        out
    }

    pub fn mul(&self, a: Fe, b: Fe) -> Fe {
        if self.sp.p == 3 {
            let (taps, nt) = self.taps();
            return f3_mul(a, b, self.k as usize, &taps[..nt]);
        }
        if fast_small_k() && self.k == 2 && self.sp.p < (1u64 << 31) {
            return self.mul_k2(a, b);
        }
        let mut x = [0u64; MAX_K];
        let mut y = [0u64; MAX_K];
        unpack(a, self.k, self.w, &mut x);
        unpack(b, self.k, self.w, &mut y);
        let mut z = [0u64; MAX_K];
        self.mul_slices(&x, &y, &mut z);
        pack(&z[..self.k as usize], self.w)
    }

    /// Inverse by the extended Euclidean algorithm over `F_p`, in place on
    /// fixed arrays (`r0 = m`, `r1 = a`, cofactors `s0`, `s1` of `a`).
    pub fn inv(&self, a: Fe) -> Option<Fe> {
        if a.is_zero() {
            return None;
        }
        if self.sp.p == 3 {
            let (taps, nt) = self.taps();
            return f3_inv(a, self.k as usize, &taps[..nt]);
        }
        let k = self.k as usize;
        let sp = self.sp;
        let deg = |v: &[u64; MAX_K + 1], hint: usize| -> Option<usize> {
            (0..=hint).rev().find(|&i| v[i] != 0)
        };
        let mut r0 = [0u64; MAX_K + 1];
        let mut r1 = [0u64; MAX_K + 1];
        let mut s0 = [0u64; MAX_K + 1];
        let mut s1 = [0u64; MAX_K + 1];
        for j in 0..k {
            let v = get_slot(&self.r, j as u32 * self.w, self.w);
            r0[j] = sp.neg(v);
        }
        r0[k] = 1;
        for j in 0..k {
            r1[j] = get_slot(&a, j as u32 * self.w, self.w);
        }
        s1[0] = 1;
        let mut d0 = Some(k);
        let mut d1 = deg(&r1, k - 1);
        let (mut ds0, mut ds1) = (0usize, 0usize);
        while let Some(e1) = d1 {
            let inv_lead = sp.inv(r1[e1]);
            // r0 ← r0 mod r1, s0 ← s0 − q·s1.
            while let Some(e0) = d0 {
                if e0 < e1 {
                    break;
                }
                let c = sp.mul(r0[e0], inv_lead);
                let shift = e0 - e1;
                for i in 0..=e1 {
                    if r1[i] != 0 {
                        r0[i + shift] = sp.sub(r0[i + shift], sp.mul(c, r1[i]));
                    }
                }
                for i in 0..=ds1 {
                    if s1[i] != 0 {
                        s0[i + shift] = sp.sub(s0[i + shift], sp.mul(c, s1[i]));
                    }
                }
                ds0 = ds0.max(ds1 + shift).min(k);
                d0 = if e0 == 0 { None } else { deg(&r0, e0 - 1) };
            }
            std::mem::swap(&mut r0, &mut r1);
            std::mem::swap(&mut s0, &mut s1);
            std::mem::swap(&mut ds0, &mut ds1);
            d0 = Some(e1);
            d1 = deg(&r1, e1);
        }
        // r0 is the gcd: a nonzero constant when m is irreducible.
        if deg(&r0, k) != Some(0) {
            return None;
        }
        let c = sp.inv(r0[0]);
        let mut out = [0u64; MAX_K];
        for i in 0..k {
            out[i] = sp.mul(s0[i], c);
        }
        Some(pack(&out[..k], self.w))
    }

    /// Whether `a` is canonical: slots below `p`, nothing above slot `k`.
    pub fn is_canonical(&self, a: Fe) -> bool {
        let top = self.k * self.w;
        for i in 0..self.k {
            if get_slot(&a, i * self.w, self.w) >= self.sp.p {
                return false;
            }
        }
        if top >= 256 {
            return true;
        }
        let mut hi = a;
        for b in 0..top {
            hi.0[(b / 64) as usize] &= !(1u64 << (b % 64));
        }
        hi.is_zero()
    }

    /// Each slot reduced mod `p`, bits above slot `k` dropped.
    pub fn canon(&self, a: Fe) -> Fe {
        let mut out = Fe::ZERO;
        for i in 0..self.k {
            let off = i * self.w;
            let v = get_slot(&a, off, self.w) % self.sp.p;
            if v != 0 {
                put_slot(&mut out, off, self.w, v);
            }
        }
        out
    }
}

// F_3 slots (two bits, 0 = 00, 1 = 01, 2 = 10), all at once: with
// a = (a1, a0) and b = (b1, b0) per slot, t = (a0 | b1) ^ (a1 | b0),
// c0 = (a1 | b1) ^ t, c1 = (a0 | b0) ^ t gives c = a + b mod 3 (checked
// against the full table in the tests); negation swaps the two bits.
const LO: u64 = 0x5555_5555_5555_5555;

#[inline(always)]
fn f3_add(a: Fe, b: Fe) -> Fe {
    let mut out = Fe::ZERO;
    for l in 0..4 {
        let (a0, a1) = (a.0[l] & LO, (a.0[l] >> 1) & LO);
        let (b0, b1) = (b.0[l] & LO, (b.0[l] >> 1) & LO);
        let t = (a0 | b1) ^ (a1 | b0);
        let c0 = (a1 | b1) ^ t;
        let c1 = (a0 | b0) ^ t;
        out.0[l] = c0 | (c1 << 1);
    }
    out
}

#[inline(always)]
fn f3_neg(a: Fe) -> Fe {
    let mut out = Fe::ZERO;
    for l in 0..4 {
        out.0[l] = ((a.0[l] & LO) << 1) | ((a.0[l] >> 1) & LO);
    }
    out
}

// Packed GF(3)[t] polynomials of up to 256 coefficients in eight words, for
// F_{3^k}: products by shifted slot-parallel additions, reduction by
// folding the part above t^k with the sparse rule t^k = Σ r_j t^j, inverse
// by the extended Euclidean algorithm on whole words.
type P8 = [u64; 8];

#[inline(always)]
fn p8_add(a: &P8, b: &P8, n: usize) -> P8 {
    let mut out = [0u64; 8];
    for l in 0..n {
        let (a0, a1) = (a[l] & LO, (a[l] >> 1) & LO);
        let (b0, b1) = (b[l] & LO, (b[l] >> 1) & LO);
        let t = (a0 | b1) ^ (a1 | b0);
        out[l] = ((a1 | b1) ^ t) | (((a0 | b0) ^ t) << 1);
    }
    out
}

#[inline(always)]
fn p8_neg(a: &P8, n: usize) -> P8 {
    let mut out = [0u64; 8];
    for l in 0..n {
        out[l] = ((a[l] & LO) << 1) | ((a[l] >> 1) & LO);
    }
    out
}

/// `c·a` for `c ∈ {0, 1, 2}`.
#[inline(always)]
fn p8_scale(a: &P8, c: u64, n: usize) -> P8 {
    match c {
        0 => [0u64; 8],
        1 => *a,
        _ => p8_neg(a, n),
    }
}

fn p8_shl(a: &P8, bits: usize, n: usize) -> P8 {
    let mut out = [0u64; 8];
    let (w, b) = (bits / 64, bits % 64);
    for i in (w..n.max(w)).rev() {
        let mut v = a[i - w] << b;
        if b > 0 && i > w {
            v |= a[i - w - 1] >> (64 - b);
        }
        out[i] = v;
    }
    out
}

fn p8_shr(a: &P8, bits: usize) -> P8 {
    let mut out = [0u64; 8];
    let (w, b) = (bits / 64, bits % 64);
    for i in 0..8 {
        if i + w >= 8 {
            break;
        }
        let mut v = a[i + w] >> b;
        if b > 0 && i + w + 1 < 8 {
            v |= a[i + w + 1] << (64 - b);
        }
        out[i] = v;
    }
    out
}

fn p8_low(a: &P8, bits: usize) -> P8 {
    let mut out = *a;
    for (i, limb) in out.iter_mut().enumerate() {
        let lo = 64 * i;
        if lo >= bits {
            *limb = 0;
        } else if bits - lo < 64 {
            *limb &= (1u64 << (bits - lo)) - 1;
        }
    }
    out
}

#[inline(always)]
fn p8_slot(a: &P8, i: usize) -> u64 {
    (a[i / 32] >> (2 * (i % 32))) & 3
}

fn p8_deg(a: &P8) -> Option<usize> {
    (0..8)
        .rev()
        .find(|&l| a[l] != 0)
        .map(|l| (64 * l + 63 - a[l].leading_zeros() as usize) / 2)
}

fn p8_is_zero(a: &P8) -> bool {
    a.iter().all(|&v| v == 0)
}

fn fe_to_p8(a: Fe) -> P8 {
    [a.0[0], a.0[1], a.0[2], a.0[3], 0, 0, 0, 0]
}

/// `a·b` in `F_{3^k}` (`t^k = Σ taps`).
fn f3_mul(a: Fe, b: Fe, k: usize, taps: &[(usize, u64)]) -> Fe {
    let n = (4 * k).div_ceil(64).clamp(1, 8);
    let pa = fe_to_p8(a);
    let na = p8_neg(&pa, n);
    let mut acc = [0u64; 8];
    for j in 0..k {
        let bj = (b.0[j / 32] >> (2 * (j % 32))) & 3;
        if bj == 0 {
            continue;
        }
        let t = p8_shl(if bj == 1 { &pa } else { &na }, 2 * j, n);
        acc = p8_add(&acc, &t, n);
    }
    loop {
        let hi = p8_shr(&acc, 2 * k);
        if p8_is_zero(&hi) {
            break;
        }
        acc = p8_low(&acc, 2 * k);
        for &(j, rj) in taps {
            let t = p8_shl(&p8_scale(&hi, rj, n), 2 * j, n);
            acc = p8_add(&acc, &t, n);
        }
    }
    Fe([acc[0], acc[1], acc[2], acc[3]])
}

/// `a^{-1}` in `F_{3^k}` by the extended Euclidean algorithm on packed words.
fn f3_inv(a: Fe, k: usize, taps: &[(usize, u64)]) -> Option<Fe> {
    if a.is_zero() {
        return None;
    }
    let n = (2 * (k + 1)).div_ceil(64).clamp(1, 8);
    // m = t^k − Σ r_j t^j.
    let mut r0 = [0u64; 8];
    for &(j, rj) in taps {
        r0[j / 32] |= ((3 - rj) % 3) << (2 * (j % 32));
    }
    r0[k / 32] |= 1u64 << (2 * (k % 32));
    let mut r1 = fe_to_p8(a);
    let mut s0 = [0u64; 8];
    let mut s1 = [0u64; 8];
    s1[0] = 1;
    while let Some(d1) = p8_deg(&r1) {
        let lead = p8_slot(&r1, d1); // its own inverse in F_3
        while let Some(d0) = p8_deg(&r0) {
            if d0 < d1 {
                break;
            }
            let c = p8_slot(&r0, d0) * lead % 3;
            let shift = 2 * (d0 - d1);
            let negc = (3 - c) % 3;
            r0 = p8_add(&r0, &p8_shl(&p8_scale(&r1, negc, n), shift, n), n);
            s0 = p8_add(&s0, &p8_shl(&p8_scale(&s1, negc, n), shift, n), n);
        }
        std::mem::swap(&mut r0, &mut r1);
        std::mem::swap(&mut s0, &mut s1);
    }
    if p8_deg(&r0) != Some(0) {
        return None;
    }
    let c = p8_slot(&r0, 0);
    let out = p8_scale(&s0, c, n);
    Some(Fe([out[0], out[1], out[2], out[3]]))
}

fn trim(v: &mut Vec<u64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn divrem(a: &[u64], b: &[u64], sp: &SmallPrime) -> (Vec<u64>, Vec<u64>) {
    let mut r = a.to_vec();
    trim(&mut r);
    let db = b.len() - 1;
    if r.len() < b.len() {
        return (vec![], r);
    }
    let inv = sp.inv(b[db]);
    let mut q = vec![0u64; r.len() - db];
    for i in (db..r.len()).rev() {
        let c = sp.mul(r[i], inv);
        q[i - db] = c;
        if c != 0 {
            for j in 0..=db {
                r[i - db + j] = sp.sub(r[i - db + j], sp.mul(c, b[j]));
            }
        }
    }
    r.truncate(db);
    trim(&mut r);
    trim(&mut q);
    (q, r)
}

/// `x^{p^j} mod m` style irreducibility over `F_p` (Rabin) for the monic
/// `m(t) = t^k − r(t)`.
fn odd_is_irreducible(e: &OddExt) -> bool {
    let k = e.k;
    let p = e.sp.p;
    // Frobenius by repeated p-th powers of t in F_p[t]/(m).
    let pow_p = |a: Fe| -> Fe {
        let mut r = pack(&[1], e.w);
        let mut base = a;
        let mut n = p;
        while n > 0 {
            if n & 1 == 1 {
                r = e.mul(r, base);
            }
            base = e.mul(base, base);
            n >>= 1;
        }
        r
    };
    let t = pack(&[0, 1], e.w);
    let checks: Vec<u32> = prime_factors_u32(k).into_iter().map(|q| k / q).collect();
    let sp = e.sp;
    let mut rr = [0u64; MAX_K];
    unpack(e.r, k, e.w, &mut rr);
    let mut m: Vec<u64> = rr[..k as usize].iter().map(|&v| sp.neg(v)).collect();
    m.push(1);
    let mut h = t;
    for j in 1..=k {
        h = pow_p(h);
        if j == k {
            return h == t;
        }
        if checks.contains(&j) {
            let mut d = [0u64; MAX_K];
            unpack(h, k, e.w, &mut d);
            d[1] = sp.sub(d[1], 1);
            let mut dv = d[..k as usize].to_vec();
            trim(&mut dv);
            if dv.is_empty() {
                return false;
            }
            // gcd(m, d)
            let (mut a, mut b) = (m.clone(), dv);
            while !b.is_empty() {
                let (_, r) = divrem(&a, &b, &sp);
                a = b;
                b = r;
            }
            if a.len() != 1 {
                return false;
            }
        }
    }
    unreachable!()
}

/// A sparse irreducible modulus for `F_{p^k}`: the binomial `t^k − c` with
/// the smallest `c`, else a trinomial `t^k − (a t^j + b)` with the smallest
/// `(j, a, b)` (coefficients below 16), else a seeded random monic one.
/// Cached per `(p, k)`.
pub fn odd_modulus(p: u64, k: u32) -> Option<OddExt> {
    use std::collections::HashMap;
    use std::sync::{Mutex, OnceLock};
    static CACHE: OnceLock<Mutex<HashMap<(u64, u32), Option<OddExt>>>> = OnceLock::new();
    let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    if let Some(v) = cache.lock().expect("cache").get(&(p, k)) {
        return *v;
    }
    let found = search_odd_modulus(p, k);
    cache.lock().expect("cache").insert((p, k), found);
    found
}

fn search_odd_modulus(p: u64, k: u32) -> Option<OddExt> {
    let w = 64 - p.leading_zeros();
    if p < 3 || k < 2 || (k as usize) > MAX_K || k * w > 256 {
        return None;
    }
    let sp = SmallPrime::new(p);
    let make = |coeffs: &[u64]| OddExt {
        sp,
        k,
        w,
        r: pack(coeffs, w),
    };
    for c in 1..p.min(512) {
        let e = make(&[c]);
        if odd_is_irreducible(&e) {
            return Some(e);
        }
    }
    let small = p.min(16);
    for j in 1..k {
        for a in 1..small {
            for b in 1..small {
                let mut c = vec![0u64; j as usize + 1];
                c[0] = b;
                c[j as usize] = a;
                let e = make(&c);
                if odd_is_irreducible(&e) {
                    return Some(e);
                }
            }
        }
    }
    let mut state = 0x9e37_79b9_7f4a_7c15u64 ^ p ^ ((k as u64) << 32);
    for _ in 0..100_000 {
        let c: Vec<u64> = (0..k)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                state % p
            })
            .collect();
        let e = make(&c);
        if c[0] != 0 && odd_is_irreducible(&e) {
            return Some(e);
        }
    }
    None
}

/// [`binary_modulus`], cached per `k`.
pub fn binary_modulus_cached(k: u32) -> Fe {
    use std::collections::HashMap;
    use std::sync::{Mutex, OnceLock};
    static CACHE: OnceLock<Mutex<HashMap<u32, Fe>>> = OnceLock::new();
    let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    if let Some(v) = cache.lock().expect("cache").get(&k) {
        return *v;
    }
    let r = binary_modulus(k);
    cache.lock().expect("cache").insert(k, r);
    r
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::{RngCore, SeedableRng};

    fn rand_binary(k: u32, rng: &mut StdRng) -> Fe {
        let mut a = Fe::ZERO;
        for i in 0..4 {
            let lo = 64 * i as u32;
            if lo >= k {
                break;
            }
            let mut v = rng.next_u64();
            if k - lo < 64 {
                v &= (1u64 << (k - lo)) - 1;
            }
            a.0[i] = v;
        }
        a
    }

    #[test]
    fn hardware_and_software_carryless_products_agree() {
        let mut rng = StdRng::seed_from_u64(1);
        for _ in 0..10_000 {
            let (a, b) = (rng.next_u64(), rng.next_u64());
            assert_eq!(clmul64(a, b), clmul64_sw(a, b));
        }
    }

    #[test]
    fn binary_fields_are_fields() {
        let mut rng = StdRng::seed_from_u64(2);
        for k in [
            2u32, 3, 7, 8, 13, 63, 64, 65, 113, 127, 128, 163, 191, 233, 255, 256,
        ] {
            let r = binary_modulus(k);
            for _ in 0..40 {
                let (a, b, c) = (
                    rand_binary(k, &mut rng),
                    rand_binary(k, &mut rng),
                    rand_binary(k, &mut rng),
                );
                let ab = binary_mul(a, b, k, &r);
                assert_eq!(ab, binary_mul(b, a, k, &r));
                assert_eq!(
                    binary_mul(ab, c, k, &r),
                    binary_mul(a, binary_mul(b, c, k, &r), k, &r),
                    "k = {k}"
                );
                if !a.is_zero() {
                    let ai = binary_inv(a, k, &r).unwrap();
                    assert_eq!(binary_mul(a, ai, k, &r), Fe::ONE, "k = {k}");
                }
                assert_eq!(binary_pow2k(a, k, k, &r), a, "Frobenius order, k = {k}");
                let t = binary_trace(a, k, &r);
                assert!(t.is_zero() || t == Fe::ONE);
            }
        }
    }

    #[test]
    fn standard_binary_moduli() {
        // x^127 + x + 1; x^163 + x^7 + x^6 + x^3 + 1 (no trinomial);
        // x^233 + x^74 + 1 (the NIST B-233 / K-233 field polynomials).
        assert_eq!(binary_modulus(127), Fe::from_u64(0b11));
        assert_eq!(
            binary_modulus(163),
            Fe::from_u64((1 << 7) | (1 << 6) | (1 << 3) | 1)
        );
        assert_eq!(binary_modulus(233), Fe([1, 1 << 10, 0, 0]));
    }

    #[test]
    fn f3_slot_arithmetic_matches_the_table() {
        for x in 0..3u64 {
            for y in 0..3u64 {
                let a = pack(&[x, y, (x + y) % 3], 2);
                let b = pack(&[y, x, (2 * x + y) % 3], 2);
                let s = f3_add(a, b);
                let mut got = [0u64; 3];
                unpack(s, 3, 2, &mut got);
                assert_eq!(got, [(x + y) % 3, (x + y) % 3, (3 * x + 2 * y) % 3]);
                let n = f3_neg(a);
                let mut gn = [0u64; 3];
                unpack(n, 3, 2, &mut gn);
                assert_eq!(gn, [(3 - x) % 3, (3 - y) % 3, (3 - (x + y) % 3) % 3]);
            }
        }
    }

    /// The packed F_3 product and inverse agree with the generic code.
    #[test]
    fn packed_f3_agrees_with_the_generic_path() {
        let mut rng = StdRng::seed_from_u64(31);
        for k in [2u32, 5, 31, 32, 33, 40, 64, 101, 127, 128] {
            let e = odd_modulus(3, k).expect("modulus");
            let (taps, nt) = e.taps();
            // The generic path: the same field seen through p = 3 without
            // the packed shortcut (mul_slices).
            for _ in 0..20 {
                let c: Vec<u64> = (0..k).map(|_| rng.next_u64() % 3).collect();
                let d: Vec<u64> = (0..k).map(|_| rng.next_u64() % 3).collect();
                let (a, b) = (pack(&c, 2), pack(&d, 2));
                let mut z = [0u64; MAX_K];
                e.mul_slices(&c, &d, &mut z);
                let generic = pack(&z[..k as usize], 2);
                assert_eq!(f3_mul(a, b, k as usize, &taps[..nt]), generic, "k = {k}");
                if !a.is_zero() {
                    let ai = f3_inv(a, k as usize, &taps[..nt]).unwrap();
                    assert_eq!(e.mul(a, ai), Fe::ONE, "k = {k}");
                }
            }
        }
    }

    #[test]
    fn odd_extension_fields_are_fields() {
        let mut rng = StdRng::seed_from_u64(3);
        for (p, k) in [
            (3u64, 2u32),
            (3, 5),
            (3, 128),
            (5, 3),
            (7, 4),
            (101, 7),
            (65537, 4),
            (4294967291, 3),
            (18446744073709551557, 4),
        ] {
            let e = odd_modulus(p, k).expect("modulus");
            let rnd = |rng: &mut StdRng| {
                let c: Vec<u64> = (0..k).map(|_| rng.next_u64() % p).collect();
                pack(&c, e.w)
            };
            for _ in 0..20 {
                let (a, b, c) = (rnd(&mut rng), rnd(&mut rng), rnd(&mut rng));
                let ab = e.mul(a, b);
                assert!(e.is_canonical(ab));
                assert_eq!(ab, e.mul(b, a));
                assert_eq!(e.mul(ab, c), e.mul(a, e.mul(b, c)), "p {p} k {k}");
                assert_eq!(e.mul(a, e.add(b, c)), e.add(ab, e.mul(a, c)));
                assert_eq!(e.add(a, e.neg(a)), Fe::ZERO);
                if !a.is_zero() {
                    let ai = e.inv(a).unwrap();
                    assert_eq!(e.mul(a, ai), Fe::ONE, "p {p} k {k}");
                }
            }
        }
    }
}
