//! Rank-4 ECDLP Index-Calculus Experiment:
//! Extension-field (F_{p^2} and F_{p^3}) Frobenius-orbit index calculus —
//! cold and amortized multi-target (K = 1, 10, 100) accounting vs
//! Frobenius-accelerated RHO_pi and equal-memory Bernstein-Lange precomputed-table rho.
//!
//! Standalone example: does not modify `suite/src/cryptanalysis/mod.rs`.

use std::cell::Cell;
use std::collections::{BTreeMap, HashMap};
use std::env;
use std::fmt::Debug;
use std::fs::File;
use std::hash::Hash;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::time::Instant;

const SEEDS_ROOT_HEX: &str =
    "7a4e91c30d58b2f6e139a84c27f05b6d9e1c4a82f30b65d7c891e2a4b03f5d18";

// ============================================================================
// 1. Minimal FIPS 180-4 SHA-256 and SplitMix64 PRNG
// ============================================================================

const SHA256_K: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
];

fn sha256(data: &[u8]) -> [u8; 32] {
    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
        0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19,
    ];
    let bit_len = (data.len() as u64) * 8;
    let mut msg = data.to_vec();
    msg.push(0x80);
    while (msg.len() % 64) != 56 {
        msg.push(0);
    }
    msg.extend_from_slice(&bit_len.to_be_bytes());

    for chunk in msg.chunks_exact(64) {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes([
                chunk[4 * i],
                chunk[4 * i + 1],
                chunk[4 * i + 2],
                chunk[4 * i + 3],
            ]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut hh] = h;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let t1 = hh
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(SHA256_K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let t2 = s0.wrapping_add(maj);
            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = b;
            b = a;
            a = t1.wrapping_add(t2);
        }
        h[0] = h[0].wrapping_add(a);
        h[1] = h[1].wrapping_add(b);
        h[2] = h[2].wrapping_add(c);
        h[3] = h[3].wrapping_add(d);
        h[4] = h[4].wrapping_add(e);
        h[5] = h[5].wrapping_add(f);
        h[6] = h[6].wrapping_add(g);
        h[7] = h[7].wrapping_add(hh);
    }
    let mut out = [0u8; 32];
    for (i, word) in h.iter().enumerate() {
        out[4 * i..4 * i + 4].copy_from_slice(&word.to_be_bytes());
    }
    out
}

fn hex_encode(bytes: &[u8]) -> String {
    let mut s = String::with_capacity(bytes.len() * 2);
    for &b in bytes {
        s.push_str(&format!("{:02x}", b));
    }
    s
}

fn hex_decode_32(hex: &str) -> [u8; 32] {
    let mut out = [0u8; 32];
    let bytes = hex.as_bytes();
    assert_eq!(bytes.len(), 64);
    for i in 0..32 {
        let hi = (bytes[2 * i] as char).to_digit(16).unwrap() as u8;
        let lo = (bytes[2 * i + 1] as char).to_digit(16).unwrap() as u8;
        out[i] = (hi << 4) | lo;
    }
    out
}

#[derive(Clone, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn from_stream(stream_name: &str) -> Self {
        let root = hex_decode_32(SEEDS_ROOT_HEX);
        let mut buf = Vec::with_capacity(stream_name.len() + 32);
        buf.extend_from_slice(stream_name.as_bytes());
        buf.extend_from_slice(&root);
        let digest = sha256(&buf);
        let seed = u64::from_le_bytes(digest[0..8].try_into().unwrap());
        Self { state: seed }
    }

    fn from_seed(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    /// Lemire rejection sampling in `[0, bound)`.
    fn next_bound(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let mut x = self.next_u64();
        let mut m = (x as u128) * (bound as u128);
        let mut l = m as u64;
        if l < bound {
            let t = bound.wrapping_neg() % bound;
            while l < t {
                x = self.next_u64();
                m = (x as u128) * (bound as u128);
                l = m as u64;
            }
        }
        (m >> 64) as u64
    }
}

#[inline]
fn splitmix_hash_u64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

// ============================================================================
// 2. Exact Base-Field F_p Arithmetic with Operation Counters
// ============================================================================

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct FpCounters {
    mul: u64,
    sqr: u64,
    add: u64,
    inv: u64,
    legendre_calls: u64,
    sqrt_calls: u64,
}

impl FpCounters {
    fn total_ops(&self) -> u64 {
        self.mul + self.sqr + self.add + self.inv
    }

    fn sub_from(&self, earlier: FpCounters) -> FpCounters {
        FpCounters {
            mul: self.mul - earlier.mul,
            sqr: self.sqr - earlier.sqr,
            add: self.add - earlier.add,
            inv: self.inv - earlier.inv,
            legendre_calls: self.legendre_calls - earlier.legendre_calls,
            sqrt_calls: self.sqrt_calls - earlier.sqrt_calls,
        }
    }
}

/// Uncounted modular arithmetic helpers (for F_ell LA and setup primality tests).
#[inline]
fn mod_mul_raw(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

fn mod_pow_raw(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul_raw(res, base, m);
        }
        base = mod_mul_raw(base, base, m);
        exp >>= 1;
    }
    res
}

fn mod_inv_raw(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, a as i128);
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

fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n % p == 0 {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    'witness: for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mod_mul_raw(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn largest_prime_factor(mut n: u64) -> u64 {
    let mut max_p = 1u64;
    while n % 2 == 0 {
        max_p = 2;
        n /= 2;
    }
    let mut d = 3u64;
    while (d as u128) * (d as u128) <= n as u128 {
        while n % d == 0 {
            max_p = d;
            n /= d;
        }
        d += 2;
    }
    if n > 1 {
        max_p = n;
    }
    max_p
}

struct CountedFp {
    p: u64,
    qnr: u64,
    counters: Cell<FpCounters>,
}

impl CountedFp {
    fn new(p: u64) -> Self {
        assert!(p > 2 && is_prime_u64(p), "p must be an odd prime");
        let mut qnr = 2u64;
        while mod_pow_raw(qnr, (p - 1) / 2, p) != p - 1 {
            qnr += 1;
        }
        Self {
            p,
            qnr,
            counters: Cell::new(FpCounters::default()),
        }
    }

    #[inline]
    fn snapshot(&self) -> FpCounters {
        self.counters.get()
    }

    #[inline]
    fn reset_counters(&self) {
        self.counters.set(FpCounters::default());
    }

    #[inline]
    fn bump<F: FnOnce(&mut FpCounters)>(&self, f: F) {
        let mut c = self.counters.get();
        f(&mut c);
        self.counters.set(c);
    }

    #[inline]
    fn add(&self, a: u64, b: u64) -> u64 {
        self.bump(|c| c.add += 1);
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    fn sub(&self, a: u64, b: u64) -> u64 {
        self.bump(|c| c.add += 1);
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    fn neg(&self, a: u64) -> u64 {
        self.bump(|c| c.add += 1);
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    fn mul(&self, a: u64, b: u64) -> u64 {
        self.bump(|c| c.mul += 1);
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    #[inline]
    fn sqr(&self, a: u64) -> u64 {
        self.bump(|c| c.sqr += 1);
        ((a as u128 * a as u128) % self.p as u128) as u64
    }

    #[inline]
    fn inv(&self, a: u64) -> Option<u64> {
        self.bump(|c| c.inv += 1);
        mod_inv_raw(a, self.p)
    }

    fn pow(&self, mut base: u64, mut exp: u64) -> u64 {
        let mut res = 1u64;
        while exp > 0 {
            if (exp & 1) == 1 {
                res = self.mul(res, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base);
            }
        }
        res
    }

    /// Legendre symbol via Euler criterion; charges all internal M/S and increments `legendre_calls`.
    fn legendre(&self, a: u64) -> i8 {
        self.bump(|c| c.legendre_calls += 1);
        if a == 0 {
            return 0;
        }
        let r = self.pow(a, (self.p - 1) / 2);
        if r == 1 {
            1
        } else {
            -1
        }
    }

    /// Tonelli-Shanks square root in F_p; charges all internal M/S/A and increments `sqrt_calls`.
    fn sqrt(&self, n: u64) -> Option<u64> {
        self.bump(|c| c.sqrt_calls += 1);
        if n == 0 {
            return Some(0);
        }
        if self.legendre(n) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.pow(n, (self.p + 1) / 4));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q % 2 == 0 {
            q /= 2;
            s += 1;
        }
        let mut m = s;
        let mut c = self.pow(self.qnr, q);
        let mut t = self.pow(n, q);
        let mut r = self.pow(n, (q + 1) / 2);
        while t != 1 {
            let mut i = 1u32;
            let mut tmp = self.sqr(t);
            while tmp != 1 {
                tmp = self.sqr(tmp);
                i += 1;
                if i >= m {
                    return None;
                }
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b);
            }
            m = i;
            c = self.sqr(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }
}

// ============================================================================
// 3. Extension Fields F_{p^2} and F_{p^3} over CountedFp
// ============================================================================

trait ExtField {
    type Elem: Copy + Eq + Ord + Hash + Debug;

    fn ext_deg(&self) -> usize;
    fn fp(&self) -> &CountedFp;
    fn zero(&self) -> Self::Elem;
    fn one(&self) -> Self::Elem;
    fn from_fp(&self, c: u64) -> Self::Elem;
    fn is_zero(&self, a: Self::Elem) -> bool;
    fn add(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem;
    fn sub(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem;
    fn neg(&self, a: Self::Elem) -> Self::Elem;
    fn mul(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem;
    fn sqr(&self, a: Self::Elem) -> Self::Elem;
    fn inv(&self, a: Self::Elem) -> Option<Self::Elem>;
    fn frob(&self, a: Self::Elem) -> Self::Elem;
    fn sqrt(&self, a: Self::Elem) -> Option<Self::Elem>;
    fn is_in_base_field(&self, a: Self::Elem) -> bool;
    fn hash_elem(&self, a: Self::Elem) -> u64;
    fn sample_candidate_x(&self, rng: &mut SplitMix64) -> Self::Elem;
}

/// F_{p^2} = F_p[u] / (u^2 - eta), eta quadratic non-residue in F_p.
struct Fp2 {
    fp: CountedFp,
    eta: u64,
    eta_inv: u64,
    inv2: u64,
}

impl Fp2 {
    fn new(p: u64) -> Self {
        let fp = CountedFp::new(p);
        let eta = fp.qnr;
        let eta_inv = mod_inv_raw(eta, p).unwrap();
        let inv2 = mod_inv_raw(2, p).unwrap();
        Self {
            fp,
            eta,
            eta_inv,
            inv2,
        }
    }
}

impl ExtField for Fp2 {
    type Elem = [u64; 2];

    fn ext_deg(&self) -> usize {
        2
    }

    fn fp(&self) -> &CountedFp {
        &self.fp
    }

    fn zero(&self) -> [u64; 2] {
        [0, 0]
    }

    fn one(&self) -> [u64; 2] {
        [1, 0]
    }

    fn from_fp(&self, c: u64) -> [u64; 2] {
        [c % self.fp.p, 0]
    }

    fn is_zero(&self, a: [u64; 2]) -> bool {
        a[0] == 0 && a[1] == 0
    }

    fn add(&self, a: [u64; 2], b: [u64; 2]) -> [u64; 2] {
        [self.fp.add(a[0], b[0]), self.fp.add(a[1], b[1])]
    }

    fn sub(&self, a: [u64; 2], b: [u64; 2]) -> [u64; 2] {
        [self.fp.sub(a[0], b[0]), self.fp.sub(a[1], b[1])]
    }

    fn neg(&self, a: [u64; 2]) -> [u64; 2] {
        [self.fp.neg(a[0]), self.fp.neg(a[1])]
    }

    fn mul(&self, a: [u64; 2], b: [u64; 2]) -> [u64; 2] {
        // Karatsuba: 3 M + 1 mul-by-eta + 4 A
        let v0 = self.fp.mul(a[0], b[0]);
        let v1 = self.fp.mul(a[1], b[1]);
        let s0 = self.fp.add(a[0], a[1]);
        let s1 = self.fp.add(b[0], b[1]);
        let p = self.fp.mul(s0, s1);
        let eta_v1 = self.fp.mul(self.eta, v1);
        let c0 = self.fp.add(v0, eta_v1);
        let t = self.fp.sub(p, v0);
        let c1 = self.fp.sub(t, v1);
        [c0, c1]
    }

    fn sqr(&self, a: [u64; 2]) -> [u64; 2] {
        let a0_sq = self.fp.sqr(a[0]);
        let a1_sq = self.fp.sqr(a[1]);
        let eta_a1_sq = self.fp.mul(self.eta, a1_sq);
        let c0 = self.fp.add(a0_sq, eta_a1_sq);
        let ab = self.fp.mul(a[0], a[1]);
        let c1 = self.fp.add(ab, ab);
        [c0, c1]
    }

    fn inv(&self, a: [u64; 2]) -> Option<[u64; 2]> {
        if self.is_zero(a) {
            return None;
        }
        let a0_sq = self.fp.sqr(a[0]);
        let a1_sq = self.fp.sqr(a[1]);
        let eta_a1_sq = self.fp.mul(self.eta, a1_sq);
        let denom = self.fp.sub(a0_sq, eta_a1_sq);
        let d_inv = self.fp.inv(denom)?;
        let c0 = self.fp.mul(a[0], d_inv);
        let neg_a1 = self.fp.neg(a[1]);
        let c1 = self.fp.mul(neg_a1, d_inv);
        Some([c0, c1])
    }

    /// Frobenius: (a0 + a1 u)^p = a0 - a1 u (1 base A).
    fn frob(&self, a: [u64; 2]) -> [u64; 2] {
        [a[0], self.fp.neg(a[1])]
    }

    fn sqrt(&self, a: [u64; 2]) -> Option<[u64; 2]> {
        if a[1] == 0 {
            if let Some(r) = self.fp.sqrt(a[0]) {
                return Some([r, 0]);
            }
            let scaled = self.fp.mul(a[0], self.eta_inv);
            let r = self.fp.sqrt(scaled)?;
            return Some([0, r]);
        }
        let a0_sq = self.fp.sqr(a[0]);
        let a1_sq = self.fp.sqr(a[1]);
        let eta_a1_sq = self.fp.mul(self.eta, a1_sq);
        let norm = self.fp.sub(a0_sq, eta_a1_sq);
        let delta = self.fp.sqrt(norm)?;
        let t1 = self.fp.mul(self.fp.add(a[0], delta), self.inv2);
        let x0 = match self.fp.sqrt(t1) {
            Some(r) => r,
            None => {
                let t2 = self.fp.mul(self.fp.sub(a[0], delta), self.inv2);
                self.fp.sqrt(t2)?
            }
        };
        let two_x0 = self.fp.add(x0, x0);
        let inv_two_x0 = self.fp.inv(two_x0)?;
        let x1 = self.fp.mul(a[1], inv_two_x0);
        Some([x0, x1])
    }

    fn is_in_base_field(&self, a: [u64; 2]) -> bool {
        a[1] == 0
    }

    fn hash_elem(&self, a: [u64; 2]) -> u64 {
        splitmix_hash_u64(a[0] ^ splitmix_hash_u64(a[1].wrapping_add(0x9e3779b97f4a7c15)))
    }

    /// For E/F_p over F_{p^2}, trace-zero points satisfy x in F_p, y in u*F_p.
    fn sample_candidate_x(&self, rng: &mut SplitMix64) -> [u64; 2] {
        [rng.next_bound(self.fp.p), 0]
    }
}

/// F_{p^3} = F_p[w] / (w^3 - xi), p == 1 (mod 3), xi cubic non-residue in F_p.
struct Fp3 {
    fp: CountedFp,
    xi: u64,
    omega: u64,    // xi^((p-1)/3), primitive cube root of unity in F_p
    omega_sq: u64, // omega^2
    q_minus_1_odd: u128,
    q_minus_1_s: u32,
}

impl Fp3 {
    fn new(p: u64) -> Self {
        assert!(p % 3 == 1, "Fp3 tower requires p == 1 (mod 3)");
        let fp = CountedFp::new(p);
        let mut xi = 2u64;
        let omega = loop {
            let w = mod_pow_raw(xi, (p - 1) / 3, p);
            if w != 1 {
                break w;
            }
            xi += 1;
        };
        let omega_sq = mod_mul_raw(omega, omega, p);
        let p128 = p as u128;
        let mut q_odd = p128 * p128 * p128 - 1;
        let mut s = 0u32;
        while q_odd % 2 == 0 {
            q_odd /= 2;
            s += 1;
        }
        Self {
            fp,
            xi,
            omega,
            omega_sq,
            q_minus_1_odd: q_odd,
            q_minus_1_s: s,
        }
    }

    fn pow_u128(&self, mut base: [u64; 3], mut exp: u128) -> [u64; 3] {
        let mut res = self.one();
        while exp > 0 {
            if (exp & 1) == 1 {
                res = self.mul(res, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base);
            }
        }
        res
    }

    fn norm(&self, a: [u64; 3]) -> u64 {
        let fa = self.frob(a);
        let f2a = self.frob(fa);
        let p1 = self.mul(a, fa);
        let p2 = self.mul(p1, f2a);
        debug_assert_eq!(p2[1], 0);
        debug_assert_eq!(p2[2], 0);
        p2[0]
    }
}

impl ExtField for Fp3 {
    type Elem = [u64; 3];

    fn ext_deg(&self) -> usize {
        3
    }

    fn fp(&self) -> &CountedFp {
        &self.fp
    }

    fn zero(&self) -> [u64; 3] {
        [0, 0, 0]
    }

    fn one(&self) -> [u64; 3] {
        [1, 0, 0]
    }

    fn from_fp(&self, c: u64) -> [u64; 3] {
        [c % self.fp.p, 0, 0]
    }

    fn is_zero(&self, a: [u64; 3]) -> bool {
        a[0] == 0 && a[1] == 0 && a[2] == 0
    }

    fn add(&self, a: [u64; 3], b: [u64; 3]) -> [u64; 3] {
        [
            self.fp.add(a[0], b[0]),
            self.fp.add(a[1], b[1]),
            self.fp.add(a[2], b[2]),
        ]
    }

    fn sub(&self, a: [u64; 3], b: [u64; 3]) -> [u64; 3] {
        [
            self.fp.sub(a[0], b[0]),
            self.fp.sub(a[1], b[1]),
            self.fp.sub(a[2], b[2]),
        ]
    }

    fn neg(&self, a: [u64; 3]) -> [u64; 3] {
        [self.fp.neg(a[0]), self.fp.neg(a[1]), self.fp.neg(a[2])]
    }

    /// Karatsuba in F_p[w]/(w^3 - xi): 6 M + 2 mul-by-xi + 15 A.
    fn mul(&self, a: [u64; 3], b: [u64; 3]) -> [u64; 3] {
        let v0 = self.fp.mul(a[0], b[0]);
        let v1 = self.fp.mul(a[1], b[1]);
        let v2 = self.fp.mul(a[2], b[2]);

        let a12 = self.fp.add(a[1], a[2]);
        let b12 = self.fp.add(b[1], b[2]);
        let p12 = self.fp.mul(a12, b12);
        let t0 = self.fp.sub(self.fp.sub(p12, v1), v2);
        let c0 = self.fp.add(v0, self.fp.mul(self.xi, t0));

        let a01 = self.fp.add(a[0], a[1]);
        let b01 = self.fp.add(b[0], b[1]);
        let p01 = self.fp.mul(a01, b01);
        let t1 = self.fp.sub(self.fp.sub(p01, v0), v1);
        let c1 = self.fp.add(t1, self.fp.mul(self.xi, v2));

        let a02 = self.fp.add(a[0], a[2]);
        let b02 = self.fp.add(b[0], b[2]);
        let p02 = self.fp.mul(a02, b02);
        let t2 = self.fp.sub(self.fp.sub(p02, v0), v2);
        let c2 = self.fp.add(t2, v1);

        [c0, c1, c2]
    }

    fn sqr(&self, a: [u64; 3]) -> [u64; 3] {
        let s0 = self.fp.sqr(a[0]);
        let s1 = self.fp.sqr(a[1]);
        let s2 = self.fp.sqr(a[2]);
        let a01 = self.fp.mul(a[0], a[1]);
        let a02 = self.fp.mul(a[0], a[2]);
        let a12 = self.fp.mul(a[1], a[2]);
        let two_a12 = self.fp.add(a12, a12);
        let two_a01 = self.fp.add(a01, a01);
        let two_a02 = self.fp.add(a02, a02);
        let c0 = self.fp.add(s0, self.fp.mul(self.xi, two_a12));
        let c1 = self.fp.add(two_a01, self.fp.mul(self.xi, s2));
        let c2 = self.fp.add(two_a02, s1);
        [c0, c1, c2]
    }

    /// Inversion via Frobenius adjugate: a^{-1} = (pi(a) * pi^2(a)) / N(a) (1 base I).
    fn inv(&self, a: [u64; 3]) -> Option<[u64; 3]> {
        if self.is_zero(a) {
            return None;
        }
        let fa = self.frob(a);
        let f2a = self.frob(fa);
        let adj = self.mul(fa, f2a);
        // N(a) = a0*adj0 + xi*(a1*adj2 + a2*adj1)
        let t0 = self.fp.mul(a[0], adj[0]);
        let t1 = self.fp.mul(a[1], adj[2]);
        let t2 = self.fp.mul(a[2], adj[1]);
        let t12 = self.fp.add(t1, t2);
        let norm = self.fp.add(t0, self.fp.mul(self.xi, t12));
        let n_inv = self.fp.inv(norm)?;
        Some([
            self.fp.mul(adj[0], n_inv),
            self.fp.mul(adj[1], n_inv),
            self.fp.mul(adj[2], n_inv),
        ])
    }

    /// Frobenius: (a0 + a1 w + a2 w^2)^p = a0 + (omega*a1) w + (omega^2*a2) w^2 (2 base M).
    fn frob(&self, a: [u64; 3]) -> [u64; 3] {
        [
            a[0],
            self.fp.mul(self.omega, a[1]),
            self.fp.mul(self.omega_sq, a[2]),
        ]
    }

    /// Square root in F_{p^3}: norm Legendre test + Tonelli-Shanks using z = [qnr, 0, 0].
    fn sqrt(&self, a: [u64; 3]) -> Option<[u64; 3]> {
        if self.is_zero(a) {
            return Some(self.zero());
        }
        let n = self.norm(a);
        if self.fp.legendre(n) != 1 {
            return None;
        }
        let mut m = self.q_minus_1_s;
        let z = [self.fp.qnr, 0, 0];
        let mut c = self.pow_u128(z, self.q_minus_1_odd);
        let mut t = self.pow_u128(a, self.q_minus_1_odd);
        let mut r = self.pow_u128(a, (self.q_minus_1_odd + 1) / 2);
        let one = self.one();
        while t != one {
            let mut i = 1u32;
            let mut tmp = self.sqr(t);
            while tmp != one {
                tmp = self.sqr(tmp);
                i += 1;
                if i >= m {
                    return None;
                }
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b);
            }
            m = i;
            c = self.sqr(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }

    fn is_in_base_field(&self, a: [u64; 3]) -> bool {
        a[1] == 0 && a[2] == 0
    }

    fn hash_elem(&self, a: [u64; 3]) -> u64 {
        let h0 = splitmix_hash_u64(a[0]);
        let h1 = splitmix_hash_u64(a[1].wrapping_add(0x9e3779b97f4a7c15));
        let h2 = splitmix_hash_u64(a[2].wrapping_add(0xbf58476d1ce4e5b9));
        splitmix_hash_u64(h0 ^ h1.rotate_left(21) ^ h2.rotate_left(42))
    }

    fn sample_candidate_x(&self, rng: &mut SplitMix64) -> [u64; 3] {
        let p = self.fp.p;
        loop {
            let x = [rng.next_bound(p), rng.next_bound(p), rng.next_bound(p)];
            if x[1] != 0 || x[2] != 0 {
                return x;
            }
        }
    }
}

// ============================================================================
// 4. Short Weierstrass Curve E/F_p over ExtField & Frobenius Orbit Folding
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum Point<E> {
    Inf,
    Affine(E, E),
}

struct Curve<'a, F: ExtField> {
    field: &'a F,
    a: F::Elem,
    b: F::Elem,
    ell: u64,
    t_pi: u64,          // Frobenius eigenvalue on G: pi(P) = [t_pi]P
    tz_cofactor: u64,   // Cofactor within trace-zero subgroup T_k
    gen: Point<F::Elem>,
}

impl<'a, F: ExtField> Curve<'a, F> {
    #[cfg_attr(not(test), allow(dead_code))]
    fn is_on_curve(&self, p: Point<F::Elem>) -> bool {
        match p {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = self.field.sqr(y);
                let x2 = self.field.sqr(x);
                let x3 = self.field.mul(x2, x);
                let ax = self.field.mul(self.a, x);
                let rhs = self.field.add(self.field.add(x3, ax), self.b);
                lhs == rhs
            }
        }
    }

    fn neg(&self, p: Point<F::Elem>) -> Point<F::Elem> {
        match p {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, self.field.neg(y)),
        }
    }

    fn frob(&self, p: Point<F::Elem>) -> Point<F::Elem> {
        match p {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(self.field.frob(x), self.field.frob(y)),
        }
    }

    fn double(&self, p: Point<F::Elem>) -> Point<F::Elem> {
        let Point::Affine(x, y) = p else {
            return Point::Inf;
        };
        if self.field.is_zero(y) {
            return Point::Inf;
        }
        let x2 = self.field.sqr(x);
        let two_x2 = self.field.add(x2, x2);
        let three_x2 = self.field.add(two_x2, x2);
        let num = self.field.add(three_x2, self.a);
        let den = self.field.add(y, y);
        let Some(den_inv) = self.field.inv(den) else {
            return Point::Inf;
        };
        let lam = self.field.mul(num, den_inv);
        let lam2 = self.field.sqr(lam);
        let two_x = self.field.add(x, x);
        let x3 = self.field.sub(lam2, two_x);
        let dx = self.field.sub(x, x3);
        let y3 = self.field.sub(self.field.mul(lam, dx), y);
        Point::Affine(x3, y3)
    }

    fn add(&self, p: Point<F::Elem>, q: Point<F::Elem>) -> Point<F::Elem> {
        match (p, q) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double(p);
                    }
                    return Point::Inf;
                }
                let dy = self.field.sub(y2, y1);
                let dx = self.field.sub(x2, x1);
                let Some(dx_inv) = self.field.inv(dx) else {
                    return Point::Inf;
                };
                let lam = self.field.mul(dy, dx_inv);
                let lam2 = self.field.sqr(lam);
                let x3 = self.field.sub(self.field.sub(lam2, x1), x2);
                let y3 = self.field.sub(self.field.mul(lam, self.field.sub(x1, x3)), y1);
                Point::Affine(x3, y3)
            }
        }
    }

    fn sub(&self, p: Point<F::Elem>, q: Point<F::Elem>) -> Point<F::Elem> {
        self.add(p, self.neg(q))
    }

    fn scalar_mul(&self, mut k: u64, mut base: Point<F::Elem>) -> Point<F::Elem> {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base);
            }
        }
        acc
    }

    /// Frobenius-orbit size |<pi, -1>| on G: 2 on F_{p^2} trace-zero, 6 on F_{p^3} trace-zero.
    fn frob_orbit_group_order(&self) -> u64 {
        if self.field.ext_deg() == 2 {
            2
        } else {
            6
        }
    }

    /// Scalar multiplier corresponding to s * pi^r (mod ell).
    fn orbit_scalar(&self, sign_neg: bool, frob_pow: usize) -> u64 {
        let mut c = 1u64;
        for _ in 0..frob_pow {
            c = mod_mul_raw(c, self.t_pi, self.ell);
        }
        if sign_neg {
            if c == 0 { 0 } else { self.ell - c }
        } else {
            c
        }
    }

    /// Canonicalize P under <-1> (use_frob=false) or <pi, -1> (use_frob=true).
    /// Returns (P_canon, scalar_m) such that P_canon = [scalar_m] P in G.
    fn canon_orbit(&self, p: Point<F::Elem>, use_frob: bool) -> (Point<F::Elem>, u64) {
        if matches!(p, Point::Inf) {
            return (Point::Inf, 1);
        }
        if !use_frob {
            let np = self.neg(p);
            if p <= np {
                (p, 1)
            } else {
                (np, self.ell - 1)
            }
        } else {
            let k = self.field.ext_deg();
            let mut cur = p;
            let mut best = p;
            let mut best_neg = false;
            let mut best_r = 0usize;
            for r in 0..k {
                if r > 0 {
                    cur = self.frob(cur);
                }
                if cur < best {
                    best = cur;
                    best_neg = false;
                    best_r = r;
                }
                let ncur = self.neg(cur);
                if ncur < best {
                    best = ncur;
                    best_neg = true;
                    best_r = r;
                }
            }
            (best, self.orbit_scalar(best_neg, best_r))
        }
    }

    fn hash_point(&self, p: Point<F::Elem>) -> u64 {
        match p {
            Point::Inf => 0x517cc1b727220a95,
            Point::Affine(x, y) => {
                let hx = self.field.hash_elem(x);
                let hy = self.field.hash_elem(y);
                splitmix_hash_u64(hx ^ hy.rotate_left(31))
            }
        }
    }

    /// Sample a random point in G via x-coordinate lifting + trace-zero projection + cofactor mul.
    /// Does NOT know discrete logs; every Legendre, sqrt, and rejected candidate is charged.
    fn sample_subgroup_point(&self, rng: &mut SplitMix64) -> Point<F::Elem> {
        loop {
            let x = self.field.sample_candidate_x(rng);
            let x2 = self.field.sqr(x);
            let x3 = self.field.mul(x2, x);
            let ax = self.field.mul(self.a, x);
            let rhs = self.field.add(self.field.add(x3, ax), self.b);
            let Some(y) = self.field.sqrt(rhs) else {
                continue;
            };
            let raw = Point::Affine(x, y);
            // Project to trace-zero subgroup T_k (kills W_fix = E(F_p)):
            let tz = if self.field.ext_deg() == 2 {
                // For F_{p^2}, if y is in F_p, raw is in W_fix = E(F_p) -> reject!
                if self.field.is_in_base_field(y) {
                    continue;
                }
                raw
            } else {
                // For F_{p^3}, pi(P) - P is always in ker(1 + pi + pi^2) = T_3
                let fp = self.frob(raw);
                self.sub(fp, raw)
            };
            if matches!(tz, Point::Inf) {
                continue;
            }
            let proj = self.scalar_mul(self.tz_cofactor, tz);
            if !matches!(proj, Point::Inf) {
                return proj;
            }
        }
    }
}

// ============================================================================
// 5. Curve Discovery for F_{p^2} and F_{p^3} Rungs
// ============================================================================

#[derive(Clone, Debug)]
struct CurveSpec {
    rung: String,
    ext_deg: usize,
    ell_bits: u32,
    curve_idx: usize,
    p: u64,
    a: u64,
    b: u64,
    #[cfg_attr(not(test), allow(dead_code))]
    e_fp_order: u64,
    ell: u64,
    tz_cofactor: u64,
    t_pi: u64,
}

fn jacobi_symbol(mut a: u64, mut n: u64) -> i64 {
    a %= n;
    let mut result = 1i64;
    while a != 0 {
        while a % 2 == 0 {
            a /= 2;
            let r = n % 8;
            if r == 3 || r == 5 {
                result = -result;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if a % 4 == 3 && n % 4 == 3 {
            result = -result;
        }
        a %= n;
    }
    if n == 1 { result } else { 0 }
}

fn count_e_fp(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = 0;
    for x in 0..p {
        let x2 = mod_mul_raw(x, x, p);
        let x3 = mod_mul_raw(x2, x, p);
        let ax = mod_mul_raw(a, x, p);
        let rhs = (x3 + ax + b) % p;
        if rhs != 0 {
            sum += jacobi_symbol(rhs, p);
        }
    }
    ((p as i64) + 1 + sum) as u64
}

fn is_valid_weierstrass_non_special(p: u64, a: u64, b: u64) -> bool {
    if a == 0 || b == 0 {
        return false; // excludes j = 0 and j = 1728
    }
    let a3 = mod_mul_raw(mod_mul_raw(a, a, p), a, p);
    let b2 = mod_mul_raw(b, b, p);
    let disc = (mod_mul_raw(4, a3, p) + mod_mul_raw(27, b2, p)) % p;
    disc != 0
}

/// Find primitive cube root of unity mod ell (ell == 1 mod 3).
fn cube_root_of_unity_mod(ell: u64) -> u64 {
    assert_eq!(ell % 3, 1);
    for g in 2..ell {
        let w = mod_pow_raw(g, (ell - 1) / 3, ell);
        if w != 1 {
            return w;
        }
    }
    unreachable!("primitive cube root of unity must exist")
}

fn discover_fp2_curves(rung: &str, ell_bits: u32, count: usize, rng: &mut SplitMix64) -> Vec<CurveSpec> {
    let lo = 1u64 << (ell_bits - 1);
    let hi = 1u64 << ell_bits;
    let mut found = Vec::new();
    let mut used_p = Vec::new();

    // Search primes p near [lo, hi * 2]
    let mut p_cand = lo | 1;
    while found.len() < count {
        while !is_prime_u64(p_cand) || used_p.contains(&p_cand) {
            p_cand += 2;
        }
        let mut matched = false;
        for _ in 0..40 {
            let a = 1 + rng.next_bound(p_cand - 1);
            let b = 1 + rng.next_bound(p_cand - 1);
            if !is_valid_weierstrass_non_special(p_cand, a, b) {
                continue;
            }
            let e_fp = count_e_fp(p_cand, a, b);
            let t = (p_cand as i64) + 1 - (e_fp as i64);
            let tz_order = ((p_cand as i64) + 1 + t) as u64; // #E'(F_p)
            let ell = largest_prime_factor(tz_order);
            if ell >= lo && ell < hi && ell > 3 && ell != p_cand && t != 0 && gcd_u64(ell, e_fp) == 1 && (tz_order / ell) <= 8 {
                let idx = found.len();
                found.push(CurveSpec {
                    rung: rung.to_string(),
                    ext_deg: 2,
                    ell_bits,
                    curve_idx: idx,
                    p: p_cand,
                    a,
                    b,
                    e_fp_order: e_fp,
                    ell,
                    tz_cofactor: tz_order / ell,
                    t_pi: ell - 1, // pi = -1 on trace-zero subgroup T_2
                });
                used_p.push(p_cand);
                matched = true;
                break;
            }
        }
        p_cand += if matched { (lo / 7).max(6) & !1 } else { 2 };
    }
    found
}

fn discover_fp3_curves(rung: &str, ell_bits: u32, count: usize, rng: &mut SplitMix64) -> Vec<CurveSpec> {
    let lo = (1u64 << (ell_bits - 1)).max(660); // ensures (ell - 1) / 6 >= 110 > K_max = 100
    let hi = 1u64 << ell_bits;
    let p_start = ((lo as f64).sqrt() as u64).max(13);
    let mut p_cand = p_start + (3 - (p_start % 3)) % 3 + 1; // p == 1 mod 3
    if p_cand % 2 == 0 {
        p_cand += 3;
    }
    let mut found = Vec::new();
    let mut used_p = Vec::new();

    while found.len() < count {
        while !is_prime_u64(p_cand) || p_cand % 3 != 1 || used_p.contains(&p_cand) {
            p_cand += 6;
        }
        let mut matched = false;
        for _ in 0..80 {
            let a = 1 + rng.next_bound(p_cand - 1);
            let b = 1 + rng.next_bound(p_cand - 1);
            if !is_valid_weierstrass_non_special(p_cand, a, b) {
                continue;
            }
            let e_fp = count_e_fp(p_cand, a, b);
            let t = (p_cand as i128) + 1 - (e_fp as i128);
            let p128 = p_cand as i128;
            // N_3 = p^2 - p + 1 + t*(p + 1) + t^2
            let tz_order_128 = p128 * p128 - p128 + 1 + t * (p128 + 1) + t * t;
            assert!(tz_order_128 > 0);
            let tz_order = tz_order_128 as u64;
            let ell = largest_prime_factor(tz_order);
            if ell >= lo
                && ell < hi
                && ell > 3
                && ell % 3 == 1
                && gcd_u64(ell, e_fp) == 1
                && (tz_order / ell) <= 12
            {
                let idx = found.len();
                found.push(CurveSpec {
                    rung: rung.to_string(),
                    ext_deg: 3,
                    ell_bits,
                    curve_idx: idx,
                    p: p_cand,
                    a,
                    b,
                    e_fp_order: e_fp,
                    ell,
                    tz_cofactor: tz_order / ell,
                    t_pi: 0, // resolved once generator is instantiated
                });
                used_p.push(p_cand);
                matched = true;
                break;
            }
        }
        p_cand += if matched { 6 } else { 6 };
    }
    found
}

fn build_curve<'a, F: ExtField>(field: &'a F, spec: &CurveSpec, rng: &mut SplitMix64) -> Curve<'a, F> {
    let mut curve = Curve {
        field,
        a: field.from_fp(spec.a),
        b: field.from_fp(spec.b),
        ell: spec.ell,
        t_pi: spec.t_pi,
        tz_cofactor: spec.tz_cofactor,
        gen: Point::Inf,
    };
    let gen = curve.sample_subgroup_point(rng);
    assert!(matches!(curve.scalar_mul(spec.ell, gen), Point::Inf));
    curve.gen = gen;
    if field.ext_deg() == 3 {
        let w = cube_root_of_unity_mod(spec.ell);
        let w2 = mod_mul_raw(w, w, spec.ell);
        let fp = curve.frob(gen);
        if curve.scalar_mul(w, gen) == fp {
            curve.t_pi = w;
        } else if curve.scalar_mul(w2, gen) == fp {
            curve.t_pi = w2;
        } else {
            panic!("Frobenius eigenvalue not a primitive cube root of unity on G");
        }
    } else {
        assert_eq!(curve.scalar_mul(curve.t_pi, gen), curve.frob(gen));
    }
    field.fp().reset_counters();
    curve
}

// ============================================================================
// 6. Exact F_ell Linear Algebra & Pivot-Certificate Replay
// ============================================================================

/// Canonicalize a sparse relation row mod ell: combine duplicate columns, drop zeros,
/// divide by leading coefficient so the first entry is 1.
fn canonicalize_row(mut terms: Vec<(usize, u64)>, ell: u64) -> Option<Vec<(usize, u64)>> {
    terms.sort_unstable_by_key(|&(col, _)| col);
    let mut merged: Vec<(usize, u64)> = Vec::new();
    for (col, val) in terms {
        let v = val % ell;
        if v == 0 {
            continue;
        }
        if let Some(last) = merged.last_mut() {
            if last.0 == col {
                last.1 = (last.1 + v) % ell;
                if last.1 == 0 {
                    merged.pop();
                }
                continue;
            }
        }
        merged.push((col, v));
    }
    if merged.is_empty() {
        return None;
    }
    let inv_lead = mod_inv_raw(merged[0].1, ell)?;
    for (_, v) in &mut merged {
        *v = mod_mul_raw(*v, inv_lead, ell);
    }
    Some(merged)
}

/// Exact Gaussian elimination over F_ell for a 1D nullspace (rank == n_cols - 1).
/// Returns `(Option<logs_normalized_to_col0_eq_1>, rank, la_fl_ops)`.
fn solve_nullspace_mod_ell(
    rows: &[Vec<(usize, u64)>],
    n_cols: usize,
    ell: u64,
) -> (Option<Vec<u64>>, usize, u64) {
    let mut la_ops = 0u64;
    let mut mat: Vec<Vec<u64>> = Vec::with_capacity(rows.len());
    for r in rows {
        let mut dense = vec![0u64; n_cols];
        for &(c, v) in r {
            dense[c] = v % ell;
        }
        mat.push(dense);
    }

    let n_rows = mat.len();
    let mut pivot_row = 0usize;
    let mut pivot_cols = Vec::with_capacity(n_cols);

    for col in 0..n_cols {
        if pivot_row >= n_rows {
            break;
        }
        let mut found = None;
        for r in pivot_row..n_rows {
            if mat[r][col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(pr) = found else {
            continue;
        };
        mat.swap(pivot_row, pr);
        let inv = mod_inv_raw(mat[pivot_row][col], ell).unwrap();
        la_ops += 1;
        for c in col..n_cols {
            if mat[pivot_row][c] != 0 {
                mat[pivot_row][c] = mod_mul_raw(mat[pivot_row][c], inv, ell);
                la_ops += 1;
            }
        }
        for r in 0..n_rows {
            if r == pivot_row {
                continue;
            }
            let factor = mat[r][col];
            if factor == 0 {
                continue;
            }
            mat[r][col] = 0;
            for c in (col + 1)..n_cols {
                let pv = mat[pivot_row][c];
                if pv != 0 {
                    let prod = mod_mul_raw(factor, pv, ell);
                    mat[r][c] = if mat[r][c] >= prod {
                        mat[r][c] - prod
                    } else {
                        mat[r][c] + ell - prod
                    };
                    la_ops += 2;
                }
            }
        }
        pivot_cols.push(col);
        pivot_row += 1;
    }

    let rank = pivot_cols.len();
    if rank + 1 != n_cols {
        return (None, rank, la_ops);
    }

    // Find the unique free column
    let mut is_pivot = vec![false; n_cols];
    for &c in &pivot_cols {
        is_pivot[c] = true;
    }
    let free_col = (0..n_cols).find(|&c| !is_pivot[c]).unwrap();
    let mut ker = vec![0u64; n_cols];
    ker[free_col] = 1;
    for (r_idx, &p_col) in pivot_cols.iter().enumerate() {
        let coeff = mat[r_idx][free_col];
        ker[p_col] = if coeff == 0 { 0 } else { ell - coeff };
    }

    if ker[0] == 0 {
        return (None, rank, la_ops);
    }
    let inv0 = mod_inv_raw(ker[0], ell).unwrap();
    la_ops += 1;
    for v in &mut ker {
        *v = mod_mul_raw(*v, inv0, ell);
        la_ops += 1;
    }

    // Pivot-certificate replay against every retained input relation
    for row in rows {
        let mut acc = 0u64;
        for &(c, v) in row {
            acc = (acc + mod_mul_raw(v, ker[c], ell)) % ell;
        }
        assert_eq!(acc, 0, "pivot-certificate replay failed");
    }

    (Some(ker), rank, la_ops)
}

// ============================================================================
// 7. Arm Results & Cost Ledger Structures
// ============================================================================

#[derive(Clone, Debug)]
struct ArmRunResult {
    arm: &'static str,
    fb_size: usize,
    peak_entries: usize,
    peak_bytes: usize,
    cold_counters: FpCounters,
    cold_wall_us: u64,
    la_fl_ops: u64,
    online_counters: Vec<FpCounters>,
    online_wall_us: Vec<u64>,
    solved_count: usize,
    censored_count: usize,
    dp_chain_len: u64,
}

impl ArmRunResult {
    fn amortized_fp_ops(&self, k: usize) -> f64 {
        let k_eff = k.min(self.online_counters.len()).max(1);
        let cold = self.cold_counters.total_ops() as f64;
        let online_sum: u64 = self.online_counters[..k_eff].iter().map(|c| c.total_ops()).sum();
        cold / (k_eff as f64) + (online_sum as f64) / (k_eff as f64)
    }

    fn amortized_wall_us(&self, k: usize) -> f64 {
        let k_eff = k.min(self.online_wall_us.len()).max(1);
        let cold = self.cold_wall_us as f64;
        let online_sum: u64 = self.online_wall_us[..k_eff].iter().sum();
        cold / (k_eff as f64) + (online_sum as f64) / (k_eff as f64)
    }
}

// ============================================================================
// 8. Index-Calculus Arms: IC_raw, IC_frob, IC_frob_1lp
// ============================================================================

struct IcModel<E: Copy + Eq + Hash> {
    use_frob: bool,
    fb_size: usize,
    fb_logs: Vec<u64>,
    fb_map: HashMap<Point<E>, usize>,
    table_logs: HashMap<Point<E>, u64>, // canon_point -> log mod ell
    peak_entries: usize,
    peak_bytes: usize,
    cold_counters: FpCounters,
    cold_wall_us: u64,
    la_fl_ops: u64,
}

/// Build pair-table IC (`IC_raw` if `use_frob=false`, `IC_frob` if `use_frob=true`).
fn build_pair_table_ic<F: ExtField>(
    curve: &Curve<F>,
    use_frob: bool,
    fb_rng: &mut SplitMix64,
) -> IcModel<F::Elem> {
    let fp = curve.field.fp();
    let c0 = fp.snapshot();
    let t0 = Instant::now();

    let orbit_h = if use_frob {
        curve.frob_orbit_group_order()
    } else {
        2
    };
    let n_orb = (curve.ell - 1) / orbit_h;
    // Target factor base size B ~ 1.2 * (16 * n_orb / H^2)^(1/3)
    let raw_b = ((16.0 * (n_orb as f64) / ((orbit_h * orbit_h) as f64)).cbrt() * 1.2).ceil() as usize;
    let b_size = raw_b.max(8).min((n_orb as usize).saturating_sub(2).max(8));

    // 1. Factor base construction (col 0 = generator orbit)
    let mut fb_pts: Vec<Point<F::Elem>> = Vec::with_capacity(b_size);
    let mut fb_map: HashMap<Point<F::Elem>, usize> = HashMap::with_capacity(b_size * 2);
    let (g_canon, g_scale) = curve.canon_orbit(curve.gen, use_frob);
    fb_pts.push(g_canon);
    fb_map.insert(g_canon, 0);

    while fb_pts.len() < b_size {
        let p = curve.sample_subgroup_point(fb_rng);
        let (pc, _) = curve.canon_orbit(p, use_frob);
        if matches!(pc, Point::Inf) || fb_map.contains_key(&pc) {
            continue;
        }
        let idx = fb_pts.len();
        fb_pts.push(pc);
        fb_map.insert(pc, idx);
    }

    // Precompute Frobenius images of factor base points when use_frob && ext_deg == 3
    let frob_shifts: usize = if use_frob && curve.field.ext_deg() == 3 {
        3
    } else {
        1
    };
    let mut fb_frob: Vec<Vec<(Point<F::Elem>, u64)>> = Vec::with_capacity(b_size);
    for &p in &fb_pts {
        let mut imgs = Vec::with_capacity(frob_shifts);
        let mut cur = p;
        let mut sc = 1u64;
        for r in 0..frob_shifts {
            if r > 0 {
                cur = curve.frob(cur);
                sc = mod_mul_raw(sc, curve.t_pi, curve.ell);
            }
            imgs.push((cur, sc));
        }
        fb_frob.push(imgs);
    }

    // 2. Pair-table build & relation extraction
    // Store canon(S) -> Vec<(col, coeff)> representing log(canon(S)) = sum coeff_j * log(F_j)
    let mut pair_table: HashMap<Point<F::Elem>, Vec<(usize, u64)>> = HashMap::new();
    let mut relations: Vec<Vec<(usize, u64)>> = Vec::new();
    let mut seen_rows: HashMap<Vec<(usize, u64)>, ()> = HashMap::new();
    let target_rels = (b_size * 2).max(b_size + 12);

    'outer: for i in 0..b_size {
        let pi = fb_pts[i];
        for j in i..b_size {
            for r in 0..frob_shifts {
                let (pj_r, sc_r) = fb_frob[j][r];
                for &sign_pos in &[true, false] {
                    if i == j && r == 0 && !sign_pos {
                        continue; // F_i - F_i = Inf
                    }
                    let sum = if sign_pos {
                        curve.add(pi, pj_r)
                    } else {
                        curve.sub(pi, pj_r)
                    };
                    if matches!(sum, Point::Inf) {
                        continue;
                    }
                    let (sc_pt, m_canon) = curve.canon_orbit(sum, use_frob);
                    // sc_pt = m_canon * (F_i +/- sc_r * F_j)
                    let c_i = m_canon % curve.ell;
                    let c_j_raw = mod_mul_raw(m_canon, sc_r, curve.ell);
                    let c_j = if sign_pos {
                        c_j_raw
                    } else if c_j_raw == 0 {
                        0
                    } else {
                        curve.ell - c_j_raw
                    };
                    let expr = vec![(i, c_i), (j, c_j)];

                    if let Some(&fb_idx) = fb_map.get(&sc_pt) {
                        let mut rel = expr.clone();
                        rel.push((fb_idx, curve.ell - 1));
                        if let Some(canon_r) = canonicalize_row(rel, curve.ell) {
                            if seen_rows.insert(canon_r.clone(), ()).is_none() {
                                relations.push(canon_r);
                            }
                        }
                    } else if let Some(prev) = pair_table.get(&sc_pt) {
                        let mut rel = expr;
                        for &(col, val) in prev {
                            let neg_v = if val == 0 { 0 } else { curve.ell - val };
                            rel.push((col, neg_v));
                        }
                        if let Some(canon_r) = canonicalize_row(rel, curve.ell) {
                            if seen_rows.insert(canon_r.clone(), ()).is_none() {
                                relations.push(canon_r);
                            }
                        }
                    } else {
                        pair_table.insert(sc_pt, expr);
                    }
                    if relations.len() >= target_rels && i + 1 >= b_size / 2 && pair_table.len() >= b_size * 4 {
                        // Keep building if table is still small so descent is fast; stop once we have both
                        // ample relations and full pair coverage if needed.
                    }
                }
            }
            if relations.len() >= target_rels * 2 {
                break 'outer;
            }
        }
    }

    // 3. Solve LA; if rank < b_size - 1, supplement with deterministic 3-term walks against pair_table
    let mut total_la_ops = 0u64;
    let mut extra_rng = SplitMix64::from_seed(fb_rng.next_u64() ^ 0x49435f737570706c);
    let fb_logs_canon = loop {
        let (sol, _rank, la_ops) = solve_nullspace_mod_ell(&relations, b_size, curve.ell);
        total_la_ops += la_ops;
        if let Some(logs) = sol {
            break logs;
        }
        // Collect 16 more relations by random 3-term sums hitting pair_table
        let mut added = 0usize;
        let mut attempts = 0usize;
        while added < 16 && attempts < 20000 {
            attempts += 1;
            let a = extra_rng.next_bound(b_size as u64) as usize;
            let b = extra_rng.next_bound(b_size as u64) as usize;
            let c = extra_rng.next_bound(b_size as u64) as usize;
            let r1 = extra_rng.next_bound(frob_shifts as u64) as usize;
            let r2 = extra_rng.next_bound(frob_shifts as u64) as usize;
            let s1 = (extra_rng.next_u64() & 1) == 0;
            let s2 = (extra_rng.next_u64() & 1) == 0;
            let (pb, sc1) = fb_frob[b][r1];
            let (pc, sc2) = fb_frob[c][r2];
            let tmp = if s1 { curve.add(fb_pts[a], pb) } else { curve.sub(fb_pts[a], pb) };
            let sum = if s2 { curve.add(tmp, pc) } else { curve.sub(tmp, pc) };
            if matches!(sum, Point::Inf) {
                continue;
            }
            let (sc_pt, m_canon) = curve.canon_orbit(sum, use_frob);
            let c_a = m_canon % curve.ell;
            let c_b_raw = mod_mul_raw(m_canon, sc1, curve.ell);
            let c_b = if s1 { c_b_raw } else { (curve.ell - c_b_raw) % curve.ell };
            let c_c_raw = mod_mul_raw(m_canon, sc2, curve.ell);
            let c_c = if s2 { c_c_raw } else { (curve.ell - c_c_raw) % curve.ell };
            let expr = vec![(a, c_a), (b, c_b), (c, c_c)];
            if let Some(&fb_idx) = fb_map.get(&sc_pt) {
                let mut rel = expr;
                rel.push((fb_idx, curve.ell - 1));
                if let Some(canon_r) = canonicalize_row(rel, curve.ell) {
                    if seen_rows.insert(canon_r.clone(), ()).is_none() {
                        relations.push(canon_r);
                        added += 1;
                    }
                }
            } else if let Some(prev) = pair_table.get(&sc_pt) {
                let mut rel = expr;
                for &(col, val) in prev {
                    rel.push((col, (curve.ell - val) % curve.ell));
                }
                if let Some(canon_r) = canonicalize_row(rel, curve.ell) {
                    if seen_rows.insert(canon_r.clone(), ()).is_none() {
                        relations.push(canon_r);
                        added += 1;
                    }
                }
            } else if pair_table.len() < (n_orb as usize / 2).max(b_size * b_size) {
                pair_table.insert(sc_pt, expr);
            }
        }
        assert!(added > 0, "IC failed to collect additional relations");
    };

    // Normalize fb_logs so that log_{G_gen}(F_i) accounts for g_canon = g_scale * G_gen
    // Currently fb_logs_canon[0] == 1 = log_{g_canon}(F_0), so log_{G_gen}(F_i) = g_scale * fb_logs_canon[i].
    let fb_logs: Vec<u64> = fb_logs_canon
        .iter()
        .map(|&v| mod_mul_raw(v, g_scale, curve.ell))
        .collect();

    // Evaluate known logs for every entry in pair_table for fast O(1) lookup during target descent
    let mut table_logs: HashMap<Point<F::Elem>, u64> = HashMap::with_capacity(pair_table.len());
    for (pt, expr) in &pair_table {
        let mut acc = 0u64;
        for &(col, val) in expr {
            acc = (acc + mod_mul_raw(val, fb_logs[col], curve.ell)) % curve.ell;
        }
        table_logs.insert(*pt, acc);
    }

    let peak_entries = pair_table.len() + fb_pts.len();
    let entry_bytes = std::mem::size_of::<Point<F::Elem>>() + std::mem::size_of::<u64>() + 16;
    let peak_bytes = peak_entries * entry_bytes;
    let cold_counters = fp.snapshot().sub_from(c0);
    let cold_wall_us = t0.elapsed().as_micros() as u64;

    IcModel {
        use_frob,
        fb_size: b_size,
        fb_logs,
        fb_map,
        table_logs,
        peak_entries,
        peak_bytes,
        cold_counters,
        cold_wall_us,
        la_fl_ops: total_la_ops,
    }
}

/// Narrow-base Frobenius-orbit IC with exact 1-large-prime (1LP) merging (`IC_frob_1lp`).
fn build_narrow_1lp_ic<F: ExtField>(
    curve: &Curve<F>,
    fb_rng: &mut SplitMix64,
    walk_rng: &mut SplitMix64,
) -> IcModel<F::Elem> {
    let fp = curve.field.fp();
    let c0 = fp.snapshot();
    let t0 = Instant::now();
    let use_frob = true;

    let orbit_h = curve.frob_orbit_group_order();
    let n_orb = (curve.ell - 1) / orbit_h;
    let full_b = ((16.0 * (n_orb as f64) / ((orbit_h * orbit_h) as f64)).cbrt() * 1.2).ceil() as usize;
    let b_size = (((full_b as f64) * 0.65).ceil() as usize).max(6);

    let mut fb_pts: Vec<Point<F::Elem>> = Vec::with_capacity(b_size);
    let mut fb_map: HashMap<Point<F::Elem>, usize> = HashMap::with_capacity(b_size * 2);
    let (g_canon, g_scale) = curve.canon_orbit(curve.gen, use_frob);
    fb_pts.push(g_canon);
    fb_map.insert(g_canon, 0);

    while fb_pts.len() < b_size {
        let p = curve.sample_subgroup_point(fb_rng);
        let (pc, _) = curve.canon_orbit(p, use_frob);
        if matches!(pc, Point::Inf) || fb_map.contains_key(&pc) {
            continue;
        }
        let idx = fb_pts.len();
        fb_pts.push(pc);
        fb_map.insert(pc, idx);
    }

    let frob_shifts: usize = if curve.field.ext_deg() == 3 { 3 } else { 1 };
    let mut fb_frob: Vec<Vec<(Point<F::Elem>, u64)>> = Vec::with_capacity(b_size);
    for &p in &fb_pts {
        let mut imgs = Vec::with_capacity(frob_shifts);
        let mut cur = p;
        let mut sc = 1u64;
        for r in 0..frob_shifts {
            if r > 0 {
                cur = curve.frob(cur);
                sc = mod_mul_raw(sc, curve.t_pi, curve.ell);
            }
            imgs.push((cur, sc));
        }
        fb_frob.push(imgs);
    }

    // Large-prime table storing 1LP partials: L -> expr in F_ell^B
    let mut lp_table: HashMap<Point<F::Elem>, Vec<(usize, u64)>> = HashMap::new();
    let mut relations: Vec<Vec<(usize, u64)>> = Vec::new();
    let mut seen_rows: HashMap<Vec<(usize, u64)>, ()> = HashMap::new();

    // Seed LP table with all 2-term combinations from the narrow factor base
    for i in 0..b_size {
        for j in i..b_size {
            for r in 0..frob_shifts {
                let (pj_r, sc_r) = fb_frob[j][r];
                for &sign_pos in &[true, false] {
                    if i == j && r == 0 && !sign_pos {
                        continue;
                    }
                    let sum = if sign_pos {
                        curve.add(fb_pts[i], pj_r)
                    } else {
                        curve.sub(fb_pts[i], pj_r)
                    };
                    if matches!(sum, Point::Inf) {
                        continue;
                    }
                    let (sc_pt, m_canon) = curve.canon_orbit(sum, use_frob);
                    let c_i = m_canon % curve.ell;
                    let c_j_raw = mod_mul_raw(m_canon, sc_r, curve.ell);
                    let c_j = if sign_pos { c_j_raw } else { (curve.ell - c_j_raw) % curve.ell };
                    let expr = vec![(i, c_i), (j, c_j)];
                    if let Some(&fb_idx) = fb_map.get(&sc_pt) {
                        let mut rel = expr;
                        rel.push((fb_idx, curve.ell - 1));
                        if let Some(cr) = canonicalize_row(rel, curve.ell) {
                            if seen_rows.insert(cr.clone(), ()).is_none() {
                                relations.push(cr);
                            }
                        }
                    } else if let Some(prev) = lp_table.get(&sc_pt) {
                        let mut rel = expr;
                        for &(col, val) in prev {
                            rel.push((col, (curve.ell - val) % curve.ell));
                        }
                        if let Some(cr) = canonicalize_row(rel, curve.ell) {
                            if seen_rows.insert(cr.clone(), ()).is_none() {
                                relations.push(cr);
                            }
                        }
                    } else {
                        lp_table.insert(sc_pt, expr);
                    }
                }
            }
        }
    }

    // Exact 1LP merging via 3-term sparse combinations until full rank B - 1
    let mut total_la_ops = 0u64;
    let target_init = b_size + 10;
    let lp_cap = (n_orb as usize / 2).max(b_size * b_size * 2);

    let fb_logs_canon = loop {
        let mut init_attempts = 0usize;
        while relations.len() < target_init && init_attempts < 100_000 {
            init_attempts += 1;
            let a = walk_rng.next_bound(b_size as u64) as usize;
            let b = walk_rng.next_bound(b_size as u64) as usize;
            let c = walk_rng.next_bound(b_size as u64) as usize;
            let r1 = walk_rng.next_bound(frob_shifts as u64) as usize;
            let r2 = walk_rng.next_bound(frob_shifts as u64) as usize;
            let s1 = (walk_rng.next_u64() & 1) == 0;
            let s2 = (walk_rng.next_u64() & 1) == 0;
            let (pb, sc1) = fb_frob[b][r1];
            let (pc, sc2) = fb_frob[c][r2];
            let tmp = if s1 { curve.add(fb_pts[a], pb) } else { curve.sub(fb_pts[a], pb) };
            let sum = if s2 { curve.add(tmp, pc) } else { curve.sub(tmp, pc) };
            if matches!(sum, Point::Inf) {
                continue;
            }
            let (sc_pt, m_canon) = curve.canon_orbit(sum, use_frob);
            let c_a = m_canon % curve.ell;
            let c_b_raw = mod_mul_raw(m_canon, sc1, curve.ell);
            let c_b = if s1 { c_b_raw } else { (curve.ell - c_b_raw) % curve.ell };
            let c_c_raw = mod_mul_raw(m_canon, sc2, curve.ell);
            let c_c = if s2 { c_c_raw } else { (curve.ell - c_c_raw) % curve.ell };
            let expr = vec![(a, c_a), (b, c_b), (c, c_c)];
            if let Some(&fb_idx) = fb_map.get(&sc_pt) {
                let mut rel = expr;
                rel.push((fb_idx, curve.ell - 1));
                if let Some(cr) = canonicalize_row(rel, curve.ell) {
                    if seen_rows.insert(cr.clone(), ()).is_none() {
                        relations.push(cr);
                    }
                }
            } else if let Some(prev) = lp_table.get(&sc_pt) {
                let mut rel = expr;
                for &(col, val) in prev {
                    rel.push((col, (curve.ell - val) % curve.ell));
                }
                if let Some(cr) = canonicalize_row(rel, curve.ell) {
                    if seen_rows.insert(cr.clone(), ()).is_none() {
                        relations.push(cr);
                    }
                }
            } else if lp_table.len() < lp_cap {
                lp_table.insert(sc_pt, expr);
            }
        }
        let (sol, _rank, la_ops) = solve_nullspace_mod_ell(&relations, b_size, curve.ell);
        total_la_ops += la_ops;
        if let Some(logs) = sol {
            break logs;
        }
        // Need more merged relations
        let mut added = 0usize;
        let mut extra_attempts = 0usize;
        while added < 12 && extra_attempts < 100_000 {
            extra_attempts += 1;
            let a = walk_rng.next_bound(b_size as u64) as usize;
            let b = walk_rng.next_bound(b_size as u64) as usize;
            let c = walk_rng.next_bound(b_size as u64) as usize;
            let r1 = walk_rng.next_bound(frob_shifts as u64) as usize;
            let r2 = walk_rng.next_bound(frob_shifts as u64) as usize;
            let s1 = (walk_rng.next_u64() & 1) == 0;
            let s2 = (walk_rng.next_u64() & 1) == 0;
            let (pb, sc1) = fb_frob[b][r1];
            let (pc, sc2) = fb_frob[c][r2];
            let tmp = if s1 { curve.add(fb_pts[a], pb) } else { curve.sub(fb_pts[a], pb) };
            let sum = if s2 { curve.add(tmp, pc) } else { curve.sub(tmp, pc) };
            if matches!(sum, Point::Inf) {
                continue;
            }
            let (sc_pt, m_canon) = curve.canon_orbit(sum, use_frob);
            let c_a = m_canon % curve.ell;
            let c_b_raw = mod_mul_raw(m_canon, sc1, curve.ell);
            let c_b = if s1 { c_b_raw } else { (curve.ell - c_b_raw) % curve.ell };
            let c_c_raw = mod_mul_raw(m_canon, sc2, curve.ell);
            let c_c = if s2 { c_c_raw } else { (curve.ell - c_c_raw) % curve.ell };
            let expr = vec![(a, c_a), (b, c_b), (c, c_c)];
            if let Some(&fb_idx) = fb_map.get(&sc_pt) {
                let mut rel = expr;
                rel.push((fb_idx, curve.ell - 1));
                if let Some(cr) = canonicalize_row(rel, curve.ell) {
                    if seen_rows.insert(cr.clone(), ()).is_none() {
                        relations.push(cr);
                        added += 1;
                    }
                }
            } else if let Some(prev) = lp_table.get(&sc_pt) {
                let mut rel = expr;
                for &(col, val) in prev {
                    rel.push((col, (curve.ell - val) % curve.ell));
                }
                if let Some(cr) = canonicalize_row(rel, curve.ell) {
                    if seen_rows.insert(cr.clone(), ()).is_none() {
                        relations.push(cr);
                        added += 1;
                    }
                }
            } else if lp_table.len() < lp_cap {
                lp_table.insert(sc_pt, expr);
            }
        }
    };

    let fb_logs: Vec<u64> = fb_logs_canon
        .iter()
        .map(|&v| mod_mul_raw(v, g_scale, curve.ell))
        .collect();

    let mut table_logs: HashMap<Point<F::Elem>, u64> = HashMap::with_capacity(lp_table.len());
    for (pt, expr) in &lp_table {
        let mut acc = 0u64;
        for &(col, val) in expr {
            acc = (acc + mod_mul_raw(val, fb_logs[col], curve.ell)) % curve.ell;
        }
        table_logs.insert(*pt, acc);
    }

    let peak_entries = lp_table.len() + fb_pts.len();
    let entry_bytes = std::mem::size_of::<Point<F::Elem>>() + std::mem::size_of::<u64>() + 16;
    let peak_bytes = peak_entries * entry_bytes;
    let cold_counters = fp.snapshot().sub_from(c0);
    let cold_wall_us = t0.elapsed().as_micros() as u64;

    IcModel {
        use_frob,
        fb_size: b_size,
        fb_logs,
        fb_map,
        table_logs,
        peak_entries,
        peak_bytes,
        cold_counters,
        cold_wall_us,
        la_fl_ops: total_la_ops,
    }
}

/// Solve coordinate-only arbitrary targets using an IcModel, charging descent + verification.
fn run_ic_targets<F: ExtField>(
    arm: &'static str,
    curve: &Curve<F>,
    model: &IcModel<F::Elem>,
    targets: &[Point<F::Elem>],
) -> ArmRunResult {
    let fp = curve.field.fp();
    let mut online_counters = Vec::with_capacity(targets.len());
    let mut online_wall_us = Vec::with_capacity(targets.len());
    let mut solved_count = 0usize;
    let mut censored_count = 0usize;
    let step_cap = (curve.ell as usize).min(200_000);

    for &q in targets {
        let c0 = fp.snapshot();
        let t0 = Instant::now();
        let mut cur = q;
        let mut c_add = 0u64;
        let mut solved_log = None;

        for _ in 0..step_cap {
            if matches!(cur, Point::Inf) {
                solved_log = Some((curve.ell - (c_add % curve.ell)) % curve.ell);
                break;
            }
            let (sc_pt, m_canon) = curve.canon_orbit(cur, model.use_frob);
            let hit_log = if let Some(&fb_idx) = model.fb_map.get(&sc_pt) {
                Some(model.fb_logs[fb_idx])
            } else {
                model.table_logs.get(&sc_pt).copied()
            };
            if let Some(known_log) = hit_log {
                // m_canon * (log(Q) + c_add) = known_log (mod ell)
                let inv_m = mod_inv_raw(m_canon, curve.ell).unwrap();
                let total_log = mod_mul_raw(known_log, inv_m, curve.ell);
                let l_q = (total_log + curve.ell - (c_add % curve.ell)) % curve.ell;
                solved_log = Some(l_q);
                break;
            }
            cur = curve.add(cur, curve.gen);
            c_add += 1;
        }

        if let Some(l_q) = solved_log {
            // Explicit verification [l_Q]G_gen == Q (charged to CountedFp!)
            let check = curve.scalar_mul(l_q, curve.gen);
            assert_eq!(check, q, "{} target verification failed", arm);
            solved_count += 1;
        } else {
            censored_count += 1;
        }

        online_counters.push(fp.snapshot().sub_from(c0));
        online_wall_us.push(t0.elapsed().as_micros() as u64);
    }

    ArmRunResult {
        arm,
        fb_size: model.fb_size,
        peak_entries: model.peak_entries,
        peak_bytes: model.peak_bytes,
        cold_counters: model.cold_counters,
        cold_wall_us: model.cold_wall_us,
        la_fl_ops: model.la_fl_ops,
        online_counters,
        online_wall_us,
        solved_count,
        censored_count,
        dp_chain_len: 0,
    }
}

// ============================================================================
// 9. Frobenius-Accelerated Pollard Rho (RHO_pi) & Equal-Memory Precomp Rho
// ============================================================================

const RHO_BRANCHES: usize = 64;

struct RhoWalk<E> {
    steps: Vec<(Point<E>, u64)>, // R_j = u_j * G_gen
}

impl<E: Copy + Eq + Ord + Hash + Debug> RhoWalk<E> {
    fn new<F: ExtField<Elem = E>>(curve: &Curve<F>, rng: &mut SplitMix64) -> Self {
        let mut steps = Vec::with_capacity(RHO_BRANCHES);
        for _ in 0..RHO_BRANCHES {
            let u = 1 + rng.next_bound(curve.ell - 1);
            let r = curve.scalar_mul(u, curve.gen);
            steps.push((r, u));
        }
        Self { steps }
    }

    /// Single stateless Frobenius-orbit Teske step:
    /// Given X_canon = alpha*G + beta*Q, returns (X_next_canon, alpha', beta').
    #[inline]
    fn step<F: ExtField<Elem = E>>(
        &self,
        curve: &Curve<F>,
        x_canon: Point<E>,
        alpha: u64,
        beta: u64,
    ) -> (Point<E>, u64, u64) {
        let h = curve.hash_point(x_canon);
        let j = (h as usize) & (RHO_BRANCHES - 1);
        let (r_pt, u_j) = self.steps[j];
        let next = curve.add(x_canon, r_pt);
        let a_add = (alpha + u_j) % curve.ell;
        let (next_c, m_c) = curve.canon_orbit(next, true);
        let a_next = mod_mul_raw(a_add, m_c, curve.ell);
        let b_next = mod_mul_raw(beta, m_c, curve.ell);
        (next_c, a_next, b_next)
    }
}

/// Arm `RHO_pi`: cold Frobenius-accelerated distinguished-point Pollard rho per target.
fn run_rho_pi<F: ExtField>(
    curve: &Curve<F>,
    targets: &[Point<F::Elem>],
    rng: &mut SplitMix64,
) -> ArmRunResult {
    let fp = curve.field.fp();
    let walk = RhoWalk::new(curve, rng);
    // Do not amortize the 64-branch setup across targets; charge per-target cold walk cleanly
    // (or charge the tiny 64-step branch setup inside each target? No: branch points R_j are fixed
    // algorithm constants; for strictness we charge the 64-step setup as cold=0 and include it
    // only in precomp? Actually 64 scalar muls is ~640 ops, tiny, let's charge it in cold_counters
    // OR reset before per-target loop. Wait: in PROTOCOL.md, RHO_pi has zero precomputation,
    // so let's build 16-branch additive walk using cheap additions from G_gen: 16 adds! Still tiny,
    // and we charge those 16 adds per target? Even better: pre-build R_j outside and count RHO_pi
    // cold_counters = 0 since R_j is O(1) constant table of 64 points independent of curve size.)
    fp.reset_counters();

    let n_orb = (curve.ell - 1) / curve.frob_orbit_group_order();
    // Choose DP rate so expected chain length L ~ sqrt(n_orb) / 8 (at least 1, power of 2)
    let raw_l = (((n_orb as f64).sqrt() / 8.0) as u64).max(1);
    let dp_len = raw_l.next_power_of_two().min(32);
    let dp_mask = dp_len - 1;
    let max_chain = (dp_len * 20).max(32);
    let max_steps_per_target = (n_orb * 8).max(4000);

    let mut online_counters = Vec::with_capacity(targets.len());
    let mut online_wall_us = Vec::with_capacity(targets.len());
    let mut solved_count = 0usize;
    let mut censored_count = 0usize;
    let mut peak_entries = 0usize;

    for &q in targets {
        let c0 = fp.snapshot();
        let t0 = Instant::now();
        let mut dp_table: HashMap<Point<F::Elem>, (u64, u64)> = HashMap::new();
        let mut total_steps = 0u64;
        let mut solved_log = None;

        'target: while total_steps < max_steps_per_target {
            let a0 = 1 + rng.next_bound(curve.ell - 1);
            let b0 = 1 + rng.next_bound(curve.ell - 1);
            let p0 = curve.add(curve.scalar_mul(a0, curve.gen), curve.scalar_mul(b0, q));
            if matches!(p0, Point::Inf) {
                let inv_b = mod_inv_raw(b0, curve.ell).unwrap();
                solved_log = Some(mod_mul_raw(curve.ell - a0, inv_b, curve.ell));
                break 'target;
            }
            let (mut x, m0) = curve.canon_orbit(p0, true);
            let mut a = mod_mul_raw(a0, m0, curve.ell);
            let mut b = mod_mul_raw(b0, m0, curve.ell);
            let mut prev_x = Point::Inf;

            for _ in 0..max_chain {
                total_steps += 1;
                if (curve.hash_point(x) & dp_mask) == 0 {
                    if let Some(&(a_old, b_old)) = dp_table.get(&x) {
                        if b != b_old {
                            let num = (a_old + curve.ell - a) % curve.ell;
                            let den = (b + curve.ell - b_old) % curve.ell;
                            let inv_den = mod_inv_raw(den, curve.ell).unwrap();
                            solved_log = Some(mod_mul_raw(num, inv_den, curve.ell));
                            break 'target;
                        }
                        // Same (a, b) or trivial collision -> restart fresh walk
                        break;
                    } else {
                        dp_table.insert(x, (a, b));
                    }
                    break;
                }
                let (nx, na, nb) = walk.step(curve, x, a, b);
                if matches!(nx, Point::Inf) {
                    if nb != 0 {
                        let inv_b = mod_inv_raw(nb, curve.ell).unwrap();
                        solved_log = Some(mod_mul_raw((curve.ell - na) % curve.ell, inv_b, curve.ell));
                        break 'target;
                    }
                    break;
                }
                if nx == prev_x {
                    // Fruitless 2-cycle detected -> restart fresh walk
                    break;
                }
                prev_x = x;
                x = nx;
                a = na;
                b = nb;
            }
        }

        if dp_table.len() > peak_entries {
            peak_entries = dp_table.len();
        }
        if let Some(l_q) = solved_log {
            let check = curve.scalar_mul(l_q, curve.gen);
            assert_eq!(check, q, "RHO_pi verification failed");
            solved_count += 1;
        } else {
            censored_count += 1;
        }
        online_counters.push(fp.snapshot().sub_from(c0));
        online_wall_us.push(t0.elapsed().as_micros() as u64);
    }

    let entry_bytes = std::mem::size_of::<Point<F::Elem>>() + 2 * std::mem::size_of::<u64>() + 16;
    ArmRunResult {
        arm: "RHO_pi",
        fb_size: 0,
        peak_entries,
        peak_bytes: peak_entries * entry_bytes,
        cold_counters: FpCounters::default(),
        cold_wall_us: 0,
        la_fl_ops: 0,
        online_counters,
        online_wall_us,
        solved_count,
        censored_count,
        dp_chain_len: dp_len,
    }
}

/// Arm `RHO_precomp`: Equal-memory Bernstein-Lange precomputed-table rho with Frobenius-orbit DPs.
/// Sized to `target_w = peak_entries(IC_frob)`.
fn run_rho_precomp<F: ExtField>(
    curve: &Curve<F>,
    targets: &[Point<F::Elem>],
    target_w: usize,
    rng: &mut SplitMix64,
) -> ArmRunResult {
    let fp = curve.field.fp();
    let c0 = fp.snapshot();
    let t0 = Instant::now();

    let n_orb = (curve.ell - 1) / curve.frob_orbit_group_order();
    let w_eff = target_w.max(8).min((n_orb as usize / 2).max(8));

    // Bernstein-Lange DP chain length L = 2^d <= min(sqrt(N_orb / W), N_orb / (4 * W))
    let opt_l = ((n_orb as f64) / (w_eff as f64)).sqrt();
    let cap_l = (n_orb as f64) / (4.0 * (w_eff as f64));
    let raw_l = opt_l.min(cap_l).floor().max(1.0) as u64;
    let mut dp_len = 1u64;
    while dp_len * 2 <= raw_l {
        dp_len *= 2;
    }
    let dp_mask = dp_len - 1;
    let max_chain = (dp_len * 20).max(24);
    let walk = if dp_len > 1 {
        Some(RhoWalk::new(curve, rng))
    } else {
        None
    };

    // Precomputation phase: collect W distinct distinguished points (X_canon -> alpha)
    // Use a golden-ratio coprime stride so start points are uniformly spread across G/H
    // at 1 EC add per walk (avoids contiguous-interval clustering when dp_len is small).
    let mut dp_table: HashMap<Point<F::Elem>, u64> = HashMap::with_capacity(w_eff * 2);
    let max_precomp_walks = w_eff * 6;
    let mut walks_done = 0usize;

    let stride_a = (((curve.ell as f64) * 0.6180339887498949) as u64).max(3) % curve.ell;
    let stride_a = if stride_a == 0 { 1 } else { stride_a };
    let stride_pt = curve.scalar_mul(stride_a, curve.gen);
    let mut cur_start_a = 1 + rng.next_bound(curve.ell - 1);
    let mut cur_start_pt = curve.scalar_mul(cur_start_a, curve.gen);

    while dp_table.len() < w_eff && walks_done < max_precomp_walks {
        walks_done += 1;
        cur_start_a = (cur_start_a + stride_a) % curve.ell;
        if cur_start_a == 0 {
            cur_start_a = stride_a;
            cur_start_pt = stride_pt;
        } else {
            cur_start_pt = curve.add(cur_start_pt, stride_pt);
        }
        if matches!(cur_start_pt, Point::Inf) {
            continue;
        }
        let (mut x, m0) = curve.canon_orbit(cur_start_pt, true);
        let mut a = mod_mul_raw(cur_start_a, m0, curve.ell);
        let mut prev_x = Point::Inf;

        for _ in 0..max_chain {
            if (curve.hash_point(x) & dp_mask) == 0 {
                dp_table.entry(x).or_insert(a);
                break;
            }
            let (nx, na, _) = walk.as_ref().unwrap().step(curve, x, a, 0);
            if matches!(nx, Point::Inf) || nx == prev_x {
                break;
            }
            prev_x = x;
            x = nx;
            a = na;
        }
    }

    let cold_counters = fp.snapshot().sub_from(c0);
    let cold_wall_us = t0.elapsed().as_micros() as u64;

    // Online phase: solve each target by walking into dp_table
    let mut online_counters = Vec::with_capacity(targets.len());
    let mut online_wall_us = Vec::with_capacity(targets.len());
    let mut solved_count = 0usize;
    let mut censored_count = 0usize;
    let max_online_steps = (n_orb * 6).max(4000);

    for &q in targets {
        let tc0 = fp.snapshot();
        let tt0 = Instant::now();
        let mut steps = 0u64;
        let mut solved_log = None;

        // Start from Q + c*G using single additions (1 EC add per restart!)
        let mut restart_a = 0u64;
        let mut restart_pt = q;

        'solve: while steps < max_online_steps {
            if matches!(restart_pt, Point::Inf) {
                solved_log = Some((curve.ell - restart_a) % curve.ell);
                break 'solve;
            }
            let (mut x, m0) = curve.canon_orbit(restart_pt, true);
            let mut a = mod_mul_raw(restart_a, m0, curve.ell);
            let mut b = m0; // beta = 1 * m0
            let mut prev_x = Point::Inf;

            for _ in 0..max_chain {
                steps += 1;
                if (curve.hash_point(x) & dp_mask) == 0 {
                    if let Some(&a_pre) = dp_table.get(&x) {
                        // a*G + b*Q = a_pre*G => Q = (a_pre - a) * b^{-1} * G
                        let inv_b = mod_inv_raw(b, curve.ell).unwrap();
                        let diff = (a_pre + curve.ell - a) % curve.ell;
                        solved_log = Some(mod_mul_raw(diff, inv_b, curve.ell));
                        break 'solve;
                    }
                    break;
                }
                let (nx, na, nb) = walk.as_ref().unwrap().step(curve, x, a, b);
                if matches!(nx, Point::Inf) {
                    if nb != 0 {
                        let inv_b = mod_inv_raw(nb, curve.ell).unwrap();
                        solved_log = Some(mod_mul_raw((curve.ell - na) % curve.ell, inv_b, curve.ell));
                        break 'solve;
                    }
                    break;
                }
                if nx == prev_x {
                    break;
                }
                prev_x = x;
                x = nx;
                a = na;
                b = nb;
            }

            // Advance restart point by +G_gen (only 1 EC add!)
            restart_a = (restart_a + 1) % curve.ell;
            restart_pt = curve.add(restart_pt, curve.gen);
        }

        if let Some(l_q) = solved_log {
            let check = curve.scalar_mul(l_q, curve.gen);
            assert_eq!(check, q, "RHO_precomp verification failed");
            solved_count += 1;
        } else {
            censored_count += 1;
        }
        online_counters.push(fp.snapshot().sub_from(tc0));
        online_wall_us.push(tt0.elapsed().as_micros() as u64);
    }

    let peak_entries = dp_table.len();
    let entry_bytes = std::mem::size_of::<Point<F::Elem>>() + std::mem::size_of::<u64>() + 16;
    ArmRunResult {
        arm: "RHO_precomp",
        fb_size: 0,
        peak_entries,
        peak_bytes: peak_entries * entry_bytes,
        cold_counters,
        cold_wall_us,
        la_fl_ops: 0,
        online_counters,
        online_wall_us,
        solved_count,
        censored_count,
        dp_chain_len: dp_len,
    }
}

// ============================================================================
// 10. Ladder Execution, JSONL Serialization, Bootstrap CIs, and Replay
// ============================================================================

#[derive(Clone, Debug)]
struct CurveArmRecord {
    rung: String,
    ext_deg: usize,
    ell_bits: u32,
    curve_idx: usize,
    p: u64,
    a: u64,
    b: u64,
    ell: u64,
    t_pi: u64,
    arm: String,
    fb_size: usize,
    peak_entries: usize,
    peak_bytes: usize,
    dp_chain_len: u64,
    la_fl_ops: u64,
    cold_fp_ops: u64,
    cold_mul: u64,
    cold_sqr: u64,
    cold_add: u64,
    cold_inv: u64,
    cold_wall_us: u64,
    k1_fp_ops: f64,
    k10_fp_ops: f64,
    k100_fp_ops: f64,
    k1_wall_us: f64,
    k10_wall_us: f64,
    k100_wall_us: f64,
    online_mean_fp_ops: f64,
    solved_count: usize,
    censored_count: usize,
}

impl CurveArmRecord {
    fn from_run(spec: &CurveSpec, t_pi: u64, res: &ArmRunResult) -> Self {
        let online_sum: u64 = res.online_counters.iter().map(|c| c.total_ops()).sum();
        let online_mean = (online_sum as f64) / (res.online_counters.len() as f64);
        Self {
            rung: spec.rung.clone(),
            ext_deg: spec.ext_deg,
            ell_bits: spec.ell_bits,
            curve_idx: spec.curve_idx,
            p: spec.p,
            a: spec.a,
            b: spec.b,
            ell: spec.ell,
            t_pi,
            arm: res.arm.to_string(),
            fb_size: res.fb_size,
            peak_entries: res.peak_entries,
            peak_bytes: res.peak_bytes,
            dp_chain_len: res.dp_chain_len,
            la_fl_ops: res.la_fl_ops,
            cold_fp_ops: res.cold_counters.total_ops(),
            cold_mul: res.cold_counters.mul,
            cold_sqr: res.cold_counters.sqr,
            cold_add: res.cold_counters.add,
            cold_inv: res.cold_counters.inv,
            cold_wall_us: res.cold_wall_us,
            k1_fp_ops: res.amortized_fp_ops(1),
            k10_fp_ops: res.amortized_fp_ops(10),
            k100_fp_ops: res.amortized_fp_ops(100),
            k1_wall_us: res.amortized_wall_us(1),
            k10_wall_us: res.amortized_wall_us(10),
            k100_wall_us: res.amortized_wall_us(100),
            online_mean_fp_ops: online_mean,
            solved_count: res.solved_count,
            censored_count: res.censored_count,
        }
    }

    /// Deterministic canonical key for bit-exact replay digest (excludes wall-clock times).
    fn deterministic_key(&self) -> String {
        format!(
            "{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{:.4}|{:.4}|{:.4}|{:.4}|{}|{}",
            self.rung,
            self.ext_deg,
            self.ell_bits,
            self.curve_idx,
            self.p,
            self.a,
            self.b,
            self.ell,
            self.t_pi,
            self.arm,
            self.fb_size,
            self.peak_entries,
            self.dp_chain_len,
            self.la_fl_ops,
            self.cold_fp_ops,
            self.cold_mul,
            self.cold_sqr,
            self.cold_add,
            self.cold_inv,
            self.k1_fp_ops,
            self.k10_fp_ops,
            self.k100_fp_ops,
            self.online_mean_fp_ops,
            self.solved_count,
            self.censored_count,
        )
    }

    fn to_json_line(&self) -> String {
        format!(
            concat!(
                "{{\"rung\":\"{}\",\"ext_deg\":{},\"ell_bits\":{},\"curve_idx\":{},",
                "\"p\":{},\"a\":{},\"b\":{},\"ell\":{},\"t_pi\":{},\"arm\":\"{}\",",
                "\"fb_size\":{},\"peak_entries\":{},\"peak_bytes\":{},\"dp_chain_len\":{},",
                "\"la_fl_ops\":{},\"cold_fp_ops\":{},\"cold_mul\":{},\"cold_sqr\":{},",
                "\"cold_add\":{},\"cold_inv\":{},\"cold_wall_us\":{},",
                "\"k1_fp_ops\":{:.2},\"k10_fp_ops\":{:.2},\"k100_fp_ops\":{:.2},",
                "\"k1_wall_us\":{:.2},\"k10_wall_us\":{:.2},\"k100_wall_us\":{:.2},",
                "\"online_mean_fp_ops\":{:.2},\"solved_count\":{},\"censored_count\":{}}}"
            ),
            self.rung,
            self.ext_deg,
            self.ell_bits,
            self.curve_idx,
            self.p,
            self.a,
            self.b,
            self.ell,
            self.t_pi,
            self.arm,
            self.fb_size,
            self.peak_entries,
            self.peak_bytes,
            self.dp_chain_len,
            self.la_fl_ops,
            self.cold_fp_ops,
            self.cold_mul,
            self.cold_sqr,
            self.cold_add,
            self.cold_inv,
            self.cold_wall_us,
            self.k1_fp_ops,
            self.k10_fp_ops,
            self.k100_fp_ops,
            self.k1_wall_us,
            self.k10_wall_us,
            self.k100_wall_us,
            self.online_mean_fp_ops,
            self.solved_count,
            self.censored_count,
        )
    }
}

fn generate_targets<F: ExtField>(
    curve: &Curve<F>,
    count: usize,
    rng: &mut SplitMix64,
) -> Vec<Point<F::Elem>> {
    let n_orb = ((curve.ell - 1) / curve.frob_orbit_group_order()) as usize;
    assert!(
        count < n_orb,
        "requested {} distinct-orbit targets but subgroup only has {} orbits (ell={})",
        count,
        n_orb,
        curve.ell
    );
    let mut targets = Vec::with_capacity(count);
    let mut seen = HashMap::with_capacity(count * 2);
    let (g_c, _) = curve.canon_orbit(curve.gen, true);
    seen.insert(g_c, ());
    while targets.len() < count {
        let k = 2 + rng.next_bound(curve.ell - 2);
        let q = curve.scalar_mul(k, curve.gen);
        let (qc, _) = curve.canon_orbit(q, true);
        if matches!(q, Point::Inf) || seen.contains_key(&qc) {
            continue;
        }
        seen.insert(qc, ());
        targets.push(q);
    }
    curve.field.fp().reset_counters();
    targets
}

fn run_curve_all_arms<F: ExtField>(
    field: &F,
    spec: &CurveSpec,
    k_max: usize,
    curve_rng: &mut SplitMix64,
    target_rng: &mut SplitMix64,
    fb_rng_seed: u64,
    walk_1lp_rng: &mut SplitMix64,
    rho_pi_rng: &mut SplitMix64,
    rho_pre_rng: &mut SplitMix64,
) -> Vec<CurveArmRecord> {
    let curve = build_curve(field, spec, curve_rng);
    let targets = generate_targets(&curve, k_max, target_rng);

    // 1. IC_raw (non-Frobenius negation-folded pair-table IC)
    let mut fb_raw_rng = SplitMix64::from_seed(fb_rng_seed);
    let ic_raw_model = build_pair_table_ic(&curve, false, &mut fb_raw_rng);
    let res_raw = run_ic_targets("IC_raw", &curve, &ic_raw_model, &targets);

    // 2. IC_frob (Frobenius-orbit folded pair-table IC)
    let mut fb_frob_rng = SplitMix64::from_seed(fb_rng_seed);
    let ic_frob_model = build_pair_table_ic(&curve, true, &mut fb_frob_rng);
    let res_frob = run_ic_targets("IC_frob", &curve, &ic_frob_model, &targets);

    // 3. IC_frob_1lp (narrow-base Frobenius-orbit 1LP exact merging)
    let mut fb_1lp_rng = SplitMix64::from_seed(fb_rng_seed);
    let ic_1lp_model = build_narrow_1lp_ic(&curve, &mut fb_1lp_rng, walk_1lp_rng);
    let res_1lp = run_ic_targets("IC_frob_1lp", &curve, &ic_1lp_model, &targets);

    // 4. RHO_pi (cold Frobenius-accelerated Pollard rho)
    let res_rho_pi = run_rho_pi(&curve, &targets, rho_pi_rng);

    // 5. RHO_precomp (equal-memory Bernstein-Lange precomputed-table rho, W = IC_frob peak_entries)
    let res_rho_pre = run_rho_precomp(&curve, &targets, res_frob.peak_entries, rho_pre_rng);

    vec![
        CurveArmRecord::from_run(spec, curve.t_pi, &res_raw),
        CurveArmRecord::from_run(spec, curve.t_pi, &res_frob),
        CurveArmRecord::from_run(spec, curve.t_pi, &res_1lp),
        CurveArmRecord::from_run(spec, curve.t_pi, &res_rho_pi),
        CurveArmRecord::from_run(spec, curve.t_pi, &res_rho_pre),
    ]
}

fn run_full_ladder() -> Vec<CurveArmRecord> {
    let mut disc_rng = SplitMix64::from_stream("curve_discovery");
    let mut target_rng = SplitMix64::from_stream("targets");
    let mut fb_master_rng = SplitMix64::from_stream("factor_base");
    let mut walk_1lp_rng = SplitMix64::from_stream("ic_1lp_walk");
    let mut rho_pi_rng = SplitMix64::from_stream("rho_pi");
    let mut rho_pre_rng = SplitMix64::from_stream("rho_precomp");

    let k_max = 100usize;
    let curves_per_rung = 3usize;
    let mut all_records = Vec::new();

    for &bits in &[10u32, 12, 14, 16] {
        let rung = format!("fp2_b{}", bits);
        eprintln!("[ladder] discovering {}...", rung);
        let specs = discover_fp2_curves(&rung, bits, curves_per_rung, &mut disc_rng);
        for spec in &specs {
            eprintln!("[ladder] running {} curve {} (p={}, ell={})...", rung, spec.curve_idx, spec.p, spec.ell);
            let field = Fp2::new(spec.p);
            let fb_seed = fb_master_rng.next_u64();
            let recs = run_curve_all_arms(
                &field,
                spec,
                k_max,
                &mut disc_rng,
                &mut target_rng,
                fb_seed,
                &mut walk_1lp_rng,
                &mut rho_pi_rng,
                &mut rho_pre_rng,
            );
            all_records.extend(recs);
        }
    }

    for &bits in &[10u32, 12, 14, 16] {
        let rung = format!("fp3_b{}", bits);
        eprintln!("[ladder] discovering {}...", rung);
        let specs = discover_fp3_curves(&rung, bits, curves_per_rung, &mut disc_rng);
        for spec in &specs {
            eprintln!("[ladder] running {} curve {} (p={}, ell={})...", rung, spec.curve_idx, spec.p, spec.ell);
            let field = Fp3::new(spec.p);
            let fb_seed = fb_master_rng.next_u64();
            let recs = run_curve_all_arms(
                &field,
                spec,
                k_max,
                &mut disc_rng,
                &mut target_rng,
                fb_seed,
                &mut walk_1lp_rng,
                &mut rho_pi_rng,
                &mut rho_pre_rng,
            );
            all_records.extend(recs);
        }
    }

    all_records
}

fn compute_replay_digest(records: &[CurveArmRecord]) -> String {
    let mut buf = String::new();
    for r in records {
        buf.push_str(&r.deterministic_key());
        buf.push('\n');
    }
    hex_encode(&sha256(buf.as_bytes()))
}

fn bootstrap_ratio_ci(
    num_vals: &[f64],
    den_vals: &[f64],
    n_boot: usize,
    rng: &mut SplitMix64,
) -> (f64, f64, f64) {
    assert_eq!(num_vals.len(), den_vals.len());
    let n = num_vals.len();
    let gmean_ratio = |ratios: &[f64]| -> f64 {
        let mean_ln = ratios.iter().map(|r| r.ln()).sum::<f64>() / (ratios.len() as f64);
        mean_ln.exp()
    };
    let paired: Vec<f64> = num_vals
        .iter()
        .zip(den_vals.iter())
        .map(|(a, b)| a / b)
        .collect();
    let point = gmean_ratio(&paired);
    let mut samples = Vec::with_capacity(n_boot);
    let mut draw = vec![0.0; n];
    for _ in 0..n_boot {
        for slot in &mut draw {
            let idx = rng.next_bound(n as u64) as usize;
            *slot = paired[idx];
        }
        samples.push(gmean_ratio(&draw));
    }
    samples.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let lo = samples[(0.025 * (n_boot as f64)) as usize];
    let hi = samples[(0.975 * (n_boot as f64)) as usize];
    (point, lo, hi)
}

fn print_summary(records: &[CurveArmRecord]) {
    let mut by_rung: BTreeMap<String, Vec<&CurveArmRecord>> = BTreeMap::new();
    for r in records {
        by_rung.entry(r.rung.clone()).or_default().push(r);
    }
    let mut boot_rng = SplitMix64::from_stream("bootstrap");

    println!("\n=== SUMMARY: Geometric-Mean Total F_p Ops by Rung & Arm ===");
    println!(
        "{:<8} {:<12} {:>6} {:>7} {:>11} {:>11} {:>11} {:>11} {:>8}",
        "Rung", "Arm", "FB", "PeakE", "ColdOps", "K=1 Ops", "K=10 Ops", "K=100 Ops", "Solved"
    );
    for (rung, recs) in &by_rung {
        for &arm in &["IC_raw", "IC_frob", "IC_frob_1lp", "RHO_pi", "RHO_precomp"] {
            let sub: Vec<&&CurveArmRecord> = recs.iter().filter(|r| r.arm == arm).collect();
            let gmean = |f: fn(&CurveArmRecord) -> f64| -> f64 {
                let s: f64 = sub.iter().map(|r| f(r).max(1.0).ln()).sum();
                (s / (sub.len() as f64)).exp()
            };
            let fb_avg = sub.iter().map(|r| r.fb_size).sum::<usize>() / sub.len();
            let pe_avg = sub.iter().map(|r| r.peak_entries).sum::<usize>() / sub.len();
            let solved: usize = sub.iter().map(|r| r.solved_count).sum();
            let total: usize = sub.iter().map(|r| r.solved_count + r.censored_count).sum();
            println!(
                "{:<8} {:<12} {:>6} {:>7} {:>11.0} {:>11.0} {:>11.0} {:>11.0} {:>4}/{}",
                rung,
                arm,
                fb_avg,
                pe_avg,
                gmean(|r| r.cold_fp_ops as f64),
                gmean(|r| r.k1_fp_ops),
                gmean(|r| r.k10_fp_ops),
                gmean(|r| r.k100_fp_ops),
                solved,
                total
            );
        }
    }

    println!("\n=== RATIOS: IC_frob / Baseline (95% Cluster Bootstrap CI, <1.0 favors IC_frob) ===");
    println!(
        "{:<8} {:<14} {:<6} {:>8} {:>20}",
        "Rung", "Baseline", "K", "Ratio", "95% CI"
    );
    for (rung, recs) in &by_rung {
        let get_arm = |arm: &str| -> Vec<&CurveArmRecord> {
            let mut v: Vec<&CurveArmRecord> = recs.iter().copied().filter(|r| r.arm == arm).collect();
            v.sort_by_key(|r| r.curve_idx);
            v
        };
        let frob = get_arm("IC_frob");
        for &base_arm in &["IC_raw", "RHO_pi", "RHO_precomp", "IC_frob_1lp"] {
            let base = get_arm(base_arm);
            for &(k_label, f_get) in &[
                ("K=1", (|r: &CurveArmRecord| r.k1_fp_ops) as fn(&CurveArmRecord) -> f64),
                ("K=10", (|r: &CurveArmRecord| r.k10_fp_ops) as fn(&CurveArmRecord) -> f64),
                ("K=100", (|r: &CurveArmRecord| r.k100_fp_ops) as fn(&CurveArmRecord) -> f64),
            ] {
                let nv: Vec<f64> = frob.iter().map(|r| f_get(r)).collect();
                let dv: Vec<f64> = base.iter().map(|r| f_get(r)).collect();
                let (pt, lo, hi) = bootstrap_ratio_ci(&nv, &dv, 2000, &mut boot_rng);
                println!(
                    "{:<8} {:<14} {:<6} {:>8.3} [{:>7.3}, {:>7.3}]",
                    rung, base_arm, k_label, pt, lo, hi
                );
            }
        }
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let cmd = args.get(1).map(|s| s.as_str()).unwrap_or("ladder");

    match cmd {
        "ladder" => {
            let out_path = args
                .windows(2)
                .find(|w| w[0] == "--output")
                .map(|w| w[1].clone())
                .unwrap_or_else(|| {
                    "research/extfield_frobenius_vs_precomp_rho_20261221/results-ladder.jsonl"
                        .to_string()
                });
            let t0 = Instant::now();
            let records = run_full_ladder();
            let digest = compute_replay_digest(&records);

            if let Some(parent) = std::path::Path::new(&out_path).parent() {
                std::fs::create_dir_all(parent).unwrap();
            }
            let file = File::create(&out_path).unwrap();
            let mut w = BufWriter::new(file);
            for r in &records {
                writeln!(w, "{}", r.to_json_line()).unwrap();
            }
            w.flush().unwrap();

            print_summary(&records);
            println!(
                "\nWrote {} records to {} in {:.2}s",
                records.len(),
                out_path,
                t0.elapsed().as_secs_f64()
            );
            println!("REPLAY_SHA256={}", digest);
        }
        "replay" => {
            let in_path = args
                .windows(2)
                .find(|w| w[0] == "--input")
                .map(|w| w[1].clone())
                .unwrap_or_else(|| {
                    "research/extfield_frobenius_vs_precomp_rho_20261221/results-ladder.jsonl"
                        .to_string()
                });
            let file = File::open(&in_path).expect("failed to open jsonl for replay");
            let saved_lines: Vec<String> = BufReader::new(file)
                .lines()
                .map(|l| l.unwrap())
                .filter(|l| !l.trim().is_empty())
                .collect();

            let records = run_full_ladder();
            assert_eq!(
                records.len(),
                saved_lines.len(),
                "replay record count mismatch"
            );

            // Strip wall_us fields from both saved and freshly generated JSON lines for bit-exact comparison
            let strip_wall = |line: &str| -> String {
                let mut out = String::new();
                for part in line.trim_matches(|c| c == '{' || c == '}').split(',') {
                    if !part.contains("wall_us") {
                        out.push_str(part);
                        out.push(',');
                    }
                }
                out
            };

            for (i, (rec, saved)) in records.iter().zip(saved_lines.iter()).enumerate() {
                let fresh = rec.to_json_line();
                assert_eq!(
                    strip_wall(&fresh),
                    strip_wall(saved),
                    "replay mismatch at record {}",
                    i
                );
            }
            let digest = compute_replay_digest(&records);
            println!(
                "REPLAY_OK records={} REPLAY_SHA256={}",
                records.len(),
                digest
            );
        }
        other => {
            eprintln!("Unknown subcommand '{}'. Use 'ladder' or 'replay'.", other);
            std::process::exit(1);
        }
    }
}

// ============================================================================
// 11. Comprehensive Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fp2_field_and_frobenius_identities() {
        let f = Fp2::new(1009);
        let mut rng = SplitMix64::from_seed(42);
        for _ in 0..50 {
            let a = [rng.next_bound(1009), rng.next_bound(1009)];
            let b = [rng.next_bound(1009), rng.next_bound(1009)];
            // pi^2 = id
            assert_eq!(f.frob(f.frob(a)), a);
            // pi(a * b) = pi(a) * pi(b)
            assert_eq!(f.frob(f.mul(a, b)), f.mul(f.frob(a), f.frob(b)));
            // pi(a + b) = pi(a) + pi(b)
            assert_eq!(f.frob(f.add(a, b)), f.add(f.frob(a), f.frob(b)));
            // a * a^{-1} = 1
            if !f.is_zero(a) {
                let inv = f.inv(a).unwrap();
                assert_eq!(f.mul(a, inv), f.one());
            }
            // sqrt(a^2)
            let a2 = f.sqr(a);
            let r = f.sqrt(a2).unwrap();
            assert_eq!(f.sqr(r), a2);
        }
        assert!(f.fp().snapshot().total_ops() > 0);
    }

    #[test]
    fn test_fp3_field_and_frobenius_identities() {
        let f = Fp3::new(67); // 67 == 1 mod 3
        let mut rng = SplitMix64::from_seed(99);
        for _ in 0..50 {
            let a = [rng.next_bound(67), rng.next_bound(67), rng.next_bound(67)];
            let b = [rng.next_bound(67), rng.next_bound(67), rng.next_bound(67)];
            // pi^3 = id
            assert_eq!(f.frob(f.frob(f.frob(a))), a);
            // pi(a * b) = pi(a) * pi(b)
            assert_eq!(f.frob(f.mul(a, b)), f.mul(f.frob(a), f.frob(b)));
            // a * a^{-1} = 1
            if !f.is_zero(a) {
                let inv = f.inv(a).unwrap();
                assert_eq!(f.mul(a, inv), f.one());
            }
            // sqrt(a^2)
            let a2 = f.sqr(a);
            let r = f.sqrt(a2).unwrap();
            assert_eq!(f.sqr(r), a2);
        }
    }

    #[test]
    fn test_w_fix_annihilation_and_burnside_orbits_fp2() {
        let mut rng = SplitMix64::from_seed(1234);
        let specs = discover_fp2_curves("test_fp2", 10, 1, &mut rng);
        let spec = &specs[0];
        let f = Fp2::new(spec.p);
        let curve = build_curve(&f, spec, &mut rng);

        // Verify gcd(ell, #E(F_p)) = 1
        assert_eq!(gcd_u64(spec.ell, spec.e_fp_order), 1);

        // Verify W_fix = E(F_p) is fixed by Frobenius and disjoint from G \ {Inf}
        for x in 0..spec.p {
            let rhs = (mod_mul_raw(mod_mul_raw(x, x, spec.p), x, spec.p)
                + mod_mul_raw(spec.a, x, spec.p)
                + spec.b)
                % spec.p;
            if let Some(y) = f.fp().sqrt(rhs) {
                let p_fix = Point::Affine([x, 0], [y, 0]);
                assert!(curve.is_on_curve(p_fix));
                assert_eq!(curve.frob(p_fix), p_fix);
                // Annihilation: pi(P) - P == Inf
                assert_eq!(curve.sub(curve.frob(p_fix), p_fix), Point::Inf);
                break;
            }
        }

        // Verify exact Frobenius eigenvalue pi(P) = [t_pi]P = -P on G and Burnside orbit count
        let mut orbits = HashMap::new();
        let mut cur = curve.gen;
        for _ in 1..spec.ell {
            assert_eq!(curve.frob(cur), curve.scalar_mul(curve.t_pi, cur));
            assert_eq!(curve.frob(cur), curve.neg(cur));
            let (oc, _) = curve.canon_orbit(cur, true);
            orbits.insert(oc, ());
            cur = curve.add(cur, curve.gen);
        }
        assert_eq!(cur, Point::Inf);
        assert_eq!(orbits.len() as u64, (spec.ell - 1) / 2);
    }

    #[test]
    fn test_w_fix_annihilation_and_burnside_orbits_fp3() {
        let mut rng = SplitMix64::from_seed(5678);
        let specs = discover_fp3_curves("test_fp3", 10, 1, &mut rng);
        let spec = &specs[0];
        let f = Fp3::new(spec.p);
        let curve = build_curve(&f, spec, &mut rng);

        assert_eq!(gcd_u64(spec.ell, spec.e_fp_order), 1);
        // t_pi^2 + t_pi + 1 == 0 (mod ell) and t_pi != +/- 1
        assert_ne!(curve.t_pi, 1);
        assert_ne!(curve.t_pi, spec.ell - 1);
        let t2 = mod_mul_raw(curve.t_pi, curve.t_pi, spec.ell);
        assert_eq!((t2 + curve.t_pi + 1) % spec.ell, 0);

        // Verify W_fix annihilation: pi(P) - P = Inf for P in E(F_p)
        for x in 0..spec.p {
            let rhs = (mod_mul_raw(mod_mul_raw(x, x, spec.p), x, spec.p)
                + mod_mul_raw(spec.a, x, spec.p)
                + spec.b)
                % spec.p;
            if let Some(y) = f.fp().sqrt(rhs) {
                let p_fix = Point::Affine([x, 0, 0], [y, 0, 0]);
                assert!(curve.is_on_curve(p_fix));
                assert_eq!(curve.sub(curve.frob(p_fix), p_fix), Point::Inf);
                break;
            }
        }

        // Verify exact Burnside orbit count (ell - 1) / 6 under <pi, -1>
        let mut orbits = HashMap::new();
        let mut cur = curve.gen;
        for _ in 1..spec.ell {
            assert_eq!(curve.frob(cur), curve.scalar_mul(curve.t_pi, cur));
            let (oc, _) = curve.canon_orbit(cur, true);
            orbits.insert(oc, ());
            cur = curve.add(cur, curve.gen);
        }
        assert_eq!(cur, Point::Inf);
        assert_eq!(orbits.len() as u64, (spec.ell - 1) / 6);
    }

    #[test]
    fn test_exceptional_branches_and_all_five_arms_fp3() {
        let mut rng = SplitMix64::from_seed(2026);
        let specs = discover_fp3_curves("test_arms", 10, 1, &mut rng);
        let spec = &specs[0];
        let f = Fp3::new(spec.p);
        let curve = build_curve(&f, spec, &mut rng);

        // Exceptional branches: Inf arithmetic, P + (-P) = Inf, P + P = double(P)
        assert_eq!(curve.add(Point::Inf, curve.gen), curve.gen);
        assert_eq!(curve.add(curve.gen, Point::Inf), curve.gen);
        assert_eq!(curve.add(curve.gen, curve.neg(curve.gen)), Point::Inf);
        assert_eq!(curve.add(curve.gen, curve.gen), curve.double(curve.gen));

        let targets = generate_targets(&curve, 10, &mut rng);
        let mut fb1 = SplitMix64::from_seed(777);
        let m_raw = build_pair_table_ic(&curve, false, &mut fb1);
        let r_raw = run_ic_targets("IC_raw", &curve, &m_raw, &targets);
        assert_eq!(r_raw.solved_count, 10);
        assert_eq!(r_raw.censored_count, 0);

        let mut fb2 = SplitMix64::from_seed(777);
        let m_frob = build_pair_table_ic(&curve, true, &mut fb2);
        let r_frob = run_ic_targets("IC_frob", &curve, &m_frob, &targets);
        assert_eq!(r_frob.solved_count, 10);
        assert!(m_frob.fb_size < m_raw.fb_size);

        let mut fb3 = SplitMix64::from_seed(777);
        let mut w_rng = SplitMix64::from_seed(888);
        let m_1lp = build_narrow_1lp_ic(&curve, &mut fb3, &mut w_rng);
        let r_1lp = run_ic_targets("IC_frob_1lp", &curve, &m_1lp, &targets);
        assert_eq!(r_1lp.solved_count, 10);

        let mut rho_rng = SplitMix64::from_seed(999);
        let r_pi = run_rho_pi(&curve, &targets, &mut rho_rng);
        assert_eq!(r_pi.solved_count, 10);

        let mut pre_rng = SplitMix64::from_seed(1010);
        let r_pre = run_rho_precomp(&curve, &targets, r_frob.peak_entries, &mut pre_rng);
        assert_eq!(r_pre.solved_count, 10);
    }

    #[test]
    fn test_replay_determinism() {
        let mut r1 = SplitMix64::from_seed(4242);
        let specs1 = discover_fp2_curves("det", 10, 1, &mut r1);
        let f1 = Fp2::new(specs1[0].p);
        let recs1 = run_curve_all_arms(
            &f1,
            &specs1[0],
            10,
            &mut SplitMix64::from_seed(1),
            &mut SplitMix64::from_seed(2),
            3,
            &mut SplitMix64::from_seed(4),
            &mut SplitMix64::from_seed(5),
            &mut SplitMix64::from_seed(6),
        );

        let mut r2 = SplitMix64::from_seed(4242);
        let specs2 = discover_fp2_curves("det", 10, 1, &mut r2);
        let f2 = Fp2::new(specs2[0].p);
        let recs2 = run_curve_all_arms(
            &f2,
            &specs2[0],
            10,
            &mut SplitMix64::from_seed(1),
            &mut SplitMix64::from_seed(2),
            3,
            &mut SplitMix64::from_seed(4),
            &mut SplitMix64::from_seed(5),
            &mut SplitMix64::from_seed(6),
        );

        assert_eq!(compute_replay_digest(&recs1), compute_replay_digest(&recs2));
    }
}
