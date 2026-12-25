//! Generic finite-field arithmetic (`Fp`, `Fq2`, `Fq3`), exact base-field `OpCounters` (`ops30`),
//! `W`-lane Montgomery batch inversion, univariate polynomial rings `K[U]`, generalized elliptic
//! curves `y^2 = x^3 + a2 x^2 + a1 x + a0`, `O(log |K|)` 2-torsion splitting & `C_1` Ciani square
//! classification, and deterministic `SplitMix64` PRNG.

use std::fmt::Debug;
use std::hash::Hash;

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounters {
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
    pub fr_mul: u64,
    pub fr_inv: u64,
}

impl OpCounters {
    #[inline]
    pub fn ops30(&self) -> u64 {
        (self.fp_mul + self.fr_mul) + self.fp_sqr + 30 * (self.fp_inv + self.fr_inv)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn next_range(&mut self, low: u64, high_excl: u64) -> u64 {
        assert!(low < high_excl);
        low + (self.next_u64() % (high_excl - low))
    }
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 0..(s.saturating_sub(1)) {
            x = ((x as u128 * x as u128) % (n as u128)) as u64;
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

pub fn mod_pow_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = ((acc as u128 * base as u128) % (m as u128)) as u64;
        }
        exp >>= 1;
        if exp > 0 {
            base = ((base as u128 * base as u128) % (m as u128)) as u64;
        }
    }
    acc
}

pub fn largest_prime_factor_and_cofactor(mut n: u64) -> (u64, u64) {
    let orig = n;
    let mut best_p = 1u64;
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            best_p = d;
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        best_p = n;
    }
    (best_p, orig / best_p)
}

#[inline]
pub fn mod_inv_raw(a: u64, m: u64) -> Option<u64> {
    let a_red = a % m;
    if a_red == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = a_red as i128;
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
        Some((t + m as i128) as u64)
    } else {
        Some(t as u64)
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m { s - m } else { s }
}

#[inline]
pub fn mod_neg(a: u64, m: u64) -> u64 {
    if a == 0 { 0 } else { m - a }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

/// Fast Barrett-reduced prime field `F_p` (`5 <= p < 2^31`).
#[derive(Clone, Debug)]
pub struct Fp {
    pub p: u64,
    barrett_m: u64,
    q_odd: u64,
    s_two_adic: u32,
    c_ts_init: u64,
    qr_table: Vec<i8>, // Populated when p <= 1_100_000 for O(1) point-count legendre
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!((5..(1 << 31)).contains(&p) && (p & 1) == 1);
        let barrett_m = (((1u128) << 64) / (p as u128)) as u64;
        let mut q_odd = p - 1;
        let mut s_two_adic = 0u32;
        while (q_odd & 1) == 0 {
            q_odd >>= 1;
            s_two_adic += 1;
        }
        let mut z = 2u64;
        while mod_pow_u64(z, (p - 1) / 2, p) != p - 1 {
            z += 1;
        }
        let c_ts_init = mod_pow_u64(z, q_odd, p);
        let qr_table = if p <= 1_100_000 {
            let mut tbl = vec![-1i8; p as usize];
            tbl[0] = 0;
            for x in 1..=((p - 1) / 2) {
                let sq = ((x as u128 * x as u128) % (p as u128)) as usize;
                tbl[sq] = 1;
            }
            tbl
        } else {
            Vec::new()
        };
        Self {
            p,
            barrett_m,
            q_odd,
            s_two_adic,
            c_ts_init,
            qr_table,
        }
    }

    #[inline(always)]
    pub fn reduce_prod(&self, prod: u64) -> u64 {
        let q = (((prod as u128) * (self.barrett_m as u128)) >> 64) as u64;
        let mut r = prod - q * self.p;
        if r >= self.p {
            r -= self.p;
            if r >= self.p {
                r -= self.p;
            }
        }
        r
    }

    #[inline(always)]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }

    #[inline(always)]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { self.p + a - b }
    }

    #[inline(always)]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }

    #[inline]
    pub fn norm_i64(&self, v: i64) -> u64 {
        let r = v.rem_euclid(self.p as i64);
        r as u64
    }

    #[inline(always)]
    pub fn mul(&self, a: u64, b: u64, c: &mut OpCounters) -> u64 {
        c.fp_mul += 1;
        self.reduce_prod(a * b)
    }

    #[inline(always)]
    pub fn sqr(&self, a: u64, c: &mut OpCounters) -> u64 {
        c.fp_sqr += 1;
        self.reduce_prod(a * a)
    }

    #[inline]
    pub fn inv(&self, a: u64, c: &mut OpCounters) -> Option<u64> {
        if a == 0 {
            return None;
        }
        c.fp_inv += 1;
        mod_inv_raw(a, self.p)
    }

    pub fn pow(&self, mut base: u64, mut exp: u64, c: &mut OpCounters) -> u64 {
        let mut acc = 1u64;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base, c);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, c);
            }
        }
        acc
    }

    #[inline]
    pub fn legendre_fast(&self, a: u64, c: &mut OpCounters) -> i8 {
        if a == 0 {
            return 0;
        }
        if !self.qr_table.is_empty() {
            return self.qr_table[a as usize];
        }
        let r = self.pow(a, (self.p - 1) / 2, c);
        if r == 1 { 1 } else { -1 }
    }

    pub fn sqrt(&self, a: u64, c: &mut OpCounters) -> Option<u64> {
        if a == 0 {
            return Some(0);
        }
        if !self.qr_table.is_empty() && self.qr_table[a as usize] != 1 {
            return None;
        }
        if self.s_two_adic == 1 {
            let r = self.pow(a, (self.p + 1) / 4, c);
            if self.sqr(r, c) != a {
                return None;
            }
            let nr = self.neg(r);
            return Some(r.min(nr));
        }
        let w = self.pow(a, (self.q_odd - 1) / 2, c);
        let mut r = self.mul(a, w, c);
        let mut t = self.mul(r, w, c);
        let mut cc = self.c_ts_init;
        let mut m_exp = self.s_two_adic;
        while t != 1 {
            let mut i = 1u32;
            let mut tt = self.sqr(t, c);
            while tt != 1 {
                if i >= m_exp {
                    return None;
                }
                tt = self.sqr(tt, c);
                i += 1;
            }
            if i >= m_exp {
                return None;
            }
            let mut b = cc;
            for _ in 0..(m_exp - i - 1) {
                b = self.sqr(b, c);
            }
            r = self.mul(r, b, c);
            cc = self.sqr(b, c);
            t = self.mul(t, cc, c);
            m_exp = i;
        }
        let nr = self.neg(r);
        Some(r.min(nr))
    }
}

/// Unified finite-field interface over `K in {F_p, F_{q^2}, F_{q^3}}`.
pub trait KField: Clone + Debug + Send + Sync {
    type Elem: Copy + Clone + Eq + PartialEq + Hash + Debug + Default + Ord + Send + Sync;

    fn base_prime(&self) -> u64;
    fn ext_deg(&self) -> usize;
    fn card(&self) -> u64;
    fn zero(&self) -> Self::Elem;
    fn one(&self) -> Self::Elem;
    #[allow(clippy::wrong_self_convention)]
    fn from_u64(&self, v: u64) -> Self::Elem;
    #[allow(clippy::wrong_self_convention)]
    fn from_i64(&self, v: i64) -> Self::Elem;
    fn is_zero(&self, a: Self::Elem) -> bool;
    /// Returns `Some(u)` with `u in [0, q)` iff `a` lies in the base prime subfield `F_q` (`F_p`).
    fn as_base_fq(&self, a: Self::Elem) -> Option<u64>;
    /// Low 64-bit hash/tag for distinguished-point masks and deterministic random branching.
    fn low_u64(&self, a: Self::Elem) -> u64;
    fn sample_random(&self, rng: &mut SplitMix64) -> Self::Elem;
    fn nth_element(&self, idx: u64) -> Self::Elem;

    fn add(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem;
    fn sub(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem;
    fn neg(&self, a: Self::Elem) -> Self::Elem;
    fn mul(&self, a: Self::Elem, b: Self::Elem, c: &mut OpCounters) -> Self::Elem;
    fn sqr(&self, a: Self::Elem, c: &mut OpCounters) -> Self::Elem;
    fn inv(&self, a: Self::Elem, c: &mut OpCounters) -> Option<Self::Elem>;
    fn is_square(&self, a: Self::Elem, c: &mut OpCounters) -> bool;
    fn sqrt(&self, a: Self::Elem, c: &mut OpCounters) -> Option<Self::Elem>;

    fn pow(&self, mut base: Self::Elem, mut exp: u64, c: &mut OpCounters) -> Self::Elem {
        let mut acc = self.one();
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base, c);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, c);
            }
        }
        acc
    }
}

/// Montgomery batch inversion over any `KField`, skipping zero entries (`invs[i] = zero`).
pub fn batch_inv_k<K: KField>(
    k: &K,
    vals: &[K::Elem],
    prefix: &mut Vec<K::Elem>,
    invs: &mut Vec<K::Elem>,
    c: &mut OpCounters,
) {
    let n = vals.len();
    let z = k.zero();
    prefix.resize(n, z);
    invs.resize(n, z);
    let mut acc = k.one();
    let mut nz = 0usize;
    for i in 0..n {
        prefix[i] = acc;
        if !k.is_zero(vals[i]) {
            acc = if nz == 0 { vals[i] } else { k.mul(acc, vals[i], c) };
            nz += 1;
        }
    }
    if nz == 0 {
        return;
    }
    let mut inv_acc = k.inv(acc, c).expect("product of non-zero field elements invertible");
    let mut seen_nz = 0usize;
    for i in (0..n).rev() {
        if k.is_zero(vals[i]) {
            invs[i] = z;
        } else {
            seen_nz += 1;
            if seen_nz == nz {
                invs[i] = inv_acc;
            } else {
                invs[i] = k.mul(inv_acc, prefix[i], c);
                inv_acc = k.mul(inv_acc, vals[i], c);
            }
        }
    }
}

// ============================================================================
// 1. Prime-Field Implementation `Fp` (`m = 1`)
// ============================================================================

impl KField for Fp {
    type Elem = u64;

    #[inline]
    fn base_prime(&self) -> u64 {
        self.p
    }
    #[inline]
    fn ext_deg(&self) -> usize {
        1
    }
    #[inline]
    fn card(&self) -> u64 {
        self.p
    }
    #[inline]
    fn zero(&self) -> u64 {
        0
    }
    #[inline]
    fn one(&self) -> u64 {
        1
    }
    #[inline]
    fn from_u64(&self, v: u64) -> u64 {
        v % self.p
    }
    #[inline]
    fn from_i64(&self, v: i64) -> u64 {
        self.norm_i64(v)
    }
    #[inline]
    fn is_zero(&self, a: u64) -> bool {
        a == 0
    }
    #[inline]
    fn as_base_fq(&self, a: u64) -> Option<u64> {
        Some(a)
    }
    #[inline]
    fn low_u64(&self, a: u64) -> u64 {
        a
    }
    #[inline]
    fn sample_random(&self, rng: &mut SplitMix64) -> u64 {
        rng.next_range(0, self.p)
    }
    #[inline]
    fn nth_element(&self, idx: u64) -> u64 {
        idx % self.p
    }
    #[inline]
    fn add(&self, a: u64, b: u64) -> u64 {
        Fp::add(self, a, b)
    }
    #[inline]
    fn sub(&self, a: u64, b: u64) -> u64 {
        Fp::sub(self, a, b)
    }
    #[inline]
    fn neg(&self, a: u64) -> u64 {
        Fp::neg(self, a)
    }
    #[inline]
    fn mul(&self, a: u64, b: u64, c: &mut OpCounters) -> u64 {
        Fp::mul(self, a, b, c)
    }
    #[inline]
    fn sqr(&self, a: u64, c: &mut OpCounters) -> u64 {
        Fp::sqr(self, a, c)
    }
    #[inline]
    fn inv(&self, a: u64, c: &mut OpCounters) -> Option<u64> {
        Fp::inv(self, a, c)
    }
    #[inline]
    fn is_square(&self, a: u64, c: &mut OpCounters) -> bool {
        a == 0 || self.legendre_fast(a, c) == 1
    }
    #[inline]
    fn sqrt(&self, a: u64, c: &mut OpCounters) -> Option<u64> {
        Fp::sqrt(self, a, c)
    }
}

// ============================================================================
// 2. Quadratic Extension `Fq2 = F_q[delta] / (delta^2 + 1)` (`q == 3 mod 4`)
// ============================================================================

pub type Fq2Elem = (u64, u64);

#[derive(Clone, Debug)]
pub struct Fq2 {
    pub fp: Fp,
    pub q2: u64,
    q_odd: u64,
    s_two_adic: u32,
    c_ts_init: Fq2Elem,
}

impl Fq2 {
    pub fn new(q: u64) -> Self {
        assert!(is_prime_u64(q) && (q & 3) == 3 && q >= 7);
        let fp = Fp::new(q);
        let q2 = q * q;
        let mut q_odd = q2 - 1;
        let mut s_two_adic = 0u32;
        while (q_odd & 1) == 0 {
            q_odd >>= 1;
            s_two_adic += 1;
        }
        let mut tmp = Self {
            fp,
            q2,
            q_odd,
            s_two_adic,
            c_ts_init: (1, 0),
        };
        let mut c = OpCounters::default();
        let mut z = (1u64, 1u64);
        while tmp.is_square(z, &mut c) {
            z.0 = (z.0 + 1) % q;
            z.1 = (z.1 + 2) % q;
        }
        tmp.c_ts_init = tmp.pow(z, q_odd, &mut c);
        tmp
    }
}

impl KField for Fq2 {
    type Elem = Fq2Elem;

    #[inline]
    fn base_prime(&self) -> u64 {
        self.fp.p
    }
    #[inline]
    fn ext_deg(&self) -> usize {
        2
    }
    #[inline]
    fn card(&self) -> u64 {
        self.q2
    }
    #[inline]
    fn zero(&self) -> Fq2Elem {
        (0, 0)
    }
    #[inline]
    fn one(&self) -> Fq2Elem {
        (1, 0)
    }
    #[inline]
    fn from_u64(&self, v: u64) -> Fq2Elem {
        (v % self.fp.p, 0)
    }
    #[inline]
    fn from_i64(&self, v: i64) -> Fq2Elem {
        (self.fp.norm_i64(v), 0)
    }
    #[inline]
    fn is_zero(&self, a: Fq2Elem) -> bool {
        a.0 == 0 && a.1 == 0
    }
    #[inline]
    fn as_base_fq(&self, a: Fq2Elem) -> Option<u64> {
        if a.1 == 0 { Some(a.0) } else { None }
    }
    #[inline]
    fn low_u64(&self, a: Fq2Elem) -> u64 {
        a.0 ^ (a.1.wrapping_mul(0x9E37_79B9))
    }
    #[inline]
    fn sample_random(&self, rng: &mut SplitMix64) -> Fq2Elem {
        (rng.next_range(0, self.fp.p), rng.next_range(0, self.fp.p))
    }
    #[inline]
    fn nth_element(&self, idx: u64) -> Fq2Elem {
        let q = self.fp.p;
        (idx % q, (idx / q) % q)
    }
    #[inline]
    fn add(&self, a: Fq2Elem, b: Fq2Elem) -> Fq2Elem {
        (self.fp.add(a.0, b.0), self.fp.add(a.1, b.1))
    }
    #[inline]
    fn sub(&self, a: Fq2Elem, b: Fq2Elem) -> Fq2Elem {
        (self.fp.sub(a.0, b.0), self.fp.sub(a.1, b.1))
    }
    #[inline]
    fn neg(&self, a: Fq2Elem) -> Fq2Elem {
        (self.fp.neg(a.0), self.fp.neg(a.1))
    }
    #[inline]
    fn mul(&self, a: Fq2Elem, b: Fq2Elem, c: &mut OpCounters) -> Fq2Elem {
        // Karatsuba: 3 base-field muls instead of 4
        let v0 = self.fp.mul(a.0, b.0, c);
        let v1 = self.fp.mul(a.1, b.1, c);
        let s_a = self.fp.add(a.0, a.1);
        let s_b = self.fp.add(b.0, b.1);
        let vs = self.fp.mul(s_a, s_b, c);
        let re = self.fp.sub(v0, v1);
        let im = self.fp.sub(self.fp.sub(vs, v0), v1);
        (re, im)
    }
    #[inline]
    fn sqr(&self, a: Fq2Elem, c: &mut OpCounters) -> Fq2Elem {
        let apb = self.fp.add(a.0, a.1);
        let amb = self.fp.sub(a.0, a.1);
        let re = self.fp.mul(apb, amb, c);
        let a0b0 = self.fp.mul(a.0, a.1, c);
        let im = self.fp.add(a0b0, a0b0);
        (re, im)
    }
    #[inline]
    fn inv(&self, a: Fq2Elem, c: &mut OpCounters) -> Option<Fq2Elem> {
        if a == (0, 0) {
            return None;
        }
        let nrm = self.fp.add(self.fp.sqr(a.0, c), self.fp.sqr(a.1, c));
        let inrm = self.fp.inv(nrm, c)?;
        Some((
            self.fp.mul(a.0, inrm, c),
            self.fp.mul(self.fp.neg(a.1), inrm, c),
        ))
    }
    #[inline]
    fn is_square(&self, a: Fq2Elem, c: &mut OpCounters) -> bool {
        if a == (0, 0) {
            return true;
        }
        let nrm = self.fp.add(self.fp.sqr(a.0, c), self.fp.sqr(a.1, c));
        self.fp.legendre_fast(nrm, c) == 1
    }
    fn sqrt(&self, a: Fq2Elem, c: &mut OpCounters) -> Option<Fq2Elem> {
        if a == (0, 0) {
            return Some((0, 0));
        }
        if !self.is_square(a, c) {
            return None;
        }
        let w = self.pow(a, (self.q_odd - 1) / 2, c);
        let mut r = self.mul(a, w, c);
        let mut t = self.mul(r, w, c);
        let mut cc = self.c_ts_init;
        let mut m_exp = self.s_two_adic;
        while t != (1, 0) {
            let mut i = 1u32;
            let mut tt = self.sqr(t, c);
            while tt != (1, 0) {
                if i >= m_exp {
                    return None;
                }
                tt = self.sqr(tt, c);
                i += 1;
            }
            if i >= m_exp {
                return None;
            }
            let mut b = cc;
            for _ in 0..(m_exp - i - 1) {
                b = self.sqr(b, c);
            }
            r = self.mul(r, b, c);
            cc = self.sqr(b, c);
            t = self.mul(t, cc, c);
            m_exp = i;
        }
        let nr = self.neg(r);
        Some(r.min(nr))
    }
}

// ============================================================================
// 3. Cubic Extension `Fq3 = F_q[theta] / (theta^3 - c1*theta - c0)`
// ============================================================================

pub type Fq3Elem = [u64; 3];

#[derive(Clone, Debug)]
pub struct Fq3 {
    pub fp: Fp,
    pub c1: u64,
    pub c0: u64,
    pub q3: u64,
    pub theta_q: Fq3Elem,
    pub theta_q_sq: Fq3Elem,
    pub theta_q2: Fq3Elem,
    q_odd: u64,
    s_two_adic: u32,
    c_ts_init: Fq3Elem,
}

impl Fq3 {
    pub fn new(q: u64) -> Self {
        assert!(is_prime_u64(q) && q >= 7);
        let fp = Fp::new(q);
        let mut c = OpCounters::default();
        let mut found = None;
        'search: for c1 in 0..q {
            for c0 in 1..q {
                let mut has_root = false;
                for x in 0..q {
                    let x3 = fp.mul(fp.sqr(x, &mut c), x, &mut c);
                    let rhs = fp.add(fp.mul(c1, x, &mut c), c0);
                    if x3 == rhs {
                        has_root = true;
                        break;
                    }
                }
                if !has_root {
                    found = Some((c1, c0));
                    break 'search;
                }
            }
        }
        let (c1, c0) = found.expect("irreducible cubic over F_q");
        let q3 = q * q * q;
        let mut q_odd = q3 - 1;
        let mut s_two_adic = 0u32;
        while (q_odd & 1) == 0 {
            q_odd >>= 1;
            s_two_adic += 1;
        }
        let mut res = Self {
            fp,
            c1,
            c0,
            q3,
            theta_q: [0, 1, 0],
            theta_q_sq: [0, 0, 1],
            theta_q2: [0, 1, 0],
            q_odd,
            s_two_adic,
            c_ts_init: [1, 0, 0],
        };
        let tq = res.pow([0, 1, 0], q, &mut c);
        let tq_sq = res.sqr(tq, &mut c);
        let tq2 = res.pow(tq, q, &mut c);
        res.theta_q = tq;
        res.theta_q_sq = tq_sq;
        res.theta_q2 = tq2;
        let mut z = [1u64, 1, 0];
        while res.is_square(z, &mut c) {
            z[0] = (z[0] + 1) % q;
            z[1] = (z[1] + 2) % q;
            z[2] = (z[2] + 1) % q;
        }
        res.c_ts_init = res.pow(z, q_odd, &mut c);
        res
    }

    #[inline]
    pub fn scale(&self, k: u64, a: Fq3Elem, c: &mut OpCounters) -> Fq3Elem {
        [
            self.fp.mul(k, a[0], c),
            self.fp.mul(k, a[1], c),
            self.fp.mul(k, a[2], c),
        ]
    }

    #[inline]
    pub fn frob(&self, a: Fq3Elem, c: &mut OpCounters) -> Fq3Elem {
        let p1 = self.scale(a[1], self.theta_q, c);
        let p2 = self.scale(a[2], self.theta_q_sq, c);
        self.add([a[0], 0, 0], self.add(p1, p2))
    }

    #[inline]
    pub fn norm_fq(&self, a: Fq3Elem, c: &mut OpCounters) -> u64 {
        let aq = self.frob(a, c);
        let aq2 = self.frob(aq, c);
        let prod = self.mul(a, self.mul(aq, aq2, c), c);
        debug_assert_eq!(prod[1], 0);
        debug_assert_eq!(prod[2], 0);
        prod[0]
    }
}

impl KField for Fq3 {
    type Elem = Fq3Elem;

    #[inline]
    fn base_prime(&self) -> u64 {
        self.fp.p
    }
    #[inline]
    fn ext_deg(&self) -> usize {
        3
    }
    #[inline]
    fn card(&self) -> u64 {
        self.q3
    }
    #[inline]
    fn zero(&self) -> Fq3Elem {
        [0, 0, 0]
    }
    #[inline]
    fn one(&self) -> Fq3Elem {
        [1, 0, 0]
    }
    #[inline]
    fn from_u64(&self, v: u64) -> Fq3Elem {
        [v % self.fp.p, 0, 0]
    }
    #[inline]
    fn from_i64(&self, v: i64) -> Fq3Elem {
        [self.fp.norm_i64(v), 0, 0]
    }
    #[inline]
    fn is_zero(&self, a: Fq3Elem) -> bool {
        a[0] == 0 && a[1] == 0 && a[2] == 0
    }
    #[inline]
    fn as_base_fq(&self, a: Fq3Elem) -> Option<u64> {
        if a[1] == 0 && a[2] == 0 {
            Some(a[0])
        } else {
            None
        }
    }
    #[inline]
    fn low_u64(&self, a: Fq3Elem) -> u64 {
        a[0] ^ (a[1].wrapping_mul(0x9E37_79B9)) ^ (a[2].wrapping_mul(0xBF58_476D))
    }
    #[inline]
    fn sample_random(&self, rng: &mut SplitMix64) -> Fq3Elem {
        [
            rng.next_range(0, self.fp.p),
            rng.next_range(0, self.fp.p),
            rng.next_range(0, self.fp.p),
        ]
    }
    #[inline]
    fn nth_element(&self, idx: u64) -> Fq3Elem {
        let q = self.fp.p;
        [idx % q, (idx / q) % q, (idx / (q * q)) % q]
    }
    #[inline]
    fn add(&self, a: Fq3Elem, b: Fq3Elem) -> Fq3Elem {
        [
            self.fp.add(a[0], b[0]),
            self.fp.add(a[1], b[1]),
            self.fp.add(a[2], b[2]),
        ]
    }
    #[inline]
    fn sub(&self, a: Fq3Elem, b: Fq3Elem) -> Fq3Elem {
        [
            self.fp.sub(a[0], b[0]),
            self.fp.sub(a[1], b[1]),
            self.fp.sub(a[2], b[2]),
        ]
    }
    #[inline]
    fn neg(&self, a: Fq3Elem) -> Fq3Elem {
        [
            self.fp.neg(a[0]),
            self.fp.neg(a[1]),
            self.fp.neg(a[2]),
        ]
    }
    #[inline]
    fn mul(&self, a: Fq3Elem, b: Fq3Elem, c: &mut OpCounters) -> Fq3Elem {
        // Karatsuba-3: 6 muls + reduction
        let v0 = self.fp.mul(a[0], b[0], c);
        let v1 = self.fp.mul(a[1], b[1], c);
        let v2 = self.fp.mul(a[2], b[2], c);
        let t01 = self.fp.mul(self.fp.add(a[0], a[1]), self.fp.add(b[0], b[1]), c);
        let t02 = self.fp.mul(self.fp.add(a[0], a[2]), self.fp.add(b[0], b[2]), c);
        let t12 = self.fp.mul(self.fp.add(a[1], a[2]), self.fp.add(b[1], b[2]), c);

        let mut d0 = v0;
        let mut d1 = self.fp.sub(self.fp.sub(t01, v0), v1);
        let mut d2 = self.fp.add(self.fp.sub(self.fp.sub(t02, v0), v2), v1);
        let d3 = self.fp.sub(self.fp.sub(t12, v1), v2);
        let d4 = v2;

        // theta^3 = c1*theta + c0; theta^4 = c1*theta^2 + c0*theta
        let c1_d4 = self.fp.mul(self.c1, d4, c);
        let c0_d4 = self.fp.mul(self.c0, d4, c);
        let c1_d3 = self.fp.mul(self.c1, d3, c);
        let c0_d3 = self.fp.mul(self.c0, d3, c);
        d2 = self.fp.add(d2, c1_d4);
        d1 = self.fp.add(d1, self.fp.add(c0_d4, c1_d3));
        d0 = self.fp.add(d0, c0_d3);
        [d0, d1, d2]
    }
    #[inline]
    fn sqr(&self, a: Fq3Elem, c: &mut OpCounters) -> Fq3Elem {
        let s0 = self.fp.sqr(a[0], c);
        let s1 = self.fp.sqr(a[1], c);
        let s2 = self.fp.sqr(a[2], c);
        let a01 = self.fp.mul(a[0], a[1], c);
        let a02 = self.fp.mul(a[0], a[2], c);
        let a12 = self.fp.mul(a[1], a[2], c);
        let mut d0 = s0;
        let mut d1 = self.fp.add(a01, a01);
        let mut d2 = self.fp.add(self.fp.add(a02, a02), s1);
        let d3 = self.fp.add(a12, a12);
        let d4 = s2;
        let c1_d4 = self.fp.mul(self.c1, d4, c);
        let c0_d4 = self.fp.mul(self.c0, d4, c);
        let c1_d3 = self.fp.mul(self.c1, d3, c);
        let c0_d3 = self.fp.mul(self.c0, d3, c);
        d2 = self.fp.add(d2, c1_d4);
        d1 = self.fp.add(d1, self.fp.add(c0_d4, c1_d3));
        d0 = self.fp.add(d0, c0_d3);
        [d0, d1, d2]
    }
    #[inline]
    fn inv(&self, a: Fq3Elem, c: &mut OpCounters) -> Option<Fq3Elem> {
        if self.is_zero(a) {
            return None;
        }
        let aq = self.frob(a, c);
        let aq2 = self.frob(aq, c);
        let conj = self.mul(aq, aq2, c);
        let nrm = self.mul(a, conj, c)[0];
        let inv_nrm = self.fp.inv(nrm, c)?;
        Some(self.scale(inv_nrm, conj, c))
    }
    #[inline]
    fn is_square(&self, a: Fq3Elem, c: &mut OpCounters) -> bool {
        if self.is_zero(a) {
            return true;
        }
        let nrm = self.norm_fq(a, c);
        self.fp.legendre_fast(nrm, c) == 1
    }
    fn sqrt(&self, a: Fq3Elem, c: &mut OpCounters) -> Option<Fq3Elem> {
        if self.is_zero(a) {
            return Some([0, 0, 0]);
        }
        if !self.is_square(a, c) {
            return None;
        }
        if self.s_two_adic == 1 {
            let r = self.pow(a, (self.q3 + 1) / 4, c);
            let nr = self.neg(r);
            return Some(r.min(nr));
        }
        let w = self.pow(a, (self.q_odd - 1) / 2, c);
        let mut r = self.mul(a, w, c);
        let mut t = self.mul(r, w, c);
        let mut cc = self.c_ts_init;
        let mut m_exp = self.s_two_adic;
        while t != [1, 0, 0] {
            let mut i = 1u32;
            let mut tt = self.sqr(t, c);
            while tt != [1, 0, 0] {
                if i >= m_exp {
                    return None;
                }
                tt = self.sqr(tt, c);
                i += 1;
            }
            if i >= m_exp {
                return None;
            }
            let mut b = cc;
            for _ in 0..(m_exp - i - 1) {
                b = self.sqr(b, c);
            }
            r = self.mul(r, b, c);
            cc = self.sqr(b, c);
            t = self.mul(t, cc, c);
            m_exp = i;
        }
        let nr = self.neg(r);
        Some(r.min(nr))
    }
}

// ============================================================================
// 4. Univariate Polynomials `K[U]` & Generalized Elliptic Curves `GenCurve<K>`
// ============================================================================

pub fn poly_trim<K: KField>(k: &K, mut p: Vec<K::Elem>) -> Vec<K::Elem> {
    while p.len() > 1 && k.is_zero(*p.last().unwrap()) {
        p.pop();
    }
    if p.is_empty() {
        p.push(k.zero());
    }
    p
}

pub fn poly_add<K: KField>(k: &K, a: &[K::Elem], b: &[K::Elem]) -> Vec<K::Elem> {
    let len = a.len().max(b.len());
    let z = k.zero();
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        out.push(k.add(
            a.get(i).copied().unwrap_or(z),
            b.get(i).copied().unwrap_or(z),
        ));
    }
    poly_trim(k, out)
}

pub fn poly_sub<K: KField>(k: &K, a: &[K::Elem], b: &[K::Elem]) -> Vec<K::Elem> {
    let len = a.len().max(b.len());
    let z = k.zero();
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        out.push(k.sub(
            a.get(i).copied().unwrap_or(z),
            b.get(i).copied().unwrap_or(z),
        ));
    }
    poly_trim(k, out)
}

pub fn poly_neg<K: KField>(k: &K, a: &[K::Elem]) -> Vec<K::Elem> {
    poly_trim(k, a.iter().map(|&v| k.neg(v)).collect())
}

pub fn poly_mul<K: KField>(k: &K, a: &[K::Elem], b: &[K::Elem], c: &mut OpCounters) -> Vec<K::Elem> {
    if (a.len() == 1 && k.is_zero(a[0])) || (b.len() == 1 && k.is_zero(b[0])) {
        return vec![k.zero()];
    }
    let mut out = vec![k.zero(); a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if k.is_zero(av) {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            if !k.is_zero(bv) {
                let prod = k.mul(av, bv, c);
                out[i + j] = k.add(out[i + j], prod);
            }
        }
    }
    poly_trim(k, out)
}

pub fn poly_divmod<K: KField>(
    k: &K,
    a: &[K::Elem],
    b: &[K::Elem],
    c: &mut OpCounters,
) -> (Vec<K::Elem>, Vec<K::Elem>) {
    let mut rem = poly_trim(k, a.to_vec());
    let div = poly_trim(k, b.to_vec());
    assert!(!(div.len() == 1 && k.is_zero(div[0])));
    if rem.len() < div.len() {
        return (vec![k.zero()], rem);
    }
    let inv_lead = k.inv(*div.last().unwrap(), c).unwrap();
    let mut quo = vec![k.zero(); rem.len() - div.len() + 1];
    let mut guard = 0usize;
    while rem.len() >= div.len() && !(rem.len() == 1 && k.is_zero(rem[0])) {
        guard += 1;
        assert!(guard <= a.len() + 4);
        let shift = rem.len() - div.len();
        let fac = k.mul(*rem.last().unwrap(), inv_lead, c);
        quo[shift] = fac;
        for i in 0..div.len() {
            let prod = k.mul(fac, div[i], c);
            rem[shift + i] = k.sub(rem[shift + i], prod);
        }
        rem = poly_trim(k, rem);
    }
    (poly_trim(k, quo), rem)
}

pub fn poly_monic<K: KField>(k: &K, a: &[K::Elem], c: &mut OpCounters) -> Vec<K::Elem> {
    let p = poly_trim(k, a.to_vec());
    if p.len() == 1 && k.is_zero(p[0]) {
        return p;
    }
    let lead = *p.last().unwrap();
    if lead == k.one() {
        return p;
    }
    let inv = k.inv(lead, c).unwrap();
    p.into_iter().map(|v| k.mul(v, inv, c)).collect()
}

pub type XgcdTriple<E> = (Vec<E>, Vec<E>, Vec<E>);

pub fn poly_xgcd<K: KField>(
    k: &K,
    a: &[K::Elem],
    b: &[K::Elem],
    c: &mut OpCounters,
) -> XgcdTriple<K::Elem> {
    let mut old_r = poly_trim(k, a.to_vec());
    let mut r = poly_trim(k, b.to_vec());
    let mut old_s = vec![k.one()];
    let mut s = vec![k.zero()];
    let mut old_t = vec![k.zero()];
    let mut t = vec![k.one()];
    let mut guard = 0usize;
    while !(r.len() == 1 && k.is_zero(r[0])) {
        guard += 1;
        assert!(guard <= a.len() + b.len() + 8);
        let (quo, rem) = poly_divmod(k, &old_r, &r, c);
        old_r = r;
        r = rem;
        let qs = poly_mul(k, &quo, &s, c);
        let ns = poly_sub(k, &old_s, &qs);
        old_s = s;
        s = ns;
        let qt = poly_mul(k, &quo, &t, c);
        let nt = poly_sub(k, &old_t, &qt);
        old_t = t;
        t = nt;
    }
    let inv = k.inv(*old_r.last().unwrap(), c).unwrap();
    let g = old_r.into_iter().map(|v| k.mul(v, inv, c)).collect();
    let u = old_s.into_iter().map(|v| k.mul(v, inv, c)).collect();
    let v = old_t.into_iter().map(|v| k.mul(v, inv, c)).collect();
    (g, u, v)
}

pub fn poly_pow_mod<K: KField>(
    k: &K,
    base: &[K::Elem],
    mut exp: u64,
    modulus: &[K::Elem],
    c: &mut OpCounters,
) -> Vec<K::Elem> {
    let mut acc = vec![k.one()];
    let (_, mut cur) = poly_divmod(k, base, modulus, c);
    while exp > 0 {
        if (exp & 1) == 1 {
            let prod = poly_mul(k, &acc, &cur, c);
            let (_, rem) = poly_divmod(k, &prod, modulus, c);
            acc = rem;
        }
        exp >>= 1;
        if exp > 0 {
            let sq = poly_mul(k, &cur, &cur, c);
            let (_, rem) = poly_divmod(k, &sq, modulus, c);
            cur = rem;
        }
    }
    acc
}

/// Generalized Weierstrass curve `y^2 = x^3 + a2 x^2 + a1 x + a0` over `K`.
#[derive(Clone, Debug)]
pub struct GenCurve<K: KField> {
    pub k: K,
    pub a2: K::Elem,
    pub a1: K::Elem,
    pub a0: K::Elem,
}

pub type KPoint<E> = Option<(E, E)>;

impl<K: KField> GenCurve<K> {
    pub fn short_weierstrass(k: K, a: K::Elem, b: K::Elem) -> Self {
        let a2 = k.zero();
        Self {
            k,
            a2,
            a1: a,
            a0: b,
        }
    }

    #[inline]
    pub fn eval_rhs(&self, x: K::Elem, c: &mut OpCounters) -> K::Elem {
        let t = self.k.add(x, self.a2);
        let t2 = self.k.add(self.k.mul(t, x, c), self.a1);
        self.k.add(self.k.mul(t2, x, c), self.a0)
    }

    /// Computes `j_invariant` for short-Weierstrass `a2 == 0` (`None` if singular).
    pub fn j_invariant_short(&self, c: &mut OpCounters) -> Option<K::Elem> {
        assert!(self.k.is_zero(self.a2));
        let a3 = self.k.mul(self.k.sqr(self.a1, c), self.a1, c);
        let four_a3 = self.k.mul(self.k.from_u64(4), a3, c);
        let t27_b2 = self.k.mul(self.k.from_u64(27), self.k.sqr(self.a0, c), c);
        let den = self.k.add(four_a3, t27_b2);
        let iden = self.k.inv(den, c)?;
        let num = self.k.mul(self.k.from_u64(1728), four_a3, c);
        Some(self.k.mul(num, iden, c))
    }

    pub fn double(&self, pt: KPoint<K::Elem>, c: &mut OpCounters) -> KPoint<K::Elem> {
        let (x, y) = pt?;
        if self.k.is_zero(y) {
            return None;
        }
        let x2 = self.k.sqr(x, c);
        let three_x2 = self.k.add(self.k.add(x2, x2), x2);
        let two_a2_x = if self.k.is_zero(self.a2) {
            self.k.zero()
        } else {
            let a2x = self.k.mul(self.a2, x, c);
            self.k.add(a2x, a2x)
        };
        let num = self.k.add(self.k.add(three_x2, two_a2_x), self.a1);
        let den = self.k.add(y, y);
        let lam = self.k.mul(num, self.k.inv(den, c)?, c);
        let x3 = self.k.sub(self.k.sub(self.k.sqr(lam, c), self.a2), self.k.add(x, x));
        let y3 = self.k.sub(self.k.mul(lam, self.k.sub(x, x3), c), y);
        Some((x3, y3))
    }

    pub fn add(&self, p1: KPoint<K::Elem>, p2: KPoint<K::Elem>, c: &mut OpCounters) -> KPoint<K::Elem> {
        match (p1, p2) {
            (None, q) => q,
            (p, None) => p,
            (Some((x1, y1)), Some((x2, y2))) => {
                if x1 == x2 {
                    if self.k.is_zero(self.k.add(y1, y2)) {
                        None
                    } else {
                        self.double(Some((x1, y1)), c)
                    }
                } else {
                    let num = self.k.sub(y2, y1);
                    let den = self.k.sub(x2, x1);
                    let lam = self.k.mul(num, self.k.inv(den, c)?, c);
                    let x3 = self.k.sub(self.k.sub(self.k.sub(self.k.sqr(lam, c), self.a2), x1), x2);
                    let y3 = self.k.sub(self.k.mul(lam, self.k.sub(x1, x3), c), y1);
                    Some((x3, y3))
                }
            }
        }
    }

    pub fn mul(&self, mut n: u64, mut cur: KPoint<K::Elem>, c: &mut OpCounters) -> KPoint<K::Elem> {
        let mut acc = None;
        while n > 0 {
            if (n & 1) == 1 {
                acc = self.add(acc, cur, c);
            }
            n >>= 1;
            if n > 0 {
                cur = self.double(cur, c);
            }
        }
        acc
    }

    /// Exact `O(|K|)` norm-character point count `#E(K)` (zero BSGS).
    pub fn count_points(&self, c: &mut OpCounters) -> u64 {
        let card = self.k.card();
        let mut cnt = 1u64;
        for idx in 0..card {
            let x = self.k.nth_element(idx);
            let rhs = self.eval_rhs(x, c);
            if self.k.is_zero(rhs) {
                cnt += 1;
            } else if self.k.is_square(rhs, c) {
                cnt += 2;
            }
        }
        cnt
    }

    /// `O(log |K|)` 2-torsion splitting & Ciani / Legendre `C_1`-square test on short-Weierstrass `E`:
    /// Returns `(num_rational_2torsion_roots, passes_c1_square_test)`.
    /// Direct 2-torsion Ciani `(2,2,2)` / Legendre `(2,2)` gluing requires all `3` roots `e1, e2, e3`
    /// of `f(x) = x^3 + a x + b` to lie in `K` AND at least one ordered difference `e_j - e_i`
    /// (allowing Legendre root permutation `y^2 = X (X - (e_j - e_i))(X - (e_k - e_i))` with
    /// `C_1 = e_j - e_i = gamma^2 in (K^*)^2`) to be a square in `K^*`.
    pub fn two_torsion_c1_square_status(&self, c: &mut OpCounters) -> (usize, bool) {
        assert!(self.k.is_zero(self.a2));
        let f3 = vec![self.a0, self.a1, self.k.zero(), self.k.one()];
        let x_poly = vec![self.k.zero(), self.k.one()];
        let xq = poly_pow_mod(&self.k, &x_poly, self.k.card(), &f3, c);
        let xq_minus_x = poly_sub(&self.k, &xq, &x_poly);
        let (g, _, _) = poly_xgcd(&self.k, &f3, &xq_minus_x, c);
        let deg = g.len() - 1;
        if deg < 3 {
            return (deg, false);
        }
        // All 3 roots lie in K! Find one root r1 via Cantor-Zassenhaus quadratic split of f3'(x) or depressed solve:
        // Since x^3 + a1 x + a0 splits completely over K, for random shift s in K, gcd((x + s)^{(|K|-1)/2} - 1, f3)
        // isolates a linear factor in O(log |K|) expected operations.
        let half = (self.k.card() - 1) / 2;
        let mut rng = SplitMix64::new(0xC1A4_1234_5678_9ABC ^ self.k.card());
        let mut root1 = None;
        for _ in 0..64 {
            let s = self.k.sample_random(&mut rng);
            let lin = vec![s, self.k.one()];
            let pw = poly_pow_mod(&self.k, &lin, half, &f3, c);
            let pw_m1 = poly_sub(&self.k, &pw, &[self.k.one()]);
            let (gg, _, _) = poly_xgcd(&self.k, &f3, &pw_m1, c);
            if gg.len() == 2 {
                root1 = Some(self.k.neg(gg[0]));
                break;
            } else if gg.len() == 3 {
                let (quo, _) = poly_divmod(&self.k, &f3, &gg, c);
                if quo.len() == 2 {
                    root1 = Some(self.k.neg(quo[0]));
                    break;
                }
            }
        }
        let Some(e1) = root1 else {
            return (3, false);
        };
        // Factor f3(x) = (x - e1)(x^2 + e1 x + (e1^2 + a1))
        let q_c1 = e1;
        let q_c0 = self.k.add(self.k.sqr(e1, c), self.a1);
        let disc = self.k.sub(self.k.sqr(q_c1, c), self.k.mul(self.k.from_u64(4), q_c0, c));
        let Some(sq) = self.k.sqrt(disc, c) else {
            return (3, false);
        };
        let inv2 = self.k.inv(self.k.from_u64(2), c).unwrap();
        let e2 = self.k.mul(self.k.sub(sq, q_c1), inv2, c);
        let e3 = self.k.mul(self.k.sub(self.k.neg(q_c1), sq), inv2, c);
        // Check canonical first-root C_1 = e2 - e1 square test (note -1 is QNR in F_q / F_{q^3} for q == 3 mod 4;
        // requiring BOTH u1 = e2 - e1 and u2 = e3 - e1 to be squares for V_4 Ciani / HLP):
        let mut sq_pairs = 0usize;
        for &(ra, rb, rc) in &[(e1, e2, e3), (e2, e3, e1), (e3, e1, e2)] {
            let d1 = self.k.sub(rb, ra);
            let d2 = self.k.sub(rc, ra);
            if self.k.is_square(d1, c) && self.k.is_square(d2, c) {
                sq_pairs += 1;
            }
        }
        (3, sq_pairs > 0)
    }

    /// Deterministically finds the first generator `G` of the prime-`r` subgroup (`#E = cofactor * r`).
    pub fn find_prime_subgroup_generator(
        &self,
        r: u64,
        cofactor: u64,
        c: &mut OpCounters,
    ) -> (K::Elem, K::Elem) {
        let card = self.k.card();
        for idx in 1..card {
            let x = self.k.nth_element(idx);
            let rhs = self.eval_rhs(x, c);
            if self.k.is_zero(rhs) {
                continue;
            }
            if let Some(y) = self.k.sqrt(rhs, c) {
                if let Some(g) = self.mul(cofactor, Some((x, y)), c) {
                    if self.mul(r, Some(g), c).is_none() {
                        return g;
                    }
                }
            }
        }
        panic!("no subgroup generator of prime order r={r} found");
    }
}
