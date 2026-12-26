//! Exact counted field tower F_p -> F_{p^2} -> F_{p^6} and generic polynomials.

use std::cell::Cell;

use crate::rng::SplitMix64;

/// Harness price of one F_p inversion in F_p multiplications (matches jv_cover/jv_sieve).
pub const FP_INV_MULS: u64 = 16;
pub const FP_INV_ADDS: u64 = 16;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCount {
    pub fp_muls: u64,
    pub fp_adds: u64,
    pub native_ops: u64,
}

impl OpCount {
    pub const ZERO: Self = Self {
        fp_muls: 0,
        fp_adds: 0,
        native_ops: 0,
    };

    pub fn add_assign(&mut self, other: OpCount) {
        self.fp_muls = self.fp_muls.saturating_add(other.fp_muls);
        self.fp_adds = self.fp_adds.saturating_add(other.fp_adds);
        self.native_ops = self.native_ops.saturating_add(other.native_ops);
    }

    pub fn sub(self, start: OpCount) -> OpCount {
        OpCount {
            fp_muls: self.fp_muls.saturating_sub(start.fp_muls),
            fp_adds: self.fp_adds.saturating_sub(start.fp_adds),
            native_ops: self.native_ops.saturating_sub(start.native_ops),
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct Counters {
    muls: Cell<u64>,
    adds: Cell<u64>,
    native: Cell<u64>,
}

impl Counters {
    pub fn new() -> Self {
        Self::default()
    }
    #[inline]
    pub fn mul(&self, k: u64) {
        self.muls.set(self.muls.get() + k);
    }
    #[inline]
    pub fn add(&self, k: u64) {
        self.adds.set(self.adds.get() + k);
    }
    #[inline]
    pub fn native(&self, k: u64) {
        self.native.set(self.native.get() + k);
    }
    pub fn snapshot(&self) -> OpCount {
        OpCount {
            fp_muls: self.muls.get(),
            fp_adds: self.adds.get(),
            native_ops: self.native.get(),
        }
    }
    pub fn reset(&self) {
        self.muls.set(0);
        self.adds.set(0);
        self.native.set(0);
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    if p < (1u64 << 31) {
        (a * b) % p
    } else {
        ((a as u128 * b as u128) % p as u128) as u64
    }
}

pub fn pow_mod(mut a: u64, mut e: u128, p: u64) -> u64 {
    let mut acc = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            acc = fp_mul(acc, a, p);
        }
        e >>= 1;
        if e > 0 {
            a = fp_mul(a, a, p);
        }
    }
    acc
}

pub fn inv_mod(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p), "inverse of zero mod {p}");
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    debug_assert_eq!(r, 1);
    if t < 0 { (t + p as i128) as u64 } else { t as u64 }
}

#[allow(dead_code)]
pub fn mod_mul_u128(a: u128, b: u128, m: u128) -> u128 {
    // Russian peasant / 64-bit safe since m < 2^64 for all our prime subgroup orders l.
    debug_assert!(m <= u64::MAX as u128);
    ((a % m) * (b % m)) % m
}

pub fn pow_mod_u64(mut a: u64, mut e: u64, m: u64) -> u64 {
    let mut acc = 1u64;
    a %= m;
    while e > 0 {
        if e & 1 == 1 {
            acc = ((acc as u128 * a as u128) % m as u128) as u64;
        }
        e >>= 1;
        if e > 0 {
            a = ((a as u128 * a as u128) % m as u128) as u64;
        }
    }
    acc
}

/// Deterministic Miller-Rabin primality test exact for all 64-bit integers.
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
    let s = d.trailing_zeros();
    d >>= s;
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = ((x as u128 * x as u128) % n as u128) as u64;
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

pub fn isqrt_u128(n: u128) -> u128 {
    if n == 0 {
        return 0;
    }
    let mut x = (n as f64).sqrt() as u128;
    if x == 0 {
        x = 1;
    }
    loop {
        let nx = (x + n / x) >> 1;
        if nx >= x {
            break;
        }
        x = nx;
    }
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

// ── Field trait ──────────────────────────────────────────────────────────

pub trait Fld {
    type E: Copy + Eq + std::fmt::Debug;
    fn zero(&self) -> Self::E;
    fn one(&self) -> Self::E;
    fn add(&self, a: &Self::E, b: &Self::E) -> Self::E;
    fn sub(&self, a: &Self::E, b: &Self::E) -> Self::E;
    fn neg(&self, a: &Self::E) -> Self::E;
    fn mul(&self, a: &Self::E, b: &Self::E) -> Self::E;
    fn inv(&self, a: &Self::E) -> Self::E;
    fn is_zero(&self, a: &Self::E) -> bool {
        *a == self.zero()
    }
}

// ── F_{p^2} = F_p[t] / (t^2 - w) ─────────────────────────────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default, PartialOrd, Ord)]
pub struct E2(pub [u64; 2]);

impl E2 {
    pub const ZERO: E2 = E2([0, 0]);
    pub const ONE: E2 = E2([1, 0]);
    #[inline]
    pub fn in_fp(&self) -> bool {
        self.0[1] == 0
    }
}

#[derive(Clone, Debug)]
pub struct Fq {
    pub p: u64,
    pub w: u64,
    pub barrett_m: u64,
    pub cnt: Counters,
}

impl Fq {
    pub fn new(p: u64) -> Self {
        assert!(p > 3 && p % 2 == 1, "expected odd prime p > 3");
        let w = (2..p)
            .find(|&w| pow_mod(w, ((p - 1) / 2) as u128, p) != 1)
            .expect("quadratic non-residue exists");
        Self {
            p,
            w,
            barrett_m: (1u64 << 32) / p,
            cnt: Counters::new(),
        }
    }

    #[inline(always)]
    pub fn mul_fp_fast(&self, a: u64, b: u64) -> u64 {
        let x = a * b;
        let q = (x * self.barrett_m) >> 32;
        let r = x - q * self.p;
        if r >= self.p { r - self.p } else { r }
    }

    #[allow(clippy::wrong_self_convention)]
    pub fn from_fp(&self, x: u64) -> E2 {
        E2([x % self.p, 0])
    }

    #[allow(dead_code)]
    pub fn scale_fp(&self, a: &E2, k: u64) -> E2 {
        self.cnt.mul(2);
        E2([fp_mul(a.0[0], k, self.p), fp_mul(a.0[1], k, self.p)])
    }

    pub fn sq(&self, a: &E2) -> E2 {
        self.mul(a, a)
    }

    #[allow(dead_code)]
    pub fn conj(&self, a: &E2) -> E2 {
        self.cnt.add(1);
        E2([a.0[0], if a.0[1] == 0 { 0 } else { self.p - a.0[1] }])
    }

    pub fn norm_fp(&self, a: &E2) -> u64 {
        self.cnt.mul(3);
        self.cnt.add(1);
        let a0sq = fp_mul(a.0[0], a.0[0], self.p);
        let a1sq = fp_mul(a.0[1], a.0[1], self.p);
        fp_sub(a0sq, fp_mul(self.w, a1sq, self.p), self.p)
    }

    pub fn order(&self) -> u128 {
        (self.p as u128) * (self.p as u128) - 1
    }

    pub fn pow(&self, a: &E2, mut e: u128) -> E2 {
        let mut base = *a;
        let mut acc = E2::ONE;
        while e > 0 {
            if e & 1 == 1 {
                acc = self.mul(&acc, &base);
            }
            e >>= 1;
            if e > 0 {
                base = self.sq(&base);
            }
        }
        acc
    }

    pub fn is_square(&self, a: &E2) -> bool {
        if *a == E2::ZERO {
            return true;
        }
        // Fast norm criterion: a is a square in F_{p^2} iff N(a) is a square in F_p!
        let n = self.norm_fp(a);
        self.cnt.mul(2 * (64 - self.p.leading_zeros() as u64));
        pow_mod(n, ((self.p - 1) / 2) as u128, self.p) == 1
    }

    pub fn random(&self, rng: &mut SplitMix64) -> E2 {
        E2([rng.gen_range_u64(self.p), rng.gen_range_u64(self.p)])
    }

    pub fn sqrt(&self, a: &E2, rng: &mut SplitMix64) -> Option<E2> {
        if *a == E2::ZERO {
            return Some(E2::ZERO);
        }
        if !self.is_square(a) {
            return None;
        }
        let q1 = self.order();
        let s = q1.trailing_zeros();
        let odd = q1 >> s;
        let z = loop {
            let z = self.random(rng);
            if z != E2::ZERO && !self.is_square(&z) {
                break z;
            }
        };
        let mut m = s;
        let mut c = self.pow(&z, odd);
        let mut t = self.pow(a, odd);
        let mut r = self.pow(a, odd.div_ceil(2));
        while t != E2::ONE {
            let mut i = 0u32;
            let mut tt = t;
            while tt != E2::ONE {
                tt = self.sq(&tt);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sq(&b);
            }
            m = i;
            c = self.sq(&b);
            t = self.mul(&t, &c);
            r = self.mul(&r, &b);
        }
        Some(r)
    }
}

impl Fld for Fq {
    type E = E2;
    fn zero(&self) -> E2 {
        E2::ZERO
    }
    fn one(&self) -> E2 {
        E2::ONE
    }
    fn add(&self, a: &E2, b: &E2) -> E2 {
        self.cnt.add(2);
        E2([fp_add(a.0[0], b.0[0], self.p), fp_add(a.0[1], b.0[1], self.p)])
    }
    fn sub(&self, a: &E2, b: &E2) -> E2 {
        self.cnt.add(2);
        E2([fp_sub(a.0[0], b.0[0], self.p), fp_sub(a.0[1], b.0[1], self.p)])
    }
    fn neg(&self, a: &E2) -> E2 {
        self.cnt.add(2);
        E2([
            if a.0[0] == 0 { 0 } else { self.p - a.0[0] },
            if a.0[1] == 0 { 0 } else { self.p - a.0[1] },
        ])
    }
    /// Schoolbook F_{p^2} product: 4 products + 1 omega scaling = 5 F_p mults, 2 F_p adds.
    fn mul(&self, a: &E2, b: &E2) -> E2 {
        self.cnt.mul(5);
        self.cnt.add(2);
        let p = self.p;
        let r0 = fp_add(
            self.mul_fp_fast(a.0[0], b.0[0]),
            self.mul_fp_fast(self.w, self.mul_fp_fast(a.0[1], b.0[1])),
            p,
        );
        let r1 = fp_add(
            self.mul_fp_fast(a.0[0], b.0[1]),
            self.mul_fp_fast(a.0[1], b.0[0]),
            p,
        );
        E2([r0, r1])
    }
    /// Exact norm inverse: 3 (norm) + 16 (F_p inv) + 2 (scale) = 21 F_p mults.
    fn inv(&self, a: &E2) -> E2 {
        debug_assert!(*a != E2::ZERO, "inverse of zero in F_{{p^2}}");
        let n = self.norm_fp(a);
        self.cnt.mul(FP_INV_MULS + 2);
        self.cnt.add(FP_INV_ADDS + 1);
        let ni = inv_mod(n, self.p);
        let neg_a1 = if a.0[1] == 0 { 0 } else { self.p - a.0[1] };
        E2([fp_mul(a.0[0], ni, self.p), fp_mul(neg_a1, ni, self.p)])
    }
}

// ── F_{p^6} = F_{p^2}[u] / (u^3 - s) ─────────────────────────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default, PartialOrd, Ord)]
pub struct E6(pub [E2; 3]);

impl E6 {
    pub const ZERO: E6 = E6([E2::ZERO, E2::ZERO, E2::ZERO]);
    pub const ONE: E6 = E6([E2::ONE, E2::ZERO, E2::ZERO]);
    #[inline]
    pub fn in_fq(&self) -> bool {
        self.0[1] == E2::ZERO && self.0[2] == E2::ZERO
    }
}

#[derive(Clone, Debug)]
pub struct Fq3 {
    pub f: Fq,
    pub s: E2,
    pub zeta: E2,
    pub zeta2: E2,
}

impl Fq3 {
    pub fn new(p: u64) -> Self {
        assert!(p > 3 && !p.is_multiple_of(3));
        let f = Fq::new(p);
        let q1 = f.order();
        let base_limit = if p % 3 == 1 { p } else { 1 };
        let base_candidates = (1..base_limit).map(|x| E2([x, 0]));
        let ext_candidates = (1..p).flat_map(|y| (0..p).map(move |x| E2([x, y])));
        let s = base_candidates
            .chain(ext_candidates)
            .find(|cand| *cand != E2::ZERO && f.pow(cand, q1 / 3) != E2::ONE)
            .expect("cubic non-residue exists in F_{p^2}");
        let zeta = f.pow(&s, q1 / 3);
        let zeta2 = f.mul(&zeta, &zeta);
        f.cnt.reset();
        Self { f, s, zeta, zeta2 }
    }

    pub fn snapshot(&self) -> OpCount {
        self.f.cnt.snapshot()
    }

    #[allow(dead_code)]
    pub fn reset_cnt(&self) {
        self.f.cnt.reset();
    }

    #[allow(clippy::wrong_self_convention)]
    pub fn from_fq(&self, x: E2) -> E6 {
        E6([x, E2::ZERO, E2::ZERO])
    }

    #[allow(clippy::wrong_self_convention)]
    pub fn from_fp(&self, x: u64) -> E6 {
        self.from_fq(self.f.from_fp(x))
    }

    pub fn scale(&self, a: &E6, k: &E2) -> E6 {
        E6([
            self.f.mul(&a.0[0], k),
            self.f.mul(&a.0[1], k),
            self.f.mul(&a.0[2], k),
        ])
    }

    pub fn sq(&self, a: &E6) -> E6 {
        self.mul(a, a)
    }

    /// q-Frobenius x -> x^{p^2}: 2 F_{p^2} mults = 10 F_p mults.
    pub fn sigma(&self, a: &E6) -> E6 {
        E6([
            a.0[0],
            self.f.mul(&a.0[1], &self.zeta),
            self.f.mul(&a.0[2], &self.zeta2),
        ])
    }

    /// Relative norm N_{F_{q^3}/F_q}(a) = a * sigma(a) * sigma^2(a) in F_{p^2}.
    pub fn norm_to_fq(&self, a: &E6) -> E2 {
        let s1 = self.sigma(a);
        let s2 = self.sigma(&s1);
        let b = self.mul(&s1, &s2);
        let n = self.mul(a, &b);
        debug_assert!(n.in_fq());
        n.0[0]
    }

    #[allow(dead_code)]
    pub fn order_u128(&self) -> u128 {
        (self.f.p as u128).pow(6) - 1
    }

    pub fn pow(&self, a: &E6, mut e: u128) -> E6 {
        let mut base = *a;
        let mut acc = E6::ONE;
        while e > 0 {
            if e & 1 == 1 {
                acc = self.mul(&acc, &base);
            }
            e >>= 1;
            if e > 0 {
                base = self.sq(&base);
            }
        }
        acc
    }

    /// Fast Frobenius-norm quadratic residuosity test in F_{p^6}:
    /// a^{(q^3 - 1)/2} = N_{F_{q^3}/F_q}(a)^{(q - 1)/2}.
    pub fn is_square(&self, a: &E6) -> bool {
        if *a == E6::ZERO {
            return true;
        }
        let n = self.norm_to_fq(a);
        self.f.is_square(&n)
    }

    pub fn random(&self, rng: &mut SplitMix64) -> E6 {
        E6([
            self.f.random(rng),
            self.f.random(rng),
            self.f.random(rng),
        ])
    }

    /// Fast square root in F_{p^6} using relative norm + Tonelli-Shanks in F_{p^6}.
    /// Note: since a^{(q^3-1)/2} = N(a)^{(q-1)/2}, we first test residuosity in O(1) norms,
    /// then lift via the Frobenius shortcut a^{(q^3+1)/...} or Tonelli-Shanks.
    pub fn sqrt(&self, a: &E6, rng: &mut SplitMix64) -> Option<E6> {
        if *a == E6::ZERO {
            return Some(E6::ZERO);
        }
        if !self.is_square(a) {
            return None;
        }
        // Frobenius-accelerated Cipolla/Tonelli shortcut:
        // Write a = b^2. Note N(a) = N(b)^2 in F_q, so find r = sqrt(N(a)) in F_q!
        // Actually direct Frobenius chain for a^{(q^3-1)/...} via Tonelli-Shanks:
        // Wait: (q^3 - 1) = (q^2 + q + 1)(q - 1). Since q^2 + q + 1 is odd, the 2-part of
        // q^3 - 1 equals the 2-part of q - 1!
        // Let q - 1 = 2^s * u (u odd). Then a^{u * (q^2+q+1)} = N(a)^u in F_q!!
        // So computing t = a^{odd} = N(a)^u takes ONLY ONE norm + F_q exponentiation!!
        // AND r_0 = a^{(odd + 1)/2}: write (q^2+q+1) * u + 1 = 2 * e.
        // Specifically: q^2 + q + 1 = 2 * ((q^2 + q)/2) + 1.
        // Wait: u * (q^2 + q + 1) + 1 = u * (q^2 + q) + (u + 1).
        // Therefore a^{(odd+1)/2} = (a^{q^2} * a^q)^{u/2? no} = (sigma(a)*sigma^2(a))^{(u-1)/2}?
        // Even cleaner: (u*(q^2+q) + (u+1)) / 2 = u * ((q^2+q)/2) + (u+1)/2.
        // Note (q^2+q)/2 = q * ((q+1)/2), so a^{u*(q^2+q)/2} = sigma(a)^{u*(q+1)/2}
        // Wait: (q+1)/2 is integer since q is odd! Let k = (q+1)/2:
        // a^{q * k} = sigma(a)^k, and (sigma(a)^k)^u!
        // Let's verify: 2 * (u * q * (q+1)/2 + (u+1)/2) = u*(q^2 + q) + u + 1 = u*(q^2+q+1) + 1 = odd + 1!
        // EXACT! And since t = N(a)^u lives ENTIRELY in F_q, the entire Tonelli-Shanks loop
        // runs in F_q (using a non-square z in F_q, which is ALSO non-square in F_{q^3} because
        // q^2 + q + 1 is odd)!!
        let q = (self.f.p as u128) * (self.f.p as u128);
        let q1 = q - 1;
        let s = q1.trailing_zeros();
        let u = q1 >> s; // odd part of q-1; odd part of q^3-1 is u*(q^2+q+1)
        let n = self.norm_to_fq(a); // in F_q
        let mut t = self.f.pow(&n, u); // = a^{odd} in F_q!
        // Compute r = a^{(odd + 1)/2} = sigma(a)^{u * (q+1)/2} * a^{(u+1)/2}
        // Wait: to avoid big exponent u*(q+1)/2, write:
        // sigma(a)^q = sigma^2(a), so sigma(a)^{(q+1)/2} = ?
        // Better: u*(q^2+q)/2 = (u*q + u) * q / 2? No, simply:
        // Let h = (u + 1) / 2, and write u * (q^2 + q) / 2 = u * q * ((q + 1) / 2).
        // Actually, u * (q^2 + q) / 2 = ((q - 1)/2^s) * q * (q + 1)/2.
        // Even simpler: compute a_u = a^u (only <= 2*log2(p) F_{p^6} muls!!),
        // then a^{u*q} = sigma(a_u), a^{u*q^2} = sigma^2(a_u)!
        // Wait: a^{(u*(q^2+q) + u + 1)/2}: since u is odd, u-1 is even!
        // Write u*(q^2+q+1) + 1 = (u-1)*(q^2+q+1) + (q^2+q+2).
        // Divide by 2: ((u-1)/2)*(q^2+q+1) + q*((q+1)/2) + 1
        // Notice ((u-1)/2)*(q^2+q+1) is a multiple of (q^2+q+1), so
        // a^{((u-1)/2)*(q^2+q+1)} = N(a)^{(u-1)/2} IN F_q!!
        // AND q*((q+1)/2) + 1: we only need a^{(q+1)/2} (<= 2*log2(p) F_{p^6} muls!),
        // apply sigma once to get a^{q*(q+1)/2}, multiply by a, and scale by N(a)^{(u-1)/2}!!
        let r_n = self.f.pow(&n, (u - 1) / 2);
        let a_half = self.pow(a, q.div_ceil(2));
        let mut r = self.scale(&self.mul(&self.sigma(&a_half), a), &r_n);
        if t == E2::ONE {
            debug_assert_eq!(self.sq(&r), *a);
            return Some(r);
        }
        // Find non-square z in F_q (also non-square in F_{q^3} since q^2+q+1 is odd!)
        let z = loop {
            let z = self.f.random(rng);
            if z != E2::ZERO && !self.f.is_square(&z) {
                break z;
            }
        };
        // c = z^{odd} = z^{u*(q^2+q+1)} = (z^3)^u in F_q (since z in F_q => z^q = z => N(z) = z^3!)
        let z3 = self.f.mul(&z, &self.f.sq(&z));
        let mut c = self.f.pow(&z3, u);
        let mut m = s;
        while t != E2::ONE {
            let mut i = 0u32;
            let mut tt = t;
            while tt != E2::ONE {
                tt = self.f.sq(&tt);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.f.sq(&b);
            }
            m = i;
            c = self.f.sq(&b);
            t = self.f.mul(&t, &c);
            r = self.scale(&r, &b);
        }
        debug_assert_eq!(self.sq(&r), *a);
        Some(r)
    }

    /// Batch inversion in F_{p^6} via Montgomery's trick (1 inv + 3(n-1) muls).
    pub fn batch_inv(&self, xs: &[E6]) -> Vec<E6> {
        let n = xs.len();
        if n == 0 {
            return Vec::new();
        }
        let mut pref = Vec::with_capacity(n);
        let mut acc = E6::ONE;
        for x in xs {
            acc = self.mul(&acc, x);
            pref.push(acc);
        }
        let mut inv_acc = self.inv(&acc);
        let mut out = vec![E6::ZERO; n];
        for i in (1..n).rev() {
            out[i] = self.mul(&inv_acc, &pref[i - 1]);
            inv_acc = self.mul(&inv_acc, &xs[i]);
        }
        out[0] = inv_acc;
        out
    }
}

impl Fld for Fq3 {
    type E = E6;
    fn zero(&self) -> E6 {
        E6::ZERO
    }
    fn one(&self) -> E6 {
        E6::ONE
    }
    fn add(&self, a: &E6, b: &E6) -> E6 {
        E6([
            self.f.add(&a.0[0], &b.0[0]),
            self.f.add(&a.0[1], &b.0[1]),
            self.f.add(&a.0[2], &b.0[2]),
        ])
    }
    fn sub(&self, a: &E6, b: &E6) -> E6 {
        E6([
            self.f.sub(&a.0[0], &b.0[0]),
            self.f.sub(&a.0[1], &b.0[1]),
            self.f.sub(&a.0[2], &b.0[2]),
        ])
    }
    fn neg(&self, a: &E6) -> E6 {
        E6([
            self.f.neg(&a.0[0]),
            self.f.neg(&a.0[1]),
            self.f.neg(&a.0[2]),
        ])
    }
    /// Schoolbook F_{p^6} product: 9 F_{p^2} muls + 2 reductions by s = 11 F_{p^2} muls = 55 F_p muls.
    fn mul(&self, a: &E6, b: &E6) -> E6 {
        let f = &self.f;
        let mut d = [E2::ZERO; 5];
        for i in 0..3 {
            for j in 0..3 {
                d[i + j] = f.add(&d[i + j], &f.mul(&a.0[i], &b.0[j]));
            }
        }
        E6([
            f.add(&d[0], &f.mul(&self.s, &d[3])),
            f.add(&d[1], &f.mul(&self.s, &d[4])),
            d[2],
        ])
    }
    /// Norm inversion: 2 sigmas (20) + 2 F_{p^6} muls (110) + 1 F_{p^2} inv (21) + 3 scales (15) = 166 F_p muls.
    fn inv(&self, a: &E6) -> E6 {
        debug_assert!(*a != E6::ZERO, "inverse of zero in F_{{p^6}}");
        let s1 = self.sigma(a);
        let s2 = self.sigma(&s1);
        let b = self.mul(&s1, &s2);
        let n = self.mul(a, &b);
        debug_assert!(n.in_fq());
        let ni = self.f.inv(&n.0[0]);
        self.scale(&b, &ni)
    }
}

// ── Generic Polynomials over Fld (low degree first, no trailing zero) ────

pub type Poly<E> = Vec<E>;

pub fn ptrim<F: Fld>(f: &F, p: &mut Poly<F::E>) {
    while p.last().is_some_and(|c| f.is_zero(c)) {
        p.pop();
    }
}

pub fn padd<F: Fld>(f: &F, a: &[F::E], b: &[F::E]) -> Poly<F::E> {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let x = a.get(i).copied().unwrap_or_else(|| f.zero());
        let y = b.get(i).copied().unwrap_or_else(|| f.zero());
        out.push(f.add(&x, &y));
    }
    ptrim(f, &mut out);
    out
}

pub fn psub<F: Fld>(f: &F, a: &[F::E], b: &[F::E]) -> Poly<F::E> {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let x = a.get(i).copied().unwrap_or_else(|| f.zero());
        let y = b.get(i).copied().unwrap_or_else(|| f.zero());
        out.push(f.sub(&x, &y));
    }
    ptrim(f, &mut out);
    out
}

pub fn pmul<F: Fld>(f: &F, a: &[F::E], b: &[F::E]) -> Poly<F::E> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![f.zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        if f.is_zero(x) {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            if f.is_zero(y) {
                continue;
            }
            out[i + j] = f.add(&out[i + j], &f.mul(x, y));
        }
    }
    ptrim(f, &mut out);
    out
}

pub fn pscale<F: Fld>(f: &F, a: &[F::E], k: &F::E) -> Poly<F::E> {
    if f.is_zero(k) {
        return Vec::new();
    }
    let mut out: Poly<F::E> = a.iter().map(|c| f.mul(c, k)).collect();
    ptrim(f, &mut out);
    out
}

pub fn pmonic<F: Fld>(f: &F, a: &[F::E]) -> Poly<F::E> {
    match a.last() {
        None => Vec::new(),
        Some(l) => {
            let li = f.inv(l);
            pscale(f, a, &li)
        }
    }
}

pub fn pdivrem<F: Fld>(f: &F, a: &[F::E], b: &[F::E]) -> (Poly<F::E>, Poly<F::E>) {
    debug_assert!(!b.is_empty(), "polynomial division by zero");
    let mut r = a.to_vec();
    ptrim(f, &mut r);
    let db = b.len() - 1;
    if r.len() <= db {
        return (Vec::new(), r);
    }
    let li = f.inv(b.last().unwrap());
    let mut q = vec![f.zero(); r.len() - db];
    while r.len() > db {
        let shift = r.len() - b.len();
        let coef = f.mul(r.last().unwrap(), &li);
        q[shift] = coef;
        for (i, c) in b.iter().enumerate() {
            r[shift + i] = f.sub(&r[shift + i], &f.mul(&coef, c));
        }
        ptrim(f, &mut r);
    }
    ptrim(f, &mut q);
    (q, r)
}

pub fn pmod<F: Fld>(f: &F, a: &[F::E], b: &[F::E]) -> Poly<F::E> {
    pdivrem(f, a, b).1
}

pub fn pgcd<F: Fld>(f: &F, a: &[F::E], b: &[F::E]) -> Poly<F::E> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    ptrim(f, &mut x);
    ptrim(f, &mut y);
    while !y.is_empty() {
        let r = pmod(f, &x, &y);
        x = y;
        y = r;
    }
    pmonic(f, &x)
}

pub type XgcdRes<E> = (Poly<E>, Poly<E>, Poly<E>);

pub fn pxgcd<F: Fld>(f: &F, a: &[F::E], b: &[F::E]) -> XgcdRes<F::E> {
    let mut old_r = a.to_vec();
    let mut r = b.to_vec();
    ptrim(f, &mut old_r);
    ptrim(f, &mut r);
    let mut old_s = vec![f.one()];
    let mut s = Vec::new();
    let mut old_t = Vec::new();
    let mut t = vec![f.one()];
    while !r.is_empty() {
        let (q, rem) = pdivrem(f, &old_r, &r);
        let ns = psub(f, &old_s, &pmul(f, &q, &s));
        let nt = psub(f, &old_t, &pmul(f, &q, &t));
        old_r = r;
        r = rem;
        old_s = s;
        s = ns;
        old_t = t;
        t = nt;
    }
    if let Some(lc) = old_r.last().copied() {
        let li = f.inv(&lc);
        (pscale(f, &old_r, &li), pscale(f, &old_s, &li), pscale(f, &old_t, &li))
    } else {
        (old_r, old_s, old_t)
    }
}

pub fn peval<F: Fld>(f: &F, p: &[F::E], x: &F::E) -> F::E {
    let mut acc = f.zero();
    for c in p.iter().rev() {
        acc = f.add(&f.mul(&acc, x), c);
    }
    acc
}

pub fn ppowmod_q3(f: &Fq3, a: &[E6], mut e: u128, m: &[E6]) -> Poly<E6> {
    let mut base = pmod(f, a, m);
    let mut acc = vec![E6::ONE];
    while e > 0 {
        if e & 1 == 1 {
            acc = pmod(f, &pmul(f, &acc, &base), m);
        }
        e >>= 1;
        if e > 0 {
            base = pmod(f, &pmul(f, &base, &base), m);
        }
    }
    acc
}

/// Distinct roots in F_{p^6} of polynomial `a` via Cantor-Zassenhaus.
pub fn roots_q3(f: &Fq3, a: &[E6], rng: &mut SplitMix64) -> Vec<E6> {
    let a = pmonic(f, a);
    if a.len() <= 1 {
        return Vec::new();
    }
    let q3 = (f.f.p as u128).pow(6);
    let x = vec![E6::ZERO, E6::ONE];
    let xq = ppowmod_q3(f, &x, q3, &a);
    let g = pgcd(f, &a, &psub(f, &xq, &x));
    let mut out = Vec::new();
    fn split(f: &Fq3, g: &[E6], q3: u128, rng: &mut SplitMix64, out: &mut Vec<E6>) {
        if g.len() <= 1 {
            return;
        }
        if g.len() == 2 {
            out.push(f.neg(&g[0]));
            return;
        }
        for _ in 0..64 {
            let r = vec![f.random(rng), E6::ONE];
            let w = psub(f, &ppowmod_q3(f, &r, (q3 - 1) / 2, g), &[E6::ONE]);
            let h = pgcd(f, g, &w);
            if h.len() > 1 && h.len() < g.len() {
                let (other, _) = pdivrem(f, g, &h);
                split(f, &h, q3, rng, out);
                split(f, &other, q3, rng, out);
                return;
            }
        }
    }
    split(f, &g, q3, rng, &mut out);
    out.sort();
    out
}
