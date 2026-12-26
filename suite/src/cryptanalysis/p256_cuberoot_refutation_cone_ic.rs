//! Pure-Index-Calculus NIST P-256 Cube-Root Solver, Learn-Once F4 Minimal Active Refutation-Cone
//! Replay Engine, and Native Rust Branch-1 PKM / `T_2`-Dickson Buchberger Gröbner-Basis Certifier.
//!
//! ## Mandatory Research Constraints Enforced Programmatically
//!
//! 1. **Strictly Ordinary Non-Special Prime-Order Curves (`j != 0, 1728`)**:
//!    Every target curve `E/F_p` (and 256-bit NIST P-256 `secp256r1`) passes
//!    [`verify_ordinary_non_special_curve`] or [`verify_nist_p256_ordinary_guard`] before any
//!    experiment or solve, rejecting singular curves (`Delta == 0`), `j == 0`, `j == 1728`,
//!    2- and 3-isogenous curves (`Phi_2(j, {0, 1728}) == 0`, `Phi_3(j, {0, 1728}) == 0`),
//!    all-degree Tate `F_p`-isogenous curves (`4p - t^2` a square or `3 * square`),
//!    supersingular (`t == 0 mod p`), anomalous (`#E(F_p) == p`), low-MOV (`p^k == 1 mod n`
//!    for `1 <= k <= 64`), non-prime-order instances, and oversized factor bases
//!    (`|B| >= 0.45 * sqrt(n)`). Small-prime test curve orders are computed via `O(p)`
//!    addition-only quadratic-residue scanning ([`count_points_qr_bitset`]) with zero BSGS.
//! 2. **100% Pure Index Calculus (`[x]G = Q` verified)**:
//!    Zero Baby-Step Giant-Step (BSGS), zero Pollard `rho` or kangaroo walks, zero
//!    distinguished-point tables, zero MITM / Wagner group-sum collision trees, and zero
//!    Pohlig-Hellman subroutines appear anywhere in factor-base construction, algebraic point
//!    decomposition, sparse Wiedemann linear algebra, or target descent.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap, HashMap, HashSet, VecDeque};
use std::hash::{BuildHasherDefault, Hash, Hasher};
use std::time::{Duration, Instant};

// ============================================================================
// Basic 64-Bit Prime-Field Arithmetic, Tonelli-Shanks, Torus T_2, & UPolyFp
// ============================================================================

/// Modular addition `(a + b) mod p`.
#[inline(always)]
pub fn addm(a: u64, b: u64, p: u64) -> u64 {
    let a = a % p;
    let b = b % p;
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

/// Modular subtraction `(a - b) mod p`.
#[inline(always)]
pub fn subm(a: u64, b: u64, p: u64) -> u64 {
    let a = a % p;
    let b = b % p;
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

/// Modular negation `(-a) mod p`.
#[inline(always)]
pub fn negm(a: u64, p: u64) -> u64 {
    let a = a % p;
    if a == 0 {
        0
    } else {
        p - a
    }
}

/// Modular multiplication `(a * b) mod p`.
#[inline(always)]
pub fn mulm(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

/// Modular exponentiation `a^e mod p`.
pub fn powm(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64 % p;
    a %= p;
    while e > 0 {
        if (e & 1) == 1 {
            r = mulm(r, a, p);
        }
        a = mulm(a, a, p);
        e >>= 1;
    }
    r
}

/// Multiplicative inverse `a^{-1} mod p` for prime `p` and `a != 0 mod p`.
pub fn invm(a: u64, p: u64) -> u64 {
    let a = a % p;
    assert!(a != 0, "invm(0, p={p})");
    powm(a, p - 2, p)
}

/// Maps signed `i128` into `[0, p)`.
pub fn mod_i128(x: i128, p: u64) -> u64 {
    let pm = p as i128;
    let r = x % pm;
    if r < 0 {
        (r + pm) as u64
    } else {
        r as u64
    }
}

/// Exact integer square test on `u128`.
pub fn is_perfect_square_u128(n: u128) -> bool {
    if n <= 1 {
        return true;
    }
    let mut x = (n as f64).sqrt() as u128;
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    x * x == n
}

/// Deterministic Miller-Rabin primality test for all 64-bit unsigned integers.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for sm in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sm {
            return true;
        }
        if n.is_multiple_of(sm) {
            return false;
        }
    }
    let mut d = n - 1;
    let s = d.trailing_zeros();
    d >>= s;
    let bases: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'witness: for a_raw in bases {
        let a = a_raw % n;
        if a == 0 {
            continue;
        }
        let mut x = powm(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mulm(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

/// Legendre symbol `(a / p)` in `{-1, 0, 1}`.
pub fn legendre(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    if powm(a, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

/// Canonical modular square root `y in [0, (p - 1)/2]` with `y^2 == a (mod p)` via Tonelli-Shanks.
pub fn sqrtm(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = powm(a, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let s = q.trailing_zeros();
    q >>= s;
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = powm(z, q, p);
    let mut t = powm(a, q, p);
    let mut r = powm(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 0u32;
        let mut tt = t;
        while tt != 1 {
            tt = mulm(tt, tt, p);
            i += 1;
        }
        let b = powm(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mulm(b, b, p);
        t = mulm(t, c, p);
        r = mulm(r, b, p);
    }
    Some(r.min(p - r))
}

/// Fast Barrett reducer for primes `3 <= p < 2^32`.
#[derive(Clone, Copy, Debug)]
pub struct Barrett {
    pub p: u64,
    pub m: u64,
}

impl Barrett {
    pub fn new(p: u64) -> Self {
        assert!(
            (3..(1u64 << 32)).contains(&p),
            "Barrett requires 3 <= p < 2^32, got {p}"
        );
        Self {
            p,
            m: ((1u128 << 64) / (p as u128)) as u64,
        }
    }

    #[inline(always)]
    pub fn reduce(self, x: u64) -> u64 {
        let q = (((x as u128) * (self.m as u128)) >> 64) as u64;
        let r = x.wrapping_sub(q.wrapping_mul(self.p));
        if r >= self.p {
            r - self.p
        } else {
            r
        }
    }

    #[inline(always)]
    pub fn mul(self, a: u64, b: u64) -> u64 {
        self.reduce(a * b)
    }

    #[inline(always)]
    pub fn inv(self, a: u64) -> u64 {
        invm(a, self.p)
    }
}

/// Deterministic `SplitMix64` PRNG for reproducible Pure-IC experiments and unit tests.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub const fn new(seed: u64) -> Self {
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

    /// Deterministic integer in `[lo, hi)` (`lo < hi`).
    #[inline]
    pub fn range(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(lo < hi);
        lo + (self.next_u64() % (hi - lo))
    }

    /// Rejection-sampled uniform integer in `[0, bound)`.
    #[inline]
    pub fn uniform(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    /// Rejection-sampled uniform integer in `[1, bound)`.
    #[inline]
    pub fn uniform_nonzero(&mut self, bound: u64) -> u64 {
        assert!(bound > 1);
        1 + self.uniform(bound - 1)
    }
}

/// Quadratic extension `F_{p^2} = F_p[i] / (i^2 + 1)` when `p == 3 (mod 4)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub u: u64,
    pub v: u64,
}

impl Fp2 {
    pub const ONE: Fp2 = Fp2 { u: 1, v: 0 };

    pub fn new(u: u64, v: u64, p: u64) -> Self {
        Self { u: u % p, v: v % p }
    }

    pub fn mul(self, rhs: Self, p: u64) -> Self {
        Self {
            u: subm(mulm(self.u, rhs.u, p), mulm(self.v, rhs.v, p), p),
            v: addm(mulm(self.u, rhs.v, p), mulm(self.v, rhs.u, p), p),
        }
    }

    pub fn sqr(self, p: u64) -> Self {
        self.mul(self, p)
    }

    pub fn norm(self, p: u64) -> u64 {
        addm(mulm(self.u, self.u, p), mulm(self.v, self.v, p), p)
    }

    pub fn trace_t2(self, p: u64) -> u64 {
        addm(self.u, self.u, p)
    }

    pub fn pow(mut self, mut e: u64, p: u64) -> Self {
        let mut r = Self::ONE;
        while e > 0 {
            if (e & 1) == 1 {
                r = r.mul(self, p);
            }
            self = self.sqr(p);
            e >>= 1;
        }
        r
    }
}

/// Hilbert-90 parameterization `(1 - g^2)/(1 + g^2) + (2g/(1 + g^2)) i` of `T_2(F_p)` (`p == 3 mod 4`).
pub fn hilbert90_t2(g: u64, p: u64) -> Option<Fp2> {
    if p % 4 != 3 {
        return None;
    }
    let g = g % p;
    let g2 = mulm(g, g, p);
    let den = addm(1, g2, p);
    if den == 0 {
        return None;
    }
    let inv_d = invm(den, p);
    let z = Fp2 {
        u: mulm(subm(1, g2, p), inv_d, p),
        v: mulm(addm(g, g, p), inv_d, p),
    };
    debug_assert_eq!(z.norm(p), 1);
    Some(z)
}

/// Deterministic primitive `2^s`-th root of unity in `T_2(F_p)` (`2^s | (p + 1)`).
pub fn t2_primitive_2pow_root(p: u64, s: usize) -> Result<Fp2, String> {
    if p % 4 != 3 || !(p + 1).is_multiple_of(1u64 << s) {
        return Err(format!("2^{s} does not divide p+1 for p={p}"));
    }
    let exp = (p + 1) >> s;
    let minus_one = Fp2::new(p - 1, 0, p);
    for g in 1..p {
        let Some(tau) = hilbert90_t2(g, p) else {
            continue;
        };
        let z = tau.pow(exp, p);
        let half = z.pow(1u64 << (s - 1), p);
        if half == minus_one {
            return Ok(z);
        }
    }
    Err(format!("failed to find primitive 2^{s} root in T_2(F_{p})"))
}

/// Deterministic primitive `2^s`-th root of unity in `F_p^*` (`2^s | (p - 1)`).
pub fn gm_primitive_2pow_root(p: u64, s: usize) -> Result<u64, String> {
    if !(p - 1).is_multiple_of(1u64 << s) {
        return Err(format!("2^{s} does not divide p-1 for p={p}"));
    }
    let exp = (p - 1) >> s;
    for h in 2..p {
        let z = powm(h, exp, p);
        if powm(z, 1u64 << (s - 1), p) == p - 1 {
            return Ok(z);
        }
    }
    Err(format!("failed to find primitive 2^{s} root in F_{p}^*"))
}

/// Univariate polynomial helpers and counted Cantor-Zassenhaus root finder over `F_p`.
#[derive(Clone, Debug)]
pub struct UPolyFp {
    pub p: u64,
    pub c: Vec<u64>,
}

impl UPolyFp {
    pub fn zero(p: u64) -> Self {
        Self { p, c: Vec::new() }
    }

    pub fn constant(p: u64, v: u64) -> Self {
        let mut f = Self { p, c: vec![v % p] };
        f.trim();
        f
    }

    pub fn x(p: u64) -> Self {
        Self { p, c: vec![0, 1] }
    }

    pub fn from_roots(roots: &[u64], p: u64) -> Self {
        let mut acc = Self::constant(p, 1);
        let mut dummy = 0u64;
        for &r in roots {
            let lin = Self {
                p,
                c: vec![negm(r, p), 1],
            };
            acc = acc.mul(&lin, &mut dummy);
        }
        acc
    }

    pub fn trim(&mut self) {
        while self.c.last() == Some(&0) {
            self.c.pop();
        }
    }

    pub fn deg(&self) -> isize {
        self.c.len() as isize - 1
    }

    pub fn eval(&self, x: u64) -> u64 {
        let mut acc = 0u64;
        for &ci in self.c.iter().rev() {
            acc = addm(mulm(acc, x, self.p), ci, self.p);
        }
        acc
    }

    pub fn sub(&self, o: &Self, ops: &mut u64) -> Self {
        let n = self.c.len().max(o.c.len());
        let mut c = vec![0u64; n];
        for (i, slot) in c.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = o.c.get(i).copied().unwrap_or(0);
            *ops += 1;
            *slot = subm(a, b, self.p);
        }
        let mut f = Self { p: self.p, c };
        f.trim();
        f
    }

    pub fn monic(&self, ops: &mut u64) -> Self {
        if self.c.is_empty() {
            return self.clone();
        }
        let lc = *self.c.last().unwrap();
        if lc == 1 {
            return self.clone();
        }
        *ops += 32;
        let inv = invm(lc, self.p);
        let c: Vec<u64> = self
            .c
            .iter()
            .map(|&v| {
                *ops += 1;
                mulm(v, inv, self.p)
            })
            .collect();
        let mut f = Self { p: self.p, c };
        f.trim();
        f
    }

    pub fn mul(&self, o: &Self, ops: &mut u64) -> Self {
        if self.c.is_empty() || o.c.is_empty() {
            return Self::zero(self.p);
        }
        let mut c = vec![0u64; self.c.len() + o.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in o.c.iter().enumerate() {
                if b != 0 {
                    *ops += 1;
                    c[i + j] = addm(c[i + j], mulm(a, b, self.p), self.p);
                }
            }
        }
        let mut f = Self { p: self.p, c };
        f.trim();
        f
    }

    pub fn div_rem(&self, d: &Self, ops: &mut u64) -> (Self, Self) {
        assert!(!d.c.is_empty(), "UPolyFp div by zero");
        let mut r = self.clone();
        r.trim();
        if r.c.len() < d.c.len() {
            return (Self::zero(self.p), r);
        }
        *ops += 32;
        let inv_lc = invm(*d.c.last().unwrap(), self.p);
        let d_deg = d.c.len() - 1;
        let mut q = vec![0u64; r.c.len() - d_deg];
        while r.c.len() >= d.c.len() && !r.c.is_empty() {
            let shift = r.c.len() - d.c.len();
            *ops += 1;
            let coef = mulm(*r.c.last().unwrap(), inv_lc, self.p);
            q[shift] = coef;
            for (i, &dc) in d.c.iter().enumerate() {
                if dc != 0 {
                    *ops += 1;
                    r.c[shift + i] = subm(r.c[shift + i], mulm(coef, dc, self.p), self.p);
                }
            }
            r.trim();
        }
        let mut qf = Self { p: self.p, c: q };
        qf.trim();
        (qf, r)
    }

    pub fn gcd(mut a: Self, mut b: Self, ops: &mut u64) -> Self {
        a.trim();
        b.trim();
        while !b.c.is_empty() {
            let (_, r) = a.div_rem(&b, ops);
            a = b;
            b = r;
        }
        a.monic(ops)
    }

    pub fn pow_mod(&self, mut e: u64, m: &Self, ops: &mut u64) -> Self {
        let mut res = Self::constant(self.p, 1);
        let (_, mut base) = self.div_rem(m, ops);
        while e > 0 {
            if (e & 1) == 1 {
                let prod = res.mul(&base, ops);
                let (_, r) = prod.div_rem(m, ops);
                res = r;
            }
            e >>= 1;
            if e > 0 {
                let b2 = base.mul(&base, ops);
                let (_, r2) = b2.div_rem(m, ops);
                base = r2;
            }
        }
        res
    }

    /// Cantor-Zassenhaus distinct `F_p` root extraction with field-operation accounting.
    pub fn roots_fp_counted(&self, ops: &mut u64) -> Vec<u64> {
        let p = self.p;
        let mut f = self.monic(ops);
        if f.c.len() <= 1 {
            return Vec::new();
        }
        let mut roots = Vec::new();
        if f.c[0] == 0 {
            roots.push(0);
            while !f.c.is_empty() && f.c[0] == 0 {
                f.c.remove(0);
            }
        }
        if f.c.len() <= 1 {
            return roots;
        }
        if f.c.len() == 2 {
            roots.push(negm(f.c[0], p));
            return roots;
        }
        let x = Self::x(p);
        let xp = x.pow_mod(p, &f, ops);
        let g = Self::gcd(f, xp.sub(&x, ops), ops);
        let mut rng = SplitMix64::new(0xCA57_0A22_5E44_BEEF ^ p);
        fn split(poly: UPolyFp, roots: &mut Vec<u64>, rng: &mut SplitMix64, ops: &mut u64) {
            let d = poly.deg();
            if d <= 0 {
                return;
            }
            if d == 1 {
                *ops += 32;
                let r = mulm(negm(poly.c[0], poly.p), invm(poly.c[1], poly.p), poly.p);
                roots.push(r);
                return;
            }
            let p = poly.p;
            loop {
                let a = rng.range(0, p);
                let lin = UPolyFp { p, c: vec![a, 1] };
                let h = lin
                    .pow_mod((p - 1) / 2, &poly, ops)
                    .sub(&UPolyFp::constant(p, 1), ops);
                let factor = UPolyFp::gcd(poly.clone(), h, ops);
                if factor.deg() > 0 && factor.deg() < d {
                    let (other, _) = poly.div_rem(&factor, ops);
                    let other_m = other.monic(ops);
                    split(factor, roots, rng, ops);
                    split(other_m, roots, rng, ops);
                    return;
                }
            }
        }
        split(g, &mut roots, &mut rng, ops);
        roots.sort_unstable();
        roots.dedup();
        roots
    }
}

// ============================================================================
// Section 1: Programmatic Ordinary Non-Special Curve Gate & 256-Bit P-256 Guard
// ============================================================================

/// Affine point on `E(F_p) : y^2 = x^3 + a x + b`, including the point at infinity `O`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct AffinePt {
    pub infinity: bool,
    pub x: u64,
    pub y: u64,
}

impl AffinePt {
    pub const INFINITY: AffinePt = AffinePt {
        infinity: true,
        x: 0,
        y: 0,
    };

    #[inline]
    pub const fn new(x: u64, y: u64) -> Self {
        Self {
            infinity: false,
            x,
            y,
        }
    }
}

/// Machine-checked safety certificate produced by [`verify_ordinary_non_special_curve`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OrdinaryCurveCertificate {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub delta_mod_p: u64,
    pub j_invariant: u64,
    pub order_n: u64,
    pub trace_t: i64,
    pub frob_disc_abs: u128,
    pub delta_nonzero: bool,
    pub j_not_0_or_1728: bool,
    pub non_2_3_modpoly_isogenous_to_0_1728: bool,
    pub non_tate_fp_isogenous_to_0_1728: bool,
    pub non_supersingular: bool,
    pub non_anomalous: bool,
    pub prime_order: bool,
    pub embedding_deg_gt_64: bool,
    pub fb_sub_sqrt_ok: bool,
}

/// Exact `O(p)` addition-only quadratic-residue bitset `#E(F_p)` computation (zero BSGS).
pub fn count_points_qr_bitset(p: u64, a: u64, b: u64) -> u64 {
    assert!(
        (5..=5_000_000).contains(&p),
        "QR bitset point count sized for 5 <= p <= 5,000,000"
    );
    let pu = p as usize;
    let mut qr_words = vec![0u64; pu.div_ceil(64)];
    let half = (p - 1) / 2;
    let mut sq = 1u64;
    let mut step = 3u64 % p;
    for _ in 1..=half {
        qr_words[(sq as usize) >> 6] |= 1u64 << (sq & 63);
        sq += step;
        if sq >= p {
            sq -= p;
        }
        step += 2;
        if step >= p {
            step -= p;
        }
    }
    let a = a % p;
    let b = b % p;
    let mut count = 1u64;
    for x in 0..p {
        let x2 = mulm(x, x, p);
        let rhs = addm(mulm(addm(x2, a, p), x, p), b, p);
        if rhs == 0 {
            count += 1;
        } else if ((qr_words[(rhs as usize) >> 6] >> (rhs & 63)) & 1) == 1 {
            count += 2;
        }
    }
    count
}

/// Evaluates factored classical modular polynomials `Phi_2(j, {0, 1728})` and `Phi_3(j, {0, 1728})` mod `p`.
pub fn check_modpoly_2_3_not_0_1728(j: u64, p: u64) -> bool {
    let j = j % p;
    let r_phi2_0 = subm(j, 54_000 % p, p);
    let r_phi2_1728_a = subm(j, 1_728 % p, p);
    let r_phi2_1728_b = subm(j, 287_496 % p, p);
    let r_phi3_0_a = j;
    let r_phi3_0_b = addm(j, 12_288_000 % p, p);
    let j2 = mulm(j, j, p);
    let c1 = mulm(mod_i128(153_542_016, p), j, p);
    let c0 = mod_i128(1_790_957_481_984, p);
    let r_phi3_1728 = subm(subm(j2, c1, p), c0, p);

    r_phi2_0 != 0
        && r_phi2_1728_a != 0
        && r_phi2_1728_b != 0
        && r_phi3_0_a != 0
        && r_phi3_0_b != 0
        && r_phi3_1728 != 0
}

/// Programmatic gate verifying that `E/F_p : y^2 = x^3 + a x + b` is a strictly ordinary,
/// prime-order, non-special curve (`j != 0, 1728`), non-2/3/Tate-isogenous to `j in {0, 1728}`,
/// non-supersingular, non-anomalous, non-MOV, and (if `fb_size_opt` is given) satisfies
/// `|B| < 0.45 * sqrt(n)`.
pub fn verify_ordinary_non_special_curve(
    p: u64,
    a: u64,
    b: u64,
    fb_size_opt: Option<usize>,
) -> Result<OrdinaryCurveCertificate, String> {
    if p <= 3 || !is_prime_u64(p) {
        return Err(format!("p={p} is not a prime > 3"));
    }
    if p > 5_000_000 {
        return Err(format!("p={p} exceeds small-prime QR-scan bound 5,000,000"));
    }
    let a = a % p;
    let b = b % p;
    let four_a3 = mulm(4 % p, mulm(a, mulm(a, a, p), p), p);
    let twentyseven_b2 = mulm(27 % p, mulm(b, b, p), p);
    let denom = addm(four_a3, twentyseven_b2, p);
    let delta = negm(mulm(16 % p, denom, p), p);
    if delta == 0 || denom == 0 {
        return Err(format!("singular curve Delta == 0 mod {p}"));
    }
    let j = mulm(mulm(1728 % p, four_a3, p), invm(denom, p), p);
    if j == 0 || j == (1728 % p) {
        return Err(format!("excluded j-invariant j={j} in {{0, 1728}} mod {p}"));
    }
    if !check_modpoly_2_3_not_0_1728(j, p) {
        return Err(format!(
            "curve j={j} is 2- or 3-isogenous to j in {{0, 1728}} mod {p}"
        ));
    }

    let order_n = count_points_qr_bitset(p, a, b);
    if !is_prime_u64(order_n) {
        return Err(format!("group order #E(F_{p}) = {order_n} is not prime"));
    }
    let trace_t = (p as i64) + 1 - (order_n as i64);
    if trace_t == 0 || trace_t.unsigned_abs().is_multiple_of(p) {
        return Err(format!("supersingular curve t_E = {trace_t} mod {p}"));
    }
    if order_n == p {
        return Err(format!("anomalous curve #E(F_{p}) = p = {p}"));
    }
    let four_p = 4u128 * (p as u128);
    let t2 = (trace_t as i128 * trace_t as i128) as u128;
    if t2 >= four_p {
        return Err(format!("Hasse bound violation: t^2={t2} >= 4p={four_p}"));
    }
    let d_pos = four_p - t2;
    if is_perfect_square_u128(d_pos)
        || (d_pos.is_multiple_of(3) && is_perfect_square_u128(d_pos / 3))
    {
        return Err(format!(
            "Tate F_p-isogenous to j in {{0, 1728}}: D_pos = 4p - t^2 = {d_pos}"
        ));
    }

    let k_max = order_n.saturating_sub(2).min(64);
    let mut pk = 1u64;
    for k in 1..=k_max {
        pk = mulm(pk, p % order_n, order_n);
        if pk == 1 {
            return Err(format!(
                "low MOV embedding degree k={k} <= 64 (n={order_n})"
            ));
        }
    }

    if let Some(fb_sz) = fb_size_opt {
        let lim = 0.45 * (order_n as f64).sqrt();
        if (fb_sz as f64) >= lim {
            return Err(format!(
                "factor base |B|={fb_sz} violates sub-sqrt gate |B| < 0.45*sqrt({order_n}) = {lim:.2}"
            ));
        }
    }

    Ok(OrdinaryCurveCertificate {
        p,
        a,
        b,
        delta_mod_p: delta,
        j_invariant: j,
        order_n,
        trace_t,
        frob_disc_abs: d_pos,
        delta_nonzero: true,
        j_not_0_or_1728: true,
        non_2_3_modpoly_isogenous_to_0_1728: true,
        non_tate_fp_isogenous_to_0_1728: true,
        non_supersingular: true,
        non_anomalous: true,
        prime_order: true,
        embedding_deg_gt_64: true,
        fb_sub_sqrt_ok: true,
    })
}

/// Checked prime-field short-Weierstrass curve `E/F_p : y^2 = x^3 + a x + b`.
#[derive(Clone, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub j_invariant: u64,
    pub order_n: u64,
    pub trace_t: i64,
    pub cert: OrdinaryCurveCertificate,
}

/// Explicit Weierstrass dilation `E_u : y^2 = x^3 + u^4 a x + u^6 b` (`(x, y) -> (u^2 x, u^3 y)`).
#[derive(Clone, Debug)]
pub struct DilatedCurveFp {
    pub u: u64,
    pub u2: u64,
    pub u3: u64,
    pub u2_inv: u64,
    pub u3_inv: u64,
    pub curve: CurveFp,
}

impl DilatedCurveFp {
    #[inline]
    pub fn map_to_dilated(&self, pt: AffinePt) -> AffinePt {
        if pt.infinity {
            AffinePt::INFINITY
        } else {
            AffinePt::new(
                mulm(self.u2, pt.x, self.curve.p),
                mulm(self.u3, pt.y, self.curve.p),
            )
        }
    }
}

impl CurveFp {
    /// Constructs and programmatically verifies all mandatory ordinary-curve safety rules.
    pub fn new_checked(p: u64, a: u64, b: u64) -> Result<Self, String> {
        let cert = verify_ordinary_non_special_curve(p, a, b, None)?;
        let c = Self {
            p: cert.p,
            a: cert.a,
            b: cert.b,
            j_invariant: cert.j_invariant,
            order_n: cert.order_n,
            trace_t: cert.trace_t,
            cert,
        };
        c.assert_rules();
        Ok(c)
    }

    /// Re-asserts all mandatory ordinary non-special curve rules prior to solving.
    pub fn assert_rules(&self) {
        assert!(self.p > 3 && is_prime_u64(self.p));
        let four_a3 = mulm(
            4 % self.p,
            mulm(self.a, mulm(self.a, self.a, self.p), self.p),
            self.p,
        );
        let twentyseven_b2 = mulm(27 % self.p, mulm(self.b, self.b, self.p), self.p);
        let denom = addm(four_a3, twentyseven_b2, self.p);
        assert!(denom != 0, "MANDATORY RULE VIOLATION: Delta(E) == 0");
        let j = mulm(
            mulm(1728 % self.p, four_a3, self.p),
            invm(denom, self.p),
            self.p,
        );
        assert!(
            j != 0 && j != (1728 % self.p),
            "MANDATORY RULE VIOLATION: j(E) in {{0, 1728}}"
        );
        assert!(
            check_modpoly_2_3_not_0_1728(j, self.p),
            "MANDATORY RULE VIOLATION: 2/3-isogenous to j in {{0, 1728}}"
        );
        assert!(self.trace_t != 0, "MANDATORY RULE VIOLATION: supersingular");
        assert!(
            self.order_n != self.p,
            "MANDATORY RULE VIOLATION: anomalous"
        );
        assert!(
            is_prime_u64(self.order_n),
            "MANDATORY RULE VIOLATION: order_n not prime"
        );
        let d_pos = 4u128 * (self.p as u128) - ((self.trace_t as i128).pow(2) as u128);
        assert!(
            !(is_perfect_square_u128(d_pos)
                || d_pos.is_multiple_of(3) && is_perfect_square_u128(d_pos / 3)),
            "MANDATORY RULE VIOLATION: Tate-isogenous to j in {{0, 1728}}"
        );
    }

    /// Finds the first P-256-shaped ordinary prime-order curve `y^2 = x^3 - 3x + b` over `F_p`.
    pub fn find_a_minus_3_curve(p: u64, b_start: u64) -> Result<(Self, AffinePt), String> {
        let a = subm(0, 3 % p, p);
        for b in b_start.max(1)..p {
            if let Ok(curve) = Self::new_checked(p, a, b) {
                let gen_g = curve.first_generator();
                return Ok((curve, gen_g));
            }
        }
        Err(format!(
            "no safe prime-order y^2 = x^3 - 3x + b curve found over F_{p}"
        ))
    }

    /// Constructs the isomorphic Weierstrass dilation `E_u : y^2 = x^3 + u^4 a x + u^6 b`.
    pub fn dilate(&self, u: u64) -> DilatedCurveFp {
        self.assert_rules();
        let u = u % self.p;
        assert!(u != 0, "dilation u must be in F_p^*");
        let u2 = mulm(u, u, self.p);
        let u3 = mulm(u2, u, self.p);
        let u4 = mulm(u2, u2, self.p);
        let u6 = mulm(u3, u3, self.p);
        let u_inv = invm(u, self.p);
        let u2_inv = mulm(u_inv, u_inv, self.p);
        let u3_inv = mulm(u2_inv, u_inv, self.p);
        let a_u = mulm(u4, self.a, self.p);
        let b_u = mulm(u6, self.b, self.p);
        let mut cert_u = self.cert.clone();
        cert_u.a = a_u;
        cert_u.b = b_u;
        let inner = CurveFp {
            p: self.p,
            a: a_u,
            b: b_u,
            j_invariant: self.j_invariant,
            order_n: self.order_n,
            trace_t: self.trace_t,
            cert: cert_u,
        };
        inner.assert_rules();
        DilatedCurveFp {
            u,
            u2,
            u3,
            u2_inv,
            u3_inv,
            curve: inner,
        }
    }

    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let x = x % self.p;
        addm(
            mulm(addm(mulm(x, x, self.p), self.a, self.p), x, self.p),
            self.b,
            self.p,
        )
    }

    pub fn is_on_curve(&self, pt: AffinePt) -> bool {
        pt.infinity || mulm(pt.y, pt.y, self.p) == self.rhs(pt.x)
    }

    pub fn lift_x(&self, x: u64) -> Option<AffinePt> {
        let y = sqrtm(self.rhs(x), self.p)?;
        Some(AffinePt::new(x % self.p, y))
    }

    pub fn first_generator(&self) -> AffinePt {
        self.assert_rules();
        for x in 1..self.p {
            if let Some(pt) = self.lift_x(x) {
                if pt.y != 0 {
                    assert!(self.mul(pt, self.order_n).infinity, "`[n]G != O`");
                    return pt;
                }
            }
        }
        panic!("no generator found on E(F_{})", self.p);
    }

    pub fn neg(&self, pt: AffinePt) -> AffinePt {
        if pt.infinity {
            pt
        } else {
            AffinePt::new(pt.x, negm(pt.y, self.p))
        }
    }

    pub fn double(&self, pt: AffinePt) -> AffinePt {
        if pt.infinity || pt.y == 0 {
            return AffinePt::INFINITY;
        }
        let num = addm(
            mulm(3 % self.p, mulm(pt.x, pt.x, self.p), self.p),
            self.a,
            self.p,
        );
        let den = invm(addm(pt.y, pt.y, self.p), self.p);
        let lam = mulm(num, den, self.p);
        let x3 = subm(mulm(lam, lam, self.p), addm(pt.x, pt.x, self.p), self.p);
        let y3 = subm(mulm(lam, subm(pt.x, x3, self.p), self.p), pt.y, self.p);
        AffinePt::new(x3, y3)
    }

    pub fn add(&self, p1: AffinePt, p2: AffinePt) -> AffinePt {
        if p1.infinity {
            return p2;
        }
        if p2.infinity {
            return p1;
        }
        if p1.x == p2.x {
            if p1.y == p2.y {
                return self.double(p1);
            } else {
                return AffinePt::INFINITY;
            }
        }
        let lam = mulm(
            subm(p2.y, p1.y, self.p),
            invm(subm(p2.x, p1.x, self.p), self.p),
            self.p,
        );
        let x3 = subm(subm(mulm(lam, lam, self.p), p1.x, self.p), p2.x, self.p);
        let y3 = subm(mulm(lam, subm(p1.x, x3, self.p), self.p), p1.y, self.p);
        AffinePt::new(x3, y3)
    }

    pub fn mul(&self, mut base: AffinePt, mut k: u64) -> AffinePt {
        let mut acc = AffinePt::INFINITY;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }
}

// ── 256-Bit NIST P-256 (`secp256r1`) Field & Programmatic Ordinary Guard ──

pub const P256_LIMBS: [u64; 4] = [
    0xFFFF_FFFF_FFFF_FFFF,
    0x0000_0000_FFFF_FFFF,
    0x0000_0000_0000_0000,
    0xFFFF_FFFF_0000_0001,
];

pub const B256_LIMBS: [u64; 4] = [
    0x3BCE_3C3E_27D2_604B,
    0x651D_06B0_CC53_B0F6,
    0xB3EB_BD55_7698_86BC,
    0x5AC6_35D8_AA3A_93E7,
];

pub const R256_LIMBS: [u64; 4] = [
    0xF3B9_CAC2_FC63_2551,
    0xBCE6_FAAD_A717_9E84,
    0xFFFF_FFFF_FFFF_FFFF,
    0xFFFF_FFFF_0000_0000,
];

pub const GX256_LIMBS: [u64; 4] = [
    0xF4A1_3945_D898_C296,
    0x7703_7D81_2DEB_33A0,
    0xF8BC_E6E5_63A4_40F2,
    0x6B17_D1F2_E12C_4247,
];

pub const GY256_LIMBS: [u64; 4] = [
    0xCBB6_4068_37BF_51F5,
    0x2BCE_3357_6B31_5ECE,
    0x8EE7_EB4A_7C0F_9E16,
    0x4FE3_42E2_FE1A_7F9B,
];

/// Little-endian 256-bit unsigned integer (`[u64; 4]`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct U256(pub [u64; 4]);

impl PartialOrd for U256 {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for U256 {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        for i in (0..4).rev() {
            match self.0[i].cmp(&other.0[i]) {
                Ordering::Equal => {}
                ord => return ord,
            }
        }
        Ordering::Equal
    }
}

impl U256 {
    pub const ZERO: U256 = U256([0, 0, 0, 0]);
    pub const ONE: U256 = U256([1, 0, 0, 0]);
    pub const P: U256 = U256(P256_LIMBS);
    pub const R: U256 = U256(R256_LIMBS);

    #[inline]
    pub const fn from_u64(v: u64) -> Self {
        Self([v, 0, 0, 0])
    }

    #[inline]
    pub fn is_zero(self) -> bool {
        (self.0[0] | self.0[1] | self.0[2] | self.0[3]) == 0
    }

    #[inline]
    pub fn bit(self, idx: usize) -> bool {
        if idx >= 256 {
            false
        } else {
            ((self.0[idx >> 6] >> (idx & 63)) & 1) == 1
        }
    }

    pub fn add_raw(self, rhs: Self) -> (Self, u64) {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        for i in 0..4 {
            let s = (self.0[i] as u128) + (rhs.0[i] as u128) + carry;
            out[i] = s as u64;
            carry = s >> 64;
        }
        (Self(out), carry as u64)
    }

    pub fn sub_raw(self, rhs: Self) -> (Self, u64) {
        let mut out = [0u64; 4];
        let mut borrow = 0i128;
        for i in 0..4 {
            let d = (self.0[i] as i128) - (rhs.0[i] as i128) - borrow;
            if d < 0 {
                out[i] = (d + (1i128 << 64)) as u64;
                borrow = 1;
            } else {
                out[i] = d as u64;
                borrow = 0;
            }
        }
        (Self(out), borrow as u64)
    }

    /// Computes `(self * rhs) mod m` via bit-by-bit shift-add reduction for arbitrary 256-bit `m`.
    pub fn mul_mod(self, rhs: Self, m: Self) -> Self {
        let mut a = self;
        while a >= m {
            a = a.sub_raw(m).0;
        }
        let mut acc = Self::ZERO;
        for b in (0..256).rev() {
            let (dbl, c1) = acc.add_raw(acc);
            acc = if c1 != 0 || dbl >= m {
                dbl.sub_raw(m).0
            } else {
                dbl
            };
            if rhs.bit(b) {
                let (s, c2) = acc.add_raw(a);
                acc = if c2 != 0 || s >= m { s.sub_raw(m).0 } else { s };
            }
        }
        acc
    }

    pub fn to_hex(self) -> String {
        format!(
            "0x{:016x}{:016x}{:016x}{:016x}",
            self.0[3], self.0[2], self.0[1], self.0[0]
        )
    }
}

/// Prime-field element of `F_{p_256}` (`p_256 = 2^256 - 2^224 + 2^192 + 2^96 - 1`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Fp256(pub U256);

fn reduce_512_p256(prod: &[u64; 8]) -> Fp256 {
    let mut c = [0i128; 16];
    for i in 0..8 {
        c[2 * i] = (prod[i] as u32) as i128;
        c[2 * i + 1] = (prod[i] >> 32) as i128;
    }
    let mut w = [0i128; 8];
    w[0] = c[0] + c[8] + c[9] - c[11] - c[12] - c[13] - c[14];
    w[1] = c[1] + c[9] + c[10] - c[12] - c[13] - c[14] - c[15];
    w[2] = c[2] + c[10] + c[11] - c[13] - c[14] - c[15];
    w[3] = c[3] + 2 * c[11] + 2 * c[12] + c[13] - c[15] - c[8] - c[9];
    w[4] = c[4] + 2 * c[12] + 2 * c[13] + c[14] - c[9] - c[10];
    w[5] = c[5] + 2 * c[13] + 2 * c[14] + c[15] - c[10] - c[11];
    w[6] = c[6] + 3 * c[14] + 2 * c[15] + c[13] - c[8] - c[9];
    w[7] = c[7] + 3 * c[15] + c[8] - c[10] - c[11] - c[12] - c[13];

    let mut carry: i128 = 0;
    for slot in &mut w {
        let v = *slot + carry;
        *slot = v & 0xFFFF_FFFF;
        carry = v >> 32;
    }
    while carry != 0 {
        w[0] += carry;
        w[3] -= carry;
        w[6] -= carry;
        w[7] += carry;
        carry = 0;
        for slot in &mut w {
            let v = *slot + carry;
            *slot = v & 0xFFFF_FFFF;
            carry = v >> 32;
        }
    }
    let mut u = U256([
        (w[0] as u64) | ((w[1] as u64) << 32),
        (w[2] as u64) | ((w[3] as u64) << 32),
        (w[4] as u64) | ((w[5] as u64) << 32),
        (w[6] as u64) | ((w[7] as u64) << 32),
    ]);
    while u >= U256::P {
        u = u.sub_raw(U256::P).0;
    }
    Fp256(u)
}

#[allow(clippy::should_implement_trait)]
impl Fp256 {
    pub const ZERO: Fp256 = Fp256(U256::ZERO);
    pub const ONE: Fp256 = Fp256(U256::ONE);

    #[inline]
    pub const fn from_u64(v: u64) -> Self {
        Self(U256::from_u64(v))
    }

    #[inline]
    pub fn is_zero(self) -> bool {
        self.0.is_zero()
    }

    #[inline]
    pub fn add(self, rhs: Self) -> Self {
        let (s, c) = self.0.add_raw(rhs.0);
        if c != 0 || s >= U256::P {
            Self(s.sub_raw(U256::P).0)
        } else {
            Self(s)
        }
    }

    #[inline]
    pub fn sub(self, rhs: Self) -> Self {
        if self.0 >= rhs.0 {
            Self(self.0.sub_raw(rhs.0).0)
        } else {
            let (d, _) = self.0.add_raw(U256::P);
            Self(d.sub_raw(rhs.0).0)
        }
    }

    #[inline]
    pub fn neg(self) -> Self {
        if self.is_zero() {
            Self::ZERO
        } else {
            Self(U256::P.sub_raw(self.0).0)
        }
    }

    #[inline]
    pub fn mul(self, rhs: Self) -> Self {
        let mut prod = [0u64; 8];
        for i in 0..4 {
            let mut carry = 0u128;
            let xi = self.0 .0[i] as u128;
            for j in 0..4 {
                let t = (prod[i + j] as u128) + xi * (rhs.0 .0[j] as u128) + carry;
                prod[i + j] = t as u64;
                carry = t >> 64;
            }
            prod[i + 4] = carry as u64;
        }
        reduce_512_p256(&prod)
    }

    #[inline]
    pub fn sqr(self) -> Self {
        self.mul(self)
    }

    pub fn pow_u256(mut self, exp: U256) -> Self {
        let mut r = Self::ONE;
        for b in 0..256 {
            if exp.bit(b) {
                r = r.mul(self);
            }
            if b < 255 {
                self = self.sqr();
            }
        }
        r
    }

    pub fn inv(self) -> Self {
        assert!(!self.is_zero(), "Fp256::inv(0)");
        let p_minus_2 = U256::P.sub_raw(U256::from_u64(2)).0;
        self.pow_u256(p_minus_2)
    }

    pub fn sqrt(self) -> Option<Self> {
        if self.is_zero() {
            return Some(Self::ZERO);
        }
        let exp = U256([
            0x0000_0000_0000_0000,
            0x0000_0000_4000_0000,
            0x4000_0000_0000_0000,
            0x3FFF_FFFF_C000_0000,
        ]);
        let r = self.pow_u256(exp);
        if r.sqr() == self {
            let rn = r.neg();
            Some(if r.0 <= rn.0 { r } else { rn })
        } else {
            None
        }
    }
}

/// Affine point on 256-bit NIST P-256 (`secp256r1`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct AffinePt256 {
    pub infinity: bool,
    pub x: Fp256,
    pub y: Fp256,
}

impl AffinePt256 {
    pub const INFINITY: AffinePt256 = AffinePt256 {
        infinity: true,
        x: Fp256::ZERO,
        y: Fp256::ZERO,
    };

    pub const fn new(x: Fp256, y: Fp256) -> Self {
        Self {
            infinity: false,
            x,
            y,
        }
    }
}

/// Machine-checked ordinary non-special guard certificate for real 256-bit NIST P-256 (`secp256r1`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NistP256GuardCertificate {
    pub v2_p_minus_1: u32,
    pub v2_p_plus_1: u32,
    pub j_invariant: Fp256,
    pub delta_nonzero: bool,
    pub j_not_0_or_1728: bool,
    pub non_2_3_modpoly_isogenous_to_0_1728: bool,
    pub non_tate_fp_isogenous_to_0_1728: bool,
    pub non_supersingular: bool,
    pub non_anomalous: bool,
    pub embedding_deg_gt_64: bool,
    pub generator_on_curve_and_order_r256: bool,
}

/// Checked 256-bit NIST P-256 (`secp256r1`) curve instance.
#[derive(Clone, Debug)]
pub struct CurveP256 {
    pub a: Fp256,
    pub b: Fp256,
    pub j_invariant: Fp256,
    pub gen_g: AffinePt256,
    pub cert: NistP256GuardCertificate,
}

/// Programmatically verifies that 256-bit NIST P-256 (`secp256r1`) satisfies every ordinary
/// non-special ECDLP research rule (`Delta != 0`, `j != 0, 1728`, `Phi_2/Phi_3 != 0`, non-Tate
/// isogenous, non-supersingular, non-anomalous, `ord_{r_256}(p_256) > 64`, `[r_256]G == O`).
pub fn verify_nist_p256_ordinary_guard() -> Result<NistP256GuardCertificate, String> {
    if (P256_LIMBS[0] & 3) != 3 {
        return Err("v_2(p_256 - 1) != 1".into());
    }
    if P256_LIMBS[0] != u64::MAX || (P256_LIMBS[1] as u32) != u32::MAX {
        return Err("2^96 does not divide p_256 + 1".into());
    }

    let a = Fp256::from_u64(3).neg();
    let b = Fp256(U256(B256_LIMBS));
    let four_a3 = Fp256::from_u64(4).mul(a.sqr().mul(a));
    let twentyseven_b2 = Fp256::from_u64(27).mul(b.sqr());
    let sum_disc = four_a3.add(twentyseven_b2);
    let disc = Fp256::from_u64(16).mul(sum_disc).neg();
    if disc.is_zero() || sum_disc.is_zero() {
        return Err("NIST P-256 Delta == 0".into());
    }

    let j_inv = Fp256::from_u64(1728).mul(four_a3).mul(sum_disc.inv());
    if j_inv == Fp256::ZERO || j_inv == Fp256::from_u64(1728) {
        return Err("NIST P-256 j_inv in {0, 1728}".into());
    }
    if j_inv == Fp256::from_u64(54_000) || j_inv == Fp256::from_u64(287_496) {
        return Err("NIST P-256 2-isogenous to j in {0, 1728}".into());
    }
    if j_inv.add(Fp256::from_u64(12_288_000)).is_zero() {
        return Err("NIST P-256 3-isogenous to j=0".into());
    }
    let phi3_1728 = j_inv
        .sqr()
        .sub(Fp256::from_u64(153_542_016).mul(j_inv))
        .sub(Fp256::from_u64(1_790_957_481_984));
    if phi3_1728.is_zero() {
        return Err("NIST P-256 3-isogenous to j=1728".into());
    }

    let r_ord = U256::R;
    if U256::P == r_ord {
        return Err("anomalous curve excluded".into());
    }
    let (p_plus_1, c_pp1) = U256::P.add_raw(U256::ONE);
    if c_pp1 != 0 || p_plus_1 == r_ord {
        return Err("supersingular curve excluded".into());
    }

    let rem_u64 = |u: U256, q: u64| -> u64 {
        let mut r = 0u128;
        for i in (0..4).rev() {
            r = ((r << 64) | (u.0[i] as u128)) % (q as u128);
        }
        r as u64
    };
    let p_m11 = rem_u64(U256::P, 11);
    let r_m11 = rem_u64(r_ord, 11);
    let t_m11 = (p_m11 + 1 + 11 - r_m11) % 11;
    let cm_m11 = (4 * p_m11 + 121 - (t_m11 * t_m11) % 11) % 11;
    let is_sq_mod11 = (0..11u64).any(|x| (x * x) % 11 == cm_m11);
    let is_3sq_mod11 = (0..11u64).any(|x| (3 * x * x) % 11 == cm_m11);
    if is_sq_mod11 || is_3sq_mod11 {
        return Err(format!("Tate-isogeny check mod 11 failed: {cm_m11}"));
    }

    let p_mod_r = U256::P.sub_raw(r_ord).0;
    let mut pk = U256::ONE;
    for k in 1..=64 {
        pk = pk.mul_mod(p_mod_r, r_ord);
        if pk == U256::ONE {
            return Err(format!("low MOV embedding degree k={k} on P-256"));
        }
    }

    let g = AffinePt256::new(Fp256(U256(GX256_LIMBS)), Fp256(U256(GY256_LIMBS)));
    let rhs_g = g.x.sqr().mul(g.x).add(a.mul(g.x)).add(b);
    if g.y.sqr() != rhs_g {
        return Err("NIST P-256 base point G not on curve".into());
    }
    if !p256_scalar_mul(a, g, r_ord).infinity {
        return Err("NIST P-256 `[r_256]G != O`".into());
    }

    Ok(NistP256GuardCertificate {
        v2_p_minus_1: 1,
        v2_p_plus_1: 96,
        j_invariant: j_inv,
        delta_nonzero: true,
        j_not_0_or_1728: true,
        non_2_3_modpoly_isogenous_to_0_1728: true,
        non_tate_fp_isogenous_to_0_1728: true,
        non_supersingular: true,
        non_anomalous: true,
        embedding_deg_gt_64: true,
        generator_on_curve_and_order_r256: true,
    })
}

fn p256_double(a: Fp256, pt: AffinePt256) -> AffinePt256 {
    if pt.infinity || pt.y.is_zero() {
        return AffinePt256::INFINITY;
    }
    let num = Fp256::from_u64(3).mul(pt.x.sqr()).add(a);
    let den = pt.y.add(pt.y).inv();
    let lam = num.mul(den);
    let x3 = lam.sqr().sub(pt.x.add(pt.x));
    let y3 = lam.mul(pt.x.sub(x3)).sub(pt.y);
    AffinePt256::new(x3, y3)
}

fn p256_add(a: Fp256, p1: AffinePt256, p2: AffinePt256) -> AffinePt256 {
    if p1.infinity {
        return p2;
    }
    if p2.infinity {
        return p1;
    }
    if p1.x == p2.x {
        if p1.y == p2.y {
            return p256_double(a, p1);
        } else {
            return AffinePt256::INFINITY;
        }
    }
    let lam = p2.y.sub(p1.y).mul(p2.x.sub(p1.x).inv());
    let x3 = lam.sqr().sub(p1.x).sub(p2.x);
    let y3 = lam.mul(p1.x.sub(x3)).sub(p1.y);
    AffinePt256::new(x3, y3)
}

fn p256_scalar_mul(a: Fp256, mut base: AffinePt256, exp: U256) -> AffinePt256 {
    let mut acc = AffinePt256::INFINITY;
    for b in 0..256 {
        if exp.bit(b) {
            acc = p256_add(a, acc, base);
        }
        if b < 255 {
            base = p256_double(a, base);
        }
    }
    acc
}

impl CurveP256 {
    /// Instantiates real 256-bit NIST P-256 (`secp256r1`) after running [`verify_nist_p256_ordinary_guard`].
    pub fn nist_p256_checked() -> Self {
        let cert = verify_nist_p256_ordinary_guard().expect("NIST P-256 ordinary guard must pass");
        Self {
            a: Fp256::from_u64(3).neg(),
            b: Fp256(U256(B256_LIMBS)),
            j_invariant: cert.j_invariant,
            gen_g: AffinePt256::new(Fp256(U256(GX256_LIMBS)), Fp256(U256(GY256_LIMBS))),
            cert,
        }
    }

    pub fn add(&self, p1: AffinePt256, p2: AffinePt256) -> AffinePt256 {
        p256_add(self.a, p1, p2)
    }

    pub fn mul(&self, base: AffinePt256, exp: U256) -> AffinePt256 {
        p256_scalar_mul(self.a, base, exp)
    }
}

// ============================================================================
// Section 2: Kaarelson Fixed-`m=6` Affine-Box Pure-IC & Sparse Scalar Wiedemann
// ============================================================================

/// Zero-heap stack univariate polynomial over `F_p` used by Kaarelson `m=6` Riemann-Roch elimination.
#[derive(Clone, Copy, Debug)]
struct StackPoly<const CAP: usize> {
    coeffs: [u64; CAP],
    len: usize,
}

impl<const CAP: usize> StackPoly<CAP> {
    #[inline]
    const fn zero() -> Self {
        Self {
            coeffs: [0u64; CAP],
            len: 0,
        }
    }

    #[inline]
    fn constant(c: u64, p: u64) -> Self {
        let mut out = Self::zero();
        let c = c % p;
        if c != 0 {
            out.coeffs[0] = c;
            out.len = 1;
        }
        out
    }

    #[inline]
    fn from_slice(s: &[u64], p: u64) -> Self {
        assert!(s.len() <= CAP);
        let mut out = Self::zero();
        for (i, &v) in s.iter().enumerate() {
            out.coeffs[i] = v % p;
        }
        out.len = s.len();
        out.normalize();
        out
    }

    #[inline]
    fn normalize(&mut self) {
        while self.len > 0 && self.coeffs[self.len - 1] == 0 {
            self.len -= 1;
        }
    }

    #[inline]
    fn is_zero(&self) -> bool {
        self.len == 0
    }

    #[inline]
    fn degree(&self) -> isize {
        self.len as isize - 1
    }

    #[inline]
    fn coeff(&self, i: usize) -> u64 {
        if i < self.len {
            self.coeffs[i]
        } else {
            0
        }
    }

    #[inline]
    fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for i in (0..self.len).rev() {
            acc = addm(mulm(acc, x, p), self.coeffs[i], p);
        }
        acc
    }

    #[inline]
    fn add(&self, rhs: &Self, p: u64) -> Self {
        let mut out = Self::zero();
        let m = self.len.max(rhs.len);
        for i in 0..m {
            out.coeffs[i] = addm(self.coeff(i), rhs.coeff(i), p);
        }
        out.len = m;
        out.normalize();
        out
    }

    #[inline]
    fn sub(&self, rhs: &Self, p: u64) -> Self {
        let mut out = Self::zero();
        let m = self.len.max(rhs.len);
        for i in 0..m {
            out.coeffs[i] = subm(self.coeff(i), rhs.coeff(i), p);
        }
        out.len = m;
        out.normalize();
        out
    }

    #[inline]
    fn scale(&self, c: u64, p: u64) -> Self {
        let c = c % p;
        if c == 0 || self.len == 0 {
            return Self::zero();
        }
        let mut out = Self::zero();
        for i in 0..self.len {
            out.coeffs[i] = mulm(self.coeffs[i], c, p);
        }
        out.len = self.len;
        out.normalize();
        out
    }

    #[inline]
    fn shift_down(&self, k: usize) -> Self {
        if self.len <= k {
            return Self::zero();
        }
        let mut out = Self::zero();
        let new_len = self.len - k;
        for i in 0..new_len {
            out.coeffs[i] = self.coeffs[i + k];
        }
        out.len = new_len;
        out.normalize();
        out
    }

    #[inline]
    fn mul(&self, rhs: &Self, p: u64) -> Self {
        if self.len == 0 || rhs.len == 0 {
            return Self::zero();
        }
        let out_len = self.len + rhs.len - 1;
        assert!(out_len <= CAP);
        let mut out = Self::zero();
        for i in 0..self.len {
            let ai = self.coeffs[i];
            if ai == 0 {
                continue;
            }
            for j in 0..rhs.len {
                let prod = mulm(ai, rhs.coeffs[j], p);
                out.coeffs[i + j] = addm(out.coeffs[i + j], prod, p);
            }
        }
        out.len = out_len;
        out.normalize();
        out
    }

    #[inline]
    fn taylor_shift(&self, x0: u64, p: u64) -> Self {
        if self.len <= 1 || x0 == 0 {
            return *self;
        }
        let mut a = *self;
        let n = a.len - 1;
        for k in 0..n {
            for i in (k..n).rev() {
                a.coeffs[i] = addm(a.coeffs[i], mulm(x0, a.coeffs[i + 1], p), p);
            }
        }
        a.normalize();
        a
    }

    #[inline]
    fn div_rem(&self, divisor: &Self, p: u64) -> (Self, Self) {
        assert!(divisor.len > 0);
        if self.len < divisor.len {
            return (Self::zero(), *self);
        }
        let mut rem = *self;
        let mut quo = Self::zero();
        let d_deg = divisor.len - 1;
        let inv_lc = invm(divisor.coeffs[d_deg], p);
        quo.len = self.len - d_deg;
        while rem.len >= divisor.len {
            let shift = rem.len - divisor.len;
            let coef = mulm(rem.coeffs[rem.len - 1], inv_lc, p);
            quo.coeffs[shift] = coef;
            rem.coeffs[rem.len - 1] = 0;
            for j in 0..d_deg {
                let sub = mulm(coef, divisor.coeffs[j], p);
                rem.coeffs[shift + j] = subm(rem.coeffs[shift + j], sub, p);
            }
            rem.normalize();
        }
        quo.normalize();
        (quo, rem)
    }

    #[inline]
    fn make_monic(&mut self, p: u64) {
        if self.len == 0 {
            return;
        }
        let lc = self.coeffs[self.len - 1];
        if lc == 1 {
            return;
        }
        let inv = invm(lc, p);
        for i in 0..(self.len - 1) {
            self.coeffs[i] = mulm(self.coeffs[i], inv, p);
        }
        self.coeffs[self.len - 1] = 1;
    }

    #[inline]
    fn pseudo_rem_assign(&mut self, divisor: &Self, p: u64) {
        if self.len < divisor.len {
            return;
        }
        let d_deg = divisor.len - 1;
        let b_lc = divisor.coeffs[d_deg];
        while self.len >= divisor.len {
            let shift = self.len - divisor.len;
            let a_lc = self.coeffs[self.len - 1];
            self.coeffs[self.len - 1] = 0;
            for i in 0..shift {
                if self.coeffs[i] != 0 {
                    self.coeffs[i] = mulm(self.coeffs[i], b_lc, p);
                }
            }
            for j in 0..d_deg {
                let lhs = mulm(self.coeffs[shift + j], b_lc, p);
                let rhs = mulm(a_lc, divisor.coeffs[j], p);
                self.coeffs[shift + j] = subm(lhs, rhs, p);
            }
            self.normalize();
        }
    }

    #[inline]
    fn gcd(&self, rhs: &Self, p: u64, steps_counter: &mut u64) -> Self {
        let mut a = *self;
        let mut b = *rhs;
        while b.len > 0 {
            *steps_counter += 1;
            a.pseudo_rem_assign(&b, p);
            std::mem::swap(&mut a, &mut b);
        }
        a.make_monic(p);
        a
    }

    fn roots_fp(&self, p: u64) -> Vec<u64> {
        if self.len <= 1 {
            return Vec::new();
        }
        let up = UPolyFp {
            p,
            c: self.coeffs[..self.len].to_vec(),
        };
        let mut dummy = 0u64;
        up.roots_fp_counted(&mut dummy)
    }
}

#[derive(Clone, Copy)]
struct BivA2 {
    c: [StackPoly<40>; 5],
}

impl BivA2 {
    #[inline]
    fn zero() -> Self {
        Self {
            c: [StackPoly::<40>::zero(); 5],
        }
    }

    #[inline]
    fn add(&self, rhs: &Self, p: u64) -> Self {
        let mut out = Self::zero();
        for i in 0..5 {
            out.c[i] = self.c[i].add(&rhs.c[i], p);
        }
        out
    }

    #[inline]
    fn sub(&self, rhs: &Self, p: u64) -> Self {
        let mut out = Self::zero();
        for i in 0..5 {
            out.c[i] = self.c[i].sub(&rhs.c[i], p);
        }
        out
    }

    #[inline]
    fn scale_poly(&self, s: &StackPoly<40>, p: u64) -> Self {
        let mut out = Self::zero();
        for i in 0..5 {
            out.c[i] = self.c[i].mul(s, p);
        }
        out
    }

    #[inline]
    fn scale_const(&self, s: u64, p: u64) -> Self {
        let mut out = Self::zero();
        for i in 0..5 {
            out.c[i] = self.c[i].scale(s, p);
        }
        out
    }

    #[inline]
    fn mul_trunc(&self, rhs: &Self, p: u64) -> Self {
        let mut out = Self::zero();
        for i in 0..5 {
            if self.c[i].is_zero() {
                continue;
            }
            for j in 0..(5 - i) {
                if rhs.c[j].is_zero() {
                    continue;
                }
                let pr = self.c[i].mul(&rhs.c[j], p);
                out.c[i + j] = out.c[i + j].add(&pr, p);
            }
        }
        out
    }
}

/// Short-interval affine-box factor base `B_u = {P in E_u(F_p) : 1 <= x(P) <= X, y(P) <= (p-1)/2}`.
#[derive(Clone, Debug)]
pub struct ShortIntervalFactorBase {
    pub x_bound: u64,
    pub points: Vec<AffinePt>,
    pub xs: Vec<u64>,
    pub vanishing_poly: UPolyFp,
    pub fb_over_sqrt_n: f64,
}

impl ShortIntervalFactorBase {
    pub fn enumerate(dc: &DilatedCurveFp, x_bound: u64) -> Result<Self, String> {
        let c = &dc.curve;
        if x_bound == 0 || x_bound >= c.p {
            return Err("invalid x_bound".into());
        }
        let mut points = Vec::new();
        let mut xs = Vec::new();
        for x in 1..=x_bound {
            if let Some(pt) = c.lift_x(x) {
                if pt.y != 0 {
                    points.push(pt);
                    xs.push(x);
                }
            }
        }
        let signed_len = 2 * points.len();
        let sqrt_n = (c.order_n as f64).sqrt();
        let ratio = (signed_len as f64) / sqrt_n;
        if ratio >= 0.45 {
            return Err(format!(
                "signed factor base 2|B_u|={signed_len} >= 0.45*sqrt({})",
                c.order_n
            ));
        }
        let vanishing_poly = UPolyFp::from_roots(&xs, c.p);
        Ok(Self {
            x_bound,
            points,
            xs,
            vanishing_poly,
            fb_over_sqrt_n: ratio,
        })
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.points.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }
}

/// Exterior Vieta quotient basis of monic degree-6 polynomial divisors `U_6(X) | H_B(X)`.
#[derive(Clone, Debug)]
pub struct ExteriorVietaQuotient6 {
    divisors: Vec<(StackPoly<8>, [u16; 6])>,
}

impl ExteriorVietaQuotient6 {
    pub fn build(fb: &ShortIntervalFactorBase, p: u64) -> Self {
        let f = fb.len();
        if f < 6 {
            return Self {
                divisors: Vec::new(),
            };
        }
        let mut divisors = Vec::new();
        let mut idx = [0usize, 1, 2, 3, 4, 5];
        loop {
            let mut cols = [0u16; 6];
            let mut u = StackPoly::<8>::constant(1, p);
            for k in 0..6 {
                cols[k] = idx[k] as u16;
                let lin = StackPoly::<8>::from_slice(&[negm(fb.xs[idx[k]], p), 1], p);
                u = u.mul(&lin, p);
            }
            divisors.push((u, cols));
            let mut pos = 6;
            while pos > 0 {
                pos -= 1;
                if idx[pos] + (6 - pos) < f {
                    idx[pos] += 1;
                    for j in (pos + 1)..6 {
                        idx[j] = idx[j - 1] + 1;
                    }
                    break;
                }
                if pos == 0 {
                    return Self { divisors };
                }
            }
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.divisors.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.divisors.is_empty()
    }
}

fn verify_and_extract_m6_section(
    curve: &CurveFp,
    fb: &ShortIntervalFactorBase,
    xr: u64,
    yr: u64,
    u6: &StackPoly<8>,
    cols: &[u16; 6],
    a3_val: u64,
    a2_val: u64,
    u_tay: &[u64; 6],
    w1: u64,
    w2: u64,
    inv2: u64,
) -> Option<[(usize, i64); 6]> {
    let p = curve.p;
    let yr2 = mulm(yr, yr, p);
    let a3_sq = mulm(a3_val, a3_val, p);
    let b1_val = mulm(subm(addm(a3_sq, u_tay[5], p), w2, p), inv2, p);

    let two_a3_a2 = mulm(2 % p, mulm(a3_val, a2_val, p), p);
    let two_w2_b1 = mulm(2 % p, mulm(w2, b1_val, p), p);
    let b1_sq = mulm(b1_val, b1_val, p);
    let b0_num = subm(
        subm(subm(addm(two_a3_a2, u_tay[4], p), w1, p), two_w2_b1, p),
        b1_sq,
        p,
    );
    let b0_val = mulm(b0_num, inv2, p);

    let a1_val = if a3_val != 0 {
        let mut rhs = mulm(w2, b1_sq, p);
        rhs = addm(rhs, yr2, p);
        rhs = subm(rhs, mulm(a2_val, a2_val, p), p);
        rhs = addm(rhs, mulm(2 % p, mulm(w1, b1_val, p), p), p);
        rhs = addm(rhs, mulm(2 % p, mulm(w2, b0_val, p), p), p);
        rhs = addm(rhs, mulm(2 % p, mulm(b1_val, b0_val, p), p), p);
        rhs = subm(rhs, u_tay[3], p);
        let den_raw = mulm(2 % p, a3_val, p);
        if den_raw == 0 {
            return None;
        }
        mulm(rhs, invm(den_raw, p), p)
    } else if b0_val != 0 {
        let b0_sq = mulm(b0_val, b0_val, p);
        let rhs = subm(
            addm(
                mulm(2 % p, mulm(yr2, mulm(b1_val, b0_val, p), p), p),
                mulm(w1, b0_sq, p),
                p,
            ),
            u_tay[0],
            p,
        );
        let den_raw = mulm(2 % p, mulm(yr, b0_val, p), p);
        if den_raw == 0 {
            return None;
        }
        mulm(rhs, invm(den_raw, p), p)
    } else {
        return None;
    };

    let a0_val = mulm(yr, b0_val, p);
    let neg_xr = negm(xr, p);
    let a_tay = StackPoly::<8>::from_slice(&[a0_val, a1_val, a2_val, a3_val], p);
    let b_tay = StackPoly::<8>::from_slice(&[b0_val, b1_val, 1], p);
    let a_x = a_tay.taylor_shift(neg_xr, p);
    let b_x = b_tay.taylor_shift(neg_xr, p);

    // Polynomial norm certificate: W_u(X) B_2(X)^2 - A_3(X)^2 == (X - x_R) U_6(X)
    let w_x = StackPoly::<8>::from_slice(&[curve.b, curve.a, 0, 1], p);
    let b_x2 = b_x.mul(&b_x, p);
    let w_b2 = StackPoly::<16>::from_slice(&w_x.coeffs[..w_x.len], p)
        .mul(&StackPoly::<16>::from_slice(&b_x2.coeffs[..b_x2.len], p), p);
    let a_x16 = StackPoly::<16>::from_slice(&a_x.coeffs[..a_x.len], p);
    let a_x2 = a_x16.mul(&a_x16, p);
    let lhs = w_b2.sub(&a_x2, p);

    let x_minus_xr = StackPoly::<16>::from_slice(&[neg_xr, 1], p);
    let u6_16 = StackPoly::<16>::from_slice(&u6.coeffs[..u6.len], p);
    let rhs = x_minus_xr.mul(&u6_16, p);
    if lhs.len != rhs.len || lhs.coeffs[..lhs.len] != rhs.coeffs[..rhs.len] {
        return None;
    }

    // Vieta divisibility certificate: U_6(X) | H_B(X)
    let u6_up = UPolyFp {
        p,
        c: u6.coeffs[..u6.len].to_vec(),
    };
    let mut dummy = 0u64;
    if !fb.vanishing_poly.div_rem(&u6_up, &mut dummy).1.c.is_empty() {
        return None;
    }

    // Algebraic sign extraction via y_k = -A_3(x_k) / B_2(x_k)
    let mut out = [(0usize, 1i64); 6];
    for idx in 0..6 {
        let col = cols[idx] as usize;
        let pt_can = fb.points[col];
        let ax = a_x.eval(pt_can.x, p);
        let bx = b_x.eval(pt_can.x, p);
        if bx == 0 {
            return None;
        }
        let y_sec = negm(mulm(ax, invm(bx, p), p), p);
        let sign = if y_sec == pt_can.y {
            1i64
        } else if y_sec == negm(pt_can.y, p) {
            -1i64
        } else {
            return None;
        };
        out[idx] = (col, sign);
    }
    Some(out)
}

fn solve_rr_m6_divisor(
    curve: &CurveFp,
    fb: &ShortIntervalFactorBase,
    xr: u64,
    yr: u64,
    u6: &StackPoly<8>,
    cols: &[u16; 6],
    gcd_steps_counter: &mut u64,
) -> Option<[(usize, i64); 6]> {
    let p = curve.p;
    if yr == 0 || u6.eval(xr, p) == 0 {
        return None;
    }
    let u_shift = u6.taylor_shift(xr, p);
    let mut u = [0u64; 6];
    for i in 0..6 {
        u[i] = u_shift.coeff(i);
    }
    let xr2 = mulm(xr, xr, p);
    let w1 = addm(mulm(3 % p, xr2, p), curve.a, p);
    let w2 = mulm(3 % p, xr, p);
    let yr2 = mulm(yr, yr, p);
    let inv2 = (p + 1) >> 1;

    // Boundary root a3 == 0 check
    {
        let b1_0 = mulm(subm(u[5], w2, p), inv2, p);
        let b1_0_sq = mulm(b1_0, b1_0, p);
        let b0_0 = mulm(
            subm(
                subm(subm(u[4], w1, p), mulm(2 % p, mulm(w2, b1_0, p), p), p),
                b1_0_sq,
                p,
            ),
            inv2,
            p,
        );
        if b0_0 != 0 {
            let b0_sq = mulm(b0_0, b0_0, p);
            let a1_num = subm(
                addm(
                    mulm(2 % p, mulm(yr2, mulm(b1_0, b0_0, p), p), p),
                    mulm(w1, b0_sq, p),
                    p,
                ),
                u[0],
                p,
            );
            let den_raw = mulm(2 % p, mulm(yr, b0_0, p), p);
            if den_raw != 0 {
                let den = invm(den_raw, p);
                let a1_0 = mulm(a1_num, den, p);
                let mut a2_num = mulm(yr2, b1_0_sq, p);
                a2_num = addm(a2_num, mulm(2 % p, mulm(yr2, b0_0, p), p), p);
                a2_num = addm(a2_num, mulm(2 % p, mulm(w1, mulm(b1_0, b0_0, p), p), p), p);
                a2_num = addm(a2_num, mulm(w2, b0_sq, p), p);
                a2_num = subm(a2_num, mulm(a1_0, a1_0, p), p);
                a2_num = subm(a2_num, u[1], p);
                let a2_0 = mulm(a2_num, den, p);
                if let Some(sol) = verify_and_extract_m6_section(
                    curve, fb, xr, yr, u6, cols, 0, a2_0, &u, w1, w2, inv2,
                ) {
                    return Some(sol);
                }
            }
        }
    }

    let b1 = StackPoly::<40>::from_slice(&[mulm(subm(u[5], w2, p), inv2, p), 0, inv2], p);
    let b1_sq = b1.mul(&b1, p);
    let mut beta00 = StackPoly::<40>::constant(subm(u[4], w1, p), p);
    beta00 = beta00.sub(&b1.scale(mulm(2 % p, w2, p), p), p);
    beta00 = beta00.sub(&b1_sq, p);
    beta00 = beta00.scale(inv2, p);
    let a3_poly = StackPoly::<40>::from_slice(&[0, 1], p);

    let mut b0 = BivA2::zero();
    b0.c[0] = beta00;
    b0.c[1] = a3_poly;

    let w2_plus_b1 = b1.add(&StackPoly::<40>::constant(w2, p), p);
    let mut alpha10 = b1_sq.scale(w2, p);
    alpha10 = alpha10.add(&StackPoly::<40>::constant(yr2, p), p);
    alpha10 = alpha10.add(&b1.scale(mulm(2 % p, w1, p), p), p);
    alpha10 = alpha10.add(&w2_plus_b1.mul(&beta00, p).scale(2 % p, p), p);
    alpha10 = alpha10.sub(&StackPoly::<40>::constant(u[3], p), p);
    let alpha11 = w2_plus_b1.mul(&a3_poly, p).scale(2 % p, p);

    let mut big_a1 = BivA2::zero();
    big_a1.c[0] = alpha10;
    big_a1.c[1] = alpha11;
    big_a1.c[2] = StackPoly::<40>::constant(negm(1, p), p);

    let b0_sq = b0.mul_trunc(&b0, p);
    let two_a3 = a3_poly.scale(2 % p, p);
    let four_a3_sq = a3_poly.mul(&a3_poly, p).scale(4 % p, p);

    let mut eq3_inner = b0_sq;
    let b0_lin_coef = b1
        .scale(mulm(2 % p, w2, p), p)
        .add(&StackPoly::<40>::constant(mulm(2 % p, w1, p), p), p)
        .sub(&a3_poly.scale(mulm(2 % p, yr, p), p), p);
    eq3_inner = eq3_inner.add(&b0.scale_poly(&b0_lin_coef, p), p);
    let eq3_const = b1
        .scale(mulm(2 % p, yr2, p), p)
        .add(&b1_sq.scale(w1, p), p)
        .sub(&StackPoly::<40>::constant(u[2], p), p);
    eq3_inner.c[0] = eq3_inner.c[0].add(&eq3_const, p);
    let mut two_a2_a1 = BivA2::zero();
    for k in 0..3 {
        two_a2_a1.c[k + 1] = big_a1.c[k].scale(2 % p, p);
    }
    let eq3 = eq3_inner.scale_poly(&two_a3, p).sub(&two_a2_a1, p);

    let mut eq1_inner = b0_sq.scale_const(w1, p);
    eq1_inner = eq1_inner.add(&b0.scale_poly(&b1.scale(mulm(2 % p, yr2, p), p), p), p);
    eq1_inner.c[0] = eq1_inner.c[0].sub(&StackPoly::<40>::constant(u[0], p), p);
    let two_yr_b0 = b0.scale_const(mulm(2 % p, yr, p), p);
    let eq1 = eq1_inner
        .scale_poly(&two_a3, p)
        .sub(&two_yr_b0.mul_trunc(&big_a1, p), p);

    let yr_a3 = a3_poly.scale(yr, p);
    let q2 = eq3.scale_poly(&yr_a3, p).sub(&eq1, p);
    let c2 = q2.c[2];
    if c2.is_zero() {
        if q2.c[1].is_zero() {
            return None;
        }
        let l1 = q2.c[1];
        let l0 = q2.c[0];
        let l1_2 = l1.mul(&l1, p);
        let l1_3 = l1_2.mul(&l1, p);
        let neg_l0 = l0.scale(negm(1, p), p);
        let neg_l0_2 = neg_l0.mul(&neg_l0, p);
        let neg_l0_3 = neg_l0_2.mul(&neg_l0, p);
        let r = eq3.c[3]
            .mul(&neg_l0_3, p)
            .add(&eq3.c[2].mul(&neg_l0_2, p).mul(&l1, p), p)
            .add(&eq3.c[1].mul(&neg_l0, p).mul(&l1_2, p), p)
            .add(&eq3.c[0].mul(&l1_3, p), p);
        for a3_cand in r.roots_fp(p) {
            let l1v = l1.eval(a3_cand, p);
            if l1v != 0 {
                let a2_cand = negm(mulm(l0.eval(a3_cand, p), invm(l1v, p), p), p);
                if let Some(sol) = verify_and_extract_m6_section(
                    curve, fb, xr, yr, u6, cols, a3_cand, a2_cand, &u, w1, w2, inv2,
                ) {
                    return Some(sol);
                }
            }
        }
        return None;
    }

    let e3_3 = eq3.c[3];
    let rem1_2 = c2.mul(&eq3.c[2], p).sub(&e3_3.mul(&q2.c[1], p), p);
    let rem1_1_a = c2.mul(&eq3.c[1], p).sub(&e3_3.mul(&q2.c[0], p), p);
    let rem1_0_a = c2.mul(&eq3.c[0], p);
    let l1 = c2.mul(&rem1_1_a, p).sub(&rem1_2.mul(&q2.c[1], p), p);
    let l0 = c2.mul(&rem1_0_a, p).sub(&rem1_2.mul(&q2.c[0], p), p);

    let mut eq2_inner = b0_sq.scale_const(w2, p);
    let eq2_b0_coef = b1
        .scale(mulm(2 % p, w1, p), p)
        .add(&StackPoly::<40>::constant(mulm(2 % p, yr2, p), p), p);
    eq2_inner = eq2_inner.add(&b0.scale_poly(&eq2_b0_coef, p), p);
    let two_yr = mulm(2 % p, yr, p);
    eq2_inner.c[1] = eq2_inner.c[1].sub(&b0.c[0].scale(two_yr, p), p);
    eq2_inner.c[2] = eq2_inner.c[2].sub(&b0.c[1].scale(two_yr, p), p);
    let eq2_const = b1_sq
        .scale(yr2, p)
        .sub(&StackPoly::<40>::constant(u[1], p), p);
    eq2_inner.c[0] = eq2_inner.c[0].add(&eq2_const, p);
    let eq2 = eq2_inner
        .scale_poly(&four_a3_sq, p)
        .sub(&big_a1.mul_trunc(&big_a1, p), p);

    let m3 = c2.mul(&eq2.c[3], p).sub(&eq2.c[4].mul(&q2.c[1], p), p);
    let m2_a = c2.mul(&eq2.c[2], p).sub(&eq2.c[4].mul(&q2.c[0], p), p);
    let m1_a = c2.mul(&eq2.c[1], p);
    let m0_a = c2.mul(&eq2.c[0], p);
    let m2_b = c2.mul(&m2_a, p).sub(&m3.mul(&q2.c[1], p), p);
    let m1_b = c2.mul(&m1_a, p).sub(&m3.mul(&q2.c[0], p), p);
    let m0_b = c2.mul(&m0_a, p);
    let m1 = c2.mul(&m1_b, p).sub(&m2_b.mul(&q2.c[1], p), p);
    let m0 = c2.mul(&m0_b, p).sub(&m2_b.mul(&q2.c[0], p), p);

    let l0_sq = l0.mul(&l0, p);
    let l1_sq = l1.mul(&l1, p);
    let l0_l1 = l0.mul(&l1, p);
    let num1 = c2
        .mul(&l0_sq, p)
        .sub(&q2.c[1].mul(&l0_l1, p), p)
        .add(&q2.c[0].mul(&l1_sq, p), p);
    let num2 = l1.mul(&m0, p).sub(&l0.mul(&m1, p), p);

    let r1 = num1.shift_down(2);
    let r2 = num2.shift_down(2);
    if r1.is_zero() && r2.is_zero() {
        return None;
    }

    let g = r1.gcd(&r2, p, gcd_steps_counter);
    let c2_deg2 = 2 * c2.degree();
    if g.degree() <= c2_deg2 {
        return None;
    }

    let c2_sq = c2.mul(&c2, p);
    let g_extraneous = g.gcd(&c2_sq, p, gcd_steps_counter);
    let (g_clean, _) = g.div_rem(&g_extraneous, p);
    if g_clean.len <= 1 {
        return None;
    }

    for a3_cand in g_clean.roots_fp(p) {
        if a3_cand == 0 {
            continue;
        }
        let l1v = l1.eval(a3_cand, p);
        if l1v != 0 {
            let l0v = l0.eval(a3_cand, p);
            let a2_cand = negm(mulm(l0v, invm(l1v, p), p), p);
            if let Some(sol) = verify_and_extract_m6_section(
                curve, fb, xr, yr, u6, cols, a3_cand, a2_cand, &u, w1, w2, inv2,
            ) {
                return Some(sol);
            }
        } else {
            let qa = q2.c[2].eval(a3_cand, p);
            let qb = q2.c[1].eval(a3_cand, p);
            let qc = q2.c[0].eval(a3_cand, p);
            let qpoly = StackPoly::<8>::from_slice(&[qc, qb, qa], p);
            for a2_cand in qpoly.roots_fp(p) {
                if let Some(sol) = verify_and_extract_m6_section(
                    curve, fb, xr, yr, u6, cols, a3_cand, a2_cand, &u, w1, w2, inv2,
                ) {
                    return Some(sol);
                }
            }
        }
    }
    None
}

/// Decomposes `target` into `m = 6` signed short-interval factor-base points purely via
/// exterior Vieta quotient + degree-28 Riemann-Roch subresultant elimination (zero BSGS / MITM).
pub fn decompose_kaarelson_m6_rr_vieta(
    curve: &CurveFp,
    fb: &ShortIntervalFactorBase,
    vieta6: &ExteriorVietaQuotient6,
    target: AffinePt,
    subres_checks: &mut u64,
    gcd_steps: &mut u64,
) -> Option<Vec<(usize, i64)>> {
    if target.infinity || target.y == 0 || vieta6.is_empty() {
        return None;
    }
    for (u6, cols) in &vieta6.divisors {
        *subres_checks += 1;
        if let Some(sol) = solve_rr_m6_divisor(curve, fb, target.x, target.y, u6, cols, gcd_steps) {
            return Some(sol.to_vec());
        }
    }
    None
}

/// Exact Berlekamp-Massey minimal connection polynomial over `F_n` (`n` prime).
pub fn berlekamp_massey_mod_n(seq: &[u64], n: u64, ops: &mut u64) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m_step = 1usize;
    let mut b_disc = 1u64;

    for idx in 0..seq.len() {
        let mut d = seq[idx] % n;
        for i in 1..=l {
            if c[i] != 0 && seq[idx - i] != 0 {
                *ops += 1;
                d = addm(d, mulm(c[i], seq[idx - i], n), n);
            }
        }
        if d == 0 {
            m_step += 1;
        } else if 2 * l <= idx {
            let t_prev = c.clone();
            let need_len = c.len().max(b.len() + m_step);
            c.resize(need_len, 0);
            *ops += 32;
            let coef = mulm(d, invm(b_disc, n), n);
            for (bi_idx, &bv) in b.iter().enumerate() {
                if bv != 0 {
                    *ops += 1;
                    c[bi_idx + m_step] = subm(c[bi_idx + m_step], mulm(coef, bv, n), n);
                }
            }
            l = idx + 1 - l;
            b = t_prev;
            b_disc = d;
            m_step = 1;
        } else {
            let need_len = c.len().max(b.len() + m_step);
            c.resize(need_len, 0);
            *ops += 32;
            let coef = mulm(d, invm(b_disc, n), n);
            for (bi_idx, &bv) in b.iter().enumerate() {
                if bv != 0 {
                    *ops += 1;
                    c[bi_idx + m_step] = subm(c[bi_idx + m_step], mulm(coef, bv, n), n);
                }
            }
            m_step += 1;
        }
    }
    while c.len() > 1 && *c.last().unwrap() == 0 {
        c.pop();
    }
    c
}

/// Preconditioned Black-Box Sparse Scalar Wiedemann + Berlekamp-Massey solver for `A * y == rhs (mod n)`.
pub fn sparse_wiedemann_solve_mod_n(
    rows: &[Vec<(usize, u64)>],
    rhs: &[u64],
    b_cols: usize,
    n: u64,
    seed: u64,
) -> Result<(Vec<u64>, usize, usize, u64), String> {
    assert_eq!(rows.len(), rhs.len());
    assert!(b_cols >= 1 && rows.len() >= b_cols);

    let mut rng = SplitMix64::new(seed ^ n.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let mut ops = 0u64;
    let mut total_krylov = 0usize;

    let apply_w = |v: &[u64], d1: &[u64], d2: &[u64], ops_cnt: &mut u64| -> Vec<u64> {
        let mut out = vec![0u64; b_cols];
        for (r_idx, r_entries) in rows.iter().enumerate() {
            let mut dot = 0u64;
            for &(col, val) in r_entries {
                if v[col] != 0 && val != 0 {
                    *ops_cnt += 1;
                    dot = addm(dot, mulm(val, v[col], n), n);
                }
            }
            if dot != 0 {
                *ops_cnt += 1;
                let scaled = mulm(d1[r_idx], dot, n);
                for &(col, val) in r_entries {
                    if val != 0 {
                        *ops_cnt += 1;
                        out[col] = addm(out[col], mulm(val, scaled, n), n);
                    }
                }
            }
        }
        for c in 0..b_cols {
            if out[c] != 0 {
                *ops_cnt += 1;
                out[c] = mulm(d2[c], out[c], n);
            }
        }
        out
    };

    for restart in 0..24usize {
        let d1: Vec<u64> = (0..rows.len()).map(|_| rng.range(1, n)).collect();
        let d2: Vec<u64> = (0..b_cols).map(|_| rng.range(1, n)).collect();
        let u_proj: Vec<u64> = (0..b_cols).map(|_| rng.range(1, n)).collect();

        let mut b_vec = vec![0u64; b_cols];
        for (r_idx, r_entries) in rows.iter().enumerate() {
            if rhs[r_idx] == 0 {
                continue;
            }
            ops += 1;
            let dr = mulm(d1[r_idx], rhs[r_idx] % n, n);
            for &(col, val) in r_entries {
                ops += 1;
                b_vec[col] = addm(b_vec[col], mulm(val, dr, n), n);
            }
        }
        for c in 0..b_cols {
            ops += 1;
            b_vec[c] = mulm(d2[c], b_vec[c], n);
        }

        let k_len = 2 * b_cols + 2;
        let mut seq = Vec::with_capacity(k_len);
        let mut cur = b_vec.clone();
        for step in 0..k_len {
            let mut proj = 0u64;
            for c in 0..b_cols {
                ops += 1;
                proj = addm(proj, mulm(u_proj[c], cur[c], n), n);
            }
            seq.push(proj);
            if step + 1 < k_len {
                cur = apply_w(&cur, &d1, &d2, &mut ops);
                total_krylov += 1;
            }
        }

        let c_poly = berlekamp_massey_mod_n(&seq, n, &mut ops);
        let deg_l = c_poly.len() - 1;
        if deg_l == 0 || c_poly[deg_l] == 0 {
            continue;
        }

        ops += 32;
        let neg_inv_cl = negm(invm(c_poly[deg_l], n), n);
        let mut y = vec![0u64; b_cols];
        let mut wj_b = b_vec;
        for j in 0..deg_l {
            let coeff = c_poly[deg_l - 1 - j];
            if coeff != 0 {
                for c in 0..b_cols {
                    ops += 1;
                    y[c] = addm(y[c], mulm(coeff, wj_b[c], n), n);
                }
            }
            if j + 1 < deg_l {
                wj_b = apply_w(&wj_b, &d1, &d2, &mut ops);
                total_krylov += 1;
            }
        }
        for c in 0..b_cols {
            ops += 1;
            y[c] = mulm(y[c], neg_inv_cl, n);
        }

        let ok = rows.iter().zip(rhs).all(|(r_entries, &target_u)| {
            let mut sum = 0u64;
            for &(col, val) in r_entries {
                sum = addm(sum, mulm(val, y[col], n), n);
            }
            sum == (target_u % n)
        });
        if ok {
            return Ok((y, total_krylov, restart, ops));
        }
    }
    Err("Sparse Wiedemann failed to converge after 24 random preconditioners".into())
}

/// Receipt for an end-to-end cold Kaarelson fixed-`m=6` Pure-IC solve.
#[derive(Clone, Debug)]
pub struct KaarelsonM6PureIcReceipt {
    pub p: u64,
    pub order_n: u64,
    pub j_invariant: u64,
    pub arity_m: usize,
    pub dilation_u: u64,
    pub x_bound: u64,
    pub fb_size: usize,
    pub signed_fb_over_sqrt_n: f64,
    pub vieta_quotient_dim: usize,
    pub planted_shift_nu: u64,
    pub matrix_nnz: usize,
    pub oracle_queries: u64,
    pub subresultant_checks: u64,
    pub poly_gcd_steps: u64,
    pub wiedemann_matvecs: u64,
    pub wiedemann_attempts: u32,
    pub recovered_x: u64,
    pub verified_xg_eq_q: bool,
    pub total_cold_ms: f64,
}

/// Solves `Q = [x]G` on ordinary prime-order `curve` using Kaarelson's fixed-`m=6` dilated
/// short-interval Pure Index Calculus (`T' - nu I` planted-diagonal matrix + low-memory two-pass
/// sparse scalar Wiedemann + Berlekamp-Massey over `F_n` + `[x]G == Q` verification).
pub fn solve_kaarelson_m6_pure_ic(
    curve: &CurveFp,
    g_orig: AffinePt,
    q_orig: AffinePt,
    x_bound: u64,
    seed: u64,
) -> Result<KaarelsonM6PureIcReceipt, String> {
    let t0 = Instant::now();
    curve.assert_rules();
    if g_orig.infinity || !curve.is_on_curve(g_orig) {
        return Err("generator G must be finite on curve".into());
    }
    if q_orig.infinity || !curve.is_on_curve(q_orig) {
        return Err("target Q must be finite on curve".into());
    }
    let n = curve.order_n;
    let mut rng = SplitMix64::new(seed);

    for _outer in 0..16 {
        let mut dc_fb_opt = None;
        for _ in 0..128 {
            let u = rng.uniform_nonzero(curve.p);
            let dc = curve.dilate(u);
            if let Ok(fb) = ShortIntervalFactorBase::enumerate(&dc, x_bound) {
                let f = fb.len();
                let min_fb = 7usize.max((x_bound.div_ceil(2)) as usize);
                if f >= min_fb && (n as u128) > 4u128 * (f as u128) * (f as u128) {
                    dc_fb_opt = Some((dc, fb));
                    break;
                }
            }
        }
        let (dc, fb) =
            dc_fb_opt.ok_or_else(|| "no valid short-interval dilation found".to_string())?;
        let f = fb.len();
        let g_u = dc.map_to_dilated(g_orig);
        let q_u = dc.map_to_dilated(q_orig);
        let vieta6 = ExteriorVietaQuotient6::build(&fb, dc.curve.p);
        let nu = rng.uniform_nonzero(n);

        let mut planted_rows: Vec<Vec<(usize, i64)>> = Vec::with_capacity(f);
        let mut alphas = Vec::with_capacity(f);
        let mut betas = Vec::with_capacity(f);
        let mut oracle_queries = 0u64;
        let mut subres_checks = 0u64;
        let mut gcd_steps = 0u64;

        for r_idx in 0..f {
            let shift_pt = dc.curve.mul(fb.points[r_idx], nu);
            loop {
                oracle_queries += 1;
                if oracle_queries > 200_000 {
                    return Err("Kaarelson m=6 relation collection exceeded query cap".into());
                }
                let alpha = rng.uniform(n);
                let beta = rng.uniform(n);
                let comb = dc
                    .curve
                    .add(dc.curve.mul(g_u, alpha), dc.curve.mul(q_u, beta));
                let target_r = dc.curve.add(shift_pt, comb);
                if let Some(mut terms) = decompose_kaarelson_m6_rr_vieta(
                    &dc.curve,
                    &fb,
                    &vieta6,
                    target_r,
                    &mut subres_checks,
                    &mut gcd_steps,
                ) {
                    terms.push((r_idx, -(nu as i64)));
                    planted_rows.push(terms);
                    alphas.push(alpha);
                    betas.push(beta);
                    break;
                }
            }
        }

        // Target descent row
        let (alpha_tgt, beta_tgt, tgt_terms) = loop {
            oracle_queries += 1;
            if oracle_queries > 250_000 {
                return Err("Kaarelson m=6 target descent exceeded query cap".into());
            }
            let alpha = rng.uniform(n);
            let beta = rng.uniform_nonzero(n);
            let target_r = dc
                .curve
                .add(dc.curve.mul(g_u, alpha), dc.curve.mul(q_u, beta));
            if let Some(terms) = decompose_kaarelson_m6_rr_vieta(
                &dc.curve,
                &fb,
                &vieta6,
                target_r,
                &mut subres_checks,
                &mut gcd_steps,
            ) {
                break (alpha, beta, terms);
            }
        };

        // Build transpose CSR for low-memory two-pass scalar Wiedemann `M^T * w == v_rhs (mod n)`
        let mut cols_csr: Vec<Vec<(usize, u64)>> = vec![Vec::new(); f];
        let mut matrix_nnz = 0usize;
        for (r, entries) in planted_rows.iter().enumerate() {
            let mut merged: Vec<(usize, i64)> = Vec::new();
            for &(c, val) in entries {
                if let Some(pos) = merged.iter().position(|x| x.0 == c) {
                    merged[pos].1 += val;
                } else {
                    merged.push((c, val));
                }
            }
            for (c, val) in merged {
                let v_mod = mod_i128(val as i128, n);
                if v_mod != 0 {
                    cols_csr[c].push((r, v_mod));
                    matrix_nnz += 1;
                }
            }
        }

        let mut v_rhs = vec![0u64; f];
        for (c, sgn) in tgt_terms {
            v_rhs[c] = addm(v_rhs[c], mod_i128(sgn as i128, n), n);
        }

        let apply_mt = |x: &[u64], mv: &mut u64| -> Vec<u64> {
            *mv += 1;
            let mut out = vec![0u64; f];
            for c in 0..f {
                let mut acc = 0u64;
                for &(r, val) in &cols_csr[c] {
                    acc = addm(acc, mulm(val, x[r], n), n);
                }
                out[c] = acc;
            }
            out
        };

        let mut matvecs = 0u64;
        let mut attempts_used = 0u32;
        let mut w_opt = None;
        if v_rhs.iter().all(|&v| v == 0) {
            attempts_used = 1;
            w_opt = Some(vec![0u64; f]);
        } else {
            let mut bm_ops = 0u64;
            for attempt in 1..=16u32 {
                attempts_used = attempt;
                let u_vec: Vec<u64> = (0..f).map(|_| rng.uniform(n)).collect();
                let mut cur = v_rhs.clone();
                let mut seq = Vec::with_capacity(2 * f);
                for _ in 0..(2 * f) {
                    let mut dot = 0u64;
                    for i in 0..f {
                        dot = addm(dot, mulm(u_vec[i], cur[i], n), n);
                    }
                    seq.push(dot);
                    cur = apply_mt(&cur, &mut matvecs);
                }
                let c_poly = berlekamp_massey_mod_n(&seq, n, &mut bm_ops);
                let l = c_poly.len() - 1;
                if l == 0 || c_poly[l] == 0 {
                    continue;
                }
                let mut acc = vec![0u64; f];
                let mut cur2 = v_rhs.clone();
                for k in 0..l {
                    let coef = c_poly[l - 1 - k];
                    if coef != 0 {
                        for i in 0..f {
                            acc[i] = addm(acc[i], mulm(coef, cur2[i], n), n);
                        }
                    }
                    if k + 1 < l {
                        cur2 = apply_mt(&cur2, &mut matvecs);
                    }
                }
                let neg_inv = negm(invm(c_poly[l], n), n);
                let cand: Vec<u64> = acc.into_iter().map(|v| mulm(v, neg_inv, n)).collect();
                if apply_mt(&cand, &mut matvecs) == v_rhs {
                    w_opt = Some(cand);
                    break;
                }
            }
        }

        let Some(w_vec) = w_opt else {
            continue;
        };

        let mut w_dot_alpha = 0u64;
        let mut w_dot_beta = 0u64;
        for i in 0..f {
            w_dot_alpha = addm(w_dot_alpha, mulm(w_vec[i], alphas[i], n), n);
            w_dot_beta = addm(w_dot_beta, mulm(w_vec[i], betas[i], n), n);
        }
        let delta_beta = subm(beta_tgt, w_dot_beta, n);
        if delta_beta == 0 {
            continue;
        }
        let recovered_x = mulm(subm(w_dot_alpha, alpha_tgt, n), invm(delta_beta, n), n);
        let verified = curve.mul(g_orig, recovered_x) == q_orig;
        if verified {
            return Ok(KaarelsonM6PureIcReceipt {
                p: curve.p,
                order_n: n,
                j_invariant: curve.j_invariant,
                arity_m: 6,
                dilation_u: dc.u,
                x_bound,
                fb_size: f,
                signed_fb_over_sqrt_n: fb.fb_over_sqrt_n,
                vieta_quotient_dim: vieta6.len(),
                planted_shift_nu: nu,
                matrix_nnz,
                oracle_queries,
                subresultant_checks: subres_checks,
                poly_gcd_steps: gcd_steps,
                wiedemann_matvecs: matvecs,
                wiedemann_attempts: attempts_used,
                recovered_x,
                verified_xg_eq_q: true,
                total_cold_ms: t0.elapsed().as_secs_f64() * 1e3,
            });
        }
    }
    Err("Kaarelson m=6 Pure-IC failed after 16 Las Vegas outer retries".into())
}

// ============================================================================
// Section 3: Weighted F4, T_2-Dickson Towers, Learn-Once Minimal Refutation-Cone
// Replay (`MinimalConeSLP`), Early-Abort Auditor, & Paired Pure-IC Solver
// ============================================================================

/// Generic field trait enabling `ParamPoly` and [`MinimalConeSLP`] to execute with zero dynamic
/// dispatch over both 64-bit `F_p` ([`Fp64Field`]) and 256-bit `F_{p_256}` ([`Fp256Field`]).
pub trait ConeField: Clone + Copy + Send + Sync + 'static {
    type Elem: Clone + Copy + PartialEq + Eq + std::fmt::Debug + Default + Send + Sync + 'static;

    fn zero(&self) -> Self::Elem;
    fn one(&self) -> Self::Elem;
    #[allow(clippy::wrong_self_convention)]
    fn from_u64(&self, v: u64) -> Self::Elem;
    fn is_zero(&self, a: Self::Elem) -> bool;
    fn is_one(&self, a: Self::Elem) -> bool;
    fn add(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem;
    fn sub(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem;
    fn neg(&self, a: Self::Elem) -> Self::Elem;
    fn mul(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem;
    fn inv(&self, a: Self::Elem) -> Self::Elem;

    #[inline(always)]
    fn is_invertible(&self, a: Self::Elem) -> bool {
        !self.is_zero(a)
    }
}

/// 64-bit Barrett-backed prime field implementation of [`ConeField`].
#[derive(Clone, Copy, Debug)]
pub struct Fp64Field {
    pub p: u64,
    pub barrett: Barrett,
}

impl Fp64Field {
    pub fn new(p: u64) -> Self {
        Self {
            p,
            barrett: Barrett::new(p),
        }
    }
}

impl ConeField for Fp64Field {
    type Elem = u64;

    #[inline(always)]
    fn zero(&self) -> u64 {
        0
    }
    #[inline(always)]
    fn one(&self) -> u64 {
        1
    }
    #[inline(always)]
    fn from_u64(&self, v: u64) -> u64 {
        v % self.p
    }
    #[inline(always)]
    fn is_zero(&self, a: u64) -> bool {
        a == 0
    }
    #[inline(always)]
    fn is_one(&self, a: u64) -> bool {
        a == 1
    }
    #[inline(always)]
    fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }
    #[inline(always)]
    fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }
    #[inline(always)]
    fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }
    #[inline(always)]
    fn mul(&self, a: u64, b: u64) -> u64 {
        self.barrett.mul(a, b)
    }
    #[inline(always)]
    fn inv(&self, a: u64) -> u64 {
        self.barrett.inv(a)
    }
}

/// Real 256-bit NIST P-256 field implementation of [`ConeField`].
#[derive(Clone, Copy, Debug, Default)]
pub struct Fp256Field;

impl ConeField for Fp256Field {
    type Elem = Fp256;

    #[inline(always)]
    fn zero(&self) -> Fp256 {
        Fp256::ZERO
    }
    #[inline(always)]
    fn one(&self) -> Fp256 {
        Fp256::ONE
    }
    #[inline(always)]
    fn from_u64(&self, v: u64) -> Fp256 {
        Fp256::from_u64(v)
    }
    #[inline(always)]
    fn is_zero(&self, a: Fp256) -> bool {
        a.is_zero()
    }
    #[inline(always)]
    fn is_one(&self, a: Fp256) -> bool {
        a == Fp256::ONE
    }
    #[inline(always)]
    fn add(&self, a: Fp256, b: Fp256) -> Fp256 {
        a.add(b)
    }
    #[inline(always)]
    fn sub(&self, a: Fp256, b: Fp256) -> Fp256 {
        a.sub(b)
    }
    #[inline(always)]
    fn neg(&self, a: Fp256) -> Fp256 {
        a.neg()
    }
    #[inline(always)]
    fn mul(&self, a: Fp256, b: Fp256) -> Fp256 {
        a.mul(b)
    }
    #[inline(always)]
    fn inv(&self, a: Fp256) -> Fp256 {
        a.inv()
    }
}

/// Canonical element `P_0(z_R) + y_R * P_1(z_R)` of `F[z_R, y_R] / (y_R^2 - W(z_R))`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParamPoly<E: Copy + PartialEq> {
    pub p0: Vec<E>,
    pub p1: Vec<E>,
}

impl<E: Copy + PartialEq + std::fmt::Debug + Default + Send + Sync + 'static> ParamPoly<E> {
    pub fn zero() -> Self {
        Self {
            p0: Vec::new(),
            p1: Vec::new(),
        }
    }

    pub fn trim<F: ConeField<Elem = E>>(&mut self, fld: &F) {
        while self.p0.last().is_some_and(|&c| fld.is_zero(c)) {
            self.p0.pop();
        }
        while self.p1.last().is_some_and(|&c| fld.is_zero(c)) {
            self.p1.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.p0.is_empty() && self.p1.is_empty()
    }

    pub fn as_const<F: ConeField<Elem = E>>(&self, fld: &F) -> Option<E> {
        if !self.p1.is_empty() || self.p0.len() > 1 {
            None
        } else if self.p0.is_empty() {
            Some(fld.zero())
        } else {
            Some(self.p0[0])
        }
    }

    pub fn max_z_deg(&self) -> usize {
        self.p0
            .len()
            .saturating_sub(1)
            .max(self.p1.len().saturating_sub(1))
    }

    pub fn constant<F: ConeField<Elem = E>>(c: E, fld: &F) -> Self {
        if fld.is_zero(c) {
            Self::zero()
        } else {
            Self {
                p0: vec![c],
                p1: Vec::new(),
            }
        }
    }

    pub fn zr<F: ConeField<Elem = E>>(fld: &F) -> Self {
        Self {
            p0: vec![fld.zero(), fld.one()],
            p1: Vec::new(),
        }
    }

    pub fn xr<F: ConeField<Elem = E>>(alpha: E, beta: E, fld: &F) -> Self {
        let mut s = Self {
            p0: vec![beta, alpha],
            p1: Vec::new(),
        };
        s.trim(fld);
        s
    }

    pub fn yr<F: ConeField<Elem = E>>(fld: &F) -> Self {
        Self {
            p0: Vec::new(),
            p1: vec![fld.one()],
        }
    }

    pub fn add<F: ConeField<Elem = E>>(&self, rhs: &Self, fld: &F) -> Self {
        let l0 = self.p0.len().max(rhs.p0.len());
        let l1 = self.p1.len().max(rhs.p1.len());
        let mut p0 = vec![fld.zero(); l0];
        let mut p1 = vec![fld.zero(); l1];
        for (i, &v) in self.p0.iter().enumerate() {
            p0[i] = fld.add(p0[i], v);
        }
        for (i, &v) in rhs.p0.iter().enumerate() {
            p0[i] = fld.add(p0[i], v);
        }
        for (i, &v) in self.p1.iter().enumerate() {
            p1[i] = fld.add(p1[i], v);
        }
        for (i, &v) in rhs.p1.iter().enumerate() {
            p1[i] = fld.add(p1[i], v);
        }
        let mut out = Self { p0, p1 };
        out.trim(fld);
        out
    }

    pub fn sub<F: ConeField<Elem = E>>(&self, rhs: &Self, fld: &F) -> Self {
        let l0 = self.p0.len().max(rhs.p0.len());
        let l1 = self.p1.len().max(rhs.p1.len());
        let mut p0 = vec![fld.zero(); l0];
        let mut p1 = vec![fld.zero(); l1];
        for (i, &v) in self.p0.iter().enumerate() {
            p0[i] = fld.add(p0[i], v);
        }
        for (i, &v) in rhs.p0.iter().enumerate() {
            p0[i] = fld.sub(p0[i], v);
        }
        for (i, &v) in self.p1.iter().enumerate() {
            p1[i] = fld.add(p1[i], v);
        }
        for (i, &v) in rhs.p1.iter().enumerate() {
            p1[i] = fld.sub(p1[i], v);
        }
        let mut out = Self { p0, p1 };
        out.trim(fld);
        out
    }

    pub fn scale<F: ConeField<Elem = E>>(&self, k: E, fld: &F) -> Self {
        if fld.is_zero(k) {
            return Self::zero();
        }
        let mut out = Self {
            p0: self.p0.iter().map(|&c| fld.mul(c, k)).collect(),
            p1: self.p1.iter().map(|&c| fld.mul(c, k)).collect(),
        };
        out.trim(fld);
        out
    }

    fn poly_mul_1d<F: ConeField<Elem = E>>(a: &[E], b: &[E], fld: &F) -> Vec<E> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![fld.zero(); a.len() + b.len() - 1];
        for (i, &va) in a.iter().enumerate() {
            if fld.is_zero(va) {
                continue;
            }
            for (j, &vb) in b.iter().enumerate() {
                if !fld.is_zero(vb) {
                    out[i + j] = fld.add(out[i + j], fld.mul(va, vb));
                }
            }
        }
        out
    }

    pub fn mul<F: ConeField<Elem = E>>(&self, rhs: &Self, w_cubic: &[E; 4], fld: &F) -> Self {
        let a0b0 = Self::poly_mul_1d(&self.p0, &rhs.p0, fld);
        let a1b1 = Self::poly_mul_1d(&self.p1, &rhs.p1, fld);
        let w_a1b1 = Self::poly_mul_1d(w_cubic, &a1b1, fld);
        let a0b1 = Self::poly_mul_1d(&self.p0, &rhs.p1, fld);
        let a1b0 = Self::poly_mul_1d(&self.p1, &rhs.p0, fld);

        let l0 = a0b0.len().max(w_a1b1.len());
        let mut p0 = vec![fld.zero(); l0];
        for (i, &v) in a0b0.iter().enumerate() {
            p0[i] = fld.add(p0[i], v);
        }
        for (i, &v) in w_a1b1.iter().enumerate() {
            p0[i] = fld.add(p0[i], v);
        }

        let l1 = a0b1.len().max(a1b0.len());
        let mut p1 = vec![fld.zero(); l1];
        for (i, &v) in a0b1.iter().enumerate() {
            p1[i] = fld.add(p1[i], v);
        }
        for (i, &v) in a1b0.iter().enumerate() {
            p1[i] = fld.add(p1[i], v);
        }

        let mut out = Self { p0, p1 };
        out.trim(fld);
        out
    }

    #[inline]
    pub fn eval_with_zpows<F: ConeField<Elem = E>>(
        &self,
        z_pows: &[E],
        yr: E,
        fld: &F,
        ops: &mut u64,
    ) -> E {
        let mut v0 = fld.zero();
        for (i, &c) in self.p0.iter().enumerate() {
            if !fld.is_zero(c) {
                if i == 0 {
                    v0 = fld.add(v0, c);
                } else {
                    *ops += 1;
                    v0 = fld.add(v0, fld.mul(c, z_pows[i]));
                }
            }
        }
        if self.p1.is_empty() {
            return v0;
        }
        let mut v1 = fld.zero();
        for (i, &c) in self.p1.iter().enumerate() {
            if !fld.is_zero(c) {
                if i == 0 {
                    v1 = fld.add(v1, c);
                } else {
                    *ops += 1;
                    v1 = fld.add(v1, fld.mul(c, z_pows[i]));
                }
            }
        }
        if !fld.is_zero(v1) {
            *ops += 1;
            v0 = fld.add(v0, fld.mul(yr, v1));
        }
        v0
    }

    pub fn map_coeffs<E2: Copy + PartialEq, G: Fn(E) -> E2>(&self, f: G) -> ParamPoly<E2> {
        ParamPoly {
            p0: self.p0.iter().map(|&c| f(c)).collect(),
            p1: self.p1.iter().map(|&c| f(c)).collect(),
        }
    }
}

/// Multivariate polynomial in `n` variables whose coefficients live in [`ParamPoly`].
#[derive(Clone, Debug)]
pub struct ParamMPoly<E: Copy + PartialEq> {
    pub n: usize,
    pub terms: BTreeMap<Vec<u16>, ParamPoly<E>>,
}

impl<E: Copy + PartialEq + std::fmt::Debug + Default + Send + Sync + 'static> ParamMPoly<E> {
    pub fn zero(n: usize) -> Self {
        Self {
            n,
            terms: BTreeMap::new(),
        }
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn map_coeffs<E2: Copy + PartialEq, G: Fn(E) -> E2 + Copy>(&self, f: G) -> ParamMPoly<E2> {
        ParamMPoly {
            n: self.n,
            terms: self
                .terms
                .iter()
                .map(|(k, pp)| (k.clone(), pp.map_coeffs(f)))
                .collect(),
        }
    }

    pub fn from_param(n: usize, c: ParamPoly<E>) -> Self {
        let mut f = Self::zero(n);
        if !c.is_zero() {
            f.terms.insert(vec![0u16; n], c);
        }
        f
    }

    pub fn constant<F: ConeField<Elem = E>>(n: usize, c: E, fld: &F) -> Self {
        Self::from_param(n, ParamPoly::constant(c, fld))
    }

    pub fn var<F: ConeField<Elem = E>>(n: usize, idx: usize, fld: &F) -> Self {
        let mut f = Self::zero(n);
        let mut e = vec![0u16; n];
        e[idx] = 1;
        f.terms.insert(e, ParamPoly::constant(fld.one(), fld));
        f
    }

    pub fn degree(&self) -> u32 {
        self.terms
            .keys()
            .map(|e| e.iter().map(|&x| x as u32).sum())
            .max()
            .unwrap_or(0)
    }

    pub fn add<F: ConeField<Elem = E>>(&self, rhs: &Self, fld: &F) -> Self {
        assert_eq!(self.n, rhs.n);
        let mut f = self.clone();
        for (e, c) in &rhs.terms {
            let nv = match f.terms.get(e) {
                Some(cur) => cur.add(c, fld),
                None => c.clone(),
            };
            if nv.is_zero() {
                f.terms.remove(e);
            } else {
                f.terms.insert(e.clone(), nv);
            }
        }
        f
    }

    pub fn sub<F: ConeField<Elem = E>>(&self, rhs: &Self, fld: &F) -> Self {
        assert_eq!(self.n, rhs.n);
        let mut f = self.clone();
        for (e, c) in &rhs.terms {
            let nv = match f.terms.get(e) {
                Some(cur) => cur.sub(c, fld),
                None => ParamPoly::zero().sub(c, fld),
            };
            if nv.is_zero() {
                f.terms.remove(e);
            } else {
                f.terms.insert(e.clone(), nv);
            }
        }
        f
    }

    pub fn scale_const<F: ConeField<Elem = E>>(&self, k: E, fld: &F) -> Self {
        if fld.is_zero(k) {
            return Self::zero(self.n);
        }
        let mut f = Self::zero(self.n);
        for (e, c) in &self.terms {
            let v = c.scale(k, fld);
            if !v.is_zero() {
                f.terms.insert(e.clone(), v);
            }
        }
        f
    }

    pub fn scale_param<F: ConeField<Elem = E>>(
        &self,
        k: &ParamPoly<E>,
        w_cubic: &[E; 4],
        fld: &F,
    ) -> Self {
        if k.is_zero() {
            return Self::zero(self.n);
        }
        let mut f = Self::zero(self.n);
        for (e, c) in &self.terms {
            let v = c.mul(k, w_cubic, fld);
            if !v.is_zero() {
                f.terms.insert(e.clone(), v);
            }
        }
        f
    }

    pub fn mul<F: ConeField<Elem = E>>(&self, rhs: &Self, w_cubic: &[E; 4], fld: &F) -> Self {
        assert_eq!(self.n, rhs.n);
        if self.is_zero() || rhs.is_zero() {
            return Self::zero(self.n);
        }
        let mut f = Self::zero(self.n);
        for (ea, ca) in &self.terms {
            for (eb, cb) in &rhs.terms {
                let prod = ca.mul(cb, w_cubic, fld);
                if prod.is_zero() {
                    continue;
                }
                let e: Vec<u16> = ea.iter().zip(eb).map(|(&a, &b)| a + b).collect();
                let nv = match f.terms.get(&e) {
                    Some(cur) => cur.add(&prod, fld),
                    None => prod,
                };
                if nv.is_zero() {
                    f.terms.remove(&e);
                } else {
                    f.terms.insert(e, nv);
                }
            }
        }
        f
    }

    pub fn remap(&self, n2: usize, new_pos_of_old: &[usize]) -> Self {
        assert_eq!(new_pos_of_old.len(), self.n);
        let mut out = Self::zero(n2);
        for (e, c) in &self.terms {
            let mut e2 = vec![0u16; n2];
            for (i, &k) in e.iter().enumerate() {
                if k > 0 {
                    e2[new_pos_of_old[i]] += k;
                }
            }
            out.terms.insert(e2, c.clone());
        }
        out
    }
}

/// Multivariate polynomial over `F_p` shared across weighted F4 and standard `grevlex` F4.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MPoly {
    pub n_vars: usize,
    pub terms: BTreeMap<Vec<u16>, u64>,
}

impl MPoly {
    pub fn zero(n_vars: usize) -> Self {
        Self {
            n_vars,
            terms: BTreeMap::new(),
        }
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn constant(n_vars: usize, c: u64, p: u64) -> Self {
        let mut f = Self::zero(n_vars);
        let c = c % p;
        if c != 0 {
            f.terms.insert(vec![0u16; n_vars], c);
        }
        f
    }

    pub fn var(n_vars: usize, idx: usize) -> Self {
        let mut e = vec![0u16; n_vars];
        e[idx] = 1;
        let mut f = Self::zero(n_vars);
        f.terms.insert(e, 1);
        f
    }

    pub fn add(&self, o: &Self, p: u64) -> Self {
        assert_eq!(self.n_vars, o.n_vars);
        let mut f = self.clone();
        for (e, &c) in &o.terms {
            let slot = f.terms.entry(e.clone()).or_insert(0);
            *slot = addm(*slot, c, p);
        }
        f.terms.retain(|_, &mut c| c != 0);
        f
    }

    pub fn scale(&self, k: u64, p: u64) -> Self {
        let k = k % p;
        if k == 0 {
            return Self::zero(self.n_vars);
        }
        let mut f = Self::zero(self.n_vars);
        for (e, &c) in &self.terms {
            let v = mulm(c, k, p);
            if v != 0 {
                f.terms.insert(e.clone(), v);
            }
        }
        f
    }

    pub fn sub(&self, o: &Self, p: u64) -> Self {
        self.add(&o.scale(p - 1, p), p)
    }

    pub fn mul(&self, o: &Self, p: u64) -> Self {
        assert_eq!(self.n_vars, o.n_vars);
        let mut f = Self::zero(self.n_vars);
        for (e1, &c1) in &self.terms {
            for (e2, &c2) in &o.terms {
                let e: Vec<u16> = e1.iter().zip(e2).map(|(&a, &b)| a + b).collect();
                let slot = f.terms.entry(e).or_insert(0);
                *slot = addm(*slot, mulm(c1, c2, p), p);
            }
        }
        f.terms.retain(|_, &mut c| c != 0);
        f
    }

    pub fn degree(&self) -> u32 {
        self.terms
            .keys()
            .map(|e| e.iter().map(|&x| x as u32).sum::<u32>())
            .max()
            .unwrap_or(0)
    }

    pub fn eval(&self, vals: &[u64], p: u64) -> u64 {
        let mut acc = 0u64;
        for (e, &c) in &self.terms {
            let mut t = c % p;
            for (i, &ei) in e.iter().enumerate() {
                if ei == 1 {
                    t = mulm(t, vals[i], p);
                } else if ei > 1 {
                    t = mulm(t, powm(vals[i], ei as u64, p), p);
                }
            }
            acc = addm(acc, t, p);
        }
        acc
    }
}

/// Computes the zero-dimensional quotient staircase dimension up to `cap` (`None` if `> cap`).
pub fn compute_staircase_qdim(leaders: &[Vec<u16>], n_vars: usize, cap: usize) -> Option<usize> {
    if leaders.iter().any(|l| l.iter().all(|&x| x == 0)) {
        return Some(0);
    }
    let zero = vec![0u16; n_vars];
    let mut visited: HashSet<Vec<u16>> = HashSet::new();
    let mut dq: VecDeque<Vec<u16>> = VecDeque::new();
    visited.insert(zero.clone());
    dq.push_back(zero);
    while let Some(cur) = dq.pop_front() {
        if visited.len() > cap {
            return None;
        }
        for j in 0..n_vars {
            let mut nxt = cur.clone();
            nxt[j] += 1;
            if visited.contains(&nxt) {
                continue;
            }
            let divisible = leaders
                .iter()
                .any(|la| la.iter().zip(&nxt).all(|(&a, &b)| a <= b));
            if divisible {
                continue;
            }
            visited.insert(nxt.clone());
            dq.push_back(nxt);
        }
    }
    Some(visited.len())
}

// ── T_2-Dickson Abscissa Tower (`z_{l+1} = z_l^2 - 2`) ──

/// Evaluates the monic Chebyshev/Dickson polynomial `D_{2^t}(z) mod p` via `t` steps of `z -> z^2 - 2`.
#[inline]
pub fn eval_dickson_2pow(mut z: u64, t: usize, p: u64) -> u64 {
    z %= p;
    let two = 2 % p;
    for _ in 0..t {
        z = subm(mulm(z, z, p), two, p);
    }
    z
}

/// `F_p`-splitting norm-one torus `T_2(F_p)` Dickson tower `z_{l+1} = z_l^2 - 2`, `x = alpha z_0 + beta`.
#[derive(Clone, Debug)]
pub struct DicksonT2Tower {
    pub p: u64,
    pub t: usize,
    pub alpha: u64,
    pub beta: u64,
    pub gamma0: Fp2,
    pub omega_t: Fp2,
    pub c_top: u64,
    pub z0_roots: Vec<u64>,
    pub x_set: Vec<u64>,
}

impl DicksonT2Tower {
    pub fn build(p: u64, t: usize, gamma0: Fp2, alpha: u64, beta: u64) -> Result<Self, String> {
        if p % 12 != 7 || (p - 1).is_multiple_of(4) {
            return Err(format!(
                "p={p} must satisfy p == 7 (mod 12) and v_2(p-1) == 1"
            ));
        }
        if t == 0 || t >= 60 || !(p + 1).is_multiple_of(1u64 << (t + 2)) {
            return Err(format!("2^{} must divide p + 1 = {}", t + 2, p + 1));
        }
        let alpha = alpha % p;
        let beta = beta % p;
        if alpha == 0 || gamma0.norm(p) != 1 {
            return Err("invalid alpha or gamma0 norm".into());
        }
        let omega_t = t2_primitive_2pow_root(p, t)?;
        let top_torus = gamma0.pow(1u64 << t, p);
        if top_torus == Fp2::ONE || top_torus == Fp2::new(p - 1, 0, p) {
            return Err("ramified T_2-Dickson fiber: gamma0^{2^t} == +-1".into());
        }
        let c_top = top_torus.trace_t2(p);

        let n_roots = 1usize << t;
        let mut z0_roots = Vec::with_capacity(n_roots);
        let mut x_set = Vec::with_capacity(n_roots);
        let mut cur = gamma0;
        for _ in 0..n_roots {
            let z0 = cur.trace_t2(p);
            let x = addm(mulm(alpha, z0, p), beta, p);
            z0_roots.push(z0);
            x_set.push(x);
            cur = cur.mul(omega_t, p);
        }
        z0_roots.sort_unstable();
        z0_roots.dedup();
        x_set.sort_unstable();
        x_set.dedup();
        if z0_roots.len() != n_roots || x_set.len() != n_roots {
            return Err("T_2-Dickson fiber collapsed".into());
        }
        let alpha_inv = invm(alpha, p);
        for &x in &x_set {
            let z0 = mulm(subm(x, beta, p), alpha_inv, p);
            if eval_dickson_2pow(z0, t, p) != c_top {
                return Err("T_2-Dickson polynomial evaluation check failed".into());
            }
        }

        Ok(Self {
            p,
            t,
            alpha,
            beta,
            gamma0,
            omega_t,
            c_top,
            z0_roots,
            x_set,
        })
    }

    pub fn factor_base_lifts(&self, curve: &CurveFp) -> Vec<AffinePt> {
        curve.assert_rules();
        assert_eq!(curve.p, self.p);
        let mut pts: Vec<AffinePt> = self
            .x_set
            .iter()
            .filter_map(|&x| curve.lift_x(x))
            .filter(|pt| !pt.infinity && pt.y != 0)
            .collect();
        pts.sort();
        pts
    }
}

/// Builds nested `T_2`-Dickson towers for `t = 2..=t_max` on `curve`.
pub fn build_nested_dickson_t2_towers(
    curve: &CurveFp,
    t_max: usize,
) -> Result<BTreeMap<usize, DicksonT2Tower>, String> {
    curve.assert_rules();
    let p = curve.p;
    let mut best_params: Option<(Fp2, u64, u64)> = None;
    let mut best_l3 = 0usize;

    'outer: for g_seed in 1..64u64 {
        let Some(gamma0) = hilbert90_t2(g_seed, p) else {
            continue;
        };
        let top = gamma0.pow(1u64 << t_max, p);
        if top == Fp2::ONE || top == Fp2::new(p - 1, 0, p) || top.u == 0 {
            continue;
        }
        for alpha in [1u64, 2, 3, 5, 7] {
            if alpha >= p {
                continue;
            }
            for beta in 0..p.min(256) {
                let Ok(dt2) = DicksonT2Tower::build(p, 2, gamma0, alpha, beta) else {
                    continue;
                };
                let l2 = dt2.factor_base_lifts(curve).len();
                if l2 < 4 {
                    continue;
                }
                let t3 = 3.min(t_max);
                let Ok(dt3) = DicksonT2Tower::build(p, t3, gamma0, alpha, beta) else {
                    continue;
                };
                let l3 = dt3.factor_base_lifts(curve).len();
                if l3 > best_l3 {
                    best_l3 = l3;
                    best_params = Some((gamma0, alpha, beta));
                }
                if (t_max >= 3 && l3 == 8) || (t_max == 2 && l2 == 4) {
                    break 'outer;
                }
            }
        }
    }

    let (gamma0, alpha, beta) =
        best_params.ok_or_else(|| format!("no suitable T_2-Dickson parameters over F_{p}"))?;
    let mut map = BTreeMap::new();
    for t in 2..=t_max {
        map.insert(t, DicksonT2Tower::build(p, t, gamma0, alpha, beta)?);
    }
    Ok(map)
}

/// Deterministically samples planted decomposable SAT targets and random `[k]G` query targets.
pub fn sample_planted_and_random_targets(
    curve: &CurveFp,
    gen_g: AffinePt,
    tower: &DicksonT2Tower,
    m: usize,
    n_planted: usize,
    n_random: usize,
    seed: u64,
) -> (Vec<AffinePt>, Vec<AffinePt>) {
    curve.assert_rules();
    let lifts = tower.factor_base_lifts(curve);
    let mut rng = SplitMix64::new(seed ^ ((m as u64) << 40) ^ ((tower.t as u64) << 16) ^ curve.p);
    let mut planted_out = Vec::with_capacity(n_planted);

    if lifts.len() >= m {
        let mut attempts = 0usize;
        while planted_out.len() < n_planted && attempts < n_planted * 128 + 512 {
            attempts += 1;
            let mut idxs: Vec<usize> = (0..lifts.len()).collect();
            for i in (1..idxs.len()).rev() {
                let j = rng.range(0, (i + 1) as u64) as usize;
                idxs.swap(i, j);
            }
            let mut sum_pt = AffinePt::INFINITY;
            let mut nondeg = true;
            for &id in &idxs[..m] {
                let mut pt = lifts[id];
                if (rng.next_u64() & 1) == 1 {
                    pt = curve.neg(pt);
                }
                if !sum_pt.infinity && sum_pt.x == pt.x && sum_pt.y != pt.y {
                    nondeg = false;
                    break;
                }
                sum_pt = curve.add(sum_pt, pt);
                if sum_pt.infinity {
                    nondeg = false;
                    break;
                }
            }
            if nondeg
                && !sum_pt.infinity
                && sum_pt.y != 0
                && tower.x_set.binary_search(&sum_pt.x).is_err()
            {
                planted_out.push(sum_pt);
            }
        }
    }

    let mut random_out = Vec::with_capacity(n_random);
    while random_out.len() < n_random {
        let k = rng.range(2, curve.order_n - 1);
        let pt = curve.mul(gen_g, k);
        if !pt.infinity && pt.y != 0 && tower.x_set.binary_search(&pt.x).is_err() {
            random_out.push(pt);
        }
    }
    (planted_out, random_out)
}

// ── Parametric T_2-Dickson Point-Decomposition Formulations ──

/// Algebraic point-decomposition formulation over `T_2`-Dickson towers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FormulationKind {
    DicksonT2RRPoleTowerExact,
    DicksonT2BALRootSlopeQuad,
    FlatUnivariateRRUnweighted,
    DicksonT2RRUnweighted,
}

impl FormulationKind {
    pub fn name(self) -> &'static str {
        match self {
            Self::DicksonT2RRPoleTowerExact => "Dickson_T2_RR_PoleTower_Exact",
            Self::DicksonT2BALRootSlopeQuad => "Dickson_T2_BAL_RootSlopeQuad",
            Self::FlatUnivariateRRUnweighted => "Flat_Univariate_RR_Unweighted",
            Self::DicksonT2RRUnweighted => "Dickson_T2_RR_Unweighted",
        }
    }
}

/// Structural variable role for quasihomogeneous pole-tower weight assignment.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VarRole {
    CoreA(usize),
    CoreB(usize),
    DivisorM(usize),
    RemP(usize, usize),
    QuotQ(usize, usize),
    CarryH(usize, usize),
    BalSlopeLambda,
    BalInternalU(usize),
    BalTowerZ(usize, usize),
}

pub fn weights_for_roles(formulation: FormulationKind, m: usize, roles: &[VarRole]) -> Vec<u32> {
    match formulation {
        FormulationKind::FlatUnivariateRRUnweighted | FormulationKind::DicksonT2RRUnweighted => {
            vec![1u32; roles.len()]
        }
        FormulationKind::DicksonT2BALRootSlopeQuad => roles
            .iter()
            .map(|r| match *r {
                VarRole::BalTowerZ(_, l) => 1u32 << l,
                _ => 1u32,
            })
            .collect(),
        FormulationKind::DicksonT2RRPoleTowerExact => roles
            .iter()
            .map(|role| match *role {
                VarRole::CoreA(i) => {
                    if m % 2 == 1 {
                        let d = m.div_ceil(2);
                        (2 * (d - i)) as u32
                    } else {
                        let d = m / 2;
                        (2 * (d - i) + 1) as u32
                    }
                }
                VarRole::CoreB(j) => {
                    if m % 2 == 1 {
                        let d = m.div_ceil(2);
                        (2 * (d - 1 - j) - 1) as u32
                    } else {
                        let d = m / 2;
                        (2 * (d - 1 - j)) as u32
                    }
                }
                VarRole::DivisorM(r) => (2 * (m - r)) as u32,
                VarRole::RemP(l, r) => ((1i64 << (l + 1)) - 2 * (r as i64)).max(1) as u32,
                VarRole::QuotQ(l, j_idx) => {
                    ((1i64 << (l + 2)) - 2 * (m as i64) - 2 * (j_idx as i64)).max(2) as u32
                }
                VarRole::CarryH(j, deg_d) => ((1i64 << (j + 1)) - 2 * (deg_d as i64)).max(2) as u32,
                _ => 1u32,
            })
            .collect(),
    }
}

/// Parametric polynomial template over `F[z_R, y_R] / (y_R^2 - W(z_R))` for fixed `(E, B_t, m)`.
#[derive(Clone, Debug)]
pub struct ParametricSystem<F: ConeField> {
    pub fld: F,
    pub curve_a: F::Elem,
    pub curve_b: F::Elem,
    pub alpha: F::Elem,
    pub alpha_inv: F::Elem,
    pub beta: F::Elem,
    pub c_top: F::Elem,
    pub w_cubic: [F::Elem; 4],
    pub m: usize,
    pub t: usize,
    pub formulation: FormulationKind,
    pub n_vars: usize,
    pub var_names: Vec<String>,
    pub var_roles: Vec<VarRole>,
    pub weights: Vec<u32>,
    pub c_var_indices: Vec<usize>,
    pub bal_z0_indices: Vec<usize>,
    pub eqs: Vec<ParamMPoly<F::Elem>>,
    pub max_z_deg: usize,
}

impl<F: ConeField> ParametricSystem<F> {
    pub fn instantiate_at_target(
        &self,
        x_r: F::Elem,
        y_r: F::Elem,
        ops: &mut u64,
    ) -> Vec<Vec<(Vec<u16>, F::Elem)>> {
        let fld = &self.fld;
        *ops += 1;
        let zr = fld.mul(fld.sub(x_r, self.beta), self.alpha_inv);
        let mut z_pows = Vec::with_capacity(self.max_z_deg + 1);
        z_pows.push(fld.one());
        for d in 1..=self.max_z_deg {
            *ops += 1;
            let nxt = fld.mul(z_pows[d - 1], zr);
            z_pows.push(nxt);
        }

        let mut out = Vec::with_capacity(self.eqs.len());
        for f in &self.eqs {
            let mut terms = Vec::with_capacity(f.terms.len());
            for (e, pp) in &f.terms {
                let val = pp.eval_with_zpows(&z_pows, y_r, fld, ops);
                if !fld.is_zero(val) {
                    terms.push((e.clone(), val));
                }
            }
            if !terms.is_empty() {
                out.push(terms);
            }
        }
        out
    }

    pub fn is_generic_training_target(&self, x_r: F::Elem, y_r: F::Elem) -> bool {
        let fld = &self.fld;
        let zr = fld.mul(fld.sub(x_r, self.beta), self.alpha_inv);
        let mut z_pows = Vec::with_capacity(self.max_z_deg + 1);
        z_pows.push(fld.one());
        for d in 1..=self.max_z_deg {
            z_pows.push(fld.mul(z_pows[d - 1], zr));
        }
        let mut dummy = 0u64;
        for f in &self.eqs {
            for pp in f.terms.values() {
                if !pp.is_zero() {
                    let val = pp.eval_with_zpows(&z_pows, y_r, fld, &mut dummy);
                    if !fld.is_invertible(val) {
                        return false;
                    }
                }
            }
        }
        true
    }
}

fn transformed_cubic_generic<F: ConeField>(
    fld: &F,
    curve_a: F::Elem,
    curve_b: F::Elem,
    alpha: F::Elem,
    beta: F::Elem,
) -> [F::Elem; 4] {
    let three = fld.from_u64(3);
    let a2 = fld.mul(alpha, alpha);
    let a3 = fld.mul(a2, alpha);
    let b2 = fld.mul(beta, beta);
    let b3 = fld.mul(b2, beta);
    let c3 = a3;
    let c2 = fld.mul(three, fld.mul(a2, beta));
    let c1 = fld.add(fld.mul(three, fld.mul(alpha, b2)), fld.mul(curve_a, alpha));
    let c0 = fld.add(fld.add(b3, fld.mul(curve_a, beta)), curve_b);
    [c0, c1, c2, c3]
}

fn dickson_2pow_poly_generic<F: ConeField>(fld: &F, l: usize) -> Vec<F::Elem> {
    let mut poly = vec![fld.zero(), fld.one()];
    let two = fld.from_u64(2);
    for _ in 0..l {
        let mut sq = vec![fld.zero(); poly.len() * 2 - 1];
        for (i, &va) in poly.iter().enumerate() {
            if fld.is_zero(va) {
                continue;
            }
            for (j, &vb) in poly.iter().enumerate() {
                if !fld.is_zero(vb) {
                    sq[i + j] = fld.add(sq[i + j], fld.mul(va, vb));
                }
            }
        }
        sq[0] = fld.sub(sq[0], two);
        while sq.last().is_some_and(|&c| fld.is_zero(c)) {
            sq.pop();
        }
        poly = sq;
    }
    poly
}

fn p_spx_trim<E: Copy + PartialEq + std::fmt::Debug + Default + Send + Sync + 'static>(
    a: &mut Vec<ParamMPoly<E>>,
) {
    while a.last().is_some_and(ParamMPoly::is_zero) {
        a.pop();
    }
}

fn p_spx_coeff<E: Copy + PartialEq + std::fmt::Debug + Default + Send + Sync + 'static>(
    a: &[ParamMPoly<E>],
    idx: usize,
    n_vars: usize,
) -> ParamMPoly<E> {
    a.get(idx)
        .cloned()
        .unwrap_or_else(|| ParamMPoly::zero(n_vars))
}

fn p_spx_sub<F: ConeField>(
    a: &[ParamMPoly<F::Elem>],
    b: &[ParamMPoly<F::Elem>],
    n_vars: usize,
    fld: &F,
) -> Vec<ParamMPoly<F::Elem>> {
    let len = a.len().max(b.len());
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        out.push(p_spx_coeff(a, i, n_vars).sub(&p_spx_coeff(b, i, n_vars), fld));
    }
    p_spx_trim(&mut out);
    out
}

fn p_spx_mul<F: ConeField>(
    a: &[ParamMPoly<F::Elem>],
    b: &[ParamMPoly<F::Elem>],
    n_vars: usize,
    w_cubic: &[F::Elem; 4],
    fld: &F,
) -> Vec<ParamMPoly<F::Elem>> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![ParamMPoly::zero(n_vars); a.len() + b.len() - 1];
    for (i, ca) in a.iter().enumerate() {
        if ca.is_zero() {
            continue;
        }
        for (j, cb) in b.iter().enumerate() {
            if !cb.is_zero() {
                let prod = ca.mul(cb, w_cubic, fld);
                out[i + j] = out[i + j].add(&prod, fld);
            }
        }
    }
    p_spx_trim(&mut out);
    out
}

fn build_parametric_rr_mc<F: ConeField>(
    fld: &F,
    w_cubic: &[F::Elem; 4],
    m: usize,
    c_base: usize,
    init_vars: usize,
) -> Vec<ParamMPoly<F::Elem>> {
    let zr_pp = ParamPoly::zr(fld);
    let yr_pp = ParamPoly::yr(fld);

    let (mut a_sym, b_sym) = if m % 2 == 1 {
        let d = m.div_ceil(2);
        let mut a = vec![ParamMPoly::zero(init_vars); d + 1];
        a[d] = ParamMPoly::constant(init_vars, fld.one(), fld);
        for i in 1..d {
            a[i] = ParamMPoly::var(init_vars, c_base + (i - 1), fld);
        }
        let mut b = Vec::new();
        if d >= 2 {
            b.resize(d - 1, ParamMPoly::zero(init_vars));
            for j in 0..(d - 1) {
                b[j] = ParamMPoly::var(init_vars, c_base + (d - 1) + j, fld);
            }
        }
        (a, b)
    } else {
        let d = m / 2;
        let mut a = vec![ParamMPoly::zero(init_vars); d + 1];
        for i in 1..=d {
            a[i] = ParamMPoly::var(init_vars, c_base + (i - 1), fld);
        }
        let mut b = vec![ParamMPoly::zero(init_vars); d];
        b[d - 1] = ParamMPoly::constant(init_vars, fld.one(), fld);
        for j in 0..(d - 1) {
            b[j] = ParamMPoly::var(init_vars, c_base + d + j, fld);
        }
        (a, b)
    };

    let eval_at_zr = |poly: &[ParamMPoly<F::Elem>]| -> ParamMPoly<F::Elem> {
        let mut acc = ParamMPoly::zero(init_vars);
        for c in poly.iter().rev() {
            acc = acc.scale_param(&zr_pp, w_cubic, fld).add(c, fld);
        }
        acc
    };

    let a_tilde = eval_at_zr(&a_sym);
    let b_at_r = eval_at_zr(&b_sym);
    a_sym[0] = b_at_r.scale_param(&yr_pp, w_cubic, fld).sub(&a_tilde, fld);

    let w_sym = vec![
        ParamMPoly::constant(init_vars, w_cubic[0], fld),
        ParamMPoly::constant(init_vars, w_cubic[1], fld),
        ParamMPoly::constant(init_vars, w_cubic[2], fld),
        ParamMPoly::constant(init_vars, w_cubic[3], fld),
    ];

    let a2 = p_spx_mul(&a_sym, &a_sym, init_vars, w_cubic, fld);
    let b2 = p_spx_mul(&b_sym, &b_sym, init_vars, w_cubic, fld);
    let wb2 = p_spx_mul(&w_sym, &b2, init_vars, w_cubic, fld);

    let numer = if m % 2 == 1 {
        p_spx_sub(&a2, &wb2, init_vars, fld)
    } else {
        let raw = p_spx_sub(&wb2, &a2, init_vars, fld);
        let inv_w3 = fld.inv(w_cubic[3]);
        raw.into_iter()
            .map(|f| f.scale_const(inv_w3, fld))
            .collect()
    };

    let deg = numer.len() - 1;
    let mut quot = vec![ParamMPoly::zero(init_vars); deg];
    let mut carry = numer[deg].clone();
    for i in (0..deg).rev() {
        quot[i] = carry.clone();
        carry = numer[i].add(&carry.scale_param(&zr_pp, w_cubic, fld), fld);
    }
    assert!(
        carry.is_zero(),
        "parametric RR division had non-zero remainder"
    );
    quot
}

fn make_c_names_and_roles(m: usize) -> (Vec<String>, Vec<VarRole>) {
    let mut names = Vec::with_capacity(m - 1);
    let mut roles = Vec::with_capacity(m - 1);
    if m % 2 == 1 {
        let d = m.div_ceil(2);
        for i in 1..d {
            names.push(format!("a{i}"));
            roles.push(VarRole::CoreA(i));
        }
        for j in 0..(d.saturating_sub(1)) {
            names.push(format!("b{j}"));
            roles.push(VarRole::CoreB(j));
        }
    } else {
        let d = m / 2;
        for i in 1..=d {
            names.push(format!("a{i}"));
            roles.push(VarRole::CoreA(i));
        }
        for j in 0..(d - 1) {
            names.push(format!("b{j}"));
            roles.push(VarRole::CoreB(j));
        }
    }
    (names, roles)
}

/// Builds a parametric `T_2`-Dickson decomposition template over any [`ConeField`].
pub fn build_parametric_system<F: ConeField>(
    fld: F,
    curve_a: F::Elem,
    curve_b: F::Elem,
    alpha: F::Elem,
    beta: F::Elem,
    c_top: F::Elem,
    m: usize,
    t: usize,
    formulation: FormulationKind,
) -> Result<ParametricSystem<F>, String> {
    if m < 2 {
        return Err("m must be >= 2".into());
    }
    let alpha_inv = fld.inv(alpha);
    let w_cubic = transformed_cubic_generic(&fld, curve_a, curve_b, alpha, beta);
    match formulation {
        FormulationKind::DicksonT2RRPoleTowerExact | FormulationKind::DicksonT2RRUnweighted => {
            build_param_dickson_rr(
                fld,
                curve_a,
                curve_b,
                alpha,
                alpha_inv,
                beta,
                c_top,
                w_cubic,
                m,
                t,
                formulation,
            )
        }
        FormulationKind::FlatUnivariateRRUnweighted => build_param_flat_univariate_rr(
            fld, curve_a, curve_b, alpha, alpha_inv, beta, c_top, w_cubic, m, t,
        ),
        FormulationKind::DicksonT2BALRootSlopeQuad => build_param_bal_rootslope_quad(
            fld, curve_a, curve_b, alpha, alpha_inv, beta, c_top, w_cubic, m, t,
        ),
    }
}

fn build_param_dickson_rr<F: ConeField>(
    fld: F,
    curve_a: F::Elem,
    curve_b: F::Elem,
    alpha: F::Elem,
    alpha_inv: F::Elem,
    beta: F::Elem,
    c_top: F::Elem,
    w_cubic: [F::Elem; 4],
    m: usize,
    t: usize,
    formulation: FormulationKind,
) -> Result<ParametricSystem<F>, String> {
    let max_vars = MAX_WEIGHTED_VARS;
    let (c_names, c_roles) = make_c_names_and_roles(m);
    let n_c = c_names.len();
    let mut alloc_names = c_names;
    let mut alloc_roles = c_roles;
    let m_base = alloc_names.len();
    for r in 0..m {
        alloc_names.push(format!("m{r}"));
        alloc_roles.push(VarRole::DivisorM(r));
    }

    let q_div = build_parametric_rr_mc(&fld, &w_cubic, m, 0, max_vars);
    let mut raw_eqs: Vec<ParamMPoly<F::Elem>> = Vec::new();
    for (r, q_r) in q_div.iter().enumerate().take(m) {
        raw_eqs.push(ParamMPoly::var(max_vars, m_base + r, &fld).sub(q_r, &fld));
    }
    let m_vars: Vec<ParamMPoly<F::Elem>> = (0..m)
        .map(|r| ParamMPoly::var(max_vars, m_base + r, &fld))
        .collect();

    let mut cp: Vec<usize> = (1..=t).filter(|&j| (1usize << j) >= m).collect();
    if cp.is_empty() {
        cp.push(t);
    }

    let mut prev_level = 0usize;
    let mut prev_poly: Option<Vec<ParamMPoly<F::Elem>>> = None;

    for &cp_j in &cp {
        let sq: Vec<ParamMPoly<F::Elem>> = if let Some(pv) = &prev_poly {
            assert_eq!(cp_j, prev_level + 1);
            let s = p_spx_mul(pv, pv, max_vars, &w_cubic, &fld);
            let two_c = vec![ParamMPoly::constant(max_vars, fld.from_u64(2), &fld)];
            p_spx_sub(&s, &two_c, max_vars, &fld)
        } else {
            dickson_2pow_poly_generic(&fld, cp_j)
                .into_iter()
                .map(|c| ParamMPoly::constant(max_vars, c, &fld))
                .collect()
        };

        if (1usize << cp_j) == m && prev_poly.is_none() {
            let mut rem_lin: Vec<ParamMPoly<F::Elem>> = (0..m)
                .map(|i| p_spx_coeff(&sq, i, max_vars).sub(&m_vars[i], &fld))
                .collect();
            if cp_j == t {
                for (i, rl) in rem_lin.iter().enumerate().take(m) {
                    let rhs = if i == 0 {
                        ParamMPoly::constant(max_vars, c_top, &fld)
                    } else {
                        ParamMPoly::zero(max_vars)
                    };
                    raw_eqs.push(rl.sub(&rhs, &fld));
                }
            } else {
                p_spx_trim(&mut rem_lin);
                prev_poly = Some(rem_lin);
                prev_level = cp_j;
            }
            continue;
        }

        let deg_sq = sq.len().saturating_sub(1);
        let mut coeffs: Vec<ParamMPoly<F::Elem>> = (0..=deg_sq.max(m - 1))
            .map(|i| p_spx_coeff(&sq, i, max_vars))
            .collect();
        if deg_sq >= m {
            for (s_idx, deg_d) in (m..=deg_sq).rev().enumerate() {
                let top_c = coeffs.pop().unwrap();
                let mult = if top_c.degree() <= 1 {
                    top_c
                } else {
                    let h_idx = alloc_names.len();
                    if h_idx >= max_vars {
                        return Err("variable cap exceeded".into());
                    }
                    alloc_names.push(format!("h{cp_j}_{s_idx}"));
                    alloc_roles.push(VarRole::CarryH(cp_j, deg_d));
                    let hv = ParamMPoly::var(max_vars, h_idx, &fld);
                    raw_eqs.push(hv.sub(&top_c, &fld));
                    hv
                };
                let shift = deg_d - m;
                for i in 0..m {
                    let prod = mult.mul(&m_vars[i], &w_cubic, &fld);
                    coeffs[shift + i] = coeffs[shift + i].sub(&prod, &fld);
                }
            }
        }

        if cp_j == t {
            for (i, cf) in coeffs.iter().enumerate().take(m) {
                let rhs = if i == 0 {
                    ParamMPoly::constant(max_vars, c_top, &fld)
                } else {
                    ParamMPoly::zero(max_vars)
                };
                raw_eqs.push(cf.sub(&rhs, &fld));
            }
        } else {
            let mut rj_poly = Vec::with_capacity(m);
            for (i, cf) in coeffs.iter().enumerate().take(m) {
                let r_idx = alloc_names.len();
                if r_idx >= max_vars {
                    return Err("variable cap exceeded".into());
                }
                alloc_names.push(format!("r{cp_j}_{i}"));
                alloc_roles.push(VarRole::RemP(cp_j, i));
                let rv = ParamMPoly::var(max_vars, r_idx, &fld);
                raw_eqs.push(rv.sub(cf, &fld));
                rj_poly.push(rv);
            }
            prev_poly = Some(rj_poly);
            prev_level = cp_j;
        }
    }

    let used_n = alloc_names.len();
    let mut h_idxs = Vec::new();
    let mut r_idxs = Vec::new();
    for (idx, role) in alloc_roles.iter().enumerate().take(used_n).skip(n_c + m) {
        match *role {
            VarRole::CarryH(_, _) | VarRole::QuotQ(_, _) => h_idxs.push(idx),
            _ => r_idxs.push(idx),
        }
    }
    let mut ordered_old = Vec::with_capacity(used_n);
    ordered_old.extend(h_idxs);
    ordered_old.extend(r_idxs);
    ordered_old.extend(n_c..(n_c + m));
    ordered_old.extend(0..n_c);

    let mut remap = vec![0usize; max_vars];
    let mut var_names = Vec::with_capacity(used_n);
    let mut var_roles = Vec::with_capacity(used_n);
    for (new_i, &old_v) in ordered_old.iter().enumerate() {
        remap[old_v] = new_i;
        var_names.push(alloc_names[old_v].clone());
        var_roles.push(alloc_roles[old_v]);
    }
    let c_var_indices: Vec<usize> = (0..n_c).map(|v| remap[v]).collect();
    let weights = weights_for_roles(formulation, m, &var_roles);
    let eqs: Vec<ParamMPoly<F::Elem>> = raw_eqs
        .into_iter()
        .map(|f| f.remap(used_n, &remap))
        .filter(|f| !f.is_zero())
        .collect();
    let max_z_deg = eqs
        .iter()
        .flat_map(|f| f.terms.values().map(ParamPoly::max_z_deg))
        .max()
        .unwrap_or(0);

    Ok(ParametricSystem {
        fld,
        curve_a,
        curve_b,
        alpha,
        alpha_inv,
        beta,
        c_top,
        w_cubic,
        m,
        t,
        formulation,
        n_vars: used_n,
        var_names,
        var_roles,
        weights,
        c_var_indices,
        bal_z0_indices: Vec::new(),
        eqs,
        max_z_deg,
    })
}

fn build_param_flat_univariate_rr<F: ConeField>(
    fld: F,
    curve_a: F::Elem,
    curve_b: F::Elem,
    alpha: F::Elem,
    alpha_inv: F::Elem,
    beta: F::Elem,
    c_top: F::Elem,
    w_cubic: [F::Elem; 4],
    m: usize,
    t: usize,
) -> Result<ParametricSystem<F>, String> {
    let mut vanish = dickson_2pow_poly_generic(&fld, t);
    vanish[0] = fld.sub(vanish[0], c_top);
    let deg_v = vanish.len() - 1;
    let q_free = deg_v.saturating_sub(m);
    let max_vars = (m - 1) + m + q_free;
    if max_vars > MAX_WEIGHTED_VARS {
        return Err(format!(
            "Flat_Univariate_RR_Unweighted n_vars={max_vars} > {MAX_WEIGHTED_VARS}"
        ));
    }

    let (c_names, c_roles) = make_c_names_and_roles(m);
    let n_c = c_names.len();
    let mut alloc_names = c_names;
    let mut alloc_roles = c_roles;
    let m_base = alloc_names.len();
    for r in 0..m {
        alloc_names.push(format!("m{r}"));
        alloc_roles.push(VarRole::DivisorM(r));
    }
    let q_base = alloc_names.len();
    for j in 0..q_free {
        alloc_names.push(format!("q{j}"));
        alloc_roles.push(VarRole::QuotQ(t, j));
    }

    let q_div = build_parametric_rr_mc(&fld, &w_cubic, m, 0, max_vars);
    let mut raw_eqs = Vec::new();
    for (r, q_r) in q_div.iter().enumerate().take(m) {
        raw_eqs.push(ParamMPoly::var(max_vars, m_base + r, &fld).sub(q_r, &fld));
    }
    let mut m_sym: Vec<ParamMPoly<F::Elem>> = (0..m)
        .map(|r| ParamMPoly::var(max_vars, m_base + r, &fld))
        .collect();
    m_sym.push(ParamMPoly::constant(max_vars, fld.one(), &fld));

    let v_spx: Vec<ParamMPoly<F::Elem>> = vanish
        .into_iter()
        .map(|c| ParamMPoly::constant(max_vars, c, &fld))
        .collect();
    if deg_v < m {
        for r in 0..=deg_v {
            raw_eqs.push(p_spx_coeff(&v_spx, r, max_vars));
        }
    } else {
        let mut q_sym: Vec<ParamMPoly<F::Elem>> = (0..q_free)
            .map(|j| ParamMPoly::var(max_vars, q_base + j, &fld))
            .collect();
        q_sym.push(ParamMPoly::constant(max_vars, fld.one(), &fld));
        let qm = p_spx_mul(&q_sym, &m_sym, max_vars, &w_cubic, &fld);
        let diff = p_spx_sub(&v_spx, &qm, max_vars, &fld);
        for r in 0..deg_v {
            raw_eqs.push(p_spx_coeff(&diff, r, max_vars));
        }
    }

    let mut ordered_old = Vec::with_capacity(max_vars);
    ordered_old.extend(q_base..(q_base + q_free));
    ordered_old.extend(m_base..(m_base + m));
    ordered_old.extend(0..n_c);

    let mut remap = vec![0usize; max_vars];
    let mut var_names = Vec::with_capacity(max_vars);
    let mut var_roles = Vec::with_capacity(max_vars);
    for (new_i, &old_v) in ordered_old.iter().enumerate() {
        remap[old_v] = new_i;
        var_names.push(alloc_names[old_v].clone());
        var_roles.push(alloc_roles[old_v]);
    }
    let c_var_indices: Vec<usize> = (0..n_c).map(|v| remap[v]).collect();
    let weights = weights_for_roles(FormulationKind::FlatUnivariateRRUnweighted, m, &var_roles);
    let eqs: Vec<ParamMPoly<F::Elem>> = raw_eqs
        .into_iter()
        .map(|f| f.remap(max_vars, &remap))
        .filter(|f| !f.is_zero())
        .collect();
    let max_z_deg = eqs
        .iter()
        .flat_map(|f| f.terms.values().map(ParamPoly::max_z_deg))
        .max()
        .unwrap_or(0);

    Ok(ParametricSystem {
        fld,
        curve_a,
        curve_b,
        alpha,
        alpha_inv,
        beta,
        c_top,
        w_cubic,
        m,
        t,
        formulation: FormulationKind::FlatUnivariateRRUnweighted,
        n_vars: max_vars,
        var_names,
        var_roles,
        weights,
        c_var_indices,
        bal_z0_indices: Vec::new(),
        eqs,
        max_z_deg,
    })
}

fn build_param_bal_rootslope_quad<F: ConeField>(
    fld: F,
    curve_a: F::Elem,
    curve_b: F::Elem,
    alpha: F::Elem,
    alpha_inv: F::Elem,
    beta: F::Elem,
    c_top: F::Elem,
    w_cubic: [F::Elem; 4],
    m: usize,
    t: usize,
) -> Result<ParametricSystem<F>, String> {
    let n_internal_u = m.saturating_sub(2);
    let n_vars = 1 + n_internal_u + m * t;
    if n_vars > MAX_WEIGHTED_VARS {
        return Err(format!(
            "BAL_RootSlopeQuad n_vars={n_vars} > {MAX_WEIGHTED_VARS}"
        ));
    }

    let mut var_names = Vec::with_capacity(n_vars);
    let mut var_roles = Vec::with_capacity(n_vars);
    var_names.push("lambda".to_string());
    var_roles.push(VarRole::BalSlopeLambda);

    for k in 0..n_internal_u {
        var_names.push(format!("u{k}"));
        var_roles.push(VarRole::BalInternalU(k));
    }

    let mut bal_z0_indices = Vec::with_capacity(m);
    for i in 0..m {
        bal_z0_indices.push(var_names.len());
        for l in 0..t {
            var_names.push(format!("z{i}_{l}"));
            var_roles.push(VarRole::BalTowerZ(i, l));
        }
    }

    let mut eqs: Vec<ParamMPoly<F::Elem>> = Vec::new();
    let two = ParamMPoly::constant(n_vars, fld.from_u64(2), &fld);
    let top_const = ParamMPoly::constant(n_vars, fld.add(fld.from_u64(2), c_top), &fld);

    let mut leaves = Vec::with_capacity(m);
    let beta_mp = ParamMPoly::constant(n_vars, beta, &fld);
    for &z0_idx in &bal_z0_indices {
        for l in 0..(t - 1) {
            let zl = ParamMPoly::var(n_vars, z0_idx + l, &fld);
            let zl1 = ParamMPoly::var(n_vars, z0_idx + l + 1, &fld);
            let zl2 = zl.mul(&zl, &w_cubic, &fld);
            eqs.push(zl2.sub(&zl1, &fld).sub(&two, &fld));
        }
        let z_last = ParamMPoly::var(n_vars, z0_idx + t - 1, &fld);
        let z_last2 = z_last.mul(&z_last, &w_cubic, &fld);
        eqs.push(z_last2.sub(&top_const, &fld));

        let z0 = ParamMPoly::var(n_vars, z0_idx, &fld);
        leaves.push(z0.scale_const(alpha, &fld).add(&beta_mp, &fld));
    }

    let emit_s3 = |u: &ParamMPoly<F::Elem>,
                   v: &ParamMPoly<F::Elem>,
                   w: &ParamMPoly<F::Elem>,
                   out_eqs: &mut Vec<ParamMPoly<F::Elem>>| {
        let u2 = u.mul(u, &w_cubic, &fld);
        let v2 = v.mul(v, &w_cubic, &fld);
        let w2 = w.mul(w, &w_cubic, &fld);
        let uv = u.mul(v, &w_cubic, &fld);
        let uw = u.mul(w, &w_cubic, &fld);
        let vw = v.mul(w, &w_cubic, &fld);
        let uvw = uv.mul(w, &w_cubic, &fld);
        let sum_uvw = u.add(v, &fld).add(w, &fld);
        let sym2 = uv.add(&uw, &fld).add(&vw, &fld);

        let t_quart = u2
            .mul(&v2, &w_cubic, &fld)
            .add(&u2.mul(&w2, &w_cubic, &fld), &fld)
            .add(&v2.mul(&w2, &w_cubic, &fld), &fld);
        let t_cubic = uvw
            .mul(&sum_uvw, &w_cubic, &fld)
            .scale_const(fld.from_u64(2), &fld);
        let two_a = fld.mul(fld.from_u64(2), curve_a);
        let four_b = fld.mul(fld.from_u64(4), curve_b);
        let a_sq = ParamMPoly::constant(n_vars, fld.mul(curve_a, curve_a), &fld);

        out_eqs.push(
            t_quart
                .sub(&t_cubic, &fld)
                .sub(&sym2.scale_const(two_a, &fld), &fld)
                .sub(&sum_uvw.scale_const(four_b, &fld), &fld)
                .add(&a_sq, &fld),
        );
    };

    fn build_subtree<F: ConeField>(
        slice: &[ParamMPoly<F::Elem>],
        next_u: &mut usize,
        n_vars: usize,
        fld: &F,
        emit_s3: &dyn Fn(
            &ParamMPoly<F::Elem>,
            &ParamMPoly<F::Elem>,
            &ParamMPoly<F::Elem>,
            &mut Vec<ParamMPoly<F::Elem>>,
        ),
        out_eqs: &mut Vec<ParamMPoly<F::Elem>>,
    ) -> ParamMPoly<F::Elem> {
        if slice.len() == 1 {
            return slice[0].clone();
        }
        let mid = slice.len().div_ceil(2);
        let left = build_subtree(&slice[..mid], next_u, n_vars, fld, emit_s3, out_eqs);
        let right = build_subtree(&slice[mid..], next_u, n_vars, fld, emit_s3, out_eqs);
        let u_var_idx = 1 + *next_u;
        *next_u += 1;
        let u_var = ParamMPoly::var(n_vars, u_var_idx, fld);
        emit_s3(&left, &right, &u_var, out_eqs);
        u_var
    }

    let mut next_u = 0usize;
    let mid = leaves.len().div_ceil(2);
    let u_left = build_subtree(
        &leaves[..mid],
        &mut next_u,
        n_vars,
        &fld,
        &emit_s3,
        &mut eqs,
    );
    let u_right = build_subtree(
        &leaves[mid..],
        &mut next_u,
        n_vars,
        &fld,
        &emit_s3,
        &mut eqs,
    );

    let xr_pp = ParamPoly::xr(alpha, beta, &fld);
    let yr_pp = ParamPoly::yr(&fld);
    let xr_mp = ParamMPoly::from_param(n_vars, xr_pp.clone());
    let lambda = ParamMPoly::var(n_vars, 0, &fld);
    let lambda2 = lambda.mul(&lambda, &w_cubic, &fld);

    let tilde_l = u_left.sub(&xr_mp, &fld);
    let tilde_r = u_right.sub(&xr_mp, &fld);
    let three_xr = ParamMPoly::from_param(n_vars, xr_pp.scale(fld.from_u64(3), &fld));
    let q1 = tilde_l
        .add(&tilde_r, &fld)
        .sub(&lambda2, &fld)
        .add(&three_xr, &fld);

    let two_yr = yr_pp.scale(fld.from_u64(2), &fld);
    let xr2 = xr_pp.mul(&xr_pp, &w_cubic, &fld);
    let a4_pp = xr2
        .scale(fld.from_u64(3), &fld)
        .add(&ParamPoly::constant(curve_a, &fld), &fld);
    let q2 = tilde_l
        .mul(&tilde_r, &w_cubic, &fld)
        .sub(&lambda.scale_param(&two_yr, &w_cubic, &fld), &fld)
        .sub(&ParamMPoly::from_param(n_vars, a4_pp), &fld);

    eqs.push(q1);
    eqs.push(q2);

    let weights = weights_for_roles(FormulationKind::DicksonT2BALRootSlopeQuad, m, &var_roles);
    let max_z_deg = eqs
        .iter()
        .flat_map(|f| f.terms.values().map(ParamPoly::max_z_deg))
        .max()
        .unwrap_or(0);

    Ok(ParametricSystem {
        fld,
        curve_a,
        curve_b,
        alpha,
        alpha_inv,
        beta,
        c_top,
        w_cubic,
        m,
        t,
        formulation: FormulationKind::DicksonT2BALRootSlopeQuad,
        n_vars,
        var_names,
        var_roles,
        weights,
        c_var_indices: Vec::new(),
        bal_z0_indices,
        eqs,
        max_z_deg,
    })
}

/// Concrete 64-bit instantiated `T_2`-Dickson polynomial system at a target point `R`.
#[derive(Clone, Debug)]
pub struct BuiltSystem {
    pub p: u64,
    pub curve: CurveFp,
    pub alpha: u64,
    pub beta: u64,
    pub c_top: u64,
    pub target: AffinePt,
    pub m: usize,
    pub t: usize,
    pub formulation: FormulationKind,
    pub x_set: Vec<u64>,
    pub n_vars: usize,
    pub weights: Vec<u32>,
    pub c_var_indices: Vec<usize>,
    pub bal_z0_indices: Vec<usize>,
    pub eqs: Vec<MPoly>,
    pub build_ops: u64,
}

pub fn build_parametric_for_tower_fp64(
    curve: &CurveFp,
    tower: &DicksonT2Tower,
    m: usize,
    formulation: FormulationKind,
) -> Result<ParametricSystem<Fp64Field>, String> {
    curve.assert_rules();
    if curve.p != tower.p {
        return Err("curve.p != tower.p".into());
    }
    build_parametric_system(
        Fp64Field::new(curve.p),
        curve.a,
        curve.b,
        tower.alpha,
        tower.beta,
        tower.c_top,
        m,
        tower.t,
        formulation,
    )
}

pub fn instantiate_built_system_from_param(
    param: &ParametricSystem<Fp64Field>,
    curve: &CurveFp,
    tower: &DicksonT2Tower,
    target: AffinePt,
) -> Result<BuiltSystem, String> {
    if target.infinity || !curve.is_on_curve(target) {
        return Err("target must be finite point on curve".into());
    }
    let mut build_ops = 0u64;
    let raw = param.instantiate_at_target(target.x % curve.p, target.y % curve.p, &mut build_ops);
    let mut eqs = Vec::with_capacity(raw.len());
    for poly_terms in raw {
        let mut mp = MPoly::zero(param.n_vars);
        for (e, v) in poly_terms {
            mp.terms.insert(e, v);
        }
        if !mp.is_zero() {
            eqs.push(mp);
        }
    }
    Ok(BuiltSystem {
        p: curve.p,
        curve: curve.clone(),
        alpha: tower.alpha,
        beta: tower.beta,
        c_top: tower.c_top,
        target,
        m: param.m,
        t: param.t,
        formulation: param.formulation,
        x_set: tower.x_set.clone(),
        n_vars: param.n_vars,
        weights: param.weights.clone(),
        c_var_indices: param.c_var_indices.clone(),
        bal_z0_indices: param.bal_z0_indices.clone(),
        eqs,
        build_ops,
    })
}

fn reconstruct_abm_numerical(
    curve: &CurveFp,
    alpha: u64,
    beta: u64,
    target: AffinePt,
    m: usize,
    c_vals: &[u64],
) -> (UPolyFp, UPolyFp, UPolyFp) {
    let p = curve.p;
    let zr = mulm(subm(target.x % p, beta % p, p), invm(alpha, p), p);
    let yr = target.y % p;

    let (mut a_c, b_c) = if m % 2 == 1 {
        let d = m.div_ceil(2);
        let mut a = vec![0u64; d + 1];
        a[d] = 1;
        for i in 1..d {
            a[i] = c_vals[i - 1] % p;
        }
        let mut b = vec![0u64; d.saturating_sub(1)];
        for j in 0..(d.saturating_sub(1)) {
            b[j] = c_vals[(d - 1) + j] % p;
        }
        (a, b)
    } else {
        let d = m / 2;
        let mut a = vec![0u64; d + 1];
        for i in 1..=d {
            a[i] = c_vals[i - 1] % p;
        }
        let mut b = vec![0u64; d];
        b[d - 1] = 1;
        for j in 0..(d - 1) {
            b[j] = c_vals[d + j] % p;
        }
        (a, b)
    };

    let b_poly = UPolyFp { p, c: b_c };
    let a_tilde = UPolyFp { p, c: a_c.clone() }.eval(zr);
    let b_at_r = b_poly.eval(zr);
    a_c[0] = subm(mulm(yr, b_at_r, p), a_tilde, p);
    let a_poly = UPolyFp { p, c: a_c };

    let fld = Fp64Field::new(p);
    let [w0, w1, w2, w3] = transformed_cubic_generic(&fld, curve.a, curve.b, alpha, beta);
    let w_poly = UPolyFp {
        p,
        c: vec![w0, w1, w2, w3],
    };

    let mut dummy = 0u64;
    let a2 = a_poly.mul(&a_poly, &mut dummy);
    let b2 = b_poly.mul(&b_poly, &mut dummy);
    let wb2 = w_poly.mul(&b2, &mut dummy);
    let numer = if m % 2 == 1 {
        a2.sub(&wb2, &mut dummy)
    } else {
        let raw = wb2.sub(&a2, &mut dummy);
        let inv_w3 = invm(w3, p);
        UPolyFp {
            p,
            c: raw.c.into_iter().map(|v| mulm(v, inv_w3, p)).collect(),
        }
    };

    let lin_div = UPolyFp {
        p,
        c: vec![negm(zr, p), 1],
    };
    let (m_poly, rem) = numer.div_rem(&lin_div, &mut dummy);
    assert!(
        rem.c.is_empty(),
        "numerical RR division had non-zero remainder"
    );
    (a_poly, b_poly, m_poly)
}

impl BuiltSystem {
    pub fn extract_and_verify_curve_points(&self, sol: &[u64]) -> Result<Vec<AffinePt>, String> {
        if sol.len() != self.n_vars {
            return Err("solution length mismatch".into());
        }
        let p = self.p;
        for f in &self.eqs {
            if f.eval(sol, p) != 0 {
                return Err("generator non-zero at witness".into());
            }
        }

        if self.formulation == FormulationKind::DicksonT2BALRootSlopeQuad {
            let mut base_pts = Vec::with_capacity(self.m);
            for &z0_i in &self.bal_z0_indices {
                let zi = sol[z0_i] % p;
                if eval_dickson_2pow(zi, self.t, p) != self.c_top {
                    return Err("BAL root fails Dickson check".into());
                }
                let xi = addm(mulm(self.alpha, zi, p), self.beta, p);
                if self.x_set.binary_search(&xi).is_err() {
                    return Err("BAL abscissa not in x_set".into());
                }
                let pt = self.curve.lift_x(xi).ok_or("abscissa does not lift")?;
                base_pts.push(pt);
            }
            for mask in 0..(1u64 << self.m) {
                let mut acc = AffinePt::INFINITY;
                let mut signed = Vec::with_capacity(self.m);
                for (j, &bp) in base_pts.iter().enumerate() {
                    let pt = if ((mask >> j) & 1) == 1 {
                        self.curve.neg(bp)
                    } else {
                        bp
                    };
                    signed.push(pt);
                    acc = self.curve.add(acc, pt);
                }
                if acc == self.target {
                    signed.sort();
                    return Ok(signed);
                }
            }
            return Err("BAL witness did not sum to target".into());
        }

        let c_vals: Vec<u64> = self.c_var_indices.iter().map(|&i| sol[i] % p).collect();
        let (a_poly, b_poly, m_poly) = reconstruct_abm_numerical(
            &self.curve,
            self.alpha,
            self.beta,
            self.target,
            self.m,
            &c_vals,
        );
        let mut dummy = 0u64;
        let distinct_z = m_poly.roots_fp_counted(&mut dummy);
        if distinct_z.len() != self.m {
            return Err("M_c(Z) did not split into m distinct F_p roots".into());
        }

        let mut pts = Vec::with_capacity(self.m);
        for &zi in &distinct_z {
            if eval_dickson_2pow(zi, self.t, p) != self.c_top {
                return Err("root fails Dickson check".into());
            }
            let xi = addm(mulm(self.alpha, zi, p), self.beta, p);
            if self.x_set.binary_search(&xi).is_err() {
                return Err("abscissa not in x_set".into());
            }
            let av = a_poly.eval(zi);
            let bv = b_poly.eval(zi);
            let yi = if bv != 0 {
                mulm(negm(av, p), invm(bv, p), p)
            } else if xi == self.target.x % p {
                self.target.y % p
            } else {
                return Err("degenerate pole cancellation".into());
            };
            let pt = AffinePt::new(xi, yi);
            if !self.curve.is_on_curve(pt) {
                return Err("extracted point not on curve".into());
            }
            pts.push(pt);
        }
        let mut acc = AffinePt::INFINITY;
        for &pt in &pts {
            acc = self.curve.add(acc, pt);
        }
        if acc != self.target {
            return Err("extracted points did not sum to target R".into());
        }
        pts.sort();
        Ok(pts)
    }
}

// ── Weighted F4 (`wdegrevlex`) Engine ──

pub const MAX_WEIGHTED_VARS: usize = 72;
pub const PUBLIC_WORDS: usize = 18;

#[derive(Default, Clone, Copy)]
pub struct FastHasher(u64);
impl Hasher for FastHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = self.0.wrapping_mul(0x0100_0000_01b3) ^ (b as u64);
        }
    }
    #[inline]
    fn write_u64(&mut self, i: u64) {
        if self.0 == 0 {
            self.0 = i;
        } else {
            self.0 = self.0.rotate_left(23).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ i;
        }
    }
    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.0 = (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ self.0.rotate_left(19);
    }
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
}

pub type FastMap<K, V> = HashMap<K, V, BuildHasherDefault<FastHasher>>;
pub type FastSet<K> = HashSet<K, BuildHasherDefault<FastHasher>>;

const WORD_MIX_18: [u64; PUBLIC_WORDS] = [
    0x9E37_79B9_7F4A_7C15,
    0xBF58_476D_1CE4_E5B9,
    0x94D0_49BB_1331_11EB,
    0xD6E8_FEB8_6659_FD93,
    0xA5A3_5625_AA39_649D,
    0xC2B2_AE3D_27D4_EB4F,
    0x1656_67B1_9E37_79F9,
    0x85EB_CA77_C2B2_AE63,
    0x27D4_EB2F_1656_67C5,
    0x9E37_79B1_85EB_CA87,
    0x517C_C1B7_2722_0A95,
    0x90B1_5A32_614F_87C3,
    0x6C62_272E_07BB_0143,
    0xD816_3841_2F9A_BC57,
    0x7F4A_7C15_9E37_79B9,
    0x1CE4_E5B9_BF58_476D,
    0x1331_11EB_94D0_49BB,
    0x6659_FD93_D6E8_FEB9,
];

#[inline(always)]
fn word_hash_contrib(k: usize, w: u64) -> u64 {
    w.wrapping_mul(WORD_MIX_18[k]).rotate_left(31)
}

#[inline(always)]
fn finalize_mono_hash(word_sum: u64, d1: u32, d2: u32) -> u64 {
    let mut h = word_sum ^ (((d1 as u64) << 32) | (d2 as u64));
    h = (h ^ (h >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    h = (h ^ (h >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    h ^ (h >> 31)
}

/// Packed weighted monomial (`wdegrevlex`, up to 72 variables).
#[repr(C, align(16))]
#[derive(Clone, Copy, Debug)]
pub struct Mono72W {
    pub wdeg: u32,
    pub udeg: u32,
    pub exps: [[u16; 4]; PUBLIC_WORDS],
}

impl Default for Mono72W {
    #[inline(always)]
    fn default() -> Self {
        Self {
            wdeg: 0,
            udeg: 0,
            exps: [[0u16; 4]; PUBLIC_WORDS],
        }
    }
}

impl PartialEq for Mono72W {
    #[inline(always)]
    fn eq(&self, other: &Self) -> bool {
        self.wdeg == other.wdeg && self.udeg == other.udeg && self.exps == other.exps
    }
}
impl Eq for Mono72W {}

impl Hash for Mono72W {
    #[inline(always)]
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write_u64(self.fast_hash());
    }
}

impl Mono72W {
    #[inline(always)]
    pub fn one() -> Self {
        Self::default()
    }

    #[inline(always)]
    pub fn word4(&self, k: usize) -> u64 {
        let [a, b, c, d] = self.exps[k];
        (a as u64) | ((b as u64) << 16) | ((c as u64) << 32) | ((d as u64) << 48)
    }

    #[inline(always)]
    pub fn word_hash_sum(&self, active_words: usize) -> u64 {
        let mut s = 0u64;
        for k in 0..active_words.min(PUBLIC_WORDS) {
            let w = self.word4(k);
            if w != 0 {
                s = s.wrapping_add(word_hash_contrib(k, w));
            }
        }
        s
    }

    #[inline(always)]
    pub fn fast_hash(&self) -> u64 {
        finalize_mono_hash(self.word_hash_sum(PUBLIC_WORDS), self.wdeg, self.udeg)
    }

    #[inline(always)]
    pub fn eq_active(&self, other: &Self, active_words: usize) -> bool {
        self.wdeg == other.wdeg
            && self.udeg == other.udeg
            && self.exps[..active_words] == other.exps[..active_words]
    }

    pub fn from_exps(exps: &[u16], weights: &[u32]) -> Self {
        assert!(exps.len() <= MAX_WEIGHTED_VARS && exps.len() == weights.len());
        let mut arr = [[0u16; 4]; PUBLIC_WORDS];
        let mut udeg = 0u32;
        let mut wdeg = 0u64;
        for (i, &e) in exps.iter().enumerate() {
            arr[i >> 2][i & 3] = e;
            udeg += e as u32;
            wdeg += (e as u64) * (weights[i] as u64);
        }
        Self {
            wdeg: wdeg as u32,
            udeg,
            exps: arr,
        }
    }

    pub fn to_exps(&self, n_vars: usize) -> Vec<u16> {
        (0..n_vars).map(|i| self.exps[i >> 2][i & 3]).collect()
    }

    #[inline(always)]
    pub fn exp(&self, i: usize) -> u16 {
        self.exps[i >> 2][i & 3]
    }

    #[inline(always)]
    pub fn mul(self, rhs: Self, active_words: usize) -> Self {
        let mut exps = [[0u16; 4]; PUBLIC_WORDS];
        for k in 0..active_words {
            exps[k] = [
                self.exps[k][0] + rhs.exps[k][0],
                self.exps[k][1] + rhs.exps[k][1],
                self.exps[k][2] + rhs.exps[k][2],
                self.exps[k][3] + rhs.exps[k][3],
            ];
        }
        Self {
            wdeg: self.wdeg + rhs.wdeg,
            udeg: self.udeg + rhs.udeg,
            exps,
        }
    }

    #[inline(always)]
    pub fn div_exact(self, divisor: Self, active_words: usize) -> Self {
        let mut exps = [[0u16; 4]; PUBLIC_WORDS];
        for k in 0..active_words {
            exps[k] = [
                self.exps[k][0] - divisor.exps[k][0],
                self.exps[k][1] - divisor.exps[k][1],
                self.exps[k][2] - divisor.exps[k][2],
                self.exps[k][3] - divisor.exps[k][3],
            ];
        }
        Self {
            wdeg: self.wdeg - divisor.wdeg,
            udeg: self.udeg - divisor.udeg,
            exps,
        }
    }

    #[inline(always)]
    pub fn divides(&self, target: &Self, active_words: usize) -> bool {
        if self.wdeg > target.wdeg || self.udeg > target.udeg {
            return false;
        }
        for k in 0..active_words {
            let [a0, a1, a2, a3] = self.exps[k];
            let [b0, b1, b2, b3] = target.exps[k];
            if (a0 > b0) | (a1 > b1) | (a2 > b2) | (a3 > b3) {
                return false;
            }
        }
        true
    }

    #[inline(always)]
    pub fn lcm_equals(&self, rhs: &Self, target: &Self, active_words: usize) -> bool {
        for k in 0..active_words {
            let [a0, a1, a2, a3] = self.exps[k];
            let [b0, b1, b2, b3] = rhs.exps[k];
            let [t0, t1, t2, t3] = target.exps[k];
            if (a0.max(b0) != t0) | (a1.max(b1) != t1) | (a2.max(b2) != t2) | (a3.max(b3) != t3) {
                return false;
            }
        }
        true
    }

    #[inline]
    pub fn lcm_padded(
        &self,
        rhs: &Self,
        weights_padded: &[[u32; 4]; PUBLIC_WORDS],
        active_words: usize,
    ) -> Self {
        let mut exps = [[0u16; 4]; PUBLIC_WORDS];
        let mut udeg = 0u32;
        let mut wdeg = 0u64;
        for k in 0..active_words {
            let [a0, a1, a2, a3] = self.exps[k];
            let [b0, b1, b2, b3] = rhs.exps[k];
            if (a0 | a1 | a2 | a3 | b0 | b1 | b2 | b3) == 0 {
                continue;
            }
            let e0 = a0.max(b0);
            let e1 = a1.max(b1);
            let e2 = a2.max(b2);
            let e3 = a3.max(b3);
            exps[k] = [e0, e1, e2, e3];
            udeg += (e0 as u32) + (e1 as u32) + (e2 as u32) + (e3 as u32);
            let [w0, w1, w2, w3] = weights_padded[k];
            wdeg += (e0 as u64) * (w0 as u64)
                + (e1 as u64) * (w1 as u64)
                + (e2 as u64) * (w2 as u64)
                + (e3 as u64) * (w3 as u64);
        }
        Self {
            wdeg: wdeg as u32,
            udeg,
            exps,
        }
    }

    #[inline(always)]
    pub fn supp_mask(&self, active_words: usize) -> u128 {
        let mut mask = 0u128;
        for k in 0..active_words {
            let [e0, e1, e2, e3] = self.exps[k];
            if (e0 | e1 | e2 | e3) == 0 {
                continue;
            }
            let base = k * 4;
            if e0 != 0 {
                mask |= 1u128 << base;
            }
            if e1 != 0 {
                mask |= 1u128 << (base + 1);
            }
            if e2 != 0 {
                mask |= 1u128 << (base + 2);
            }
            if e3 != 0 {
                mask |= 1u128 << (base + 3);
            }
        }
        mask
    }

    #[inline(always)]
    pub fn cmp_wgrevlex(&self, other: &Self, active_words: usize) -> Ordering {
        match self.wdeg.cmp(&other.wdeg) {
            Ordering::Equal => {}
            ord => return ord,
        }
        for k in (0..active_words).rev() {
            let wa = self.word4(k);
            let wb = other.word4(k);
            if wa != wb {
                return wb.cmp(&wa);
            }
        }
        Ordering::Equal
    }
}

pub type WF4Poly = Vec<(Mono72W, u32)>;

#[derive(Clone, Debug)]
pub struct WF4Config {
    pub max_wdegree: u32,
    pub max_cols_cap: usize,
    pub max_nnz_cap: usize,
    pub budget: Option<Duration>,
}

impl Default for WF4Config {
    fn default() -> Self {
        Self {
            max_wdegree: 10_000_000,
            max_cols_cap: 500_000,
            max_nnz_cap: 100_000_000,
            budget: Some(Duration::from_secs(30)),
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct WF4Metrics {
    pub inconsistent: bool,
    pub timed_out: bool,
    pub capped: bool,
    pub d_f4_weighted: u32,
    pub d_new_weighted: u32,
    pub degree_reached_weighted: u32,
    pub max_unweighted_deg: u32,
    pub refutation_step_w_deg: Option<u32>,
    pub refutation_step_u_deg: Option<u32>,
    pub steps: usize,
    pub total_macaulay_rows: usize,
    pub max_rows: usize,
    pub max_cols: usize,
    pub field_ops: u64,
    pub inv_count: u64,
    pub basis_size: usize,
    pub ms: f64,
}

#[derive(Clone, Debug)]
pub struct WF4Result {
    pub basis: Vec<WF4Poly>,
    pub metrics: WF4Metrics,
}

#[derive(Clone)]
struct CritPairW {
    seq: u64,
    i: usize,
    j: usize,
    supp: u128,
    lcm: Mono72W,
}

fn gm_update_w(
    h: Mono72W,
    lms: &[Mono72W],
    lm_supps: &[u128],
    pairs: &mut Vec<CritPairW>,
    pair_refcnt: &mut [u32],
    alive: &mut [bool],
    k: usize,
    weights_padded: &[[u32; 4]; PUBLIC_WORDS],
    active_words: usize,
) -> Vec<(usize, u128, Mono72W)> {
    let h_supp = h.supp_mask(active_words);
    let mut write_idx = 0usize;
    for read_idx in 0..pairs.len() {
        let keep = {
            let pr = &pairs[read_idx];
            (h_supp & !pr.supp) != 0
                || h.wdeg > pr.lcm.wdeg
                || h.udeg > pr.lcm.udeg
                || !h.divides(&pr.lcm, active_words)
                || lms[pr.i].lcm_equals(&h, &pr.lcm, active_words)
                || lms[pr.j].lcm_equals(&h, &pr.lcm, active_words)
        };
        if keep {
            if write_idx != read_idx {
                pairs[write_idx] = pairs[read_idx].clone();
            }
            write_idx += 1;
        } else {
            let pr = &pairs[read_idx];
            pair_refcnt[pr.i] -= 1;
            pair_refcnt[pr.j] -= 1;
        }
    }
    pairs.truncate(write_idx);

    let mut cand: Vec<(usize, usize, u128, bool, Mono72W)> = Vec::with_capacity(k);
    for i in 0..k {
        if !alive[i] {
            continue;
        }
        let lmi = lms[i];
        let i_supp = lm_supps[i];
        if (h_supp & !i_supp) == 0 && h.divides(&lmi, active_words) {
            alive[i] = false;
        }
        let cp = (h_supp & i_supp) == 0;
        let l = if cp {
            h.mul(lmi, active_words)
        } else {
            h.lcm_padded(&lmi, weights_padded, active_words)
        };
        cand.push((cand.len(), i, h_supp | i_supp, cp, l));
    }

    cand.sort_unstable_by(|a, b| {
        a.4.wdeg
            .cmp(&b.4.wdeg)
            .then_with(|| a.4.udeg.cmp(&b.4.udeg))
            .then_with(|| a.0.cmp(&b.0))
    });

    let n_c = cand.len();
    let mut kept = vec![true; n_c];
    for a in 0..n_c {
        if cand[a].3 {
            continue;
        }
        let a_supp = cand[a].2;
        let a_wdeg = cand[a].4.wdeg;
        let a_udeg = cand[a].4.udeg;
        let a_orig = cand[a].0;
        for b in 0..n_c {
            if cand[b].4.wdeg > a_wdeg {
                break;
            }
            if b == a || !kept[b] || (cand[b].2 & !a_supp) != 0 || cand[b].4.udeg > a_udeg {
                continue;
            }
            if cand[b].4.divides(&cand[a].4, active_words) {
                if cand[b].4.eq_active(&cand[a].4, active_words) && cand[b].0 < a_orig {
                    continue;
                }
                kept[a] = false;
                break;
            }
        }
    }

    cand.into_iter()
        .zip(kept)
        .filter_map(|((_, i, s, cp, l), keep)| (!cp && keep).then_some((i, s, l)))
        .collect()
}

/// Generic two-level 64-bit hierarchical bitset sparse accumulator over any [`ConeField`].
pub struct SparseFieldAcc<F: ConeField> {
    vals: Vec<F::Elem>,
    l2: Vec<u64>,
    l1: Vec<u64>,
    active_l1_len: usize,
}

impl<F: ConeField> Default for SparseFieldAcc<F> {
    fn default() -> Self {
        Self::new()
    }
}

impl<F: ConeField> SparseFieldAcc<F> {
    pub fn new() -> Self {
        Self {
            vals: Vec::new(),
            l2: Vec::new(),
            l1: Vec::new(),
            active_l1_len: 0,
        }
    }

    #[inline]
    pub fn clear_all(&mut self, fld: &F) {
        let z = fld.zero();
        for i1 in 0..self.active_l1_len {
            let mut w1 = self.l1[i1];
            if w1 != 0 {
                self.l1[i1] = 0;
                while w1 != 0 {
                    let b1 = w1.trailing_zeros() as usize;
                    w1 &= w1 - 1;
                    let i2 = (i1 << 6) | b1;
                    let mut w2 = self.l2[i2];
                    self.l2[i2] = 0;
                    while w2 != 0 {
                        let b2 = w2.trailing_zeros() as usize;
                        w2 &= w2 - 1;
                        self.vals[(i2 << 6) | b2] = z;
                    }
                }
            }
        }
    }

    #[inline]
    pub fn prepare(&mut self, n_cols: usize, fld: &F) {
        self.clear_all(fld);
        let n_cols = n_cols.max(1);
        let l2_len = n_cols.div_ceil(64);
        let l1_len = l2_len.div_ceil(64);
        if self.vals.len() < n_cols {
            self.vals
                .resize(n_cols.next_power_of_two().max(64), fld.zero());
        }
        if self.l2.len() < l2_len {
            self.l2.resize(l2_len.next_power_of_two().max(4), 0);
        }
        if self.l1.len() < l1_len {
            self.l1.resize(l1_len.next_power_of_two().max(4), 0);
        }
        self.active_l1_len = l1_len;
    }

    #[inline(always)]
    pub fn set_nonzero(&mut self, col: usize, val: F::Elem, fld: &F) {
        if fld.is_zero(val) {
            return;
        }
        self.vals[col] = val;
        let i2 = col >> 6;
        let prev2 = self.l2[i2];
        self.l2[i2] = prev2 | (1u64 << (col & 63));
        if prev2 == 0 {
            self.l1[i2 >> 6] |= 1u64 << (i2 & 63);
        }
    }

    #[inline(always)]
    pub fn add_single(&mut self, col: usize, val: F::Elem, fld: &F) {
        if fld.is_zero(val) {
            return;
        }
        let cur = self.vals[col];
        if fld.is_zero(cur) {
            let i2 = col >> 6;
            let prev2 = self.l2[i2];
            self.l2[i2] = prev2 | (1u64 << (col & 63));
            if prev2 == 0 {
                self.l1[i2 >> 6] |= 1u64 << (i2 & 63);
            }
            self.vals[col] = val;
        } else {
            self.vals[col] = fld.add(cur, val);
        }
    }

    #[inline(always)]
    pub fn add_mul_zip(&mut self, neg_f: F::Elem, cols: &[u32], coeffs: &[F::Elem], fld: &F) {
        if cols.is_empty() {
            return;
        }
        let mut cur_i2 = (cols[0] as usize) >> 6;
        let mut acc_w2 = 0u64;
        for (&cc_u32, &rv) in cols.iter().zip(coeffs) {
            if fld.is_zero(rv) {
                continue;
            }
            let cc = cc_u32 as usize;
            let i2 = cc >> 6;
            if i2 != cur_i2 {
                if acc_w2 != 0 {
                    let prev2 = self.l2[cur_i2];
                    self.l2[cur_i2] = prev2 | acc_w2;
                    if prev2 == 0 {
                        self.l1[cur_i2 >> 6] |= 1u64 << (cur_i2 & 63);
                    }
                    acc_w2 = 0;
                }
                cur_i2 = i2;
            }
            let prod = fld.mul(neg_f, rv);
            let cur = self.vals[cc];
            if fld.is_zero(cur) {
                acc_w2 |= 1u64 << (cc & 63);
                self.vals[cc] = prod;
            } else {
                self.vals[cc] = fld.add(cur, prod);
            }
        }
        if acc_w2 != 0 {
            let prev2 = self.l2[cur_i2];
            self.l2[cur_i2] = prev2 | acc_w2;
            if prev2 == 0 {
                self.l1[cur_i2 >> 6] |= 1u64 << (cur_i2 & 63);
            }
        }
    }

    #[inline(always)]
    pub fn add_mul_slice(&mut self, neg_f: F::Elem, tail: &[(u32, F::Elem)], fld: &F) {
        if tail.is_empty() {
            return;
        }
        let mut cur_i2 = (tail[0].0 as usize) >> 6;
        let mut acc_w2 = 0u64;
        for &(cc_u32, rv) in tail {
            let cc = cc_u32 as usize;
            let i2 = cc >> 6;
            if i2 != cur_i2 {
                if acc_w2 != 0 {
                    let prev2 = self.l2[cur_i2];
                    self.l2[cur_i2] = prev2 | acc_w2;
                    if prev2 == 0 {
                        self.l1[cur_i2 >> 6] |= 1u64 << (cur_i2 & 63);
                    }
                    acc_w2 = 0;
                }
                cur_i2 = i2;
            }
            let prod = fld.mul(neg_f, rv);
            let cur = self.vals[cc];
            if fld.is_zero(cur) {
                acc_w2 |= 1u64 << (cc & 63);
                self.vals[cc] = prod;
            } else {
                self.vals[cc] = fld.add(cur, prod);
            }
        }
        if acc_w2 != 0 {
            let prev2 = self.l2[cur_i2];
            self.l2[cur_i2] = prev2 | acc_w2;
            if prev2 == 0 {
                self.l1[cur_i2 >> 6] |= 1u64 << (cur_i2 & 63);
            }
        }
    }

    #[inline(always)]
    pub fn next_and_clear(&mut self, cur_idx1: &mut usize, fld: &F) -> Option<(usize, F::Elem)> {
        let l1_len = self.active_l1_len;
        let z = fld.zero();
        let mut i1 = *cur_idx1;
        while i1 < l1_len {
            let w1 = self.l1[i1];
            if w1 != 0 {
                *cur_idx1 = i1;
                let b1 = w1.trailing_zeros() as usize;
                let i2 = (i1 << 6) | b1;
                let w2 = self.l2[i2];
                let b2 = w2.trailing_zeros() as usize;
                let col = (i2 << 6) | b2;
                let val = self.vals[col];
                self.vals[col] = z;
                let nw2 = w2 & (w2 - 1);
                self.l2[i2] = nw2;
                if nw2 == 0 {
                    self.l1[i1] = w1 & (w1 - 1);
                }
                return Some((col, val));
            }
            i1 += 1;
        }
        *cur_idx1 = l1_len;
        None
    }
}

struct WInterner {
    slots: Vec<(u64, u32, u32)>,
    cur_gen: u32,
}

impl WInterner {
    fn with_capacity(cap: usize) -> Self {
        Self {
            slots: vec![(0, 0, 0); cap.next_power_of_two().max(1024)],
            cur_gen: 1,
        }
    }
    fn begin_round(&mut self) {
        self.cur_gen = self.cur_gen.wrapping_add(1);
        if self.cur_gen == 0 {
            self.slots.fill((0, 0, 0));
            self.cur_gen = 1;
        }
    }
    fn grow(&mut self, monos: &[Mono72W], aw: usize) {
        let new_cap = (self.slots.len() * 2).max(2048);
        self.slots = vec![(0, 0, 0); new_cap];
        self.cur_gen = 1;
        let mask = new_cap - 1;
        for (id, m) in monos.iter().enumerate() {
            let h = finalize_mono_hash(m.word_hash_sum(aw), m.wdeg, m.udeg);
            let mut s = (h as usize) & mask;
            while self.slots[s].1 == 1 {
                s = (s + 1) & mask;
            }
            self.slots[s] = (h, 1, id as u32);
        }
    }
    #[inline]
    fn intern(
        &mut self,
        m: &Mono72W,
        aw: usize,
        monos: &mut Vec<Mono72W>,
        done: &mut Vec<bool>,
        queue: &mut Vec<u32>,
    ) -> u32 {
        if (monos.len() + 1) * 2 > self.slots.len() {
            self.grow(monos, aw);
        }
        let h = finalize_mono_hash(m.word_hash_sum(aw), m.wdeg, m.udeg);
        let g = self.cur_gen;
        let mask = self.slots.len() - 1;
        let mut s = (h as usize) & mask;
        loop {
            let (sh, sg, sid) = self.slots[s];
            if sg != g {
                let id = monos.len() as u32;
                self.slots[s] = (h, g, id);
                monos.push(*m);
                done.push(false);
                queue.push(id);
                return id;
            }
            if sh == h && monos[sid as usize].eq_active(m, aw) {
                return sid;
            }
            s = (s + 1) & mask;
        }
    }
}

struct TraceBasisPoly {
    hdrs: Vec<(u32, u32)>,
    nz: Vec<(u16, u16)>,
}

impl TraceBasisPoly {
    fn from_monos(monos: &[Mono72W], aw: usize) -> Self {
        let mut hdrs = Vec::with_capacity(monos.len());
        let mut nz = Vec::with_capacity(monos.len() * 2);
        for m in monos {
            for k in 0..aw {
                let [e0, e1, e2, e3] = m.exps[k];
                if (e0 | e1 | e2 | e3) == 0 {
                    continue;
                }
                let base = (k * 4) as u16;
                if e0 != 0 {
                    nz.push((base, e0));
                }
                if e1 != 0 {
                    nz.push((base + 1, e1));
                }
                if e2 != 0 {
                    nz.push((base + 2, e2));
                }
                if e3 != 0 {
                    nz.push((base + 3, e3));
                }
            }
            hdrs.push((m.wdeg, nz.len() as u32));
        }
        Self { hdrs, nz }
    }

    fn to_wf4poly(&self, coeffs: &[u64]) -> WF4Poly {
        let mut out = Vec::with_capacity(self.hdrs.len());
        let mut prev = 0usize;
        for (&(wdeg, nz_end_u32), &c) in self.hdrs.iter().zip(coeffs) {
            let nz_end = nz_end_u32 as usize;
            let mut exps = [[0u16; 4]; PUBLIC_WORDS];
            let mut udeg = 0u32;
            for &(vi, e) in &self.nz[prev..nz_end] {
                let v = vi as usize;
                exps[v >> 2][v & 3] = e;
                udeg += e as u32;
            }
            out.push((Mono72W { wdeg, udeg, exps }, c as u32));
            prev = nz_end;
        }
        out
    }

    fn push_multiplied_ids(
        &self,
        mult: Mono72W,
        aw: usize,
        interner: &mut WInterner,
        monos: &mut Vec<Mono72W>,
        done: &mut Vec<bool>,
        queue: &mut Vec<u32>,
        out_ids: &mut Vec<u32>,
    ) {
        let mut work = mult;
        let mut prev = 0usize;
        for &(twdeg, nz_end_u32) in &self.hdrs {
            let nz_end = nz_end_u32 as usize;
            let mut uadd = 0u32;
            for &(vi, e) in &self.nz[prev..nz_end] {
                let v = vi as usize;
                work.exps[v >> 2][v & 3] += e;
                uadd += e as u32;
            }
            work.wdeg = mult.wdeg + twdeg;
            work.udeg = mult.udeg + uadd;
            let id = interner.intern(&work, aw, monos, done, queue);
            out_ids.push(id);
            for &(vi, _) in &self.nz[prev..nz_end] {
                let v = vi as usize;
                work.exps[v >> 2][v & 3] = mult.exps[v >> 2][v & 3];
            }
            prev = nz_end;
        }
    }
}

pub fn mpoly_to_wf4poly(f: &MPoly, weights: &[u32], p: u64, active_words: usize) -> WF4Poly {
    let fp = Barrett::new(p);
    let mut out: WF4Poly = f
        .terms
        .iter()
        .filter_map(|(e, &c)| {
            let v = (c % p) as u32;
            (v != 0).then(|| (Mono72W::from_exps(e, weights), v))
        })
        .collect();
    normalise_wf4poly(&mut out, fp, active_words);
    out
}

pub fn wf4poly_to_mpoly(f: &WF4Poly, n_vars: usize) -> MPoly {
    let mut out = MPoly::zero(n_vars);
    for &(m, c) in f {
        if c != 0 {
            out.terms.insert(m.to_exps(n_vars), c as u64);
        }
    }
    out
}

fn normalise_wf4poly(out: &mut WF4Poly, fp: Barrett, active_words: usize) {
    let p = fp.p as u32;
    out.retain(|(_, c)| !c.is_multiple_of(p));
    out.sort_unstable_by(|(a, _), (b, _)| b.cmp_wgrevlex(a, active_words));
    out.dedup_by(|later, kept| {
        if later.0 == kept.0 {
            let s = kept.1 + later.1;
            kept.1 = if s >= p { s - p } else { s };
            true
        } else {
            false
        }
    });
    out.retain(|(_, c)| *c != 0);
    if !out.is_empty() && out[0].1 != 1 {
        let inv = fp.inv(out[0].1 as u64);
        out[0].1 = 1;
        for (_, c) in &mut out[1..] {
            *c = fp.mul(*c as u64, inv) as u32;
        }
    }
}

#[derive(Clone, Copy)]
struct WHeapTerm {
    m: Mono72W,
    c: u32,
}
impl PartialEq for WHeapTerm {
    fn eq(&self, other: &Self) -> bool {
        self.m == other.m
    }
}
impl Eq for WHeapTerm {}
impl PartialOrd for WHeapTerm {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for WHeapTerm {
    fn cmp(&self, other: &Self) -> Ordering {
        self.m.cmp_wgrevlex(&other.m, PUBLIC_WORDS)
    }
}

fn interreduce_wf4_basis(basis: &mut [WF4Poly], fp: Barrett, active_words: usize, ops: &mut u64) {
    let p = fp.p as u32;
    let supps: Vec<u128> = basis
        .iter()
        .map(|g| g[0].0.supp_mask(active_words))
        .collect();
    let mut heap: BinaryHeap<WHeapTerm> = BinaryHeap::new();

    for i in 1..basis.len() {
        let (earlier, rest) = basis.split_at_mut(i);
        let target = &mut rest[0];
        if target.len() <= 1 {
            continue;
        }
        let any_reducible = target[1..].iter().any(|&(tm, _)| {
            let t_supp = tm.supp_mask(active_words);
            earlier.iter().enumerate().any(|(j, g)| {
                (supps[j] & !t_supp) == 0
                    && g[0].0.wdeg <= tm.wdeg
                    && g[0].0.udeg <= tm.udeg
                    && g[0].0.divides(&tm, active_words)
            })
        });
        if !any_reducible {
            continue;
        }
        heap.clear();
        for &(m, c) in &target[1..] {
            heap.push(WHeapTerm { m, c });
        }
        let mut out: WF4Poly = Vec::with_capacity(target.len());
        out.push(target[0]);
        while let Some(top) = heap.pop() {
            let tm = top.m;
            let mut tc = top.c;
            while let Some(nxt) = heap.peek() {
                if nxt.m == tm {
                    let s = tc + nxt.c;
                    tc = if s >= p { s - p } else { s };
                    heap.pop();
                } else {
                    break;
                }
            }
            if tc == 0 {
                continue;
            }
            let t_supp = tm.supp_mask(active_words);
            if let Some((_, red)) = earlier.iter().enumerate().find(|&(j, g)| {
                (supps[j] & !t_supp) == 0
                    && g[0].0.wdeg <= tm.wdeg
                    && g[0].0.udeg <= tm.udeg
                    && g[0].0.divides(&tm, active_words)
            }) {
                let mult = tm.div_exact(red[0].0, active_words);
                let neg = p - tc;
                for &(rm, rc) in &red[1..] {
                    let v = fp.mul(neg as u64, rc as u64) as u32;
                    if v != 0 {
                        heap.push(WHeapTerm {
                            m: rm.mul(mult, active_words),
                            c: v,
                        });
                        *ops += 1;
                    }
                }
            } else {
                out.push((tm, tc));
            }
        }
        *target = out;
    }
}

/// Computes the reduced weighted `wdegrevlex` Gröbner basis via sparse Gebauer-Möller F4 over `F_p`.
pub fn wf4_solve_gb(eqs: &[MPoly], weights: &[u32], p: u64, cfg: &WF4Config) -> WF4Result {
    let n_vars = weights.len();
    let aw = n_vars.div_ceil(4).max(1);
    let fp = Barrett::new(p);
    let mut init_ops = 0u64;
    let mut init_invs = 0u64;
    let mut polys: Vec<WF4Poly> = Vec::with_capacity(eqs.len());
    for f in eqs {
        let mut out: WF4Poly = f
            .terms
            .iter()
            .filter_map(|(e, &c)| {
                let v = (c % p) as u32;
                (v != 0).then(|| (Mono72W::from_exps(e, weights), v))
            })
            .collect();
        out.sort_unstable_by(|(a, _), (b, _)| b.cmp_wgrevlex(a, aw));
        if !out.is_empty() && out[0].1 != 1 {
            init_invs += 1;
            let inv = fp.inv(out[0].1 as u64);
            out[0].1 = 1;
            for (_, c) in &mut out[1..] {
                *c = fp.mul(*c as u64, inv) as u32;
                init_ops += 1;
            }
        }
        if !out.is_empty() {
            polys.push(out);
        }
    }
    let mut res = wf4_core(&polys, weights, p, cfg);
    res.metrics.field_ops += init_ops;
    res.metrics.inv_count += init_invs;
    res
}

fn wf4_core(input: &[WF4Poly], weights: &[u32], p: u64, cfg: &WF4Config) -> WF4Result {
    const NONE_U32: u32 = u32::MAX;
    let t0 = Instant::now();
    let deadline = cfg.budget.map(|b| t0 + b);
    let fld = Fp64Field::new(p);
    let aw = weights.len().div_ceil(4).max(1);
    let mut weights_padded = [[0u32; 4]; PUBLIC_WORDS];
    for (i, &w) in weights.iter().enumerate() {
        weights_padded[i >> 2][i & 3] = w;
    }

    let mut metrics = WF4Metrics::default();
    let mut basis_polys: Vec<TraceBasisPoly> = Vec::new();
    let mut basis_coeffs: Vec<Vec<u64>> = Vec::new();
    let mut lms: Vec<Mono72W> = Vec::new();
    let mut lm_supps: Vec<u128> = Vec::new();
    let mut alive: Vec<bool> = Vec::new();
    let mut pair_refcnt: Vec<u32> = Vec::new();
    let mut pairs: Vec<CritPairW> = Vec::new();
    let mut next_seq = 0u64;
    let mut pairs_dirty = false;

    let add_poly = |f: WF4Poly,
                    basis_polys: &mut Vec<TraceBasisPoly>,
                    basis_coeffs: &mut Vec<Vec<u64>>,
                    lms: &mut Vec<Mono72W>,
                    lm_supps: &mut Vec<u128>,
                    alive: &mut Vec<bool>,
                    pair_refcnt: &mut Vec<u32>,
                    pairs: &mut Vec<CritPairW>,
                    next_seq: &mut u64,
                    pairs_dirty: &mut bool,
                    metrics: &mut WF4Metrics| {
        let k = basis_polys.len();
        let h = f[0].0;
        let new_p = gm_update_w(
            h,
            lms,
            lm_supps,
            pairs,
            pair_refcnt,
            alive,
            k,
            &weights_padded,
            aw,
        );
        pair_refcnt.push(0);
        for (i, s, l) in new_p {
            if l.wdeg <= cfg.max_wdegree {
                pair_refcnt[i] += 1;
                pair_refcnt[k] += 1;
                let seq = *next_seq;
                *next_seq += 1;
                pairs.push(CritPairW {
                    seq,
                    i,
                    j: k,
                    supp: s,
                    lcm: l,
                });
                *pairs_dirty = true;
            } else {
                metrics.capped = true;
            }
        }
        lms.push(h);
        lm_supps.push(h.supp_mask(aw));
        let monos_f: Vec<Mono72W> = f.iter().map(|&(m, _)| m).collect();
        let coeffs_f: Vec<u64> = f.iter().map(|&(_, c)| c as u64).collect();
        basis_polys.push(TraceBasisPoly::from_monos(&monos_f, aw));
        basis_coeffs.push(coeffs_f);
        alive.push(true);
    };

    let mut sorted_in: Vec<WF4Poly> = input.iter().filter(|f| !f.is_empty()).cloned().collect();
    sorted_in.sort_by(|a, b| a[0].0.cmp_wgrevlex(&b[0].0, aw));
    for mut f in sorted_in {
        normalise_wf4poly(&mut f, fld.barrett, aw);
        if f.is_empty() {
            continue;
        }
        if f[0].0.udeg == 0 {
            metrics.inconsistent = true;
            metrics.refutation_step_w_deg = Some(0);
            metrics.refutation_step_u_deg = Some(0);
            metrics.basis_size = 1;
            metrics.ms = t0.elapsed().as_secs_f64() * 1e3;
            return WF4Result {
                basis: vec![vec![(Mono72W::one(), 1)]],
                metrics,
            };
        }
        add_poly(
            f,
            &mut basis_polys,
            &mut basis_coeffs,
            &mut lms,
            &mut lm_supps,
            &mut alive,
            &mut pair_refcnt,
            &mut pairs,
            &mut next_seq,
            &mut pairs_dirty,
            &mut metrics,
        );
    }

    let mut ops = 0u64;
    let mut inv_count = 0u64;
    let mut interner = WInterner::with_capacity(4096);
    let mut monos: Vec<Mono72W> = Vec::with_capacity(4096);
    let mut done: Vec<bool> = Vec::with_capacity(4096);
    let mut queue: Vec<u32> = Vec::with_capacity(4096);
    let mut selected: Vec<CritPairW> = Vec::new();
    let mut seed_rows: Vec<(usize, Mono72W)> = Vec::new();
    let mut seen_mult: FastSet<(usize, Mono72W)> = FastSet::default();
    let mut col_acc: SparseFieldAcc<Fp64Field> = SparseFieldAcc::new();
    let mut free_acc: SparseFieldAcc<Fp64Field> = SparseFieldAcc::new();
    let mut rref_acc: SparseFieldAcc<Fp64Field> = SparseFieldAcc::new();

    while !pairs.is_empty() {
        if deadline.is_some_and(|dl| Instant::now() >= dl) {
            metrics.timed_out = true;
            break;
        }
        if pairs_dirty {
            pairs.sort_by(|a, b| b.lcm.wdeg.cmp(&a.lcm.wdeg).then_with(|| b.seq.cmp(&a.seq)));
            pairs_dirty = false;
        }
        let d = pairs.last().unwrap().lcm.wdeg;
        metrics.degree_reached_weighted = metrics.degree_reached_weighted.max(d);
        selected.clear();
        while pairs.last().is_some_and(|pr| pr.lcm.wdeg == d) {
            selected.push(pairs.pop().unwrap());
        }

        seed_rows.clear();
        seen_mult.clear();
        for pr in &selected {
            for idx in [pr.i, pr.j] {
                let m = pr.lcm.div_exact(lms[idx], aw);
                if seen_mult.insert((idx, m)) {
                    seed_rows.push((idx, m));
                }
            }
        }

        let alive_lms: Vec<(usize, u128, u32, u32)> = (0..basis_polys.len())
            .filter(|&i| alive[i])
            .map(|i| (i, lm_supps[i], lms[i].wdeg, lms[i].udeg))
            .collect();

        interner.begin_round();
        monos.clear();
        done.clear();
        queue.clear();

        let mut raw_row_meta: Vec<(usize, usize, usize)> = Vec::new();
        let mut raw_col_ids: Vec<u32> = Vec::new();
        let n_pair_rows = seed_rows.len();
        for &(idx, mult) in &seed_rows {
            let start = raw_col_ids.len();
            basis_polys[idx].push_multiplied_ids(
                mult,
                aw,
                &mut interner,
                &mut monos,
                &mut done,
                &mut queue,
                &mut raw_col_ids,
            );
            done[raw_col_ids[start] as usize] = true;
            raw_row_meta.push((idx, start, basis_coeffs[idx].len()));
        }

        let mut q_head = 0usize;
        while q_head < queue.len() {
            if (q_head & 1023) == 0
                && (monos.len() > cfg.max_cols_cap || raw_col_ids.len() > cfg.max_nnz_cap)
            {
                metrics.capped = true;
                break;
            }
            let id = queue[q_head];
            q_head += 1;
            if done[id as usize] {
                continue;
            }
            done[id as usize] = true;
            let mono = monos[id as usize];
            let m_supp = mono.supp_mask(aw);
            let found = alive_lms
                .iter()
                .find(|&&(i, s, wd, ud)| {
                    (s & !m_supp) == 0
                        && wd <= mono.wdeg
                        && ud <= mono.udeg
                        && lms[i].divides(&mono, aw)
                })
                .map(|x| x.0);
            if let Some(b_idx) = found {
                let mult = mono.div_exact(lms[b_idx], aw);
                let start = raw_col_ids.len();
                basis_polys[b_idx].push_multiplied_ids(
                    mult,
                    aw,
                    &mut interner,
                    &mut monos,
                    &mut done,
                    &mut queue,
                    &mut raw_col_ids,
                );
                raw_row_meta.push((b_idx, start, basis_coeffs[b_idx].len()));
            }
        }
        if metrics.capped {
            break;
        }

        let n_cols = monos.len();
        let n_rows = raw_row_meta.len();
        let mut step_max_udeg = 0u32;
        let mut col_order: Vec<(u32, u32)> = Vec::with_capacity(n_cols);
        for (id, m) in monos.iter().enumerate() {
            step_max_udeg = step_max_udeg.max(m.udeg);
            col_order.push((u32::MAX - m.wdeg, id as u32));
        }
        metrics.max_unweighted_deg = metrics.max_unweighted_deg.max(step_max_udeg);
        col_order.sort_unstable_by(|a, b| match a.0.cmp(&b.0) {
            Ordering::Equal => monos[b.1 as usize].cmp_wgrevlex(&monos[a.1 as usize], aw),
            ord => ord,
        });

        let mut col_of_id = vec![0u32; n_cols];
        for (col, &(_, id)) in col_order.iter().enumerate() {
            col_of_id[id as usize] = col as u32;
        }
        for id in &mut raw_col_ids {
            *id = col_of_id[*id as usize];
        }

        let (pair_meta, red_meta) = raw_row_meta.split_at(n_pair_rows);
        let mut red_at_col = vec![NONE_U32; n_cols];
        for (r_idx, &(_, start, _)) in red_meta.iter().enumerate() {
            red_at_col[raw_col_ids[start] as usize] = r_idx as u32;
        }
        let mut input_lm = vec![false; n_cols];
        for &(_, start, _) in &raw_row_meta {
            input_lm[raw_col_ids[start] as usize] = true;
        }

        let mut free_cols = Vec::new();
        let mut free_idx_of_col = vec![NONE_U32; n_cols];
        for c in 0..n_cols {
            if red_at_col[c] == NONE_U32 {
                free_idx_of_col[c] = free_cols.len() as u32;
                free_cols.push(c as u32);
            }
        }
        let n_free = free_cols.len();

        metrics.steps += 1;
        metrics.total_macaulay_rows += n_rows;
        metrics.max_rows = metrics.max_rows.max(n_rows);
        metrics.max_cols = metrics.max_cols.max(n_cols);

        let mut pivot_at_free = vec![NONE_U32; n_free];
        let mut piv_rows_sparse: Vec<Vec<(u32, u64)>> = Vec::new();
        let mut found_unit = false;

        for &(b_idx, start, len) in pair_meta {
            let r_cols = &raw_col_ids[start..(start + len)];
            let r_coeffs = &basis_coeffs[b_idx];
            col_acc.prepare(n_cols, &fld);
            free_acc.prepare(n_free, &fld);
            for (&c, &v) in r_cols.iter().zip(r_coeffs) {
                col_acc.set_nonzero(c as usize, v, &fld);
            }
            let mut cur_idx1 = (r_cols[0] as usize) >> 12;
            while let Some((c, f)) = col_acc.next_and_clear(&mut cur_idx1, &fld) {
                if f == 0 {
                    continue;
                }
                let r_idx = red_at_col[c];
                if r_idx == NONE_U32 {
                    free_acc.set_nonzero(free_idx_of_col[c] as usize, f, &fld);
                } else {
                    let (rb_idx, rstart, rlen) = red_meta[r_idx as usize];
                    let red_tail_cols = &raw_col_ids[(rstart + 1)..(rstart + rlen)];
                    let red_tail_coeffs = &basis_coeffs[rb_idx][1..];
                    col_acc.add_mul_zip(fld.neg(f), red_tail_cols, red_tail_coeffs, &fld);
                    ops += red_tail_cols.len() as u64;
                }
            }

            let mut out_row: Vec<(u32, u64)> = Vec::new();
            let mut f_idx1 = 0usize;
            while let Some((fc, f)) = free_acc.next_and_clear(&mut f_idx1, &fld) {
                if f == 0 {
                    continue;
                }
                let pidx = pivot_at_free[fc];
                if pidx != NONE_U32 {
                    let piv_tail = &piv_rows_sparse[pidx as usize][1..];
                    free_acc.add_mul_slice(fld.neg(f), piv_tail, &fld);
                    ops += piv_tail.len() as u64;
                } else {
                    out_row.push((fc as u32, f));
                }
            }
            if out_row.is_empty() {
                continue;
            }
            let lead_fc = out_row[0].0;
            let lead_val = out_row[0].1;
            if lead_val != 1 {
                inv_count += 1;
                let inv = fld.inv(lead_val);
                out_row[0].1 = 1;
                for (_, coeff) in &mut out_row[1..] {
                    *coeff = fld.mul(*coeff, inv);
                }
                ops += (out_row.len() - 1) as u64;
            }
            let new_pidx = piv_rows_sparse.len() as u32;
            pivot_at_free[lead_fc as usize] = new_pidx;
            piv_rows_sparse.push(out_row);

            let orig_col = free_cols[lead_fc as usize] as usize;
            if !input_lm[orig_col] && monos[col_order[orig_col].1 as usize].udeg == 0 {
                found_unit = true;
                break;
            }
            if piv_rows_sparse.len() == n_free {
                break;
            }
        }

        for pr in &selected {
            pair_refcnt[pr.i] -= 1;
            pair_refcnt[pr.j] -= 1;
        }

        if found_unit {
            metrics.inconsistent = true;
            metrics.d_f4_weighted = metrics.d_f4_weighted.max(d);
            metrics.d_new_weighted = d;
            metrics.refutation_step_w_deg = Some(d);
            metrics.refutation_step_u_deg = Some(step_max_udeg);
            metrics.field_ops = ops;
            metrics.inv_count = inv_count;
            metrics.basis_size = 1;
            metrics.ms = t0.elapsed().as_secs_f64() * 1e3;
            return WF4Result {
                basis: vec![vec![(Mono72W::one(), 1)]],
                metrics,
            };
        }

        let n_piv = piv_rows_sparse.len();
        let mut order: Vec<u32> = (0..n_piv as u32).collect();
        order.sort_unstable_by_key(|&pidx| piv_rows_sparse[pidx as usize][0].0);

        let mut is_prod = vec![false; n_piv];
        let mut any_prod = false;
        for pidx in 0..n_piv {
            let oc = free_cols[piv_rows_sparse[pidx][0].0 as usize] as usize;
            if !input_lm[oc] {
                is_prod[pidx] = true;
                any_prod = true;
            }
        }
        if !any_prod {
            continue;
        }

        let mut needed = is_prod.clone();
        for &pidx_u32 in &order {
            let pidx = pidx_u32 as usize;
            if !needed[pidx] {
                continue;
            }
            for &(fc, _) in &piv_rows_sparse[pidx][1..] {
                let p2 = pivot_at_free[fc as usize];
                if p2 != NONE_U32 {
                    needed[p2 as usize] = true;
                }
            }
        }

        let mut rref_rows: Vec<Vec<(u32, u64)>> = vec![Vec::new(); n_piv];
        for &pidx_u32 in order.iter().rev() {
            let pidx = pidx_u32 as usize;
            if !needed[pidx] {
                continue;
            }
            rref_acc.prepare(n_free, &fld);
            for &(fc, v) in &piv_rows_sparse[pidx][1..] {
                let p2 = pivot_at_free[fc as usize];
                if p2 == NONE_U32 {
                    rref_acc.add_single(fc as usize, v, &fld);
                } else {
                    let r2_tail = &rref_rows[p2 as usize][1..];
                    rref_acc.add_mul_slice(fld.neg(v), r2_tail, &fld);
                    ops += r2_tail.len() as u64;
                }
            }
            let lead_fc = piv_rows_sparse[pidx][0].0;
            let mut out = vec![(lead_fc, 1u64)];
            let mut idx1 = ((lead_fc as usize) + 1) >> 12;
            while let Some((fc, f)) = rref_acc.next_and_clear(&mut idx1, &fld) {
                if f != 0 {
                    out.push((fc as u32, f));
                }
            }
            rref_rows[pidx] = out;
        }

        metrics.d_f4_weighted = metrics.d_f4_weighted.max(d);
        metrics.d_new_weighted = d;
        for &pidx_u32 in &order {
            let pidx = pidx_u32 as usize;
            if !is_prod[pidx] {
                continue;
            }
            let poly: WF4Poly = rref_rows[pidx]
                .iter()
                .map(|&(fc, v)| {
                    let oc = free_cols[fc as usize] as usize;
                    (monos[col_order[oc].1 as usize], v as u32)
                })
                .collect();
            add_poly(
                poly,
                &mut basis_polys,
                &mut basis_coeffs,
                &mut lms,
                &mut lm_supps,
                &mut alive,
                &mut pair_refcnt,
                &mut pairs,
                &mut next_seq,
                &mut pairs_dirty,
                &mut metrics,
            );
        }
    }

    if metrics.timed_out || metrics.capped {
        metrics.field_ops = ops;
        metrics.inv_count = inv_count;
        metrics.ms = t0.elapsed().as_secs_f64() * 1e3;
        return WF4Result {
            basis: Vec::new(),
            metrics,
        };
    }

    let mut kept: Vec<WF4Poly> = basis_polys
        .into_iter()
        .zip(basis_coeffs)
        .zip(alive)
        .filter_map(|((f, coeffs), a)| a.then(|| f.to_wf4poly(&coeffs)))
        .collect();
    kept.sort_by(|a, b| a[0].0.cmp_wgrevlex(&b[0].0, aw));
    interreduce_wf4_basis(&mut kept, fld.barrett, aw, &mut ops);
    metrics.field_ops = ops;
    metrics.inv_count = inv_count;
    metrics.basis_size = kept.len();
    metrics.ms = t0.elapsed().as_secs_f64() * 1e3;
    WF4Result {
        basis: kept,
        metrics,
    }
}

fn eval_wf4poly(f: &WF4Poly, vals: &[u64], p: u64) -> u64 {
    let mut acc = 0u64;
    for &(m, c) in f {
        let mut t = c as u64;
        for (i, &v) in vals.iter().enumerate() {
            let e = m.exp(i);
            if e == 1 {
                t = mulm(t, v, p);
            } else if e > 1 {
                t = mulm(t, powm(v, e as u64, p), p);
            }
        }
        acc = addm(acc, t, p);
    }
    acc
}

fn normal_form_wf4(
    poly: WF4Poly,
    gb: &[WF4Poly],
    gb_supps: &[u128],
    fp: Barrett,
    active_words: usize,
) -> WF4Poly {
    let p = fp.p as u32;
    let mut heap: BinaryHeap<WHeapTerm> = BinaryHeap::with_capacity(poly.len());
    for (m, c) in poly {
        let c = c % p;
        if c != 0 {
            heap.push(WHeapTerm { m, c });
        }
    }
    let mut out: WF4Poly = Vec::new();
    while let Some(top) = heap.pop() {
        let lm = top.m;
        let mut lc = top.c;
        while let Some(nxt) = heap.peek() {
            if nxt.m == lm {
                let s = lc + nxt.c;
                lc = if s >= p { s - p } else { s };
                heap.pop();
            } else {
                break;
            }
        }
        if lc == 0 {
            continue;
        }
        let l_supp = lm.supp_mask(active_words);
        if let Some((_, red)) = gb.iter().enumerate().find(|&(j, g)| {
            (gb_supps[j] & !l_supp) == 0
                && g[0].0.wdeg <= lm.wdeg
                && g[0].0.udeg <= lm.udeg
                && g[0].0.divides(&lm, active_words)
        }) {
            let mult = lm.div_exact(red[0].0, active_words);
            let neg = p - lc;
            for &(rm, rc) in &red[1..] {
                let v = fp.mul(neg as u64, rc as u64) as u32;
                if v != 0 {
                    heap.push(WHeapTerm {
                        m: rm.mul(mult, active_words),
                        c: v,
                    });
                }
            }
        } else {
            out.push((lm, lc));
        }
    }
    out
}

fn minimal_poly_wf4(
    gb: &[WF4Poly],
    gb_supps: &[u128],
    staircase: &[Mono72W],
    mono_idx: &FastMap<Mono72W, usize>,
    var_mono: Mono72W,
    fp: Barrett,
    active_words: usize,
) -> Vec<u64> {
    let d = staircase.len();
    let p = fp.p;
    let mut rref_pivots: Vec<(usize, Vec<u64>, Vec<u64>)> = Vec::with_capacity(d);
    let mut cur_poly: WF4Poly = vec![(Mono72W::one(), 1)];

    for step in 0..=d {
        let mut vec_d = vec![0u64; d];
        for &(m, c) in &cur_poly {
            if let Some(&pos) = mono_idx.get(&m) {
                vec_d[pos] = c as u64;
            }
        }
        let mut comb = vec![0u64; step + 1];
        comb[step] = 1;
        for (pc, prow, pcomb) in &rref_pivots {
            let f = vec_d[*pc];
            if f != 0 {
                for j in *pc..d {
                    vec_d[j] = subm(vec_d[j], mulm(f, prow[j], p), p);
                }
                for (j, &cv) in pcomb.iter().enumerate() {
                    comb[j] = subm(comb[j], mulm(f, cv, p), p);
                }
            }
        }
        if let Some(lead) = vec_d.iter().position(|&v| v != 0) {
            let inv = invm(vec_d[lead], p);
            for x in &mut vec_d[lead..] {
                *x = mulm(*x, inv, p);
            }
            for x in &mut comb {
                *x = mulm(*x, inv, p);
            }
            let ins = rref_pivots.partition_point(|(pc, _, _)| *pc < lead);
            rref_pivots.insert(ins, (lead, vec_d, comb));
        } else {
            return comb;
        }
        if step < d {
            let next_raw: WF4Poly = cur_poly
                .iter()
                .map(|&(m, c)| (m.mul(var_mono, active_words), c))
                .collect();
            cur_poly = normal_form_wf4(next_raw, gb, gb_supps, fp, active_words);
        }
    }
    vec![1]
}

/// Extracts all `F_p^n` roots of a zero-dimensional weighted Gröbner basis algebraically.
pub fn extract_fp_solutions_from_wf4_gb(
    gb_mpolys: &[MPoly],
    weights: &[u32],
    p: u64,
) -> (Option<usize>, Vec<Vec<u64>>) {
    let n_vars = weights.len();
    let aw = n_vars.div_ceil(4).max(1);
    let fp = Barrett::new(p);
    let gb: Vec<WF4Poly> = gb_mpolys
        .iter()
        .map(|f| mpoly_to_wf4poly(f, weights, p, aw))
        .filter(|f| !f.is_empty())
        .collect();
    if gb.iter().any(|g| g[0].0.udeg == 0) {
        return (Some(0), Vec::new());
    }
    let leaders: Vec<Vec<u16>> = gb.iter().map(|g| g[0].0.to_exps(n_vars)).collect();
    let Some(qdim) = compute_staircase_qdim(&leaders, n_vars, 2048) else {
        return (None, Vec::new());
    };
    if qdim == 0 {
        return (Some(0), Vec::new());
    }

    fn solve_rec(gb: &[WF4Poly], weights: &[u32], p: u64, fp: Barrett) -> Vec<Vec<u64>> {
        let n_vars = weights.len();
        if n_vars == 0 {
            return if gb.iter().any(|g| !g.is_empty()) {
                Vec::new()
            } else {
                vec![Vec::new()]
            };
        }
        let aw = n_vars.div_ceil(4).max(1);
        if gb.iter().any(|g| !g.is_empty() && g[0].0.udeg == 0) {
            return Vec::new();
        }
        let mut lin_vals: Vec<Option<u64>> = vec![None; n_vars];
        for g in gb {
            if g[0].0.udeg == 1 && g.iter().all(|(m, _)| m.udeg <= 1) && g.len() <= 2 {
                if let Some(vi) = (0..n_vars).find(|&i| g[0].0.exp(i) == 1) {
                    if g.len() == 1 {
                        lin_vals[vi] = Some(0);
                    } else if g[1].0.udeg == 0 {
                        lin_vals[vi] = Some(negm(g[1].1 as u64, p));
                    }
                }
            }
        }
        if lin_vals.iter().all(Option::is_some) {
            let cand: Vec<u64> = lin_vals.into_iter().map(Option::unwrap).collect();
            return if gb.iter().all(|g| eval_wf4poly(g, &cand, p) == 0) {
                vec![cand]
            } else {
                Vec::new()
            };
        }

        let gb_supps: Vec<u128> = gb.iter().map(|g| g[0].0.supp_mask(aw)).collect();
        let mut staircase: Vec<Mono72W> = vec![Mono72W::one()];
        let mut mono_idx: FastMap<Mono72W, usize> = FastMap::default();
        mono_idx.insert(Mono72W::one(), 0);
        let mut head = 0usize;
        while head < staircase.len() && staircase.len() <= 512 {
            let cur = staircase[head];
            head += 1;
            for j in 0..n_vars {
                let mut exps = cur.to_exps(n_vars);
                exps[j] += 1;
                let nxt = Mono72W::from_exps(&exps, weights);
                if mono_idx.contains_key(&nxt) {
                    continue;
                }
                let nxt_supp = nxt.supp_mask(aw);
                if gb
                    .iter()
                    .enumerate()
                    .any(|(gi, g)| (gb_supps[gi] & !nxt_supp) == 0 && g[0].0.divides(&nxt, aw))
                {
                    continue;
                }
                let idx = staircase.len();
                staircase.push(nxt);
                mono_idx.insert(nxt, idx);
            }
        }
        if staircase.len() > 512 {
            return Vec::new();
        }

        let branch_var = n_vars - 1;
        let mut var_exps = vec![0u16; n_vars];
        var_exps[branch_var] = 1;
        let var_mono = Mono72W::from_exps(&var_exps, weights);
        let min_poly = minimal_poly_wf4(gb, &gb_supps, &staircase, &mono_idx, var_mono, fp, aw);
        let mut dummy = 0u64;
        let roots = UPolyFp { p, c: min_poly }.roots_fp_counted(&mut dummy);
        if roots.is_empty() {
            return Vec::new();
        }

        let sub_weights = weights[..branch_var].to_vec();
        let next_aw = sub_weights.len().div_ceil(4).max(1);
        let cfg = WF4Config::default();
        let mut all_sols = Vec::new();
        for rval in roots {
            let mut spec_polys: Vec<WF4Poly> = Vec::with_capacity(gb.len());
            for g in gb {
                let mut out: WF4Poly = Vec::with_capacity(g.len());
                for &(m, c) in g {
                    let mut exps = m.to_exps(n_vars);
                    let k = exps.remove(branch_var);
                    let factor = if k == 0 {
                        1
                    } else if k == 1 {
                        rval % p
                    } else {
                        powm(rval, k as u64, p)
                    };
                    let nc = fp.mul(c as u64, factor) as u32;
                    if nc != 0 {
                        out.push((Mono72W::from_exps(&exps, &sub_weights), nc));
                    }
                }
                normalise_wf4poly(&mut out, fp, next_aw);
                if !out.is_empty() {
                    spec_polys.push(out);
                }
            }
            if sub_weights.is_empty() {
                if spec_polys.is_empty() {
                    all_sols.push(vec![rval]);
                }
                continue;
            }
            let sub_res = wf4_core(&spec_polys, &sub_weights, p, &cfg);
            if !sub_res.metrics.inconsistent
                && !sub_res.metrics.timed_out
                && !sub_res.metrics.capped
            {
                for mut s in solve_rec(&sub_res.basis, &sub_weights, p, fp) {
                    s.push(rval);
                    if gb.iter().all(|g| eval_wf4poly(g, &s, p) == 0) {
                        all_sols.push(s);
                    }
                }
            }
        }
        all_sols
    }

    (Some(qdim), solve_rec(&gb, weights, p, fp))
}

// ── Constructive Nullstellensatz Learn-Once Refutation-Cone Compiler & Replay (`MinimalConeSLP`) ──

const CONE_NONE: u32 = u32::MAX;
const TAG_FREE_BIT: u32 = 0x8000_0000;
const TAG_GUARD_ZERO: u32 = 0x4000_0000;

struct RawInitGen<E: Copy + PartialEq> {
    basis_id: usize,
    lead_is_const_one: bool,
    lead_param: ParamPoly<E>,
    tail_params: Vec<ParamPoly<E>>,
}

struct RawReducerRow {
    b_idx: usize,
    cols: Vec<u32>,
}

struct RawPairRow {
    b_idx: usize,
    cols: Vec<u32>,
    triggered_reducers: Vec<u32>,
    triggered_fwd_pivots: Vec<u32>,
    produced_piv: Option<u32>,
}

struct RawFwdPivot {
    pair_row_idx: usize,
    lead_fc: u32,
    rref_children: Vec<u32>,
    produced_basis_id: Option<usize>,
    produced_basis_fcs: Vec<u32>,
}

struct RawStepTrace {
    w_deg: u32,
    u_deg: u32,
    n_cols: usize,
    n_free: usize,
    free_idx_of_col: Vec<u32>,
    orig_col_of_free: Vec<u32>,
    red_at_col: Vec<u32>,
    reducers: Vec<RawReducerRow>,
    pair_rows: Vec<RawPairRow>,
    fwd_pivots: Vec<RawFwdPivot>,
    unit_pidx: Option<u32>,
}

/// Recorded Stage-0 raw F4 refutation trace prior to backward-reachability cone pruning.
pub struct RawF4Trace<F: ConeField> {
    pub fld: F,
    pub alpha_inv: F::Elem,
    pub beta: F::Elem,
    pub max_z_deg: usize,
    init_gens: Vec<RawInitGen<F::Elem>>,
    basis_lens: Vec<usize>,
    steps: Vec<RawStepTrace>,
    pub refutation_w_deg: u32,
    pub refutation_u_deg: u32,
    pub total_macaulay_rows: usize,
    pub total_pair_rows: usize,
    pub total_syzygy_rows: usize,
    pub total_red_rows: usize,
    pub learn_field_ops: u64,
    pub learn_inv_count: u64,
    pub learn_ms: f64,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum LearnFailure {
    TargetWasSatOrNoUnit,
    NonGenericTrainingTarget,
    TimedOut,
    Capped(String),
}

#[derive(Clone, Debug)]
pub enum ParamEvalKind<E: Copy + PartialEq> {
    Const(E),
    Dynamic(ParamPoly<E>),
}

#[derive(Clone, Debug)]
pub struct CompiledInitGen<E: Copy + PartialEq> {
    pub compiled_basis_id: u32,
    pub val_offset: u32,
    pub len: u32,
    pub lead_eval: Option<ParamPoly<E>>,
    pub tail_evals: Vec<ParamEvalKind<E>>,
}

#[derive(Clone, Debug)]
pub struct CompiledPairOp {
    pub compiled_basis_id: u32,
    pub col_start: u32,
    pub col_len: u32,
    pub expected_lead_fc: u32,
    pub produced_piv_id: u32,
    pub is_terminal_unit: bool,
}

#[derive(Clone, Debug)]
pub struct CompiledBasisExtract {
    pub piv_id: u32,
    pub compiled_basis_id: u32,
    pub val_offset: u32,
    pub len: u32,
    pub fc_to_slot: Vec<(u32, u32)>,
}

#[derive(Clone, Debug)]
pub struct CompiledStep {
    pub w_deg: u32,
    pub u_deg: u32,
    pub n_cols: usize,
    pub n_free: usize,
    pub col_dispatch: Vec<u32>,
    pub reducers: Vec<(u32, u32, u32)>,
    pub red_tail_cols: Vec<u32>,
    pub pairs: Vec<CompiledPairOp>,
    pub pair_cols: Vec<u32>,
    pub n_active_pivots: usize,
    pub rref_schedule: Vec<u32>,
    pub basis_extracts: Vec<CompiledBasisExtract>,
}

#[derive(Clone, Debug)]
pub struct ConeCompileStats {
    pub is_minimal_cone: bool,
    pub refutation_w_deg: u32,
    pub refutation_u_deg: u32,
    pub total_steps: usize,
    pub active_steps: usize,
    pub total_macaulay_rows: usize,
    pub active_cone_rows: usize,
    pub cone_row_prune_pct: f64,
    pub pruned_syzygy_rows: usize,
    pub learn_field_ops: u64,
    pub learn_ms: f64,
}

/// Constructively guarded flat-CSR Straight-Line Program for active-cone Nullstellensatz refutation.
#[derive(Clone, Debug)]
pub struct MinimalConeSLP<F: ConeField> {
    pub fld: F,
    pub alpha_inv: F::Elem,
    pub beta: F::Elem,
    pub max_z_deg: usize,
    pub total_basis_val_slots: usize,
    pub basis_offsets: Vec<(u32, u32)>,
    pub init_gens: Vec<CompiledInitGen<F::Elem>>,
    pub steps: Vec<CompiledStep>,
    pub max_step_cols: usize,
    pub max_step_free: usize,
    pub max_step_pivots: usize,
    pub stats: ConeCompileStats,
}

pub type CompiledRefutationSLP<F> = MinimalConeSLP<F>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FallbackReason {
    ZeroInitLead,
    PrunedReducerNonzero,
    UnexpectedLeftNonzero,
    ZeroPivot,
    SyzygyRowNonzero,
    TrailingNonzeroAfterUnit,
    UnexpectedRrefSupport,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReplayVerdict<E: Copy + PartialEq> {
    CertifiedUnsat { unit_val: E },
    NeedsFallback(FallbackReason),
}

#[derive(Clone, Copy, Debug, Default)]
pub struct ReplayCost {
    pub input_eval_ops: u64,
    pub elim_muladds: u64,
    pub inv_count: u64,
}

impl ReplayCost {
    #[inline]
    pub fn total_ops(&self) -> u64 {
        self.input_eval_ops + self.elim_muladds
    }
}

/// Reusable zero-allocation scratch workspace for [`replay_compiled_slp`].
pub struct ConeReplayWorkspace<F: ConeField> {
    z_pows: Vec<F::Elem>,
    basis_vals: Vec<F::Elem>,
    col_acc: SparseFieldAcc<F>,
    free_acc: SparseFieldAcc<F>,
    rref_acc: SparseFieldAcc<F>,
    pivot_at_free: Vec<u32>,
    piv_ranges: Vec<(u32, u32)>,
    piv_entries: Vec<(u32, F::Elem)>,
    rref_rows: Vec<Vec<(u32, F::Elem)>>,
    rref_done: Vec<bool>,
    rref_stack: Vec<usize>,
    fc_slot_lookup: Vec<u32>,
}

impl<F: ConeField> ConeReplayWorkspace<F> {
    pub fn for_slp(slp: &MinimalConeSLP<F>) -> Self {
        let z = slp.fld.zero();
        let mut col_acc = SparseFieldAcc::new();
        let mut free_acc = SparseFieldAcc::new();
        let mut rref_acc = SparseFieldAcc::new();
        col_acc.prepare(slp.max_step_cols.max(16), &slp.fld);
        free_acc.prepare(slp.max_step_free.max(16), &slp.fld);
        rref_acc.prepare(slp.max_step_free.max(16), &slp.fld);
        Self {
            z_pows: vec![z; slp.max_z_deg + 1],
            basis_vals: vec![z; slp.total_basis_val_slots.max(1)],
            col_acc,
            free_acc,
            rref_acc,
            pivot_at_free: vec![CONE_NONE; slp.max_step_free.max(1)],
            piv_ranges: vec![(0, 0); slp.max_step_pivots.max(1)],
            piv_entries: Vec::with_capacity(slp.max_step_pivots * 8 + 64),
            rref_rows: (0..slp.max_step_pivots.max(1))
                .map(|_| Vec::new())
                .collect(),
            rref_done: vec![false; slp.max_step_pivots.max(1)],
            rref_stack: Vec::with_capacity(64),
            fc_slot_lookup: vec![CONE_NONE; slp.max_step_free.max(1)],
        }
    }
}

pub fn learn_raw_f4_trace<F: ConeField>(
    param: &ParametricSystem<F>,
    r0_x: F::Elem,
    r0_y: F::Elem,
    cfg: &WF4Config,
) -> Result<RawF4Trace<F>, LearnFailure> {
    learn_raw_f4_trace_with_ops(param, r0_x, r0_y, cfg).map_err(|(e, _)| e)
}

pub fn learn_raw_f4_trace_with_ops<F: ConeField>(
    param: &ParametricSystem<F>,
    r0_x: F::Elem,
    r0_y: F::Elem,
    cfg: &WF4Config,
) -> Result<RawF4Trace<F>, (LearnFailure, u64)> {
    let t0 = Instant::now();
    let deadline = cfg.budget.map(|b| t0 + b);
    let fld = &param.fld;

    if !param.is_generic_training_target(r0_x, r0_y) {
        return Err((
            LearnFailure::NonGenericTrainingTarget,
            (param.max_z_deg as u64) + 1,
        ));
    }

    let n_vars = param.n_vars;
    let aw = n_vars.div_ceil(4).max(1);
    let mut weights_padded = [[0u32; 4]; PUBLIC_WORDS];
    for (i, &w) in param.weights.iter().enumerate() {
        weights_padded[i >> 2][i & 3] = w;
    }

    let mut ops = 1u64;
    let mut inv_count = 0u64;
    let zr = fld.mul(fld.sub(r0_x, param.beta), param.alpha_inv);
    let mut z_pows = Vec::with_capacity(param.max_z_deg + 1);
    z_pows.push(fld.one());
    for d in 1..=param.max_z_deg {
        ops += 1;
        z_pows.push(fld.mul(z_pows[d - 1], zr));
    }

    let mut sorted_param_eqs: Vec<Vec<(Mono72W, ParamPoly<F::Elem>)>> = param
        .eqs
        .iter()
        .filter_map(|f| {
            let mut terms: Vec<(Mono72W, ParamPoly<F::Elem>)> = f
                .terms
                .iter()
                .filter(|(_, pp)| !pp.is_zero())
                .map(|(e, pp)| (Mono72W::from_exps(e, &param.weights), pp.clone()))
                .collect();
            if terms.is_empty() {
                None
            } else {
                terms.sort_by(|a, b| b.0.cmp_wgrevlex(&a.0, aw));
                Some(terms)
            }
        })
        .collect();
    sorted_param_eqs.sort_by(|a, b| a[0].0.cmp_wgrevlex(&b[0].0, aw));

    let mut basis_polys: Vec<TraceBasisPoly> = Vec::new();
    let mut basis_coeffs: Vec<Vec<F::Elem>> = Vec::new();
    let mut basis_lens: Vec<usize> = Vec::new();
    let mut lms: Vec<Mono72W> = Vec::new();
    let mut lm_supps: Vec<u128> = Vec::new();
    let mut alive: Vec<bool> = Vec::new();
    let mut pair_refcnt: Vec<u32> = Vec::new();
    let mut pairs: Vec<CritPairW> = Vec::new();
    let mut next_seq = 0u64;
    let mut pairs_dirty = false;
    let mut init_gens: Vec<RawInitGen<F::Elem>> = Vec::with_capacity(sorted_param_eqs.len());

    let insert_basis = |monos: &[Mono72W],
                        coeffs: Vec<F::Elem>,
                        basis_polys: &mut Vec<TraceBasisPoly>,
                        basis_coeffs: &mut Vec<Vec<F::Elem>>,
                        basis_lens: &mut Vec<usize>,
                        lms: &mut Vec<Mono72W>,
                        lm_supps: &mut Vec<u128>,
                        alive: &mut Vec<bool>,
                        pair_refcnt: &mut Vec<u32>,
                        pairs: &mut Vec<CritPairW>,
                        next_seq: &mut u64,
                        pairs_dirty: &mut bool|
     -> Result<usize, LearnFailure> {
        let k = basis_polys.len();
        let h = monos[0];
        let new_p = gm_update_w(
            h,
            lms,
            lm_supps,
            pairs,
            pair_refcnt,
            alive,
            k,
            &weights_padded,
            aw,
        );
        pair_refcnt.push(0);
        for (i, s, l) in new_p {
            if l.wdeg > cfg.max_wdegree {
                return Err(LearnFailure::Capped("max_wdegree exceeded".into()));
            }
            pair_refcnt[i] += 1;
            pair_refcnt[k] += 1;
            let seq = *next_seq;
            *next_seq += 1;
            pairs.push(CritPairW {
                seq,
                i,
                j: k,
                supp: s,
                lcm: l,
            });
            *pairs_dirty = true;
        }
        lms.push(h);
        lm_supps.push(h.supp_mask(aw));
        basis_lens.push(monos.len());
        basis_polys.push(TraceBasisPoly::from_monos(monos, aw));
        basis_coeffs.push(coeffs);
        alive.push(true);
        Ok(k)
    };

    for terms in sorted_param_eqs {
        if terms[0].0.udeg == 0 {
            return Err((LearnFailure::NonGenericTrainingTarget, ops));
        }
        let monos: Vec<Mono72W> = terms.iter().map(|(m, _)| *m).collect();
        let lead_pp = terms[0].1.clone();
        let lead_is_const_one = lead_pp.as_const(fld).is_some_and(|c| fld.is_one(c));
        let lead_val = lead_pp.eval_with_zpows(&z_pows, r0_y, fld, &mut ops);
        if !fld.is_invertible(lead_val) {
            return Err((LearnFailure::NonGenericTrainingTarget, ops));
        }
        let inv_lead = if fld.is_one(lead_val) {
            fld.one()
        } else {
            inv_count += 1;
            fld.inv(lead_val)
        };

        let mut coeffs = Vec::with_capacity(terms.len());
        coeffs.push(fld.one());
        let mut tail_params = Vec::with_capacity(terms.len() - 1);
        for (_, pp) in terms.into_iter().skip(1) {
            let mut tv = pp.eval_with_zpows(&z_pows, r0_y, fld, &mut ops);
            if !fld.is_one(inv_lead) {
                ops += 1;
                tv = fld.mul(tv, inv_lead);
            }
            coeffs.push(tv);
            tail_params.push(pp);
        }

        let b_id = insert_basis(
            &monos,
            coeffs,
            &mut basis_polys,
            &mut basis_coeffs,
            &mut basis_lens,
            &mut lms,
            &mut lm_supps,
            &mut alive,
            &mut pair_refcnt,
            &mut pairs,
            &mut next_seq,
            &mut pairs_dirty,
        )
        .map_err(|e| (e, ops))?;
        init_gens.push(RawInitGen {
            basis_id: b_id,
            lead_is_const_one,
            lead_param: lead_pp,
            tail_params,
        });
    }

    let mut interner = WInterner::with_capacity(4096);
    let mut monos: Vec<Mono72W> = Vec::with_capacity(4096);
    let mut done: Vec<bool> = Vec::with_capacity(4096);
    let mut queue: Vec<u32> = Vec::with_capacity(4096);
    let mut selected: Vec<CritPairW> = Vec::new();
    let mut seed_rows: Vec<(usize, Mono72W)> = Vec::new();
    let mut seen_mult: FastSet<(usize, Mono72W)> = FastSet::default();
    let mut col_acc: SparseFieldAcc<F> = SparseFieldAcc::new();
    let mut free_acc: SparseFieldAcc<F> = SparseFieldAcc::new();
    let mut rref_acc: SparseFieldAcc<F> = SparseFieldAcc::new();

    let mut raw_steps: Vec<RawStepTrace> = Vec::new();
    let mut max_w_deg_reached = 0u32;
    let mut max_u_deg_reached = 0u32;
    let mut total_macaulay_rows = 0usize;
    let mut total_pair_rows = 0usize;
    let mut total_syzygy_rows = 0usize;
    let mut total_red_rows = 0usize;

    while !pairs.is_empty() {
        if deadline.is_some_and(|dl| Instant::now() >= dl) {
            return Err((LearnFailure::TimedOut, ops));
        }
        if pairs_dirty {
            pairs.sort_by(|a, b| b.lcm.wdeg.cmp(&a.lcm.wdeg).then_with(|| b.seq.cmp(&a.seq)));
            pairs_dirty = false;
        }
        let d = pairs.last().unwrap().lcm.wdeg;
        max_w_deg_reached = max_w_deg_reached.max(d);
        selected.clear();
        while pairs.last().is_some_and(|pr| pr.lcm.wdeg == d) {
            selected.push(pairs.pop().unwrap());
        }

        seed_rows.clear();
        seen_mult.clear();
        for pr in &selected {
            for idx in [pr.i, pr.j] {
                let m = pr.lcm.div_exact(lms[idx], aw);
                if seen_mult.insert((idx, m)) {
                    seed_rows.push((idx, m));
                }
            }
        }

        let alive_lms: Vec<(usize, u128, u32, u32)> = (0..basis_polys.len())
            .filter(|&i| alive[i])
            .map(|i| (i, lm_supps[i], lms[i].wdeg, lms[i].udeg))
            .collect();

        interner.begin_round();
        monos.clear();
        done.clear();
        queue.clear();

        let mut raw_row_meta: Vec<(usize, usize, usize)> = Vec::new();
        let mut raw_col_ids: Vec<u32> = Vec::new();
        let n_pair_rows = seed_rows.len();
        for &(idx, mult) in &seed_rows {
            let start = raw_col_ids.len();
            basis_polys[idx].push_multiplied_ids(
                mult,
                aw,
                &mut interner,
                &mut monos,
                &mut done,
                &mut queue,
                &mut raw_col_ids,
            );
            done[raw_col_ids[start] as usize] = true;
            raw_row_meta.push((idx, start, basis_lens[idx]));
        }

        let mut q_head = 0usize;
        while q_head < queue.len() {
            if (q_head & 1023) == 0
                && (monos.len() > cfg.max_cols_cap || raw_col_ids.len() > cfg.max_nnz_cap)
            {
                return Err((LearnFailure::Capped("trace symbolic cap".into()), ops));
            }
            let id = queue[q_head];
            q_head += 1;
            if done[id as usize] {
                continue;
            }
            done[id as usize] = true;
            let mono = monos[id as usize];
            let m_supp = mono.supp_mask(aw);
            let found = alive_lms
                .iter()
                .find(|&&(i, s, wd, ud)| {
                    (s & !m_supp) == 0
                        && wd <= mono.wdeg
                        && ud <= mono.udeg
                        && lms[i].divides(&mono, aw)
                })
                .map(|x| x.0);
            if let Some(b_idx) = found {
                let mult = mono.div_exact(lms[b_idx], aw);
                let start = raw_col_ids.len();
                basis_polys[b_idx].push_multiplied_ids(
                    mult,
                    aw,
                    &mut interner,
                    &mut monos,
                    &mut done,
                    &mut queue,
                    &mut raw_col_ids,
                );
                raw_row_meta.push((b_idx, start, basis_lens[b_idx]));
            }
        }

        let n_cols = monos.len();
        let n_rows = raw_row_meta.len();
        let n_red_rows = n_rows - n_pair_rows;

        let mut step_max_udeg = 0u32;
        let mut col_order: Vec<(u32, u32)> = Vec::with_capacity(n_cols);
        for (id, m) in monos.iter().enumerate() {
            step_max_udeg = step_max_udeg.max(m.udeg);
            col_order.push((u32::MAX - m.wdeg, id as u32));
        }
        max_u_deg_reached = max_u_deg_reached.max(step_max_udeg);
        col_order.sort_unstable_by(|a, b| match a.0.cmp(&b.0) {
            Ordering::Equal => monos[b.1 as usize].cmp_wgrevlex(&monos[a.1 as usize], aw),
            ord => ord,
        });

        let mut col_of_id = vec![0u32; n_cols];
        for (col, &(_, id)) in col_order.iter().enumerate() {
            col_of_id[id as usize] = col as u32;
        }
        for id in &mut raw_col_ids {
            *id = col_of_id[*id as usize];
        }

        let (pair_meta, red_meta) = raw_row_meta.split_at(n_pair_rows);
        let mut red_at_col = vec![CONE_NONE; n_cols];
        let mut reducers = Vec::with_capacity(n_red_rows);
        for (r_idx, &(b_idx, start, len)) in red_meta.iter().enumerate() {
            let cols = raw_col_ids[start..(start + len)].to_vec();
            red_at_col[cols[0] as usize] = r_idx as u32;
            reducers.push(RawReducerRow { b_idx, cols });
        }

        let mut input_lm = vec![false; n_cols];
        for &(_, start, _) in &raw_row_meta {
            input_lm[raw_col_ids[start] as usize] = true;
        }

        let mut orig_col_of_free = Vec::new();
        let mut free_idx_of_col = vec![CONE_NONE; n_cols];
        for c in 0..n_cols {
            if red_at_col[c] == CONE_NONE {
                let fc = orig_col_of_free.len() as u32;
                free_idx_of_col[c] = fc;
                orig_col_of_free.push(c as u32);
            }
        }
        let n_free = orig_col_of_free.len();

        total_macaulay_rows += n_rows;
        total_pair_rows += n_pair_rows;
        total_red_rows += n_red_rows;

        let mut pivot_at_free = vec![CONE_NONE; n_free];
        let mut piv_rows_sparse: Vec<Vec<(u32, F::Elem)>> = Vec::new();
        let mut raw_pair_rows: Vec<RawPairRow> = Vec::with_capacity(n_pair_rows);
        let mut fwd_pivots: Vec<RawFwdPivot> = Vec::new();
        let mut unit_pidx: Option<u32> = None;

        for (p_row_idx, &(b_idx, start, len)) in pair_meta.iter().enumerate() {
            let r_cols = raw_col_ids[start..(start + len)].to_vec();
            let r_coeffs = &basis_coeffs[b_idx];
            col_acc.prepare(n_cols, fld);
            free_acc.prepare(n_free, fld);
            for (&c, &v) in r_cols.iter().zip(r_coeffs) {
                col_acc.set_nonzero(c as usize, v, fld);
            }

            let mut triggered_reducers = Vec::new();
            let mut cur_idx1 = (r_cols[0] as usize) >> 12;
            while let Some((c, f)) = col_acc.next_and_clear(&mut cur_idx1, fld) {
                if fld.is_zero(f) {
                    continue;
                }
                let r_idx = red_at_col[c];
                if r_idx == CONE_NONE {
                    free_acc.set_nonzero(free_idx_of_col[c] as usize, f, fld);
                } else {
                    triggered_reducers.push(r_idx);
                    let red = &reducers[r_idx as usize];
                    let red_tail_cols = &red.cols[1..];
                    let red_tail_coeffs = &basis_coeffs[red.b_idx][1..];
                    col_acc.add_mul_zip(fld.neg(f), red_tail_cols, red_tail_coeffs, fld);
                    ops += red_tail_cols.len() as u64;
                }
            }

            let mut triggered_fwd_pivots = Vec::new();
            let mut out_row: Vec<(u32, F::Elem)> = Vec::new();
            let mut f_idx1 = 0usize;
            while let Some((fc, f)) = free_acc.next_and_clear(&mut f_idx1, fld) {
                if fld.is_zero(f) {
                    continue;
                }
                let pidx = pivot_at_free[fc];
                if pidx != CONE_NONE {
                    triggered_fwd_pivots.push(pidx);
                    let piv_tail = &piv_rows_sparse[pidx as usize][1..];
                    free_acc.add_mul_slice(fld.neg(f), piv_tail, fld);
                    ops += piv_tail.len() as u64;
                } else {
                    out_row.push((fc as u32, f));
                }
            }

            if out_row.is_empty() {
                total_syzygy_rows += 1;
                raw_pair_rows.push(RawPairRow {
                    b_idx,
                    cols: r_cols,
                    triggered_reducers,
                    triggered_fwd_pivots,
                    produced_piv: None,
                });
                continue;
            }

            let lead_fc = out_row[0].0;
            let lead_val = out_row[0].1;
            if !fld.is_invertible(lead_val) {
                return Err((LearnFailure::NonGenericTrainingTarget, ops));
            }
            if !fld.is_one(lead_val) {
                inv_count += 1;
                let inv = fld.inv(lead_val);
                out_row[0].1 = fld.one();
                for (_, coeff) in &mut out_row[1..] {
                    *coeff = fld.mul(*coeff, inv);
                }
                ops += (out_row.len() - 1) as u64;
            }

            let new_pidx = fwd_pivots.len() as u32;
            pivot_at_free[lead_fc as usize] = new_pidx;
            piv_rows_sparse.push(out_row);

            let orig_col = orig_col_of_free[lead_fc as usize] as usize;
            let is_prod = !input_lm[orig_col];
            let is_unit = is_prod && monos[col_order[orig_col].1 as usize].udeg == 0;
            if is_unit && unit_pidx.is_none() {
                unit_pidx = Some(new_pidx);
            }

            fwd_pivots.push(RawFwdPivot {
                pair_row_idx: p_row_idx,
                lead_fc,
                rref_children: Vec::new(),
                produced_basis_id: None,
                produced_basis_fcs: Vec::new(),
            });
            raw_pair_rows.push(RawPairRow {
                b_idx,
                cols: r_cols,
                triggered_reducers,
                triggered_fwd_pivots,
                produced_piv: Some(new_pidx),
            });

            if fwd_pivots.len() == n_free {
                break;
            }
        }

        for pr in &selected {
            pair_refcnt[pr.i] -= 1;
            pair_refcnt[pr.j] -= 1;
        }

        if unit_pidx.is_some() {
            raw_steps.push(RawStepTrace {
                w_deg: d,
                u_deg: step_max_udeg,
                n_cols,
                n_free,
                free_idx_of_col,
                orig_col_of_free,
                red_at_col,
                reducers,
                pair_rows: raw_pair_rows,
                fwd_pivots,
                unit_pidx,
            });
            return Ok(RawF4Trace {
                fld: param.fld,
                alpha_inv: param.alpha_inv,
                beta: param.beta,
                max_z_deg: param.max_z_deg,
                init_gens,
                basis_lens,
                steps: raw_steps,
                refutation_w_deg: max_w_deg_reached,
                refutation_u_deg: max_u_deg_reached,
                total_macaulay_rows,
                total_pair_rows,
                total_syzygy_rows,
                total_red_rows,
                learn_field_ops: ops,
                learn_inv_count: inv_count,
                learn_ms: t0.elapsed().as_secs_f64() * 1e3,
            });
        }

        let n_piv = fwd_pivots.len();
        let mut order: Vec<u32> = (0..n_piv as u32).collect();
        order.sort_unstable_by_key(|&pidx| fwd_pivots[pidx as usize].lead_fc);

        let mut is_prod_vec = vec![false; n_piv];
        let mut any_prod = false;
        for pidx in 0..n_piv {
            let oc = orig_col_of_free[fwd_pivots[pidx].lead_fc as usize] as usize;
            if !input_lm[oc] {
                is_prod_vec[pidx] = true;
                any_prod = true;
            }
        }

        if any_prod {
            let mut needed = is_prod_vec.clone();
            for &pidx_u32 in &order {
                let pidx = pidx_u32 as usize;
                if !needed[pidx] {
                    continue;
                }
                for &(fc, _) in &piv_rows_sparse[pidx][1..] {
                    let p2 = pivot_at_free[fc as usize];
                    if p2 != CONE_NONE {
                        needed[p2 as usize] = true;
                    }
                }
            }

            let mut rref_rows: Vec<Vec<(u32, F::Elem)>> = vec![Vec::new(); n_piv];
            for &pidx_u32 in order.iter().rev() {
                let pidx = pidx_u32 as usize;
                if !needed[pidx] {
                    continue;
                }
                rref_acc.prepare(n_free, fld);
                let mut rref_children = Vec::new();
                for &(fc, v) in &piv_rows_sparse[pidx][1..] {
                    let p2 = pivot_at_free[fc as usize];
                    if p2 == CONE_NONE {
                        rref_acc.add_single(fc as usize, v, fld);
                    } else {
                        rref_children.push(p2);
                        let r2_tail = &rref_rows[p2 as usize][1..];
                        rref_acc.add_mul_slice(fld.neg(v), r2_tail, fld);
                        ops += r2_tail.len() as u64;
                    }
                }
                let lead_fc = fwd_pivots[pidx].lead_fc;
                let mut out = vec![(lead_fc, fld.one())];
                let mut idx1 = ((lead_fc as usize) + 1) >> 12;
                while let Some((fc, f)) = rref_acc.next_and_clear(&mut idx1, fld) {
                    if !fld.is_zero(f) {
                        out.push((fc as u32, f));
                    }
                }
                fwd_pivots[pidx].rref_children = rref_children;
                rref_rows[pidx] = out;
            }

            for &pidx_u32 in &order {
                let pidx = pidx_u32 as usize;
                if !is_prod_vec[pidx] {
                    continue;
                }
                let rrow = &rref_rows[pidx];
                let poly_monos: Vec<Mono72W> = rrow
                    .iter()
                    .map(|&(fc, _)| {
                        let oc = orig_col_of_free[fc as usize] as usize;
                        monos[col_order[oc].1 as usize]
                    })
                    .collect();
                let poly_coeffs: Vec<F::Elem> = rrow.iter().map(|&(_, v)| v).collect();
                let fcs: Vec<u32> = rrow.iter().map(|&(fc, _)| fc).collect();
                let b_new = insert_basis(
                    &poly_monos,
                    poly_coeffs,
                    &mut basis_polys,
                    &mut basis_coeffs,
                    &mut basis_lens,
                    &mut lms,
                    &mut lm_supps,
                    &mut alive,
                    &mut pair_refcnt,
                    &mut pairs,
                    &mut next_seq,
                    &mut pairs_dirty,
                )
                .map_err(|e| (e, ops))?;
                fwd_pivots[pidx].produced_basis_id = Some(b_new);
                fwd_pivots[pidx].produced_basis_fcs = fcs;
            }
        }

        raw_steps.push(RawStepTrace {
            w_deg: d,
            u_deg: step_max_udeg,
            n_cols,
            n_free,
            free_idx_of_col,
            orig_col_of_free,
            red_at_col,
            reducers,
            pair_rows: raw_pair_rows,
            fwd_pivots,
            unit_pidx: None,
        });
    }

    Err((LearnFailure::TargetWasSatOrNoUnit, ops))
}

#[derive(Clone, Copy)]
struct DualConeField<F: ConeField> {
    inner: F,
}

impl<F: ConeField> ConeField for DualConeField<F> {
    type Elem = (F::Elem, F::Elem);

    #[inline(always)]
    fn zero(&self) -> Self::Elem {
        (self.inner.zero(), self.inner.zero())
    }
    #[inline(always)]
    fn one(&self) -> Self::Elem {
        (self.inner.one(), self.inner.one())
    }
    #[inline(always)]
    fn from_u64(&self, v: u64) -> Self::Elem {
        let e = self.inner.from_u64(v);
        (e, e)
    }
    #[inline(always)]
    fn is_zero(&self, a: Self::Elem) -> bool {
        self.inner.is_zero(a.0) && self.inner.is_zero(a.1)
    }
    #[inline(always)]
    fn is_one(&self, a: Self::Elem) -> bool {
        self.inner.is_one(a.0) && self.inner.is_one(a.1)
    }
    #[inline(always)]
    fn is_invertible(&self, a: Self::Elem) -> bool {
        self.inner.is_invertible(a.0) && self.inner.is_invertible(a.1)
    }
    #[inline(always)]
    fn add(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem {
        (self.inner.add(a.0, b.0), self.inner.add(a.1, b.1))
    }
    #[inline(always)]
    fn sub(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem {
        (self.inner.sub(a.0, b.0), self.inner.sub(a.1, b.1))
    }
    #[inline(always)]
    fn neg(&self, a: Self::Elem) -> Self::Elem {
        (self.inner.neg(a.0), self.inner.neg(a.1))
    }
    #[inline(always)]
    fn mul(&self, a: Self::Elem, b: Self::Elem) -> Self::Elem {
        (self.inner.mul(a.0, b.0), self.inner.mul(a.1, b.1))
    }
    #[inline(always)]
    fn inv(&self, a: Self::Elem) -> Self::Elem {
        (self.inner.inv(a.0), self.inner.inv(a.1))
    }
}

/// Two-point Stage-0 trace learner over `F x F`, bounding accidental small-prime RREF zeroing by `O(1/p^2)`.
pub fn learn_raw_f4_trace_2pt_with_ops<F: ConeField>(
    param: &ParametricSystem<F>,
    r0_x: F::Elem,
    r0_y: F::Elem,
    r1_x: F::Elem,
    r1_y: F::Elem,
    cfg: &WF4Config,
) -> Result<RawF4Trace<F>, (LearnFailure, u64)> {
    let diag = |c: F::Elem| -> (F::Elem, F::Elem) { (c, c) };
    let dual_param: ParametricSystem<DualConeField<F>> = ParametricSystem {
        fld: DualConeField { inner: param.fld },
        curve_a: diag(param.curve_a),
        curve_b: diag(param.curve_b),
        alpha: diag(param.alpha),
        alpha_inv: diag(param.alpha_inv),
        beta: diag(param.beta),
        c_top: diag(param.c_top),
        w_cubic: [
            diag(param.w_cubic[0]),
            diag(param.w_cubic[1]),
            diag(param.w_cubic[2]),
            diag(param.w_cubic[3]),
        ],
        m: param.m,
        t: param.t,
        formulation: param.formulation,
        n_vars: param.n_vars,
        var_names: param.var_names.clone(),
        var_roles: param.var_roles.clone(),
        weights: param.weights.clone(),
        c_var_indices: param.c_var_indices.clone(),
        bal_z0_indices: param.bal_z0_indices.clone(),
        eqs: param.eqs.iter().map(|f| f.map_coeffs(diag)).collect(),
        max_z_deg: param.max_z_deg,
    };

    let raw_dual = learn_raw_f4_trace_with_ops(&dual_param, (r0_x, r1_x), (r0_y, r1_y), cfg)
        .map_err(|(e, ops)| (e, 2 * ops))?;

    let proj0 = |c: (F::Elem, F::Elem)| -> F::Elem { c.0 };
    let init_gens = raw_dual
        .init_gens
        .into_iter()
        .map(|ig| RawInitGen {
            basis_id: ig.basis_id,
            lead_is_const_one: ig.lead_is_const_one,
            lead_param: ig.lead_param.map_coeffs(proj0),
            tail_params: ig
                .tail_params
                .into_iter()
                .map(|pp| pp.map_coeffs(proj0))
                .collect(),
        })
        .collect();

    Ok(RawF4Trace {
        fld: param.fld,
        alpha_inv: param.alpha_inv,
        beta: param.beta,
        max_z_deg: param.max_z_deg,
        init_gens,
        basis_lens: raw_dual.basis_lens,
        steps: raw_dual.steps,
        refutation_w_deg: raw_dual.refutation_w_deg,
        refutation_u_deg: raw_dual.refutation_u_deg,
        total_macaulay_rows: raw_dual.total_macaulay_rows,
        total_pair_rows: raw_dual.total_pair_rows,
        total_syzygy_rows: raw_dual.total_syzygy_rows,
        total_red_rows: raw_dual.total_red_rows,
        learn_field_ops: 2 * raw_dual.learn_field_ops,
        learn_inv_count: 2 * raw_dual.learn_inv_count,
        learn_ms: raw_dual.learn_ms,
    })
}

pub fn learn_raw_f4_trace_2pt<F: ConeField>(
    param: &ParametricSystem<F>,
    r0_x: F::Elem,
    r0_y: F::Elem,
    r1_x: F::Elem,
    r1_y: F::Elem,
    cfg: &WF4Config,
) -> Result<RawF4Trace<F>, LearnFailure> {
    learn_raw_f4_trace_2pt_with_ops(param, r0_x, r0_y, r1_x, r1_y, cfg).map_err(|(e, _)| e)
}

/// Compiles a recorded [`RawF4Trace`] into either a backward-pruned [`MinimalConeSLP`]
/// (`minimal_cone == true`) or full-trace replay bytecode (`minimal_cone == false`).
pub fn compile_slp_from_raw<F: ConeField>(
    raw: &RawF4Trace<F>,
    minimal_cone: bool,
) -> MinimalConeSLP<F> {
    let n_steps = raw.steps.len();
    assert!(n_steps >= 1);
    let n_total_basis = raw.basis_lens.len();

    let mut active_basis = vec![!minimal_cone; n_total_basis];
    let mut step_active = vec![false; n_steps];
    let mut step_active_pairs: Vec<Vec<bool>> = raw
        .steps
        .iter()
        .map(|st| vec![false; st.pair_rows.len()])
        .collect();
    let mut step_active_pivs: Vec<Vec<bool>> = raw
        .steps
        .iter()
        .map(|st| vec![false; st.fwd_pivots.len()])
        .collect();
    let mut step_rref_pivs: Vec<Vec<bool>> = raw
        .steps
        .iter()
        .map(|st| vec![false; st.fwd_pivots.len()])
        .collect();
    let mut step_active_reds: Vec<Vec<bool>> = raw
        .steps
        .iter()
        .map(|st| vec![false; st.reducers.len()])
        .collect();

    if minimal_cone {
        for s in (0..n_steps).rev() {
            let st = &raw.steps[s];
            let n_piv = st.fwd_pivots.len();
            if s == n_steps - 1 {
                let u_piv = st.unit_pidx.expect("terminal step must have unit_pidx") as usize;
                step_active_pivs[s][u_piv] = true;
                step_active[s] = true;
            } else {
                let mut any_needed_basis = false;
                for (pidx, fpiv) in st.fwd_pivots.iter().enumerate() {
                    if let Some(b_id) = fpiv.produced_basis_id {
                        if active_basis[b_id] {
                            step_rref_pivs[s][pidx] = true;
                            any_needed_basis = true;
                        }
                    }
                }
                if !any_needed_basis {
                    continue;
                }
                step_active[s] = true;

                let mut order: Vec<usize> = (0..n_piv).collect();
                order.sort_unstable_by_key(|&pidx| st.fwd_pivots[pidx].lead_fc);
                for &pidx in &order {
                    if step_rref_pivs[s][pidx] {
                        for &child in &st.fwd_pivots[pidx].rref_children {
                            step_rref_pivs[s][child as usize] = true;
                        }
                    }
                }
                for pidx in 0..n_piv {
                    if step_rref_pivs[s][pidx] {
                        step_active_pivs[s][pidx] = true;
                    }
                }
            }

            for pidx in (0..n_piv).rev() {
                if step_active_pivs[s][pidx] {
                    let pr_idx = st.fwd_pivots[pidx].pair_row_idx;
                    step_active_pairs[s][pr_idx] = true;
                    for &dep_piv in &st.pair_rows[pr_idx].triggered_fwd_pivots {
                        step_active_pivs[s][dep_piv as usize] = true;
                    }
                }
            }

            for (pr_idx, pr) in st.pair_rows.iter().enumerate() {
                if step_active_pairs[s][pr_idx] {
                    active_basis[pr.b_idx] = true;
                    for &r_idx in &pr.triggered_reducers {
                        step_active_reds[s][r_idx as usize] = true;
                    }
                }
            }
            for (r_idx, red) in st.reducers.iter().enumerate() {
                if step_active_reds[s][r_idx] {
                    active_basis[red.b_idx] = true;
                }
            }
        }
    } else {
        for s in 0..n_steps {
            let st = &raw.steps[s];
            step_active[s] = true;
            step_active_reds[s].fill(true);
            if s == n_steps - 1 {
                let u_piv = st.unit_pidx.unwrap() as usize;
                let max_pr = st.fwd_pivots[u_piv].pair_row_idx;
                for pr_idx in 0..=max_pr {
                    step_active_pairs[s][pr_idx] = true;
                    if let Some(pidx) = st.pair_rows[pr_idx].produced_piv {
                        if (pidx as usize) <= u_piv {
                            step_active_pivs[s][pidx as usize] = true;
                        }
                    }
                }
            } else {
                step_active_pairs[s].fill(true);
                step_active_pivs[s].fill(true);
                let mut order: Vec<usize> = (0..st.fwd_pivots.len()).collect();
                order.sort_unstable_by_key(|&pidx| st.fwd_pivots[pidx].lead_fc);
                for (pidx, fpiv) in st.fwd_pivots.iter().enumerate() {
                    if fpiv.produced_basis_id.is_some() {
                        step_rref_pivs[s][pidx] = true;
                    }
                }
                for &pidx in &order {
                    if step_rref_pivs[s][pidx] {
                        for &child in &st.fwd_pivots[pidx].rref_children {
                            step_rref_pivs[s][child as usize] = true;
                        }
                    }
                }
            }
        }
    }

    let mut compiled_basis_of_raw = vec![CONE_NONE; n_total_basis];
    let mut basis_offsets: Vec<(u32, u32)> = Vec::new();
    let mut total_basis_val_slots = 0usize;
    for (b_id, &is_act) in active_basis.iter().enumerate() {
        if is_act {
            let cb = basis_offsets.len() as u32;
            compiled_basis_of_raw[b_id] = cb;
            let len = raw.basis_lens[b_id];
            basis_offsets.push((total_basis_val_slots as u32, len as u32));
            total_basis_val_slots += len;
        }
    }

    let mut compiled_init_gens = Vec::new();
    for ig in &raw.init_gens {
        let cb = compiled_basis_of_raw[ig.basis_id];
        if cb == CONE_NONE {
            continue;
        }
        let (val_offset, len) = basis_offsets[cb as usize];
        let lead_eval = if ig.lead_is_const_one {
            None
        } else {
            Some(ig.lead_param.clone())
        };
        let tail_evals: Vec<ParamEvalKind<F::Elem>> = ig
            .tail_params
            .iter()
            .map(|pp| match pp.as_const(&raw.fld) {
                Some(c) => ParamEvalKind::Const(c),
                None => ParamEvalKind::Dynamic(pp.clone()),
            })
            .collect();
        compiled_init_gens.push(CompiledInitGen {
            compiled_basis_id: cb,
            val_offset,
            len,
            lead_eval,
            tail_evals,
        });
    }

    let mut compiled_steps = Vec::new();
    let mut active_pair_rows_total = 0usize;
    let mut active_red_rows_total = 0usize;
    let mut max_step_cols_active = 0usize;
    let mut max_step_free = 0usize;
    let mut max_step_pivots = 0usize;

    for s in 0..n_steps {
        if !step_active[s] {
            continue;
        }
        let st = &raw.steps[s];
        let mut col_touched = vec![false; st.n_cols];
        for (pr_idx, pr) in st.pair_rows.iter().enumerate() {
            if step_active_pairs[s][pr_idx] {
                for &c in &pr.cols {
                    col_touched[c as usize] = true;
                }
            }
        }
        for (r_idx, red) in st.reducers.iter().enumerate() {
            if step_active_reds[s][r_idx] {
                for &c in &red.cols {
                    col_touched[c as usize] = true;
                }
            }
        }
        for (pidx, fpiv) in st.fwd_pivots.iter().enumerate() {
            if step_active_pivs[s][pidx] {
                col_touched[st.orig_col_of_free[fpiv.lead_fc as usize] as usize] = true;
                if let Some(b_id) = fpiv.produced_basis_id {
                    if active_basis[b_id] {
                        for &fc in &fpiv.produced_basis_fcs {
                            col_touched[st.orig_col_of_free[fc as usize] as usize] = true;
                        }
                    }
                }
            }
        }
        if s == n_steps - 1 {
            let u_piv = st.unit_pidx.unwrap() as usize;
            let u_fc = st.fwd_pivots[u_piv].lead_fc as usize;
            col_touched[st.orig_col_of_free[u_fc] as usize] = true;
        }

        let mut new_col_of_orig = vec![CONE_NONE; st.n_cols];
        let mut active_orig_cols = Vec::new();
        for (orig_c, &touched) in col_touched.iter().enumerate() {
            if touched {
                new_col_of_orig[orig_c] = active_orig_cols.len() as u32;
                active_orig_cols.push(orig_c as u32);
            }
        }
        let new_n_cols = active_orig_cols.len();

        let mut new_red_of_orig = vec![CONE_NONE; st.reducers.len()];
        let mut compiled_reducers = Vec::new();
        let mut red_tail_cols = Vec::new();
        for (r_idx, red) in st.reducers.iter().enumerate() {
            if step_active_reds[s][r_idx] {
                let nr = compiled_reducers.len() as u32;
                new_red_of_orig[r_idx] = nr;
                let cb = compiled_basis_of_raw[red.b_idx];
                let t_start = red_tail_cols.len() as u32;
                for &oc in &red.cols[1..] {
                    red_tail_cols.push(new_col_of_orig[oc as usize]);
                }
                let t_len = (red.cols.len() - 1) as u32;
                compiled_reducers.push((cb, t_start, t_len));
            }
        }

        let mut col_dispatch = vec![0u32; new_n_cols];
        let mut new_fc_of_orig_fc = vec![CONE_NONE; st.n_free];
        let mut new_n_free = 0usize;
        for (new_c, &orig_c_u32) in active_orig_cols.iter().enumerate() {
            let orig_c = orig_c_u32 as usize;
            let orig_r = st.red_at_col[orig_c];
            if orig_r == CONE_NONE {
                let orig_fc = st.free_idx_of_col[orig_c] as usize;
                let nfc = new_n_free as u32;
                new_n_free += 1;
                new_fc_of_orig_fc[orig_fc] = nfc;
                col_dispatch[new_c] = TAG_FREE_BIT | nfc;
            } else {
                let nr = new_red_of_orig[orig_r as usize];
                col_dispatch[new_c] = if nr != CONE_NONE { nr } else { TAG_GUARD_ZERO };
            }
        }

        let mut new_piv_of_orig = vec![CONE_NONE; st.fwd_pivots.len()];
        let mut n_active_pivots = 0usize;
        for pidx in 0..st.fwd_pivots.len() {
            if step_active_pivs[s][pidx] {
                new_piv_of_orig[pidx] = n_active_pivots as u32;
                n_active_pivots += 1;
            }
        }

        let mut compiled_pairs = Vec::new();
        let mut pair_cols = Vec::new();
        for (pr_idx, pr) in st.pair_rows.iter().enumerate() {
            if !step_active_pairs[s][pr_idx] {
                continue;
            }
            let cb = compiled_basis_of_raw[pr.b_idx];
            let c_start = pair_cols.len() as u32;
            for &oc in &pr.cols {
                pair_cols.push(new_col_of_orig[oc as usize]);
            }
            let c_len = pr.cols.len() as u32;

            let (expected_lead_fc, produced_piv_id, is_terminal_unit) =
                if let Some(orig_piv_u32) = pr.produced_piv {
                    let orig_piv = orig_piv_u32 as usize;
                    let npiv = new_piv_of_orig[orig_piv];
                    let fpiv = &st.fwd_pivots[orig_piv];
                    let nfc = new_fc_of_orig_fc[fpiv.lead_fc as usize];
                    let is_term = s == n_steps - 1 && st.unit_pidx == Some(orig_piv_u32);
                    (nfc, npiv, is_term)
                } else {
                    (CONE_NONE, CONE_NONE, false)
                };

            compiled_pairs.push(CompiledPairOp {
                compiled_basis_id: cb,
                col_start: c_start,
                col_len: c_len,
                expected_lead_fc,
                produced_piv_id,
                is_terminal_unit,
            });
            if is_terminal_unit {
                break;
            }
        }

        let mut rref_list: Vec<(u32, u32)> = Vec::new();
        for (pidx, fpiv) in st.fwd_pivots.iter().enumerate() {
            if step_rref_pivs[s][pidx] {
                rref_list.push((
                    new_fc_of_orig_fc[fpiv.lead_fc as usize],
                    new_piv_of_orig[pidx],
                ));
            }
        }
        rref_list.sort_unstable_by(|a, b| b.0.cmp(&a.0));
        let rref_schedule: Vec<u32> = rref_list.into_iter().map(|(_, npiv)| npiv).collect();

        let mut basis_extracts = Vec::new();
        for (pidx, fpiv) in st.fwd_pivots.iter().enumerate() {
            if let Some(b_id) = fpiv.produced_basis_id {
                let cb = compiled_basis_of_raw[b_id];
                if cb != CONE_NONE {
                    let npiv = new_piv_of_orig[pidx];
                    let (val_offset, len) = basis_offsets[cb as usize];
                    let mut fc_to_slot = Vec::with_capacity(fpiv.produced_basis_fcs.len() - 1);
                    for (slot_idx, &orig_fc) in fpiv.produced_basis_fcs.iter().enumerate().skip(1) {
                        fc_to_slot.push((new_fc_of_orig_fc[orig_fc as usize], slot_idx as u32));
                    }
                    basis_extracts.push(CompiledBasisExtract {
                        piv_id: npiv,
                        compiled_basis_id: cb,
                        val_offset,
                        len,
                        fc_to_slot,
                    });
                }
            }
        }

        active_pair_rows_total += compiled_pairs.len();
        active_red_rows_total += compiled_reducers.len();
        max_step_cols_active = max_step_cols_active.max(new_n_cols);
        max_step_free = max_step_free.max(new_n_free);
        max_step_pivots = max_step_pivots.max(n_active_pivots);

        compiled_steps.push(CompiledStep {
            w_deg: st.w_deg,
            u_deg: st.u_deg,
            n_cols: new_n_cols,
            n_free: new_n_free,
            col_dispatch,
            reducers: compiled_reducers,
            red_tail_cols,
            pairs: compiled_pairs,
            pair_cols,
            n_active_pivots,
            rref_schedule,
            basis_extracts,
        });
    }

    let active_cone_rows = active_pair_rows_total + active_red_rows_total;
    let cone_row_prune_pct = if raw.total_macaulay_rows > 0 {
        ((1.0 - (active_cone_rows as f64) / (raw.total_macaulay_rows as f64)) * 10_000.0).round()
            / 100.0
    } else {
        0.0
    };

    let stats = ConeCompileStats {
        is_minimal_cone: minimal_cone,
        refutation_w_deg: raw.refutation_w_deg,
        refutation_u_deg: raw.refutation_u_deg,
        total_steps: n_steps,
        active_steps: compiled_steps.len(),
        total_macaulay_rows: raw.total_macaulay_rows,
        active_cone_rows,
        cone_row_prune_pct,
        pruned_syzygy_rows: if minimal_cone {
            raw.total_syzygy_rows
        } else {
            0
        },
        learn_field_ops: raw.learn_field_ops,
        learn_ms: raw.learn_ms,
    };

    MinimalConeSLP {
        fld: raw.fld,
        alpha_inv: raw.alpha_inv,
        beta: raw.beta,
        max_z_deg: raw.max_z_deg,
        total_basis_val_slots,
        basis_offsets,
        init_gens: compiled_init_gens,
        steps: compiled_steps,
        max_step_cols: max_step_cols_active,
        max_step_free,
        max_step_pivots,
        stats,
    }
}

pub fn compile_minimal_refutation_cone<F: ConeField>(raw: &RawF4Trace<F>) -> MinimalConeSLP<F> {
    compile_slp_from_raw(raw, true)
}

pub fn compile_full_trace_slp<F: ConeField>(raw: &RawF4Trace<F>) -> MinimalConeSLP<F> {
    compile_slp_from_raw(raw, false)
}

/// Evaluates [`MinimalConeSLP`] at target `(x_r, y_r)` with runtime guards on pruned reducers
/// (`TAG_GUARD_ZERO`), left free columns, pivot denominators, and RREF staircase slots (`0` false negatives).
pub fn replay_compiled_slp<F: ConeField>(
    slp: &MinimalConeSLP<F>,
    ws: &mut ConeReplayWorkspace<F>,
    x_r: F::Elem,
    y_r: F::Elem,
) -> (ReplayVerdict<F::Elem>, ReplayCost) {
    let fld = &slp.fld;
    let mut cost = ReplayCost::default();

    cost.input_eval_ops += 1;
    let zr = fld.mul(fld.sub(x_r, slp.beta), slp.alpha_inv);
    ws.z_pows[0] = fld.one();
    for d in 1..=slp.max_z_deg {
        cost.input_eval_ops += 1;
        ws.z_pows[d] = fld.mul(ws.z_pows[d - 1], zr);
    }

    for ig in &slp.init_gens {
        let base = ig.val_offset as usize;
        let inv_lead = if let Some(ref lpp) = ig.lead_eval {
            let lv = lpp.eval_with_zpows(&ws.z_pows, y_r, fld, &mut cost.input_eval_ops);
            if fld.is_zero(lv) {
                return (
                    ReplayVerdict::NeedsFallback(FallbackReason::ZeroInitLead),
                    cost,
                );
            }
            if fld.is_one(lv) {
                None
            } else {
                cost.inv_count += 1;
                Some(fld.inv(lv))
            }
        } else {
            None
        };

        ws.basis_vals[base] = fld.one();
        for (i, kind) in ig.tail_evals.iter().enumerate() {
            let mut tv = match kind {
                ParamEvalKind::Const(c) => *c,
                ParamEvalKind::Dynamic(pp) => {
                    pp.eval_with_zpows(&ws.z_pows, y_r, fld, &mut cost.input_eval_ops)
                }
            };
            if let Some(inv) = inv_lead {
                if !fld.is_zero(tv) {
                    cost.elim_muladds += 1;
                    tv = fld.mul(tv, inv);
                }
            }
            ws.basis_vals[base + 1 + i] = tv;
        }
    }

    for st in &slp.steps {
        ws.pivot_at_free[..st.n_free].fill(CONE_NONE);
        ws.piv_entries.clear();

        for p_op in &st.pairs {
            let (b_off, b_len) = slp.basis_offsets[p_op.compiled_basis_id as usize];
            let r_cols = &st.pair_cols
                [(p_op.col_start as usize)..(p_op.col_start as usize + p_op.col_len as usize)];
            let r_coeffs = &ws.basis_vals[(b_off as usize)..(b_off as usize + b_len as usize)];

            ws.col_acc.prepare(st.n_cols, fld);
            ws.free_acc.prepare(st.n_free, fld);
            for (&c, &v) in r_cols.iter().zip(r_coeffs) {
                ws.col_acc.set_nonzero(c as usize, v, fld);
            }

            let mut cur_idx1 = (r_cols[0] as usize) >> 12;
            while let Some((c, f)) = ws.col_acc.next_and_clear(&mut cur_idx1, fld) {
                if fld.is_zero(f) {
                    continue;
                }
                let tag = st.col_dispatch[c];
                if (tag & TAG_FREE_BIT) != 0 {
                    ws.free_acc
                        .set_nonzero((tag & !TAG_FREE_BIT) as usize, f, fld);
                } else if tag == TAG_GUARD_ZERO {
                    ws.col_acc.clear_all(fld);
                    ws.free_acc.clear_all(fld);
                    return (
                        ReplayVerdict::NeedsFallback(FallbackReason::PrunedReducerNonzero),
                        cost,
                    );
                } else {
                    let (rb_cb, t_start, t_len) = st.reducers[tag as usize];
                    let (rb_off, _) = slp.basis_offsets[rb_cb as usize];
                    let red_cols =
                        &st.red_tail_cols[(t_start as usize)..(t_start as usize + t_len as usize)];
                    let red_coeffs = &ws.basis_vals
                        [(rb_off as usize + 1)..(rb_off as usize + 1 + t_len as usize)];
                    ws.col_acc
                        .add_mul_zip(fld.neg(f), red_cols, red_coeffs, fld);
                    cost.elim_muladds += t_len as u64;
                }
            }

            if p_op.expected_lead_fc == CONE_NONE {
                let mut f_idx1 = 0usize;
                while let Some((fc, f)) = ws.free_acc.next_and_clear(&mut f_idx1, fld) {
                    if fld.is_zero(f) {
                        continue;
                    }
                    let pidx = ws.pivot_at_free[fc];
                    if pidx != CONE_NONE {
                        let (ps, pe) = ws.piv_ranges[pidx as usize];
                        let piv_tail = &ws.piv_entries[(ps as usize + 1)..(pe as usize)];
                        ws.free_acc.add_mul_slice(fld.neg(f), piv_tail, fld);
                        cost.elim_muladds += piv_tail.len() as u64;
                    } else {
                        ws.free_acc.clear_all(fld);
                        return (
                            ReplayVerdict::NeedsFallback(FallbackReason::SyzygyRowNonzero),
                            cost,
                        );
                    }
                }
                continue;
            }

            let exp_fc = p_op.expected_lead_fc as usize;
            let mut f_idx1 = 0usize;
            let mut lead_val_opt: Option<F::Elem> = None;
            while let Some((fc, f)) = ws.free_acc.next_and_clear(&mut f_idx1, fld) {
                if fld.is_zero(f) {
                    continue;
                }
                if fc < exp_fc {
                    let pidx = ws.pivot_at_free[fc];
                    if pidx == CONE_NONE {
                        ws.free_acc.clear_all(fld);
                        return (
                            ReplayVerdict::NeedsFallback(FallbackReason::UnexpectedLeftNonzero),
                            cost,
                        );
                    }
                    let (ps, pe) = ws.piv_ranges[pidx as usize];
                    let piv_tail = &ws.piv_entries[(ps as usize + 1)..(pe as usize)];
                    ws.free_acc.add_mul_slice(fld.neg(f), piv_tail, fld);
                    cost.elim_muladds += piv_tail.len() as u64;
                } else if fc == exp_fc {
                    lead_val_opt = Some(f);
                    break;
                } else {
                    ws.free_acc.clear_all(fld);
                    return (
                        ReplayVerdict::NeedsFallback(FallbackReason::ZeroPivot),
                        cost,
                    );
                }
            }

            let Some(lead_val) = lead_val_opt else {
                return (
                    ReplayVerdict::NeedsFallback(FallbackReason::ZeroPivot),
                    cost,
                );
            };

            if p_op.is_terminal_unit {
                while let Some((_, f_after)) = ws.free_acc.next_and_clear(&mut f_idx1, fld) {
                    if !fld.is_zero(f_after) {
                        ws.free_acc.clear_all(fld);
                        return (
                            ReplayVerdict::NeedsFallback(FallbackReason::TrailingNonzeroAfterUnit),
                            cost,
                        );
                    }
                }
                return (ReplayVerdict::CertifiedUnsat { unit_val: lead_val }, cost);
            }

            let ps = ws.piv_entries.len() as u32;
            ws.piv_entries.push((exp_fc as u32, fld.one()));
            if fld.is_one(lead_val) {
                while let Some((fc_t, f_t)) = ws.free_acc.next_and_clear(&mut f_idx1, fld) {
                    if !fld.is_zero(f_t) {
                        ws.piv_entries.push((fc_t as u32, f_t));
                    }
                }
            } else {
                cost.inv_count += 1;
                let inv = fld.inv(lead_val);
                while let Some((fc_t, f_t)) = ws.free_acc.next_and_clear(&mut f_idx1, fld) {
                    if !fld.is_zero(f_t) {
                        cost.elim_muladds += 1;
                        ws.piv_entries.push((fc_t as u32, fld.mul(f_t, inv)));
                    }
                }
            }
            let pe = ws.piv_entries.len() as u32;
            let pidx = p_op.produced_piv_id as usize;
            ws.piv_ranges[pidx] = (ps, pe);
            ws.pivot_at_free[exp_fc] = p_op.produced_piv_id;
        }

        if !st.basis_extracts.is_empty() {
            ws.rref_done[..st.n_active_pivots].fill(false);
            for &root_pidx_u32 in &st.rref_schedule {
                let root_pidx = root_pidx_u32 as usize;
                if ws.rref_done[root_pidx] {
                    continue;
                }
                ws.rref_stack.clear();
                ws.rref_stack.push(root_pidx);
                while let Some(&pidx) = ws.rref_stack.last() {
                    if ws.rref_done[pidx] {
                        ws.rref_stack.pop();
                        continue;
                    }
                    let (ps, pe) = ws.piv_ranges[pidx];
                    let mut pushed_child = false;
                    for i in (ps as usize + 1)..(pe as usize) {
                        let fc = ws.piv_entries[i].0 as usize;
                        let p2 = ws.pivot_at_free[fc];
                        if p2 != CONE_NONE && !ws.rref_done[p2 as usize] {
                            ws.rref_stack.push(p2 as usize);
                            pushed_child = true;
                        }
                    }
                    if pushed_child {
                        continue;
                    }
                    let lead_fc = ws.piv_entries[ps as usize].0;
                    ws.rref_acc.prepare(st.n_free, fld);
                    for i in (ps as usize + 1)..(pe as usize) {
                        let (fc, v) = ws.piv_entries[i];
                        let p2 = ws.pivot_at_free[fc as usize];
                        if p2 == CONE_NONE {
                            ws.rref_acc.add_single(fc as usize, v, fld);
                        } else {
                            let r2_tail = &ws.rref_rows[p2 as usize][1..];
                            ws.rref_acc.add_mul_slice(fld.neg(v), r2_tail, fld);
                            cost.elim_muladds += r2_tail.len() as u64;
                        }
                    }
                    let out = &mut ws.rref_rows[pidx];
                    out.clear();
                    out.push((lead_fc, fld.one()));
                    let mut idx1 = ((lead_fc as usize) + 1) >> 12;
                    while let Some((fc, f)) = ws.rref_acc.next_and_clear(&mut idx1, fld) {
                        if !fld.is_zero(f) {
                            out.push((fc as u32, f));
                        }
                    }
                    ws.rref_done[pidx] = true;
                    ws.rref_stack.pop();
                }
            }

            for ext in &st.basis_extracts {
                let base = ext.val_offset as usize;
                let len = ext.len as usize;
                ws.basis_vals[base..(base + len)].fill(fld.zero());
                ws.basis_vals[base] = fld.one();
                for &(nfc, slot) in &ext.fc_to_slot {
                    ws.fc_slot_lookup[nfc as usize] = slot;
                }
                let rrow = &ws.rref_rows[ext.piv_id as usize];
                let mut unexpected = false;
                for &(fc, val) in &rrow[1..] {
                    let slot = ws.fc_slot_lookup[fc as usize];
                    if slot == CONE_NONE {
                        unexpected = true;
                        break;
                    }
                    ws.basis_vals[base + (slot as usize)] = val;
                }
                for &(nfc, _) in &ext.fc_to_slot {
                    ws.fc_slot_lookup[nfc as usize] = CONE_NONE;
                }
                if unexpected {
                    return (
                        ReplayVerdict::NeedsFallback(FallbackReason::UnexpectedRrefSupport),
                        cost,
                    );
                }
            }
        }
    }

    (
        ReplayVerdict::NeedsFallback(FallbackReason::ZeroPivot),
        cost,
    )
}

// ── Degree-(D-1) Early-Abort Degree-CDF Auditor (`Contrarian Note E.4`) ──

/// Empirical degree-CDF report auditing whether stopping F4 at degree `<= D_max - 1` can refute UNSAT targets.
#[derive(Clone, Debug)]
pub struct EarlyAbortAuditReport {
    pub formulation: FormulationKind,
    pub m: usize,
    pub t: usize,
    pub unsat_confirmed: usize,
    pub sat_confirmed: usize,
    pub d_max_weighted: u32,
    pub d_max_unweighted: u32,
    pub unsat_wdeg_hist: BTreeMap<u32, usize>,
    pub unsat_udeg_hist: BTreeMap<u32, usize>,
    pub sat_completion_wdeg_hist: BTreeMap<u32, usize>,
    pub early_abort_frac_d_minus_1: f64,
    pub early_abort_frac_u_d_minus_1: f64,
}

/// Audits the UNSAT refutation degree CDF vs planted SAT Gröbner completion degree CDF.
pub fn audit_early_abort_degree_cdf(
    curve: &CurveFp,
    gen_g: AffinePt,
    tower: &DicksonT2Tower,
    m: usize,
    formulation: FormulationKind,
    n_unsat_target: usize,
    n_sat_target: usize,
    seed: u64,
) -> Result<EarlyAbortAuditReport, String> {
    let param = build_parametric_for_tower_fp64(curve, tower, m, formulation)?;
    let cfg = WF4Config::default();
    let (planted_pts, random_pts) = sample_planted_and_random_targets(
        curve,
        gen_g,
        tower,
        m,
        n_sat_target,
        n_unsat_target * 3 + 16,
        seed,
    );

    let mut sat_completion_wdeg_hist = BTreeMap::new();
    let mut sat_confirmed = 0usize;
    for pt in planted_pts {
        let sys = instantiate_built_system_from_param(&param, curve, tower, pt)?;
        let res = wf4_solve_gb(&sys.eqs, &sys.weights, sys.p, &cfg);
        assert!(
            !res.metrics.inconsistent && !res.metrics.timed_out && !res.metrics.capped,
            "planted SAT target unexpectedly refuted"
        );
        *sat_completion_wdeg_hist
            .entry(res.metrics.degree_reached_weighted)
            .or_insert(0) += 1;
        sat_confirmed += 1;
    }

    let mut unsat_wdeg_hist = BTreeMap::new();
    let mut unsat_udeg_hist = BTreeMap::new();
    let mut unsat_confirmed = 0usize;
    for pt in random_pts {
        if unsat_confirmed >= n_unsat_target {
            break;
        }
        let sys = instantiate_built_system_from_param(&param, curve, tower, pt)?;
        let res = wf4_solve_gb(&sys.eqs, &sys.weights, sys.p, &cfg);
        if res.metrics.inconsistent {
            let wd = res.metrics.refutation_step_w_deg.unwrap_or(0);
            let ud = res.metrics.refutation_step_u_deg.unwrap_or(0);
            *unsat_wdeg_hist.entry(wd).or_insert(0) += 1;
            *unsat_udeg_hist.entry(ud).or_insert(0) += 1;
            unsat_confirmed += 1;
        }
    }

    let d_max_weighted = unsat_wdeg_hist.keys().next_back().copied().unwrap_or(0);
    let d_max_unweighted = unsat_udeg_hist.keys().next_back().copied().unwrap_or(0);
    let below_w: usize = unsat_wdeg_hist
        .iter()
        .filter(|(&d, _)| d < d_max_weighted)
        .map(|(_, &c)| c)
        .sum();
    let below_u: usize = unsat_udeg_hist
        .iter()
        .filter(|(&d, _)| d < d_max_unweighted)
        .map(|(_, &c)| c)
        .sum();

    Ok(EarlyAbortAuditReport {
        formulation,
        m,
        t: tower.t,
        unsat_confirmed,
        sat_confirmed,
        d_max_weighted,
        d_max_unweighted,
        unsat_wdeg_hist,
        unsat_udeg_hist,
        sat_completion_wdeg_hist,
        early_abort_frac_d_minus_1: if unsat_confirmed > 0 {
            (below_w as f64) / (unsat_confirmed as f64)
        } else {
            0.0
        },
        early_abort_frac_u_d_minus_1: if unsat_confirmed > 0 {
            (below_u as f64) / (unsat_confirmed as f64)
        } else {
            0.0
        },
    })
}

// ── Paired Cold F4 vs Learn-Once Cone End-to-End Pure-IC Solver (`[x]G = Q`) ──

#[derive(Clone, Debug)]
pub struct PureIcPairedReceipt {
    pub solver_mode: &'static str,
    pub formulation: &'static str,
    pub p: u64,
    pub j_invariant: u64,
    pub order_n: u64,
    pub m: usize,
    pub t: usize,
    pub fb_canon_size: usize,
    pub fb_signed_size: usize,
    pub recovered_x: u64,
    pub verified_xg_eq_q: bool,
    pub stage0_learn_ops: u64,
    pub total_cone_rows: usize,
    pub active_cone_rows: usize,
    pub rel_queries: usize,
    pub rel_hits: usize,
    pub rel_cone_certified_unsat: usize,
    pub rel_fallbacks: usize,
    pub descent_queries: usize,
    pub descent_cone_certified_unsat: usize,
    pub descent_fallbacks: usize,
    pub wiedemann_ops: u64,
    pub total_cold_ops: u64,
    pub total_cold_ms: f64,
}

fn decompose_cold_from_sys(
    sys: &BuiltSystem,
    fb_index_by_x: &HashMap<u64, (usize, AffinePt)>,
    cfg: &WF4Config,
) -> (Option<Vec<(usize, u64)>>, u64) {
    let res = wf4_solve_gb(&sys.eqs, &sys.weights, sys.p, cfg);
    let f4_ops = sys.build_ops + res.metrics.field_ops;
    if res.metrics.inconsistent || res.metrics.timed_out || res.metrics.capped {
        return (None, f4_ops);
    }
    let gb_polys: Vec<_> = res
        .basis
        .iter()
        .map(|g| wf4poly_to_mpoly(g, sys.n_vars))
        .collect();
    let (_qd, sols) = extract_fp_solutions_from_wf4_gb(&gb_polys, &sys.weights, sys.p);
    let n = sys.curve.order_n;
    for s in &sols {
        if let Ok(pts) = sys.extract_and_verify_curve_points(s) {
            let mut row_map: HashMap<usize, u64> = HashMap::with_capacity(sys.m);
            let mut valid = true;
            for pt in pts {
                let Some(&(fb_idx, canon_pt)) = fb_index_by_x.get(&pt.x) else {
                    valid = false;
                    break;
                };
                let coeff = if pt.y == canon_pt.y {
                    1u64
                } else if pt.y == negm(canon_pt.y, sys.p) {
                    n - 1
                } else {
                    valid = false;
                    break;
                };
                let entry = row_map.entry(fb_idx).or_insert(0);
                *entry = addm(*entry, coeff, n);
            }
            if !valid {
                continue;
            }
            let mut sparse_row: Vec<(usize, u64)> =
                row_map.into_iter().filter(|&(_, v)| v != 0).collect();
            sparse_row.sort_unstable_by_key(|&(idx, _)| idx);
            if !sparse_row.is_empty() {
                return (Some(sparse_row), f4_ops);
            }
        }
    }
    (None, f4_ops)
}

struct IncrementalRankTracker {
    pivots: HashMap<usize, Vec<(usize, u64)>>,
    n: u64,
}

impl IncrementalRankTracker {
    fn new(n: u64) -> Self {
        Self {
            pivots: HashMap::new(),
            n,
        }
    }
    fn rank(&self) -> usize {
        self.pivots.len()
    }
    fn try_insert(&mut self, row: &[(usize, u64)]) -> bool {
        let n = self.n;
        let mut work: HashMap<usize, u64> = row.iter().copied().collect();
        loop {
            work.retain(|_, &mut v| !v.is_multiple_of(n));
            let Some(&lead_col) = work.keys().min() else {
                return false;
            };
            if let Some(piv) = self.pivots.get(&lead_col) {
                let f = work[&lead_col];
                for &(c, pv) in piv {
                    let cur = work.get(&c).copied().unwrap_or(0);
                    let nxt = subm(cur, mulm(f, pv, n), n);
                    if nxt == 0 {
                        work.remove(&c);
                    } else {
                        work.insert(c, nxt);
                    }
                }
            } else {
                let inv = invm(work[&lead_col], n);
                let mut norm_row: Vec<(usize, u64)> = work
                    .into_iter()
                    .map(|(c, v)| (c, mulm(v, inv, n)))
                    .collect();
                norm_row.sort_unstable_by_key(|&(c, _)| c);
                self.pivots.insert(lead_col, norm_row);
                return true;
            }
        }
    }
}

/// Runs a complete Cold Pure-IC ECDLP solve (`use_minimal_cone = false` for `Cold_F4_PureIC`,
/// `use_minimal_cone = true` for `LearnOnce_MinimalCone_PureIC` charging 100% of Stage-0 compilation).
pub fn solve_ecdlp_pure_ic_dickson_mode(
    use_minimal_cone: bool,
    curve: &CurveFp,
    gen_g: AffinePt,
    target_q: AffinePt,
    tower: &DicksonT2Tower,
    m: usize,
    formulation: FormulationKind,
    seed: u64,
) -> Result<PureIcPairedReceipt, String> {
    let t_total = Instant::now();
    curve.assert_rules();
    if gen_g.infinity
        || !curve.is_on_curve(gen_g)
        || target_q.infinity
        || !curve.is_on_curve(target_q)
    {
        return Err("G and Q must be finite on curve".into());
    }
    let n = curve.order_n;
    let b_plus = tower.factor_base_lifts(curve);
    let b_len = b_plus.len();
    let signed_fb_len = 2 * b_len;
    let gate_limit = 0.45 * (n as f64).sqrt();
    if (signed_fb_len as f64) >= gate_limit || (tower.x_set.len() as f64) >= gate_limit {
        return Err("factor-base sub-sqrt gate violated".into());
    }
    if b_len < m {
        return Err("factor-base lifts smaller than arity m".into());
    }

    let mut fb_index_by_x = HashMap::with_capacity(b_len);
    for (idx, &pt) in b_plus.iter().enumerate() {
        fb_index_by_x.insert(pt.x, (idx, pt));
    }

    let cfg = WF4Config::default();
    let param = build_parametric_for_tower_fp64(curve, tower, m, formulation)?;

    let mut cone_state: Option<(MinimalConeSLP<Fp64Field>, ConeReplayWorkspace<Fp64Field>)> = None;
    let mut stage0_learn_ops = 0u64;
    let mut total_cone_rows = 0usize;
    let mut active_cone_rows = 0usize;

    if use_minimal_cone {
        let mut s0_rng = SplitMix64::new(seed ^ 0x57A6_E000_2026);
        let mut learned = None;
        for _ in 0..64 {
            let u0 = s0_rng.range(1, n);
            let u1 = s0_rng.range(1, n);
            let p0 = curve.mul(gen_g, u0);
            let p1 = curve.mul(gen_g, u1);
            if p0.infinity
                || p1.infinity
                || p0.y == 0
                || p1.y == 0
                || p0.x == p1.x
                || fb_index_by_x.contains_key(&p0.x)
                || fb_index_by_x.contains_key(&p1.x)
            {
                continue;
            }
            match learn_raw_f4_trace_2pt_with_ops(
                &param,
                p0.x % curve.p,
                p0.y % curve.p,
                p1.x % curve.p,
                p1.y % curve.p,
                &cfg,
            ) {
                Ok(rt) => {
                    stage0_learn_ops += rt.learn_field_ops;
                    learned = Some(rt);
                    break;
                }
                Err((_, spent)) => {
                    stage0_learn_ops += spent;
                }
            }
        }
        let raw_tr = learned.ok_or("Stage-0 trace learning failed")?;
        let cone_slp = compile_minimal_refutation_cone(&raw_tr);
        let ws = ConeReplayWorkspace::for_slp(&cone_slp);
        total_cone_rows = cone_slp.stats.total_macaulay_rows;
        active_cone_rows = cone_slp.stats.active_cone_rows;
        cone_state = Some((cone_slp, ws));
    }

    let mut query_oracle = |pt: AffinePt,
                            cone_cert_cnt: &mut usize,
                            fb_cnt: &mut usize|
     -> (Option<Vec<(usize, u64)>>, u64) {
        if pt.infinity || pt.y == 0 || fb_index_by_x.contains_key(&pt.x) {
            return (None, 0);
        }
        if !use_minimal_cone {
            let Ok(sys) = instantiate_built_system_from_param(&param, curve, tower, pt) else {
                return (None, 0);
            };
            return decompose_cold_from_sys(&sys, &fb_index_by_x, &cfg);
        }

        let (ref cone_slp, ref mut ws) = *cone_state.as_mut().unwrap();
        let (verdict, rcost) = replay_compiled_slp(cone_slp, ws, pt.x % curve.p, pt.y % curve.p);
        let cone_ops = rcost.total_ops();
        match verdict {
            ReplayVerdict::CertifiedUnsat { .. } => {
                *cone_cert_cnt += 1;
                (None, cone_ops)
            }
            ReplayVerdict::NeedsFallback(_) => {
                *fb_cnt += 1;
                let Ok(sys) = instantiate_built_system_from_param(&param, curve, tower, pt) else {
                    return (None, cone_ops);
                };
                let (decomp, cold_ops) = decompose_cold_from_sys(&sys, &fb_index_by_x, &cfg);
                (decomp, cone_ops + cold_ops)
            }
        }
    };

    let mut rng = SplitMix64::new(seed ^ 0x1C50_2026_D1C5);
    let target_rels = b_len + 4;
    let mut rows: Vec<Vec<(usize, u64)>> = Vec::with_capacity(target_rels);
    let mut rhs_u: Vec<u64> = Vec::with_capacity(target_rels);
    let mut rank_tracker = IncrementalRankTracker::new(n);

    let mut rel_queries = 0usize;
    let mut rel_hits = 0usize;
    let mut rel_cone_cert = 0usize;
    let mut rel_fallbacks = 0usize;
    let mut rel_oracle_ops = 0u64;

    while rank_tracker.rank() < b_len || rows.len() < target_rels {
        if rel_queries > 250_000 {
            return Err("relation collection exceeded 250k queries".into());
        }
        let u_k = rng.range(1, n);
        let r_pt = curve.mul(gen_g, u_k);
        rel_queries += 1;
        let (decomp_opt, ops) = query_oracle(r_pt, &mut rel_cone_cert, &mut rel_fallbacks);
        rel_oracle_ops += ops;
        if let Some(s_row) = decomp_opt {
            rel_hits += 1;
            let indep = rank_tracker.try_insert(&s_row);
            if indep || rows.len() < target_rels {
                rows.push(s_row);
                rhs_u.push(u_k);
            }
        }
    }

    let (fb_logs, _krylov_iters, _restarts, wiedemann_ops) =
        sparse_wiedemann_solve_mod_n(&rows, &rhs_u, b_len, n, seed ^ 0xB1AC_CB0C)?;
    for (j, &y_j) in fb_logs.iter().enumerate() {
        if curve.mul(gen_g, y_j) != b_plus[j] {
            return Err("Wiedemann factor-base log check failed".into());
        }
    }

    let mut descent_queries = 0usize;
    let mut descent_cone_cert = 0usize;
    let mut descent_fallbacks = 0usize;
    let mut descent_oracle_ops = 0u64;

    let recovered_x = loop {
        if descent_queries > 150_000 {
            return Err("algebraic target descent exceeded 150k queries".into());
        }
        let w = rng.range(0, n);
        let blinded = curve.add(target_q, curve.mul(gen_g, w));
        descent_queries += 1;
        let (decomp_opt, ops) =
            query_oracle(blinded, &mut descent_cone_cert, &mut descent_fallbacks);
        descent_oracle_ops += ops;
        if let Some(s_row) = decomp_opt {
            let mut sum_log = 0u64;
            for &(idx, coeff) in &s_row {
                sum_log = addm(sum_log, mulm(coeff, fb_logs[idx], n), n);
            }
            break subm(sum_log, w, n);
        }
    };

    let verified_xg_eq_q = curve.mul(gen_g, recovered_x) == target_q;
    if !verified_xg_eq_q {
        return Err("end-to-end `[x]G == Q` verification failed".into());
    }

    let total_cold_ops = stage0_learn_ops + rel_oracle_ops + wiedemann_ops + descent_oracle_ops;
    Ok(PureIcPairedReceipt {
        solver_mode: if use_minimal_cone {
            "LearnOnce_MinimalCone_PureIC"
        } else {
            "Cold_F4_PureIC"
        },
        formulation: formulation.name(),
        p: curve.p,
        j_invariant: curve.j_invariant,
        order_n: n,
        m,
        t: tower.t,
        fb_canon_size: b_len,
        fb_signed_size: signed_fb_len,
        recovered_x,
        verified_xg_eq_q,
        stage0_learn_ops,
        total_cone_rows,
        active_cone_rows,
        rel_queries,
        rel_hits,
        rel_cone_certified_unsat: rel_cone_cert,
        rel_fallbacks,
        descent_queries,
        descent_cone_certified_unsat: descent_cone_cert,
        descent_fallbacks,
        wiedemann_ops,
        total_cold_ops,
        total_cold_ms: t_total.elapsed().as_secs_f64() * 1e3,
    })
}

/// Executes a paired Cold F4 vs Learn-Once Cone Pure-IC solve on the identical problem instance.
pub fn solve_paired_cold_vs_cone_pure_ic(
    curve: &CurveFp,
    gen_g: AffinePt,
    target_q: AffinePt,
    tower: &DicksonT2Tower,
    m: usize,
    formulation: FormulationKind,
    seed: u64,
) -> Result<(PureIcPairedReceipt, PureIcPairedReceipt), String> {
    let cold = solve_ecdlp_pure_ic_dickson_mode(
        false,
        curve,
        gen_g,
        target_q,
        tower,
        m,
        formulation,
        seed,
    )?;
    let cone = solve_ecdlp_pure_ic_dickson_mode(
        true,
        curve,
        gen_g,
        target_q,
        tower,
        m,
        formulation,
        seed,
    )?;
    Ok((cold, cone))
}

// ============================================================================
// Section 4: Pure-Rust Standard-Grevlex F4, Exact `FirstCriterionOnly`
// Buchberger GB Certifier, & Branch-1 PKM (`Kummer` vs `DicksonT2`) Systems
// ============================================================================

/// Maximum number of variables supported by packed `Mono32` in standard `grevlex` F4.
pub const MAX_GREVLEX_VARS: usize = 32;
const GREVLEX_WORDS: usize = 8; // 8 * 4 = 32 u16 lanes

/// Packed 32-variable exponent vector with cached total degree and variable support bitmask,
/// ordered by exact standard `grevlex` (`x_0 > x_1 > ... > x_{n-1}`).
#[repr(C, align(16))]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Mono32 {
    pub deg: u32,
    pub supp: u32,
    pub exps: [[u16; 4]; GREVLEX_WORDS],
}

impl Hash for Mono32 {
    #[inline(always)]
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write_u64(self.fast_hash());
    }
}

impl Mono32 {
    #[inline(always)]
    pub fn one() -> Self {
        Self::default()
    }

    #[inline(always)]
    pub fn word4(&self, k: usize) -> u64 {
        let [a, b, c, d] = self.exps[k];
        (a as u64) | ((b as u64) << 16) | ((c as u64) << 32) | ((d as u64) << 48)
    }

    #[inline(always)]
    pub fn word_hash_sum(&self, active_words: usize) -> u64 {
        let mut s = 0u64;
        for k in 0..active_words {
            let w = self.word4(k);
            if w != 0 {
                s = s.wrapping_add(word_hash_contrib(k, w));
            }
        }
        s
    }

    #[inline(always)]
    pub fn fast_hash(&self) -> u64 {
        finalize_mono_hash(self.word_hash_sum(GREVLEX_WORDS), self.deg, self.supp)
    }

    pub fn from_exps(exps: &[u16]) -> Self {
        assert!(
            exps.len() <= MAX_GREVLEX_VARS,
            "n_vars={} > {MAX_GREVLEX_VARS}",
            exps.len()
        );
        let mut arr = [[0u16; 4]; GREVLEX_WORDS];
        let mut deg = 0u32;
        let mut supp = 0u32;
        for (i, &e) in exps.iter().enumerate() {
            if e != 0 {
                arr[i >> 2][i & 3] = e;
                deg += e as u32;
                supp |= 1u32 << i;
            }
        }
        Self {
            deg,
            supp,
            exps: arr,
        }
    }

    pub fn var(i: usize) -> Self {
        assert!(i < MAX_GREVLEX_VARS);
        let mut arr = [[0u16; 4]; GREVLEX_WORDS];
        arr[i >> 2][i & 3] = 1;
        Self {
            deg: 1,
            supp: 1u32 << i,
            exps: arr,
        }
    }

    pub fn to_exps(&self, n_vars: usize) -> Vec<u16> {
        (0..n_vars).map(|i| self.exps[i >> 2][i & 3]).collect()
    }

    #[inline(always)]
    pub fn exp(&self, i: usize) -> u16 {
        self.exps[i >> 2][i & 3]
    }

    #[inline(always)]
    pub fn eq_active(&self, other: &Self, active_words: usize) -> bool {
        self.deg == other.deg
            && self.supp == other.supp
            && self.exps[..active_words] == other.exps[..active_words]
    }

    #[inline(always)]
    pub fn mul(self, rhs: Self, active_words: usize) -> Self {
        let deg = self.deg + rhs.deg;
        debug_assert!(deg <= u16::MAX as u32);
        let supp = self.supp | rhs.supp;
        let mut exps = [[0u16; 4]; GREVLEX_WORDS];
        for k in 0..active_words {
            exps[k] = [
                self.exps[k][0] + rhs.exps[k][0],
                self.exps[k][1] + rhs.exps[k][1],
                self.exps[k][2] + rhs.exps[k][2],
                self.exps[k][3] + rhs.exps[k][3],
            ];
        }
        Self { deg, supp, exps }
    }

    #[inline(always)]
    pub fn div_exact(self, divisor: Self, active_words: usize) -> Self {
        let mut exps = [[0u16; 4]; GREVLEX_WORDS];
        let mut supp = 0u32;
        for k in 0..active_words {
            let e0 = self.exps[k][0] - divisor.exps[k][0];
            let e1 = self.exps[k][1] - divisor.exps[k][1];
            let e2 = self.exps[k][2] - divisor.exps[k][2];
            let e3 = self.exps[k][3] - divisor.exps[k][3];
            exps[k] = [e0, e1, e2, e3];
            let base = k * 4;
            if e0 != 0 {
                supp |= 1u32 << base;
            }
            if e1 != 0 {
                supp |= 1u32 << (base + 1);
            }
            if e2 != 0 {
                supp |= 1u32 << (base + 2);
            }
            if e3 != 0 {
                supp |= 1u32 << (base + 3);
            }
        }
        Self {
            deg: self.deg - divisor.deg,
            supp,
            exps,
        }
    }

    #[inline(always)]
    pub fn divides(&self, target: &Self, active_words: usize) -> bool {
        if (self.supp & !target.supp) != 0 || self.deg > target.deg {
            return false;
        }
        for k in 0..active_words {
            let [a0, a1, a2, a3] = self.exps[k];
            let [b0, b1, b2, b3] = target.exps[k];
            if (a0 > b0) | (a1 > b1) | (a2 > b2) | (a3 > b3) {
                return false;
            }
        }
        true
    }

    #[inline(always)]
    pub fn lcm(&self, rhs: &Self, active_words: usize) -> Self {
        let mut exps = [[0u16; 4]; GREVLEX_WORDS];
        let mut deg = 0u32;
        for k in 0..active_words {
            let [a0, a1, a2, a3] = self.exps[k];
            let [b0, b1, b2, b3] = rhs.exps[k];
            let e0 = a0.max(b0);
            let e1 = a1.max(b1);
            let e2 = a2.max(b2);
            let e3 = a3.max(b3);
            exps[k] = [e0, e1, e2, e3];
            deg += (e0 as u32) + (e1 as u32) + (e2 as u32) + (e3 as u32);
        }
        Self {
            deg,
            supp: self.supp | rhs.supp,
            exps,
        }
    }

    #[inline(always)]
    pub fn lcm_equals(&self, rhs: &Self, target: &Self, active_words: usize) -> bool {
        if (self.supp | rhs.supp) != target.supp {
            return false;
        }
        for k in 0..active_words {
            let [a0, a1, a2, a3] = self.exps[k];
            let [b0, b1, b2, b3] = rhs.exps[k];
            let [t0, t1, t2, t3] = target.exps[k];
            if (a0.max(b0) != t0) | (a1.max(b1) != t1) | (a2.max(b2) != t2) | (a3.max(b3) != t3) {
                return false;
            }
        }
        true
    }

    /// Standard `grevlex` (`x_0 > x_1 > ... > x_{n-1}`): larger total degree first; ties broken by
    /// smaller exponent in the last differing variable.
    #[inline(always)]
    pub fn cmp_grevlex(&self, other: &Self, active_words: usize) -> Ordering {
        match self.deg.cmp(&other.deg) {
            Ordering::Equal => {}
            ord => return ord,
        }
        for k in (0..active_words).rev() {
            let wa = self.word4(k);
            let wb = other.word4(k);
            if wa != wb {
                return wb.cmp(&wa);
            }
        }
        Ordering::Equal
    }
}

impl PartialOrd for Mono32 {
    #[inline(always)]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Mono32 {
    #[inline(always)]
    fn cmp(&self, other: &Self) -> Ordering {
        self.cmp_grevlex(other, GREVLEX_WORDS)
    }
}

/// Monic descending-`grevlex` sparse polynomial over `F_p` (`p < 2^32`).
pub type GPoly = Vec<(Mono32, u32)>;

/// Converts [`MPoly`] into a monic descending-`grevlex` [`GPoly`].
pub fn mpoly_to_gpoly(f: &MPoly, p: u64, active_words: usize) -> GPoly {
    let fp = Barrett::new(p);
    let mut out: GPoly = f
        .terms
        .iter()
        .filter_map(|(e, &c)| {
            let v = (c % p) as u32;
            (v != 0).then(|| (Mono32::from_exps(e), v))
        })
        .collect();
    normalise_gpoly(&mut out, fp, active_words);
    out
}

/// Converts [`GPoly`] back into [`MPoly`].
pub fn gpoly_to_mpoly(f: &GPoly, n_vars: usize) -> MPoly {
    let mut out = MPoly::zero(n_vars);
    for &(m, c) in f {
        if c != 0 {
            out.terms.insert(m.to_exps(n_vars), c as u64);
        }
    }
    out
}

/// Evaluates [`GPoly`] at `vals` modulo `p`.
pub fn eval_gpoly(f: &GPoly, vals: &[u64], p: u64) -> u64 {
    let mut acc = 0u64;
    for &(m, c) in f {
        let mut t = (c as u64) % p;
        let mut s = m.supp;
        while s != 0 {
            let i = s.trailing_zeros() as usize;
            s &= s - 1;
            let e = m.exp(i);
            if e == 1 {
                t = mulm(t, vals[i], p);
            } else if e > 1 {
                t = mulm(t, powm(vals[i], e as u64, p), p);
            }
        }
        acc = addm(acc, t, p);
    }
    acc
}

/// Sorts, merges like terms modulo `p`, and normalizes leading coefficient to `1`.
pub fn normalise_gpoly(out: &mut GPoly, fp: Barrett, active_words: usize) {
    let p = fp.p as u32;
    out.retain(|(_, c)| !c.is_multiple_of(p));
    out.sort_unstable_by(|(a, _), (b, _)| b.cmp_grevlex(a, active_words));
    out.dedup_by(|later, kept| {
        if later.0.eq_active(&kept.0, active_words) {
            let s = kept.1 + (later.1 % p);
            kept.1 = if s >= p { s - p } else { s };
            true
        } else {
            false
        }
    });
    out.retain(|(_, c)| *c != 0);
    if !out.is_empty() && out[0].1 != 1 {
        let inv = fp.inv(out[0].1 as u64);
        out[0].1 = 1;
        for (_, c) in &mut out[1..] {
            *c = fp.mul(*c as u64, inv) as u32;
        }
    }
}

/// Two-level 64-bit hierarchical bitset sparse row accumulator (`O(nnz)` scatter, scan, and clear).
struct GrevlexSparseAcc {
    vals: Vec<u64>,
    l2: Vec<u64>,
    l1: Vec<u64>,
    active_l1_len: usize,
}

impl GrevlexSparseAcc {
    fn new() -> Self {
        Self {
            vals: Vec::new(),
            l2: Vec::new(),
            l1: Vec::new(),
            active_l1_len: 0,
        }
    }

    #[inline]
    fn prepare(&mut self, n_cols: usize) {
        self.clear_all();
        if self.vals.len() < n_cols {
            self.vals.resize(n_cols, 0);
        }
        let n_l2 = n_cols.div_ceil(64);
        if self.l2.len() < n_l2 {
            self.l2.resize(n_l2, 0);
        }
        let n_l1 = n_l2.div_ceil(64);
        if self.l1.len() < n_l1 {
            self.l1.resize(n_l1, 0);
        }
        self.active_l1_len = n_l1;
    }

    #[inline]
    fn clear_all(&mut self) {
        for i1 in 0..self.active_l1_len {
            let mut w1 = self.l1[i1];
            if w1 != 0 {
                self.l1[i1] = 0;
                while w1 != 0 {
                    let b1 = w1.trailing_zeros() as usize;
                    w1 &= w1 - 1;
                    let i2 = (i1 << 6) | b1;
                    let mut w2 = self.l2[i2];
                    self.l2[i2] = 0;
                    while w2 != 0 {
                        let b2 = w2.trailing_zeros() as usize;
                        w2 &= w2 - 1;
                        self.vals[(i2 << 6) | b2] = 0;
                    }
                }
            }
        }
    }

    #[inline(always)]
    fn set_nonzero(&mut self, col: usize, val: u64) {
        if val == 0 {
            return;
        }
        let cur = self.vals[col];
        if cur == 0 {
            let i2 = col >> 6;
            self.l2[i2] |= 1u64 << (col & 63);
            self.l1[i2 >> 6] |= 1u64 << (i2 & 63);
        }
        self.vals[col] = cur + val;
    }

    #[inline(always)]
    fn add_single(&mut self, col: usize, val: u64, overflow_guard: u64, fp: Barrett) {
        if val == 0 {
            return;
        }
        let mut cur = self.vals[col];
        if cur == 0 {
            let i2 = col >> 6;
            self.l2[i2] |= 1u64 << (col & 63);
            self.l1[i2 >> 6] |= 1u64 << (i2 & 63);
        } else if cur > overflow_guard {
            cur = fp.reduce(cur);
        }
        self.vals[col] = cur + val;
    }

    #[inline(always)]
    fn add_mul_zip(
        &mut self,
        factor: u64,
        cols: &[u32],
        coeffs: &[u32],
        overflow_guard: u64,
        fp: Barrett,
    ) {
        debug_assert_eq!(cols.len(), coeffs.len());
        let mut prev_i2 = usize::MAX;
        let mut acc_w2 = 0u64;
        for (&c_u32, &v_u32) in cols.iter().zip(coeffs) {
            let cc = c_u32 as usize;
            let mut cur = self.vals[cc];
            if cur == 0 {
                let i2 = cc >> 6;
                if i2 != prev_i2 {
                    if acc_w2 != 0 {
                        self.l2[prev_i2] |= acc_w2;
                        self.l1[prev_i2 >> 6] |= 1u64 << (prev_i2 & 63);
                    }
                    prev_i2 = i2;
                    acc_w2 = 0;
                }
                acc_w2 |= 1u64 << (cc & 63);
            } else if cur > overflow_guard {
                cur = fp.reduce(cur);
            }
            self.vals[cc] = cur + factor * (v_u32 as u64);
        }
        if acc_w2 != 0 {
            self.l2[prev_i2] |= acc_w2;
            self.l1[prev_i2 >> 6] |= 1u64 << (prev_i2 & 63);
        }
    }

    #[inline(always)]
    fn next_and_clear(&mut self, cur_i1: &mut usize, fp: Barrett) -> Option<(usize, u64)> {
        while *cur_i1 < self.active_l1_len {
            let w1 = self.l1[*cur_i1];
            if w1 == 0 {
                *cur_i1 += 1;
                continue;
            }
            let b1 = w1.trailing_zeros() as usize;
            let i2 = (*cur_i1 << 6) | b1;
            let w2 = self.l2[i2];
            debug_assert!(w2 != 0);
            let b2 = w2.trailing_zeros() as usize;
            let w2_new = w2 & (w2 - 1);
            self.l2[i2] = w2_new;
            if w2_new == 0 {
                self.l1[*cur_i1] = w1 & !(1u64 << b1);
            }
            let col = (i2 << 6) | b2;
            let raw = self.vals[col];
            self.vals[col] = 0;
            return Some((col, fp.reduce(raw)));
        }
        None
    }
}

struct Mono32Interner {
    gen: u32,
    mask: usize,
    gens: Vec<u32>,
    hashes: Vec<u64>,
    ids: Vec<u32>,
    len: usize,
}

impl Mono32Interner {
    fn with_capacity(cap: usize) -> Self {
        let sz = (cap * 2).next_power_of_two().max(1024);
        Self {
            gen: 1,
            mask: sz - 1,
            gens: vec![0; sz],
            hashes: vec![0; sz],
            ids: vec![0; sz],
            len: 0,
        }
    }

    fn begin_round(&mut self) {
        self.len = 0;
        self.gen = self.gen.wrapping_add(1);
        if self.gen == 0 {
            self.gens.fill(0);
            self.gen = 1;
        }
    }

    #[inline(always)]
    fn intern_with_hash(
        &mut self,
        m: &Mono32,
        h: u64,
        active_words: usize,
        monos: &mut Vec<Mono32>,
        done: &mut Vec<bool>,
        queue: &mut Vec<u32>,
    ) -> u32 {
        if (self.len + 1) * 10 >= (self.mask + 1) * 7 {
            self.grow();
        }
        let mut pos = (h as usize) & self.mask;
        loop {
            if self.gens[pos] != self.gen {
                let id = monos.len() as u32;
                monos.push(*m);
                done.push(false);
                queue.push(id);
                self.gens[pos] = self.gen;
                self.hashes[pos] = h;
                self.ids[pos] = id;
                self.len += 1;
                return id;
            }
            if self.hashes[pos] == h && monos[self.ids[pos] as usize].eq_active(m, active_words) {
                return self.ids[pos];
            }
            pos = (pos + 1) & self.mask;
        }
    }

    fn grow(&mut self) {
        let new_sz = (self.mask + 1) * 2;
        let new_mask = new_sz - 1;
        let mut new_gens = vec![0u32; new_sz];
        let mut new_hashes = vec![0u64; new_sz];
        let mut new_ids = vec![0u32; new_sz];
        for i in 0..=self.mask {
            if self.gens[i] == self.gen {
                let h = self.hashes[i];
                let mut pos = (h as usize) & new_mask;
                while new_gens[pos] == self.gen {
                    pos = (pos + 1) & new_mask;
                }
                new_gens[pos] = self.gen;
                new_hashes[pos] = h;
                new_ids[pos] = self.ids[i];
            }
        }
        self.mask = new_mask;
        self.gens = new_gens;
        self.hashes = new_hashes;
        self.ids = new_ids;
    }
}

struct CompactBasisPoly {
    len: u32,
    hdrs: Vec<(u32, u32, u32)>,
    nz: Vec<(u16, u16)>,
}

impl CompactBasisPoly {
    fn from_gpoly(f: &GPoly, active_words: usize) -> Self {
        let mut hdrs = Vec::with_capacity(f.len());
        let mut nz = Vec::with_capacity(f.len() * 2);
        for (m, _) in f {
            for k in 0..active_words {
                let [e0, e1, e2, e3] = m.exps[k];
                if (e0 | e1 | e2 | e3) == 0 {
                    continue;
                }
                let base = (k * 4) as u16;
                if e0 != 0 {
                    nz.push((base, e0));
                }
                if e1 != 0 {
                    nz.push((base + 1, e1));
                }
                if e2 != 0 {
                    nz.push((base + 2, e2));
                }
                if e3 != 0 {
                    nz.push((base + 3, e3));
                }
            }
            hdrs.push((m.deg, m.supp, nz.len() as u32));
        }
        hdrs.shrink_to_fit();
        nz.shrink_to_fit();
        Self {
            len: f.len() as u32,
            hdrs,
            nz,
        }
    }

    #[inline]
    fn len(&self) -> usize {
        self.len as usize
    }

    #[inline]
    fn free_memory(&mut self) {
        self.hdrs = Vec::new();
        self.nz = Vec::new();
    }

    fn to_gpoly(&self, coeffs: &[u32]) -> GPoly {
        assert_eq!(self.hdrs.len(), self.len as usize);
        assert_eq!(coeffs.len(), self.len as usize);
        let mut out = Vec::with_capacity(self.len as usize);
        let mut prev_end = 0usize;
        for (&(deg, supp, nz_end_u32), &c) in self.hdrs.iter().zip(coeffs) {
            let nz_end = nz_end_u32 as usize;
            let mut exps = [[0u16; 4]; GREVLEX_WORDS];
            for &(vi, e) in &self.nz[prev_end..nz_end] {
                let v = vi as usize;
                exps[v >> 2][v & 3] = e;
            }
            out.push((Mono32 { deg, supp, exps }, c));
            prev_end = nz_end;
        }
        out
    }

    #[inline(always)]
    fn push_multiplied_ids(
        &self,
        mult: Mono32,
        active_words: usize,
        interner: &mut Mono32Interner,
        monos: &mut Vec<Mono32>,
        done: &mut Vec<bool>,
        queue: &mut Vec<u32>,
        raw_col_ids: &mut Vec<u32>,
    ) {
        let mult_sum = mult.word_hash_sum(active_words);
        let mut work = mult;
        let mut prev_end = 0usize;
        for &(term_deg, term_supp, nz_end_u32) in &self.hdrs {
            let nz_end = nz_end_u32 as usize;
            let term_len = nz_end - prev_end;
            if term_len == 1 {
                let (vi, e) = self.nz[prev_end];
                let v = vi as usize;
                let k = v >> 2;
                let lane = v & 3;
                let old_w = mult.word4(k);
                work.exps[k][lane] += e;
                work.deg = mult.deg + term_deg;
                work.supp = mult.supp | term_supp;
                let new_w = work.word4(k);
                let h_sum = mult_sum
                    .wrapping_sub(word_hash_contrib(k, old_w))
                    .wrapping_add(word_hash_contrib(k, new_w));
                let h = finalize_mono_hash(h_sum, work.deg, work.supp);
                let id = interner.intern_with_hash(&work, h, active_words, monos, done, queue);
                raw_col_ids.push(id);
                work.exps[k][lane] = mult.exps[k][lane];
            } else if term_len == 0 {
                let h = finalize_mono_hash(mult_sum, mult.deg, mult.supp);
                let id = interner.intern_with_hash(&mult, h, active_words, monos, done, queue);
                raw_col_ids.push(id);
            } else {
                let mut h_sum = mult_sum;
                let mut touched: u32 = 0;
                for &(vi, e) in &self.nz[prev_end..nz_end] {
                    let v = vi as usize;
                    let k = v >> 2;
                    let bit = 1u32 << k;
                    if (touched & bit) == 0 {
                        touched |= bit;
                        let old_w = mult.word4(k);
                        if old_w != 0 {
                            h_sum = h_sum.wrapping_sub(word_hash_contrib(k, old_w));
                        }
                    }
                    work.exps[k][v & 3] += e;
                }
                work.deg = mult.deg + term_deg;
                work.supp = mult.supp | term_supp;
                let mut tm = touched;
                while tm != 0 {
                    let k = tm.trailing_zeros() as usize;
                    tm &= tm - 1;
                    h_sum = h_sum.wrapping_add(word_hash_contrib(k, work.word4(k)));
                }
                let h = finalize_mono_hash(h_sum, work.deg, work.supp);
                let id = interner.intern_with_hash(&work, h, active_words, monos, done, queue);
                raw_col_ids.push(id);
                let mut rm = touched;
                while rm != 0 {
                    let k = rm.trailing_zeros() as usize;
                    rm &= rm - 1;
                    work.exps[k] = mult.exps[k];
                }
            }
            prev_end = nz_end;
        }
    }
}

/// Configuration for standard `grevlex` F4 ([`f4_solve_grevlex`]).
#[derive(Clone, Debug)]
pub struct F4Config {
    pub max_degree: u32,
    pub max_cols_cap: usize,
    pub max_nnz_cap: usize,
    pub max_pivot_nnz_cap: usize,
    pub budget: Option<Duration>,
    pub parallel_la: bool,
}

impl Default for F4Config {
    fn default() -> Self {
        Self {
            max_degree: 64,
            max_cols_cap: 1_500_000,
            max_nnz_cap: 350_000_000,
            max_pivot_nnz_cap: 200_000_000,
            budget: Some(Duration::from_secs(180)),
            parallel_la: true,
        }
    }
}

/// Metrics emitted by standard `grevlex` F4 ([`f4_solve_grevlex`]).
#[derive(Clone, Debug, Default)]
pub struct F4GrevlexMetrics {
    pub inconsistent: bool,
    pub timed_out: bool,
    pub capped: bool,
    pub cap_reason: String,
    pub solving_degree_max: u32,
    pub last_productive_degree: u32,
    pub degree_reached: u32,
    pub productive_degrees: Vec<u32>,
    pub steps: usize,
    pub max_rows: usize,
    pub max_cols: usize,
    pub max_free_cols: usize,
    pub max_nnz: usize,
    pub max_pivot_nnz: usize,
    pub field_ops: u64,
    pub basis_size_reduced: usize,
    pub basis_size_inserted: usize,
    pub wall_ms: f64,
}

/// Reduced Gröbner basis and metrics returned by [`f4_solve_grevlex`].
#[derive(Clone, Debug)]
pub struct F4GrevlexResult {
    pub basis: Vec<GPoly>,
    pub metrics: F4GrevlexMetrics,
}

#[derive(Clone)]
struct CritPair32 {
    seq: u64,
    i: usize,
    j: usize,
    lcm: Mono32,
}

/// Exact Gebauer-Möller critical-pair update when inserting element `k` with leading monomial `h`.
fn gm_update_32(
    h: Mono32,
    lms: &[Mono32],
    pairs: &mut Vec<CritPair32>,
    pair_refcnt: &mut [u32],
    alive: &mut [bool],
    k: usize,
    active_words: usize,
    div_buckets: &mut [Vec<(usize, u32, u32)>],
) -> Vec<(usize, Mono32)> {
    let h_supp = h.supp;
    let mut write_idx = 0usize;
    for read_idx in 0..pairs.len() {
        let keep = {
            let pr = &pairs[read_idx];
            (h_supp & !pr.lcm.supp) != 0
                || h.deg > pr.lcm.deg
                || !h.divides(&pr.lcm, active_words)
                || lms[pr.i].lcm_equals(&h, &pr.lcm, active_words)
                || lms[pr.j].lcm_equals(&h, &pr.lcm, active_words)
        };
        if keep {
            if write_idx != read_idx {
                pairs[write_idx] = pairs[read_idx].clone();
            }
            write_idx += 1;
        } else {
            let pr = &pairs[read_idx];
            pair_refcnt[pr.i] -= 1;
            pair_refcnt[pr.j] -= 1;
        }
    }
    pairs.truncate(write_idx);

    let mut cand: Vec<(usize, usize, bool, Mono32)> = Vec::with_capacity(k);
    for i in 0..k {
        if !alive[i] {
            continue;
        }
        let lmi = lms[i];
        if (h_supp & !lmi.supp) == 0 && h.divides(&lmi, active_words) {
            alive[i] = false;
        }
        let cp = (h_supp & lmi.supp) == 0;
        let l = if cp {
            h.mul(lmi, active_words)
        } else {
            h.lcm(&lmi, active_words)
        };
        cand.push((cand.len(), i, cp, l));
    }

    cand.sort_unstable_by(|a, b| a.3.deg.cmp(&b.3.deg).then_with(|| a.0.cmp(&b.0)));

    let n_c = cand.len();
    let mut kept = vec![true; n_c];
    if n_c <= 64 {
        for a in 0..n_c {
            if cand[a].2 {
                continue;
            }
            let a_lcm = cand[a].3;
            let a_orig = cand[a].0;
            for b in 0..n_c {
                if cand[b].3.deg > a_lcm.deg {
                    break;
                }
                if b == a || !kept[b] || (cand[b].3.supp & !a_lcm.supp) != 0 {
                    continue;
                }
                if cand[b].3.divides(&a_lcm, active_words) {
                    if cand[b].3.eq_active(&a_lcm, active_words) && cand[b].0 < a_orig {
                        continue;
                    }
                    kept[a] = false;
                    break;
                }
            }
        }
    } else {
        for b in div_buckets.iter_mut() {
            b.clear();
        }
        let mut grp_order: Vec<(u64, usize)> = Vec::new();
        let mut grp_start = 0usize;
        while grp_start < n_c {
            let g_deg = cand[grp_start].3.deg;
            let mut grp_end = grp_start + 1;
            while grp_end < n_c && cand[grp_end].3.deg == g_deg {
                grp_end += 1;
            }
            let grp_len = grp_end - grp_start;
            if grp_len <= 8 {
                for a in grp_start..grp_end {
                    if cand[a].2 {
                        continue;
                    }
                    let has_later_dup =
                        ((a + 1)..grp_end).any(|b| cand[b].3.eq_active(&cand[a].3, active_words));
                    if has_later_dup {
                        kept[a] = false;
                        continue;
                    }
                    let a_supp = cand[a].3.supp;
                    let mut rem = a_supp;
                    'outer8: while rem != 0 {
                        let v = rem.trailing_zeros() as usize;
                        rem &= rem - 1;
                        for &(b, b_supp, b_deg) in &div_buckets[v] {
                            if (b_supp & !a_supp) == 0
                                && b_deg < g_deg
                                && cand[b].3.divides(&cand[a].3, active_words)
                            {
                                kept[a] = false;
                                break 'outer8;
                            }
                        }
                    }
                }
                for a in grp_start..grp_end {
                    if kept[a]
                        && !((a + 1)..grp_end)
                            .any(|b| kept[b] && cand[b].3.eq_active(&cand[a].3, active_words))
                    {
                        let a_supp = cand[a].3.supp;
                        debug_assert!(a_supp != 0);
                        let anchor = 31 - (a_supp.leading_zeros() as usize);
                        div_buckets[anchor].push((a, a_supp, g_deg));
                    }
                }
            } else {
                grp_order.clear();
                grp_order.reserve(grp_len);
                for (idx, item) in cand.iter().enumerate().take(grp_end).skip(grp_start) {
                    let h_val =
                        finalize_mono_hash(item.3.word_hash_sum(active_words), g_deg, item.3.supp);
                    grp_order.push((h_val, idx));
                }
                grp_order.sort_unstable_by(|x, y| {
                    x.0.cmp(&y.0)
                        .then_with(|| {
                            cand[x.1].3.exps[..active_words].cmp(&cand[y.1].3.exps[..active_words])
                        })
                        .then_with(|| x.1.cmp(&y.1))
                });
                let mut r0 = 0usize;
                while r0 < grp_len {
                    let base_idx = grp_order[r0].1;
                    let mut r1 = r0 + 1;
                    while r1 < grp_len
                        && grp_order[r1].0 == grp_order[r0].0
                        && cand[grp_order[r1].1]
                            .3
                            .eq_active(&cand[base_idx].3, active_words)
                    {
                        r1 += 1;
                    }
                    for item in grp_order.iter().take(r1 - 1).skip(r0) {
                        let idx = item.1;
                        if !cand[idx].2 {
                            kept[idx] = false;
                        }
                    }
                    let rep = grp_order[r1 - 1].1;
                    let rep_supp = cand[rep].3.supp;
                    if !cand[rep].2 {
                        let mut rem = rep_supp;
                        'outer_g: while rem != 0 {
                            let v = rem.trailing_zeros() as usize;
                            rem &= rem - 1;
                            for &(b, b_supp, b_deg) in &div_buckets[v] {
                                if (b_supp & !rep_supp) == 0
                                    && b_deg < g_deg
                                    && cand[b].3.divides(&cand[rep].3, active_words)
                                {
                                    kept[rep] = false;
                                    break 'outer_g;
                                }
                            }
                        }
                    }
                    let any_kept = kept[rep]
                        || grp_order
                            .iter()
                            .take(r1 - 1)
                            .skip(r0)
                            .any(|item| kept[item.1]);
                    if any_kept {
                        let anchor = 31 - (rep_supp.leading_zeros() as usize);
                        div_buckets[anchor].push((rep, rep_supp, g_deg));
                    }
                    r0 = r1;
                }
            }
            grp_start = grp_end;
        }
    }

    cand.into_iter()
        .zip(kept)
        .filter_map(|((_, i, cp, l), keep)| (!cp && keep).then_some((i, l)))
        .collect()
}

/// Hybrid Schur-complement pivot storage: uses contiguous SIMD-friendly dense `u32` tails for
/// high-density pivots when `n_free <= 16_384` and branchless SoA `(cols, vals)` for sparse pivots.
struct HybridSchurPivots {
    pivot_at_free: Vec<u32>,
    lead_fcs: Vec<u32>,
    /// Sparse tail storage (`SoA`) for ALL pivots (also used by sparse fallback & RREF).
    sp_ranges: Vec<(u32, u32)>,
    sp_cols: Vec<u32>,
    sp_vals: Vec<u32>,
    /// Optional contiguous dense tail `dense_pool[d_start..d_end]` covering `(lead_fc + 1)..=max_fc`.
    dense_meta: Vec<Option<(u32, u32, u32)>>, // (d_start, d_end, tail_nnz_for_op_count)
    dense_pool: Vec<u32>,
}

impl HybridSchurPivots {
    fn new() -> Self {
        Self {
            pivot_at_free: Vec::new(),
            lead_fcs: Vec::new(),
            sp_ranges: Vec::new(),
            sp_cols: Vec::new(),
            sp_vals: Vec::new(),
            dense_meta: Vec::new(),
            dense_pool: Vec::new(),
        }
    }

    fn reset(&mut self, n_free: usize, none_val: u32) {
        self.pivot_at_free.clear();
        self.pivot_at_free.resize(n_free, none_val);
        self.lead_fcs.clear();
        self.sp_ranges.clear();
        self.sp_cols.clear();
        self.sp_vals.clear();
        self.dense_meta.clear();
        self.dense_pool.clear();
    }

    #[inline]
    fn len(&self) -> usize {
        self.lead_fcs.len()
    }

    #[inline]
    fn total_nnz(&self) -> usize {
        self.lead_fcs.len() + self.sp_cols.len()
    }

    fn push_monic_row(
        &mut self,
        lead_fc: u32,
        tail_cols: &[u32],
        tail_vals: &[u32],
        allow_dense: bool,
    ) {
        debug_assert_eq!(tail_cols.len(), tail_vals.len());
        let pidx = self.lead_fcs.len() as u32;
        self.lead_fcs.push(lead_fc);
        let ps = self.sp_cols.len() as u32;
        self.sp_cols.extend_from_slice(tail_cols);
        self.sp_vals.extend_from_slice(tail_vals);
        let pe = self.sp_cols.len() as u32;
        self.sp_ranges.push((ps, pe));

        if allow_dense && !tail_cols.is_empty() {
            let max_fc = *tail_cols.last().unwrap();
            let span = (max_fc - lead_fc) as usize;
            if tail_cols.len() * 16 >= span && span >= 32 {
                let d_start = self.dense_pool.len() as u32;
                self.dense_pool.resize(d_start as usize + span, 0);
                let base = (lead_fc + 1) as usize;
                let slice = &mut self.dense_pool[(d_start as usize)..(d_start as usize + span)];
                for (&c, &v) in tail_cols.iter().zip(tail_vals) {
                    slice[(c as usize) - base] = v;
                }
                let d_end = self.dense_pool.len() as u32;
                self.dense_meta
                    .push(Some((d_start, d_end, tail_cols.len() as u32)));
            } else {
                self.dense_meta.push(None);
            }
        } else {
            self.dense_meta.push(None);
        }
        self.pivot_at_free[lead_fc as usize] = pidx;
    }

    #[inline(always)]
    fn eliminate_into_dense(
        &self,
        pidx: usize,
        fc: usize,
        neg_f: u64,
        dense_row: &mut [u64],
    ) -> u64 {
        if let Some((ds, de, nnz)) = self.dense_meta[pidx] {
            let dpiv = &self.dense_pool[(ds as usize)..(de as usize)];
            let dst_slice = &mut dense_row[(fc + 1)..(fc + 1 + dpiv.len())];
            for (dst, &v) in dst_slice.iter_mut().zip(dpiv) {
                *dst += neg_f * (v as u64);
            }
            nnz as u64
        } else {
            let (ps, pe) = self.sp_ranges[pidx];
            let cols = &self.sp_cols[(ps as usize)..(pe as usize)];
            let vals = &self.sp_vals[(ps as usize)..(pe as usize)];
            for (&cc, &v) in cols.iter().zip(vals) {
                dense_row[cc as usize] += neg_f * (v as u64);
            }
            cols.len() as u64
        }
    }
}

/// Computes the exact reduced Gröbner basis of `eqs` over `F_p` under standard `grevlex`
/// (`x_0 > x_1 > ... > x_{n-1}`), recording the exact `solving_degree_max`.
pub fn f4_solve_grevlex(eqs: &[MPoly], n_vars: usize, p: u64, cfg: &F4Config) -> F4GrevlexResult {
    assert!(
        n_vars <= MAX_GREVLEX_VARS,
        "n_vars={n_vars} > {MAX_GREVLEX_VARS}"
    );
    let active_words = n_vars.div_ceil(4).max(1);
    let polys: Vec<GPoly> = eqs
        .iter()
        .map(|f| mpoly_to_gpoly(f, p, active_words))
        .filter(|f| !f.is_empty())
        .collect();
    f4_grevlex_core(&polys, n_vars, p, cfg)
}

/// Core standard `grevlex` F4 solver operating on pre-normalized [`GPoly`] slices.
pub fn f4_grevlex_core(input: &[GPoly], n_vars: usize, p: u64, cfg: &F4Config) -> F4GrevlexResult {
    use std::sync::atomic::{AtomicBool, AtomicU64, Ordering as AtomicOrd};

    let t0 = Instant::now();
    let deadline = cfg.budget.map(|b| t0 + b);
    let fp = Barrett::new(p);
    let active_words = n_vars.div_ceil(4).max(1);
    let max_prod = ((p - 1) as u128) * ((p - 1) as u128);
    let overflow_guard = (u64::MAX as u128 - max_prod) as u64;
    let max_unreduced_steps: usize = if max_prod == 0 {
        usize::MAX
    } else {
        (((u64::MAX as u128) - ((p - 1) as u128)) / max_prod).min(usize::MAX as u128) as usize
    };

    let mut metrics = F4GrevlexMetrics::default();

    let mut basis: Vec<CompactBasisPoly> = Vec::new();
    let mut basis_coeffs: Vec<Vec<u32>> = Vec::new();
    let mut lms: Vec<Mono32> = Vec::new();
    let mut alive: Vec<bool> = Vec::new();
    let mut pair_refcnt: Vec<u32> = Vec::new();
    let mut pairs: Vec<CritPair32> = Vec::new();
    let mut next_pair_seq = 0u64;
    let mut pairs_dirty = false;
    let mut gm_div_buckets: Vec<Vec<(usize, u32, u32)>> = vec![Vec::new(); MAX_GREVLEX_VARS];

    let add_poly = |f: GPoly,
                    basis: &mut Vec<CompactBasisPoly>,
                    basis_coeffs: &mut Vec<Vec<u32>>,
                    lms: &mut Vec<Mono32>,
                    alive: &mut Vec<bool>,
                    pair_refcnt: &mut Vec<u32>,
                    pairs: &mut Vec<CritPair32>,
                    next_seq: &mut u64,
                    pairs_dirty: &mut bool,
                    div_buckets: &mut [Vec<(usize, u32, u32)>],
                    metrics: &mut F4GrevlexMetrics| {
        let k = basis.len();
        let h = f[0].0;
        let new_p = gm_update_32(
            h,
            lms,
            pairs,
            pair_refcnt,
            alive,
            k,
            active_words,
            div_buckets,
        );
        pair_refcnt.push(0);
        for (i, l) in new_p {
            if l.deg <= cfg.max_degree {
                pair_refcnt[i] += 1;
                pair_refcnt[k] += 1;
                let seq = *next_seq;
                *next_seq += 1;
                pairs.push(CritPair32 {
                    seq,
                    i,
                    j: k,
                    lcm: l,
                });
                *pairs_dirty = true;
            } else {
                metrics.capped = true;
                if metrics.cap_reason.is_empty() {
                    metrics.cap_reason =
                        format!("pair deg {} > max_degree {}", l.deg, cfg.max_degree);
                }
            }
        }
        lms.push(h);
        let mut coeffs: Vec<u32> = f.iter().map(|&(_, c)| c).collect();
        coeffs.shrink_to_fit();
        basis_coeffs.push(coeffs);
        basis.push(CompactBasisPoly::from_gpoly(&f, active_words));
        alive.push(true);
    };

    let mut sorted_in: Vec<GPoly> = input.iter().filter(|f| !f.is_empty()).cloned().collect();
    sorted_in.sort_by(|a, b| a[0].0.cmp_grevlex(&b[0].0, active_words));

    for mut f in sorted_in {
        normalise_gpoly(&mut f, fp, active_words);
        if f.is_empty() {
            continue;
        }
        if f[0].0.deg == 0 {
            metrics.inconsistent = true;
            metrics.basis_size_reduced = 1;
            metrics.basis_size_inserted = 1;
            metrics.wall_ms = t0.elapsed().as_secs_f64() * 1e3;
            return F4GrevlexResult {
                basis: vec![vec![(Mono32::one(), 1)]],
                metrics,
            };
        }
        add_poly(
            f,
            &mut basis,
            &mut basis_coeffs,
            &mut lms,
            &mut alive,
            &mut pair_refcnt,
            &mut pairs,
            &mut next_pair_seq,
            &mut pairs_dirty,
            &mut gm_div_buckets,
            &mut metrics,
        );
    }
    for idx in 0..basis.len() {
        if !alive[idx] && pair_refcnt[idx] == 0 {
            basis[idx].free_memory();
            basis_coeffs[idx] = Vec::new();
        }
    }

    let total_ops = AtomicU64::new(0);
    let mut interner = Mono32Interner::with_capacity(4096);
    let mut monos: Vec<Mono32> = Vec::with_capacity(4096);
    let mut done: Vec<bool> = Vec::with_capacity(4096);
    let mut queue: Vec<u32> = Vec::with_capacity(4096);
    let mut selected: Vec<CritPair32> = Vec::new();
    let mut seed_rows: Vec<(usize, Mono32)> = Vec::new();
    let mut seen_mult: FastSet<(usize, Mono32)> = FastSet::default();
    let mut lm_buckets: Vec<Vec<(usize, u32, u32)>> = vec![Vec::new(); MAX_GREVLEX_VARS];
    let mut lms_dirty = true;

    let mut raw_row_meta: Vec<(u32, u32, u32)> = Vec::new();
    let mut raw_col_ids: Vec<u32> = Vec::new();
    let mut col_order: Vec<(u32, u32)> = Vec::new();
    let mut col_of_id: Vec<u32> = Vec::new();
    let mut col_dispatch: Vec<u32> = Vec::new();
    let mut input_lm: Vec<bool> = Vec::new();
    let mut free_cols: Vec<u32> = Vec::new();

    let mut schur = HybridSchurPivots::new();
    let mut serial_dense_buf: Vec<u64> = Vec::new();
    let mut serial_free_acc = GrevlexSparseAcc::new();
    let mut rref_acc = GrevlexSparseAcc::new();
    let mut worker_col_acc_a = GrevlexSparseAcc::new();
    let mut worker_free_acc_a = GrevlexSparseAcc::new();
    let mut worker_dense_a: Vec<u64> = Vec::new();
    let mut worker_col_dense_a: Vec<u64> = Vec::new();
    let mut worker_col_acc_b = GrevlexSparseAcc::new();
    let mut worker_free_acc_b = GrevlexSparseAcc::new();
    let mut worker_dense_b: Vec<u64> = Vec::new();
    let mut worker_col_dense_b: Vec<u64> = Vec::new();
    let mut red_dense_meta: Vec<Option<(u32, u32, u32)>> = Vec::new();
    let mut red_dense_pool: Vec<u32> = Vec::new();

    const NONE: u32 = u32::MAX;
    const IS_FREE_BIT: u32 = 0x8000_0000;

    while !pairs.is_empty() {
        if deadline.is_some_and(|dl| Instant::now() >= dl) {
            metrics.timed_out = true;
            break;
        }

        if pairs_dirty {
            pairs.sort_by(|a, b| b.lcm.deg.cmp(&a.lcm.deg).then_with(|| b.seq.cmp(&a.seq)));
            pairs_dirty = false;
        }

        let d = pairs.last().unwrap().lcm.deg;
        metrics.degree_reached = metrics.degree_reached.max(d);

        selected.clear();
        while pairs.last().is_some_and(|pr| pr.lcm.deg == d) {
            selected.push(pairs.pop().unwrap());
        }

        seed_rows.clear();
        seen_mult.clear();
        for pr in &selected {
            for &idx in &[pr.i, pr.j] {
                let m = pr.lcm.div_exact(lms[idx], active_words);
                if seen_mult.insert((idx, m)) {
                    seed_rows.push((idx, m));
                }
            }
        }

        if lms_dirty {
            for b in &mut lm_buckets {
                b.clear();
            }
            for i in 0..basis.len() {
                if alive[i] {
                    let s = lms[i].supp;
                    debug_assert!(s != 0);
                    let anchor = 31 - (s.leading_zeros() as usize);
                    lm_buckets[anchor].push((i, s, lms[i].deg));
                }
            }
            lms_dirty = false;
        }

        interner.begin_round();
        monos.clear();
        done.clear();
        queue.clear();
        raw_row_meta.clear();
        raw_col_ids.clear();

        let n_pair_rows = seed_rows.len();
        for &(idx, mult) in &seed_rows {
            let poly = &basis[idx];
            let start = raw_col_ids.len() as u32;
            poly.push_multiplied_ids(
                mult,
                active_words,
                &mut interner,
                &mut monos,
                &mut done,
                &mut queue,
                &mut raw_col_ids,
            );
            let first_id = raw_col_ids[start as usize] as usize;
            done[first_id] = true;
            raw_row_meta.push((idx as u32, start, poly.len() as u32));
        }

        let mut hit_cap = false;
        let mut hit_timeout = false;
        let mut q_head = 0usize;
        while q_head < queue.len() {
            if (q_head & 1023) == 0 {
                if deadline.is_some_and(|dl| Instant::now() >= dl) {
                    hit_timeout = true;
                    break;
                }
                if monos.len() > cfg.max_cols_cap || raw_col_ids.len() > cfg.max_nnz_cap {
                    hit_cap = true;
                    metrics.cap_reason = format!(
                        "symbolic cap (cols={}, nnz={})",
                        monos.len(),
                        raw_col_ids.len()
                    );
                    break;
                }
            }
            let id = queue[q_head];
            q_head += 1;
            if done[id as usize] {
                continue;
            }
            done[id as usize] = true;
            let red_opt = {
                let mono = &monos[id as usize];
                let m_supp = mono.supp;
                let mut best_b = usize::MAX;
                let mut rem = m_supp;
                while rem != 0 {
                    let v = 31 - (rem.leading_zeros() as usize);
                    rem &= !(1u32 << v);
                    for &(i, s, dg) in &lm_buckets[v] {
                        if i >= best_b {
                            break;
                        }
                        if (s & !m_supp) == 0
                            && dg <= mono.deg
                            && lms[i].divides(mono, active_words)
                        {
                            best_b = i;
                            break;
                        }
                    }
                }
                (best_b != usize::MAX).then(|| (best_b, mono.div_exact(lms[best_b], active_words)))
            };
            if let Some((b_idx, mult)) = red_opt {
                let poly = &basis[b_idx];
                let start = raw_col_ids.len() as u32;
                poly.push_multiplied_ids(
                    mult,
                    active_words,
                    &mut interner,
                    &mut monos,
                    &mut done,
                    &mut queue,
                    &mut raw_col_ids,
                );
                raw_row_meta.push((b_idx as u32, start, poly.len() as u32));
            }
        }

        let total_nnz = raw_col_ids.len();
        if hit_timeout {
            metrics.max_rows = metrics.max_rows.max(raw_row_meta.len());
            metrics.max_cols = metrics.max_cols.max(monos.len());
            metrics.max_nnz = metrics.max_nnz.max(total_nnz);
            metrics.timed_out = true;
            break;
        }
        if hit_cap || monos.len() > cfg.max_cols_cap || total_nnz > cfg.max_nnz_cap {
            if metrics.cap_reason.is_empty() {
                metrics.cap_reason =
                    format!("symbolic cap (cols={}, nnz={total_nnz})", monos.len());
            }
            metrics.max_rows = metrics.max_rows.max(raw_row_meta.len());
            metrics.max_cols = metrics.max_cols.max(monos.len());
            metrics.max_nnz = metrics.max_nnz.max(total_nnz);
            metrics.capped = true;
            break;
        }

        let n_cols = monos.len();
        let n_rows = raw_row_meta.len();
        col_order.clear();
        col_order.reserve(n_cols);
        for (id, m) in monos.iter().enumerate() {
            col_order.push((u32::MAX - m.deg, id as u32));
        }

        col_order.sort_unstable_by(|a, b| match a.0.cmp(&b.0) {
            Ordering::Equal => monos[b.1 as usize].cmp_grevlex(&monos[a.1 as usize], active_words),
            ord => ord,
        });

        col_of_id.clear();
        col_of_id.resize(n_cols, 0);
        for (col, &(_, id)) in col_order.iter().enumerate() {
            col_of_id[id as usize] = col as u32;
        }

        for id in &mut raw_col_ids {
            *id = col_of_id[*id as usize];
        }

        let (pair_meta, red_meta) = raw_row_meta.split_at(n_pair_rows);

        col_dispatch.clear();
        col_dispatch.resize(n_cols, NONE);
        for (k, &(_, start, _)) in red_meta.iter().enumerate() {
            col_dispatch[raw_col_ids[start as usize] as usize] = k as u32;
        }

        input_lm.clear();
        input_lm.resize(n_cols, false);
        for &(_, start, _) in &raw_row_meta {
            input_lm[raw_col_ids[start as usize] as usize] = true;
        }

        free_cols.clear();
        for c in 0..n_cols {
            if col_dispatch[c] == NONE {
                let fc = free_cols.len() as u32;
                col_dispatch[c] = IS_FREE_BIT | fc;
                free_cols.push(c as u32);
            }
        }
        let n_free = free_cols.len();
        let use_dense_free = n_free > 0 && n_free <= 16_384 && n_free <= max_unreduced_steps;
        let use_dense_cols = use_dense_free && n_cols <= 24_576 && n_cols <= max_unreduced_steps;

        metrics.steps += 1;
        metrics.max_rows = metrics.max_rows.max(n_rows);
        metrics.max_cols = metrics.max_cols.max(n_cols);
        metrics.max_free_cols = metrics.max_free_cols.max(n_free);
        metrics.max_nnz = metrics.max_nnz.max(total_nnz);

        schur.reset(n_free, NONE);
        if use_dense_free {
            if serial_dense_buf.len() < n_free {
                serial_dense_buf.resize(n_free, 0);
            }
            if worker_dense_a.len() < n_free {
                worker_dense_a.resize(n_free, 0);
            }
            if worker_dense_b.len() < n_free {
                worker_dense_b.resize(n_free, 0);
            }
        }
        red_dense_meta.clear();
        red_dense_pool.clear();
        if use_dense_cols {
            if worker_col_dense_a.len() < n_cols {
                worker_col_dense_a.resize(n_cols, 0);
            }
            if worker_col_dense_b.len() < n_cols {
                worker_col_dense_b.resize(n_cols, 0);
            }
            red_dense_meta.reserve(red_meta.len());
            for &(rb_idx, rstart, rlen) in red_meta {
                if rlen > 1 {
                    let lead_col = raw_col_ids[rstart as usize];
                    let red_cols =
                        &raw_col_ids[(rstart as usize + 1)..(rstart as usize + rlen as usize)];
                    let last_col = *red_cols.last().unwrap();
                    let span = (last_col - lead_col) as usize;
                    if red_cols.len() * 16 >= span && span >= 32 {
                        let ds = red_dense_pool.len() as u32;
                        red_dense_pool.resize((ds as usize) + span, 0);
                        let base = (lead_col + 1) as usize;
                        let slice = &mut red_dense_pool[(ds as usize)..((ds as usize) + span)];
                        let red_coeffs = &basis_coeffs[rb_idx as usize][1..];
                        for (&cc, &rc) in red_cols.iter().zip(red_coeffs) {
                            slice[(cc as usize) - base] = rc;
                        }
                        let de = red_dense_pool.len() as u32;
                        red_dense_meta.push(Some((ds, de, red_cols.len() as u32)));
                    } else {
                        red_dense_meta.push(None);
                    }
                } else {
                    red_dense_meta.push(None);
                }
            }
        }

        let abort_flag = AtomicBool::new(false);
        let mut hit_mem_cap = false;
        const CHUNK: usize = 64;

        let reduce_slice = |rows_slice: &[(u32, u32, u32)],
                            col_acc: &mut GrevlexSparseAcc,
                            free_acc: &mut GrevlexSparseAcc,
                            dense_buf: &mut [u64],
                            col_dense_buf: &mut [u64],
                            schur_ref: &HybridSchurPivots|
         -> Vec<Option<(u32, Vec<u32>, Vec<u32>)>> {
            let mut out_batch = Vec::with_capacity(rows_slice.len());
            let mut local_ops = 0u64;
            for &(b_idx, start, len) in rows_slice {
                if abort_flag.load(AtomicOrd::Relaxed) {
                    out_batch.push(None);
                    continue;
                }
                if len == 0 {
                    out_batch.push(None);
                    continue;
                }
                let r_cols = &raw_col_ids[(start as usize)..(start as usize + len as usize)];
                let r_coeffs = &basis_coeffs[b_idx as usize];
                let mut step_checks = 0usize;

                if use_dense_cols {
                    let dcol = &mut col_dense_buf[..n_cols];
                    let drow = &mut dense_buf[..n_free];
                    for (&c, &v) in r_cols.iter().zip(r_coeffs) {
                        dcol[c as usize] += v as u64;
                    }
                    let mut min_fc = n_free;
                    let mut aborted = false;
                    let start_c = r_cols[0] as usize;
                    for c in start_c..n_cols {
                        let raw = dcol[c];
                        if raw == 0 {
                            continue;
                        }
                        dcol[c] = 0;
                        step_checks += 1;
                        if (step_checks & 2047) == 0
                            && deadline.is_some_and(|dl| Instant::now() >= dl)
                        {
                            abort_flag.store(true, AtomicOrd::Relaxed);
                            dcol[(c + 1)..n_cols].fill(0);
                            drow[min_fc.min(n_free)..n_free].fill(0);
                            aborted = true;
                            break;
                        }
                        let f = fp.reduce(raw);
                        if f == 0 {
                            continue;
                        }
                        let tag = col_dispatch[c];
                        if (tag & IS_FREE_BIT) != 0 {
                            let fc = (tag & !IS_FREE_BIT) as usize;
                            drow[fc] += f;
                            if fc < min_fc {
                                min_fc = fc;
                            }
                        } else {
                            let ridx = tag as usize;
                            let neg_f = fp.p - f;
                            if let Some((ds, de, nnz)) = red_dense_meta[ridx] {
                                let dred = &red_dense_pool[(ds as usize)..(de as usize)];
                                let dst_slice = &mut dcol[(c + 1)..(c + 1 + dred.len())];
                                for (dst, &rc) in dst_slice.iter_mut().zip(dred) {
                                    *dst += neg_f * (rc as u64);
                                }
                                local_ops += nnz as u64;
                            } else {
                                let (rb_idx, rstart, rlen) = red_meta[ridx];
                                let red_cols = &raw_col_ids
                                    [(rstart as usize + 1)..(rstart as usize + rlen as usize)];
                                let red_coeffs = &basis_coeffs[rb_idx as usize][1..];
                                for (&cc, &rc) in red_cols.iter().zip(red_coeffs) {
                                    dcol[cc as usize] += neg_f * (rc as u64);
                                }
                                local_ops += red_cols.len() as u64;
                            }
                        }
                    }
                    if aborted || min_fc >= n_free {
                        out_batch.push(None);
                        continue;
                    }
                    let mut lead_opt: Option<u32> = None;
                    let mut lead_val: u32 = 0;
                    let mut out_cols: Vec<u32> = Vec::new();
                    let mut out_vals: Vec<u32> = Vec::new();
                    for fc in min_fc..n_free {
                        let raw = drow[fc];
                        if raw == 0 {
                            continue;
                        }
                        drow[fc] = 0;
                        let f = fp.reduce(raw);
                        if f == 0 {
                            continue;
                        }
                        let pidx = schur_ref.pivot_at_free[fc];
                        if pidx != NONE {
                            local_ops +=
                                schur_ref.eliminate_into_dense(pidx as usize, fc, fp.p - f, drow);
                        } else if lead_opt.is_none() {
                            lead_opt = Some(fc as u32);
                            lead_val = f as u32;
                        } else {
                            out_cols.push(fc as u32);
                            out_vals.push(f as u32);
                        }
                    }
                    if let Some(lfc) = lead_opt {
                        if lead_val != 1 {
                            let inv = fp.inv(lead_val as u64);
                            for v in &mut out_vals {
                                *v = fp.mul(*v as u64, inv) as u32;
                            }
                            local_ops += out_vals.len() as u64;
                        }
                        out_batch.push(Some((lfc, out_cols, out_vals)));
                    } else {
                        out_batch.push(None);
                    }
                } else if use_dense_free {
                    col_acc.prepare(n_cols);
                    for (&c, &v) in r_cols.iter().zip(r_coeffs) {
                        col_acc.set_nonzero(c as usize, v as u64);
                    }
                    let mut cur_idx1 = (r_cols[0] as usize) >> 12;
                    let drow = &mut dense_buf[..n_free];
                    let mut min_fc = n_free;
                    let mut aborted = false;
                    while let Some((c, f)) = col_acc.next_and_clear(&mut cur_idx1, fp) {
                        step_checks += 1;
                        if (step_checks & 2047) == 0
                            && deadline.is_some_and(|dl| Instant::now() >= dl)
                        {
                            abort_flag.store(true, AtomicOrd::Relaxed);
                            col_acc.clear_all();
                            drow[min_fc.min(n_free)..n_free].fill(0);
                            aborted = true;
                            break;
                        }
                        if f == 0 {
                            continue;
                        }
                        let tag = col_dispatch[c];
                        if (tag & IS_FREE_BIT) != 0 {
                            let fc = (tag & !IS_FREE_BIT) as usize;
                            drow[fc] += f;
                            if fc < min_fc {
                                min_fc = fc;
                            }
                        } else {
                            let (rb_idx, rstart, rlen) = red_meta[tag as usize];
                            let red_cols = &raw_col_ids
                                [(rstart as usize + 1)..(rstart as usize + rlen as usize)];
                            let red_coeffs = &basis_coeffs[rb_idx as usize][1..];
                            col_acc.add_mul_zip(fp.p - f, red_cols, red_coeffs, overflow_guard, fp);
                            local_ops += red_cols.len() as u64;
                        }
                    }
                    if aborted || min_fc >= n_free {
                        out_batch.push(None);
                        continue;
                    }
                    let mut lead_opt: Option<u32> = None;
                    let mut lead_val: u32 = 0;
                    let mut out_cols: Vec<u32> = Vec::new();
                    let mut out_vals: Vec<u32> = Vec::new();
                    for fc in min_fc..n_free {
                        let raw = drow[fc];
                        if raw == 0 {
                            continue;
                        }
                        drow[fc] = 0;
                        let f = fp.reduce(raw);
                        if f == 0 {
                            continue;
                        }
                        let pidx = schur_ref.pivot_at_free[fc];
                        if pidx != NONE {
                            local_ops +=
                                schur_ref.eliminate_into_dense(pidx as usize, fc, fp.p - f, drow);
                        } else if lead_opt.is_none() {
                            lead_opt = Some(fc as u32);
                            lead_val = f as u32;
                        } else {
                            out_cols.push(fc as u32);
                            out_vals.push(f as u32);
                        }
                    }
                    if let Some(lfc) = lead_opt {
                        if lead_val != 1 {
                            let inv = fp.inv(lead_val as u64);
                            for v in &mut out_vals {
                                *v = fp.mul(*v as u64, inv) as u32;
                            }
                            local_ops += out_vals.len() as u64;
                        }
                        out_batch.push(Some((lfc, out_cols, out_vals)));
                    } else {
                        out_batch.push(None);
                    }
                } else {
                    free_acc.prepare(n_free);
                    col_acc.prepare(n_cols);
                    for (&c, &v) in r_cols.iter().zip(r_coeffs) {
                        col_acc.set_nonzero(c as usize, v as u64);
                    }
                    let mut cur_idx1 = (r_cols[0] as usize) >> 12;
                    let mut aborted = false;
                    while let Some((c, f)) = col_acc.next_and_clear(&mut cur_idx1, fp) {
                        step_checks += 1;
                        if (step_checks & 2047) == 0
                            && deadline.is_some_and(|dl| Instant::now() >= dl)
                        {
                            abort_flag.store(true, AtomicOrd::Relaxed);
                            col_acc.clear_all();
                            free_acc.clear_all();
                            aborted = true;
                            break;
                        }
                        if f == 0 {
                            continue;
                        }
                        let tag = col_dispatch[c];
                        if (tag & IS_FREE_BIT) != 0 {
                            free_acc.set_nonzero((tag & !IS_FREE_BIT) as usize, f);
                        } else {
                            let (rb_idx, rstart, rlen) = red_meta[tag as usize];
                            let red_cols = &raw_col_ids
                                [(rstart as usize + 1)..(rstart as usize + rlen as usize)];
                            let red_coeffs = &basis_coeffs[rb_idx as usize][1..];
                            col_acc.add_mul_zip(fp.p - f, red_cols, red_coeffs, overflow_guard, fp);
                            local_ops += red_cols.len() as u64;
                        }
                    }
                    if aborted {
                        out_batch.push(None);
                        continue;
                    }
                    let mut lead_opt: Option<u32> = None;
                    let mut lead_val: u32 = 0;
                    let mut out_cols: Vec<u32> = Vec::new();
                    let mut out_vals: Vec<u32> = Vec::new();
                    let mut f_idx1 = 0usize;
                    while let Some((fc, f)) = free_acc.next_and_clear(&mut f_idx1, fp) {
                        if f == 0 {
                            continue;
                        }
                        let pidx = schur_ref.pivot_at_free[fc];
                        if pidx != NONE {
                            let (ps, pe) = schur_ref.sp_ranges[pidx as usize];
                            let p_cols = &schur_ref.sp_cols[(ps as usize)..(pe as usize)];
                            let p_vals = &schur_ref.sp_vals[(ps as usize)..(pe as usize)];
                            free_acc.add_mul_zip(fp.p - f, p_cols, p_vals, overflow_guard, fp);
                            local_ops += p_cols.len() as u64;
                        } else if lead_opt.is_none() {
                            lead_opt = Some(fc as u32);
                            lead_val = f as u32;
                        } else {
                            out_cols.push(fc as u32);
                            out_vals.push(f as u32);
                        }
                    }
                    if let Some(lfc) = lead_opt {
                        if lead_val != 1 {
                            let inv = fp.inv(lead_val as u64);
                            for v in &mut out_vals {
                                *v = fp.mul(*v as u64, inv) as u32;
                            }
                            local_ops += out_vals.len() as u64;
                        }
                        out_batch.push(Some((lfc, out_cols, out_vals)));
                    } else {
                        out_batch.push(None);
                    }
                }
            }
            total_ops.fetch_add(local_ops, AtomicOrd::Relaxed);
            out_batch
        };

        for chunk in pair_meta.chunks(CHUNK) {
            if schur.len() == n_free || n_free == 0 {
                break;
            }
            if deadline.is_some_and(|dl| Instant::now() >= dl) {
                abort_flag.store(true, AtomicOrd::Relaxed);
                break;
            }
            if schur.total_nnz() > cfg.max_pivot_nnz_cap {
                hit_mem_cap = true;
                metrics.cap_reason = format!(
                    "Schur pivot guard (pivot_nnz={}, n_free={n_free})",
                    schur.total_nnz()
                );
                break;
            }

            let use_two_threads = cfg.parallel_la && chunk.len() >= 8 && n_cols >= 2_048;
            let chunk_res: Vec<Option<(u32, Vec<u32>, Vec<u32>)>> = if use_two_threads {
                let mid = chunk.len() / 2;
                let (left, right) = chunk.split_at(mid);
                let schur_ref = &schur;
                std::thread::scope(|s| {
                    let h_left = s.spawn(|| {
                        reduce_slice(
                            left,
                            &mut worker_col_acc_a,
                            &mut worker_free_acc_a,
                            &mut worker_dense_a,
                            &mut worker_col_dense_a,
                            schur_ref,
                        )
                    });
                    let mut res_right = reduce_slice(
                        right,
                        &mut worker_col_acc_b,
                        &mut worker_free_acc_b,
                        &mut worker_dense_b,
                        &mut worker_col_dense_b,
                        schur_ref,
                    );
                    let mut res_left = h_left.join().expect("F4 worker thread panicked");
                    res_left.append(&mut res_right);
                    res_left
                })
            } else {
                reduce_slice(
                    chunk,
                    &mut worker_col_acc_a,
                    &mut worker_free_acc_a,
                    &mut worker_dense_a,
                    &mut worker_col_dense_a,
                    &schur,
                )
            };

            if abort_flag.load(AtomicOrd::Relaxed) {
                break;
            }

            let pivots_before = schur.len();
            let mut serial_ops = 0u64;
            for opt_row in chunk_res {
                let Some((mut lead_fc, mut t_cols, mut t_vals)) = opt_row else {
                    continue;
                };
                let needs_re_reduce = schur.len() > pivots_before
                    && (schur.pivot_at_free[lead_fc as usize] != NONE
                        || t_cols
                            .iter()
                            .any(|&fc| schur.pivot_at_free[fc as usize] != NONE));
                if needs_re_reduce {
                    if use_dense_free {
                        let drow = &mut serial_dense_buf[..n_free];
                        let start_fc = lead_fc as usize;
                        drow[start_fc] = 1;
                        for (&c, &v) in t_cols.iter().zip(&t_vals) {
                            drow[c as usize] = v as u64;
                        }
                        t_cols.clear();
                        t_vals.clear();
                        let mut new_lead: Option<u32> = None;
                        let mut new_lead_val: u32 = 0;
                        for fc in start_fc..n_free {
                            let raw = drow[fc];
                            if raw == 0 {
                                continue;
                            }
                            drow[fc] = 0;
                            let f = fp.reduce(raw);
                            if f == 0 {
                                continue;
                            }
                            let pidx = schur.pivot_at_free[fc];
                            if pidx != NONE {
                                serial_ops +=
                                    schur.eliminate_into_dense(pidx as usize, fc, fp.p - f, drow);
                            } else if new_lead.is_none() {
                                new_lead = Some(fc as u32);
                                new_lead_val = f as u32;
                            } else {
                                t_cols.push(fc as u32);
                                t_vals.push(f as u32);
                            }
                        }
                        let Some(nl) = new_lead else {
                            continue;
                        };
                        lead_fc = nl;
                        if new_lead_val != 1 {
                            let inv = fp.inv(new_lead_val as u64);
                            for v in &mut t_vals {
                                *v = fp.mul(*v as u64, inv) as u32;
                            }
                            serial_ops += t_vals.len() as u64;
                        }
                    } else {
                        serial_free_acc.prepare(n_free);
                        serial_free_acc.set_nonzero(lead_fc as usize, 1);
                        for (&c, &v) in t_cols.iter().zip(&t_vals) {
                            serial_free_acc.set_nonzero(c as usize, v as u64);
                        }
                        let mut f_idx1 = (lead_fc as usize) >> 12;
                        t_cols.clear();
                        t_vals.clear();
                        let mut new_lead: Option<u32> = None;
                        let mut new_lead_val: u32 = 0;
                        while let Some((fc, f)) = serial_free_acc.next_and_clear(&mut f_idx1, fp) {
                            if f == 0 {
                                continue;
                            }
                            let pidx = schur.pivot_at_free[fc];
                            if pidx != NONE {
                                let (ps, pe) = schur.sp_ranges[pidx as usize];
                                let p_cols = &schur.sp_cols[(ps as usize)..(pe as usize)];
                                let p_vals = &schur.sp_vals[(ps as usize)..(pe as usize)];
                                serial_free_acc.add_mul_zip(
                                    fp.p - f,
                                    p_cols,
                                    p_vals,
                                    overflow_guard,
                                    fp,
                                );
                                serial_ops += p_cols.len() as u64;
                            } else if new_lead.is_none() {
                                new_lead = Some(fc as u32);
                                new_lead_val = f as u32;
                            } else {
                                t_cols.push(fc as u32);
                                t_vals.push(f as u32);
                            }
                        }
                        let Some(nl) = new_lead else {
                            continue;
                        };
                        lead_fc = nl;
                        if new_lead_val != 1 {
                            let inv = fp.inv(new_lead_val as u64);
                            for v in &mut t_vals {
                                *v = fp.mul(*v as u64, inv) as u32;
                            }
                            serial_ops += t_vals.len() as u64;
                        }
                    }
                }

                schur.push_monic_row(lead_fc, &t_cols, &t_vals, use_dense_free);
                if schur.len() == n_free {
                    break;
                }
            }
            total_ops.fetch_add(serial_ops, AtomicOrd::Relaxed);
        }

        metrics.max_pivot_nnz = metrics.max_pivot_nnz.max(schur.total_nnz());

        for pr in &selected {
            pair_refcnt[pr.i] -= 1;
            pair_refcnt[pr.j] -= 1;
            if !alive[pr.i] && pair_refcnt[pr.i] == 0 && !basis_coeffs[pr.i].is_empty() {
                basis[pr.i].free_memory();
                basis_coeffs[pr.i] = Vec::new();
            }
            if !alive[pr.j] && pair_refcnt[pr.j] == 0 && !basis_coeffs[pr.j].is_empty() {
                basis[pr.j].free_memory();
                basis_coeffs[pr.j] = Vec::new();
            }
        }

        if hit_mem_cap {
            metrics.capped = true;
            break;
        }
        if abort_flag.load(AtomicOrd::Relaxed) || deadline.is_some_and(|dl| Instant::now() >= dl) {
            metrics.timed_out = true;
            break;
        }

        let n_piv = schur.len();
        let mut found_unit = false;
        let mut productive_pidxs: Vec<u32> = Vec::new();
        for pidx in 0..n_piv {
            let lead_fc = schur.lead_fcs[pidx] as usize;
            let orig_col = free_cols[lead_fc] as usize;
            if !input_lm[orig_col] {
                let mono_id = col_order[orig_col].1 as usize;
                if monos[mono_id].deg == 0 {
                    found_unit = true;
                    break;
                }
                productive_pidxs.push(pidx as u32);
            }
        }

        if found_unit {
            metrics.inconsistent = true;
            metrics.solving_degree_max = metrics.solving_degree_max.max(d);
            metrics.last_productive_degree = d;
            metrics.productive_degrees.push(d);
            metrics.field_ops = total_ops.load(AtomicOrd::Relaxed);
            metrics.basis_size_reduced = 1;
            metrics.basis_size_inserted = basis.len() + 1;
            metrics.wall_ms = t0.elapsed().as_secs_f64() * 1e3;
            return F4GrevlexResult {
                basis: vec![vec![(Mono32::one(), 1)]],
                metrics,
            };
        }

        if productive_pidxs.is_empty() {
            continue;
        }

        let mut order: Vec<u32> = (0..n_piv as u32).collect();
        order.sort_unstable_by_key(|&pidx| schur.lead_fcs[pidx as usize]);

        let mut needed = vec![false; n_piv];
        for &pidx in &productive_pidxs {
            needed[pidx as usize] = true;
        }
        for &pidx_u32 in &order {
            let pidx = pidx_u32 as usize;
            if !needed[pidx] {
                continue;
            }
            let (ps, pe) = schur.sp_ranges[pidx];
            for &fc in &schur.sp_cols[(ps as usize)..(pe as usize)] {
                let p2 = schur.pivot_at_free[fc as usize];
                if p2 != NONE {
                    needed[p2 as usize] = true;
                }
            }
        }

        let mut rref_cols: Vec<Vec<u32>> = vec![Vec::new(); n_piv];
        let mut rref_vals: Vec<Vec<u32>> = vec![Vec::new(); n_piv];
        let mut b_ops = 0u64;
        let mut back_aborted = false;

        if use_dense_free {
            let mut rref_dense_meta: Vec<Option<(u32, u32, u32, u32)>> = vec![None; n_piv];
            let mut rref_dense_pool: Vec<u32> = Vec::new();
            let drow = &mut serial_dense_buf[..n_free];
            for (step_k, &pidx_u32) in order.iter().rev().enumerate() {
                let pidx = pidx_u32 as usize;
                if !needed[pidx] {
                    continue;
                }
                if (step_k & 63) == 0 && deadline.is_some_and(|dl| Instant::now() >= dl) {
                    back_aborted = true;
                    break;
                }
                let lead_fc = schur.lead_fcs[pidx];
                let (ps, pe) = schur.sp_ranges[pidx];
                let t_cols = &schur.sp_cols[(ps as usize)..(pe as usize)];
                let t_vals = &schur.sp_vals[(ps as usize)..(pe as usize)];
                for (&fc, &v) in t_cols.iter().zip(t_vals) {
                    let p2 = schur.pivot_at_free[fc as usize];
                    if p2 == NONE {
                        drow[fc as usize] += v as u64;
                    } else {
                        let neg_v = fp.p - (v as u64);
                        if let Some((base_fc, ds, de, nnz)) = rref_dense_meta[p2 as usize] {
                            let drref = &rref_dense_pool[(ds as usize)..(de as usize)];
                            let dst_slice =
                                &mut drow[(base_fc as usize)..((base_fc as usize) + drref.len())];
                            for (dst, &rv) in dst_slice.iter_mut().zip(drref) {
                                *dst += neg_v * (rv as u64);
                            }
                            b_ops += nnz as u64;
                        } else {
                            let r2c = &rref_cols[p2 as usize];
                            let r2v = &rref_vals[p2 as usize];
                            for (&cc, &rv) in r2c.iter().zip(r2v) {
                                drow[cc as usize] += neg_v * (rv as u64);
                            }
                            b_ops += r2c.len() as u64;
                        }
                    }
                }
                let mut out_c = Vec::new();
                let mut out_v = Vec::new();
                for fc in ((lead_fc as usize) + 1)..n_free {
                    let raw = drow[fc];
                    if raw != 0 {
                        drow[fc] = 0;
                        let f = fp.reduce(raw);
                        if f != 0 {
                            out_c.push(fc as u32);
                            out_v.push(f as u32);
                        }
                    }
                }
                if !out_c.is_empty() {
                    let min_fc = out_c[0];
                    let max_fc = *out_c.last().unwrap();
                    let span = (max_fc - min_fc + 1) as usize;
                    if out_c.len() * 16 >= span && span >= 32 {
                        let ds = rref_dense_pool.len() as u32;
                        rref_dense_pool.resize((ds as usize) + span, 0);
                        let slice = &mut rref_dense_pool[(ds as usize)..((ds as usize) + span)];
                        for (&c, &val) in out_c.iter().zip(&out_v) {
                            slice[(c - min_fc) as usize] = val;
                        }
                        let de = rref_dense_pool.len() as u32;
                        rref_dense_meta[pidx] = Some((min_fc, ds, de, out_c.len() as u32));
                    }
                }
                rref_cols[pidx] = out_c;
                rref_vals[pidx] = out_v;
            }
        } else {
            rref_acc.prepare(n_free);
            for (step_k, &pidx_u32) in order.iter().rev().enumerate() {
                let pidx = pidx_u32 as usize;
                if !needed[pidx] {
                    continue;
                }
                if (step_k & 63) == 0 && deadline.is_some_and(|dl| Instant::now() >= dl) {
                    back_aborted = true;
                    break;
                }
                let lead_fc = schur.lead_fcs[pidx];
                let (ps, pe) = schur.sp_ranges[pidx];
                let t_cols = &schur.sp_cols[(ps as usize)..(pe as usize)];
                let t_vals = &schur.sp_vals[(ps as usize)..(pe as usize)];
                for (&fc, &v) in t_cols.iter().zip(t_vals) {
                    let p2 = schur.pivot_at_free[fc as usize];
                    if p2 == NONE {
                        rref_acc.add_single(fc as usize, v as u64, overflow_guard, fp);
                    } else {
                        let r2c = &rref_cols[p2 as usize];
                        let r2v = &rref_vals[p2 as usize];
                        rref_acc.add_mul_zip(fp.p - (v as u64), r2c, r2v, overflow_guard, fp);
                        b_ops += r2c.len() as u64;
                    }
                }
                let mut out_c = Vec::new();
                let mut out_v = Vec::new();
                let mut idx1 = ((lead_fc as usize) + 1) >> 12;
                while let Some((fc, f)) = rref_acc.next_and_clear(&mut idx1, fp) {
                    if f != 0 {
                        out_c.push(fc as u32);
                        out_v.push(f as u32);
                    }
                }
                rref_cols[pidx] = out_c;
                rref_vals[pidx] = out_v;
            }
        }
        total_ops.fetch_add(b_ops, AtomicOrd::Relaxed);

        if back_aborted {
            metrics.timed_out = true;
            break;
        }

        metrics.solving_degree_max = metrics.solving_degree_max.max(d);
        metrics.last_productive_degree = d;
        metrics.productive_degrees.push(d);
        lms_dirty = true;

        let mut add_aborted = false;
        let mut add_cnt = 0usize;
        for &pidx_u32 in &order {
            let pidx = pidx_u32 as usize;
            let lead_fc = schur.lead_fcs[pidx] as usize;
            let orig_col = free_cols[lead_fc] as usize;
            if input_lm[orig_col] {
                continue;
            }
            if (add_cnt & 31) == 0 && deadline.is_some_and(|dl| Instant::now() >= dl) {
                add_aborted = true;
                break;
            }
            add_cnt += 1;
            let rc = std::mem::take(&mut rref_cols[pidx]);
            let rv = std::mem::take(&mut rref_vals[pidx]);
            let mut poly: GPoly = Vec::with_capacity(1 + rc.len());
            let lead_mid = col_order[orig_col].1 as usize;
            poly.push((monos[lead_mid], 1));
            for (fc, v) in rc.into_iter().zip(rv) {
                let oc = free_cols[fc as usize] as usize;
                let mid = col_order[oc].1 as usize;
                poly.push((monos[mid], v));
            }
            add_poly(
                poly,
                &mut basis,
                &mut basis_coeffs,
                &mut lms,
                &mut alive,
                &mut pair_refcnt,
                &mut pairs,
                &mut next_pair_seq,
                &mut pairs_dirty,
                &mut gm_div_buckets,
                &mut metrics,
            );
        }
        for idx in 0..basis.len() {
            if !alive[idx] && pair_refcnt[idx] == 0 && !basis_coeffs[idx].is_empty() {
                basis[idx].free_memory();
                basis_coeffs[idx] = Vec::new();
            }
        }
        if add_aborted {
            metrics.timed_out = true;
            break;
        }
    }

    metrics.basis_size_inserted = basis.len();
    if metrics.timed_out || metrics.capped {
        metrics.field_ops = total_ops.load(AtomicOrd::Relaxed);
        metrics.basis_size_reduced = alive.iter().filter(|&&a| a).count();
        metrics.wall_ms = t0.elapsed().as_secs_f64() * 1e3;
        return F4GrevlexResult {
            basis: Vec::new(),
            metrics,
        };
    }

    let mut kept: Vec<GPoly> = basis
        .into_iter()
        .zip(basis_coeffs)
        .zip(alive)
        .filter_map(|((f, coeffs), a)| a.then(|| f.to_gpoly(&coeffs)))
        .collect();
    kept.sort_by(|a, b| a[0].0.cmp_grevlex(&b[0].0, active_words));
    let mut minimal: Vec<GPoly> = Vec::with_capacity(kept.len());
    for g in kept {
        if !minimal
            .iter()
            .any(|m| m[0].0.divides(&g[0].0, active_words))
        {
            minimal.push(g);
        }
    }
    let mut kept = minimal;
    let mut ir_ops = 0u64;
    interreduce_gpoly_basis(&mut kept, fp, active_words, &mut ir_ops);
    metrics.field_ops = total_ops.load(AtomicOrd::Relaxed) + ir_ops;
    metrics.basis_size_reduced = kept.len();
    metrics.wall_ms = t0.elapsed().as_secs_f64() * 1e3;
    F4GrevlexResult {
        basis: kept,
        metrics,
    }
}

/// Tail interreduction of a minimal `grevlex` basis via hash-deduped max-heap.
pub fn interreduce_gpoly_basis(
    basis: &mut [GPoly],
    fp: Barrett,
    active_words: usize,
    ops: &mut u64,
) {
    let p = fp.p as u32;
    let mut map: FastMap<Mono32, u32> = FastMap::default();
    let mut heap: BinaryHeap<Mono32> = BinaryHeap::new();

    for i in 1..basis.len() {
        let (earlier, rest) = basis.split_at_mut(i);
        let target = &mut rest[0];
        if target.len() <= 1 {
            continue;
        }
        let any_reducible = target[1..]
            .iter()
            .any(|&(tm, _)| earlier.iter().any(|g| g[0].0.divides(&tm, active_words)));
        if !any_reducible {
            continue;
        }

        map.clear();
        heap.clear();
        for &(m, c) in &target[1..] {
            map.insert(m, c);
            heap.push(m);
        }
        let mut out: GPoly = Vec::with_capacity(target.len());
        out.push(target[0]);

        while let Some(tm) = heap.pop() {
            let Some(tc) = map.remove(&tm) else { continue };
            if tc == 0 {
                continue;
            }
            if let Some(red) = earlier.iter().find(|g| g[0].0.divides(&tm, active_words)) {
                let mult = tm.div_exact(red[0].0, active_words);
                let neg = p - tc;
                for &(rm, rc) in &red[1..] {
                    let v = fp.mul(neg as u64, rc as u64) as u32;
                    if v != 0 {
                        *ops += 1;
                        let nm = rm.mul(mult, active_words);
                        match map.get_mut(&nm) {
                            Some(slot) => {
                                let s = *slot + v;
                                *slot = if s >= p { s - p } else { s };
                            }
                            None => {
                                map.insert(nm, v);
                                heap.push(nm);
                            }
                        }
                    }
                }
            } else {
                out.push((tm, tc));
            }
        }
        *target = out;
    }
}

/// Enumerates standard monomials under `<LM(gb)>` up to `bound` (`None` if infinite or `> bound`).
pub fn enumerate_staircase(gb: &[GPoly], n_vars: usize, bound: usize) -> Option<Vec<Mono32>> {
    if gb.is_empty() {
        return None;
    }
    let active_words = n_vars.div_ceil(4).max(1);
    if gb.len() == 1 && gb[0][0].0.deg == 0 {
        return Some(Vec::new());
    }
    let lms: Vec<Mono32> = gb.iter().map(|g| g[0].0).collect();
    let mut cap = vec![0u16; n_vars];
    for (k, slot) in cap.iter_mut().enumerate() {
        let pure_mask = 1u32 << k;
        *slot = lms
            .iter()
            .filter(|m| m.supp == pure_mask)
            .map(|m| m.exp(k))
            .min()?;
    }

    let mut out = Vec::new();
    let mut exps = vec![0u16; n_vars];
    fn dfs(
        k: usize,
        n_vars: usize,
        exps: &mut Vec<u16>,
        cap: &[u16],
        lms: &[Mono32],
        aw: usize,
        bound: usize,
        out: &mut Vec<Mono32>,
    ) -> bool {
        let cur = Mono32::from_exps(exps);
        if lms.iter().any(|l| l.divides(&cur, aw)) {
            return true;
        }
        if k == n_vars {
            out.push(cur);
            return out.len() <= bound;
        }
        for e in 0..cap[k] {
            exps[k] = e;
            if !dfs(k + 1, n_vars, exps, cap, lms, aw, bound, out) {
                exps[k] = 0;
                return false;
            }
        }
        exps[k] = 0;
        true
    }
    if dfs(
        0,
        n_vars,
        &mut exps,
        &cap,
        &lms,
        active_words,
        bound,
        &mut out,
    ) {
        out.sort_by(|a, b| a.cmp_grevlex(b, active_words));
        Some(out)
    } else {
        None
    }
}

/// Normal form of `poly` modulo reduced `grevlex` Gröbner basis `gb` with field-op accounting.
pub fn normal_form_gpoly_counted(
    poly: &GPoly,
    gb: &[GPoly],
    fp: Barrett,
    active_words: usize,
    ops: &mut u64,
) -> GPoly {
    let p = fp.p as u32;
    let mut map: FastMap<Mono32, u32> = FastMap::default();
    let mut heap: BinaryHeap<Mono32> = BinaryHeap::new();
    for &(m, c) in poly {
        let c = c % p;
        if c != 0 {
            map.insert(m, c);
            heap.push(m);
        }
    }
    let mut out = Vec::new();
    while let Some(lm) = heap.pop() {
        let Some(lc) = map.remove(&lm) else { continue };
        if lc == 0 {
            continue;
        }
        if let Some(red) = gb.iter().find(|g| g[0].0.divides(&lm, active_words)) {
            let mult = lm.div_exact(red[0].0, active_words);
            let neg = p - lc;
            for &(rm, rc) in &red[1..] {
                let v = fp.mul(neg as u64, rc as u64) as u32;
                if v != 0 {
                    *ops += 1;
                    let nm = rm.mul(mult, active_words);
                    match map.get_mut(&nm) {
                        Some(slot) => {
                            let s = *slot + v;
                            *slot = if s >= p { s - p } else { s };
                        }
                        None => {
                            map.insert(nm, v);
                            heap.push(nm);
                        }
                    }
                }
            }
        } else {
            out.push((lm, lc));
        }
    }
    out
}

fn minimal_poly_in_gpoly_quotient(
    gb: &[GPoly],
    staircase: &[Mono32],
    var_idx: usize,
    n_vars: usize,
    p: u64,
    ops: &mut u64,
) -> UPolyFp {
    let fp = Barrett::new(p);
    let aw = n_vars.div_ceil(4).max(1);
    let qdim = staircase.len();
    let mut mono_to_col: FastMap<Mono32, usize> = FastMap::default();
    for (idx, &m) in staircase.iter().enumerate() {
        mono_to_col.insert(m, idx);
    }
    let var_m = Mono32::var(var_idx);

    let mut piv_col_for_row: Vec<usize> = Vec::new();
    let mut piv_rows: Vec<Vec<u64>> = Vec::new();
    let mut piv_comb: Vec<Vec<u64>> = Vec::new();

    let mut cur_nf: GPoly = vec![(Mono32::one(), 1)];
    for deg in 0..=qdim {
        let mut vec_st = vec![0u64; qdim];
        for &(m, c) in &cur_nf {
            let col = mono_to_col[&m];
            vec_st[col] = c as u64;
        }
        let mut comb = vec![0u64; deg + 1];
        comb[deg] = 1;

        for r in 0..piv_rows.len() {
            let pc = piv_col_for_row[r];
            let factor = vec_st[pc];
            if factor != 0 {
                for c in pc..qdim {
                    if piv_rows[r][c] != 0 {
                        *ops += 1;
                        vec_st[c] = subm(vec_st[c], mulm(factor, piv_rows[r][c], p), p);
                    }
                }
                for (j, &cv) in piv_comb[r].iter().enumerate() {
                    if cv != 0 {
                        *ops += 1;
                        comb[j] = subm(comb[j], mulm(factor, cv, p), p);
                    }
                }
            }
        }

        if let Some(lead_c) = (0..qdim).find(|&c| vec_st[c] != 0) {
            *ops += 32;
            let inv = invm(vec_st[lead_c], p);
            for slot in &mut vec_st[lead_c..qdim] {
                if *slot != 0 {
                    *ops += 1;
                    *slot = mulm(*slot, inv, p);
                }
            }
            for slot in &mut comb {
                if *slot != 0 {
                    *ops += 1;
                    *slot = mulm(*slot, inv, p);
                }
            }
            piv_col_for_row.push(lead_c);
            piv_rows.push(vec_st);
            piv_comb.push(comb);
        } else {
            let mut up = UPolyFp { p, c: comb };
            up.trim();
            return up;
        }

        if deg < qdim {
            let mut prod: GPoly = cur_nf.iter().map(|&(m, c)| (m.mul(var_m, aw), c)).collect();
            let pm = fp.p as u32;
            prod.retain(|(_, c)| !c.is_multiple_of(pm));
            prod.sort_unstable_by(|(a, _), (b, _)| b.cmp_grevlex(a, aw));
            prod.dedup_by(|later, kept| {
                if later.0.eq_active(&kept.0, aw) {
                    let s = kept.1 + (later.1 % pm);
                    kept.1 = if s >= pm { s - pm } else { s };
                    true
                } else {
                    false
                }
            });
            prod.retain(|(_, c)| *c != 0);
            cur_nf = normal_form_gpoly_counted(&prod, gb, fp, aw, ops);
        }
    }
    unreachable!("qdim + 1 vectors in qdim-dimensional quotient must be dependent");
}

/// Purely algebraic `F_p^n` variety extraction from a zero-dimensional reduced `grevlex` Gröbner
/// basis `gb` (quotient minimal polynomial + Cantor-Zassenhaus + recursive F4 specialization).
pub fn extract_fp_solutions_from_gb(
    gb: &[GPoly],
    n_vars: usize,
    p: u64,
) -> (usize, Vec<Vec<u64>>, u64) {
    let mut ops = 0u64;
    let Some(staircase) = enumerate_staircase(gb, n_vars, 512) else {
        return (usize::MAX, Vec::new(), ops);
    };
    let qdim = staircase.len();
    if qdim == 0 {
        return (0, Vec::new(), ops);
    }

    let mut sols = Vec::new();
    solve_recursive_gpoly_gb(gb, n_vars, p, &mut sols, &mut ops);
    sols.sort();
    sols.dedup();
    (qdim, sols, ops)
}

fn solve_recursive_gpoly_gb(
    gb: &[GPoly],
    n_vars: usize,
    p: u64,
    sols: &mut Vec<Vec<u64>>,
    ops: &mut u64,
) {
    let Some(staircase) = enumerate_staircase(gb, n_vars, 512) else {
        return;
    };
    if staircase.is_empty() {
        return;
    }

    let mut fixed: Vec<Option<u64>> = vec![None; n_vars];
    for g in gb {
        if g[0].0.deg == 1 {
            let v = g[0].0.supp.trailing_zeros() as usize;
            if g.len() == 1 {
                fixed[v] = Some(0);
            } else if g.len() == 2 && g[1].0.deg == 0 {
                fixed[v] = Some((p - (g[1].1 as u64 % p)) % p);
            }
        }
    }
    if fixed.iter().all(Option::is_some) {
        let cand: Vec<u64> = fixed.into_iter().map(|x| x.unwrap()).collect();
        if gb.iter().all(|g| eval_gpoly(g, &cand, p) == 0) {
            sols.push(cand);
        }
        return;
    }

    let Some(v) = (0..n_vars).rev().find(|&i| fixed[i].is_none()) else {
        return;
    };
    let min_poly = minimal_poly_in_gpoly_quotient(gb, &staircase, v, n_vars, p, ops);
    let roots = min_poly.roots_fp_counted(ops);
    if roots.is_empty() {
        return;
    }

    let cfg = F4Config {
        max_degree: 64,
        parallel_la: false,
        budget: Some(Duration::from_secs(10)),
        ..F4Config::default()
    };
    for r in roots {
        let mut aug: Vec<GPoly> = gb.to_vec();
        let mut lin: GPoly = vec![(Mono32::var(v), 1)];
        if !r.is_multiple_of(p) {
            lin.push((Mono32::one(), (p - (r % p)) as u32));
        }
        aug.push(lin);
        let sub = f4_grevlex_core(&aug, n_vars, p, &cfg);
        *ops += sub.metrics.field_ops;
        if !sub.metrics.inconsistent && !sub.metrics.timed_out && !sub.metrics.capped {
            solve_recursive_gpoly_gb(&sub.basis, n_vars, p, sols, ops);
        }
    }
}

// ── Exact Buchberger S-Polynomial Criterion Gröbner-Basis Certifier ──

/// Report emitted by [`certify_groebner_basis`].
#[derive(Clone, Debug, Default)]
pub struct BuchbergerCertReport {
    pub buchberger_certified: bool,
    pub is_minimal_and_tail_reduced: bool,
    pub all_inputs_reduce_to_zero: bool,
    pub prune_mode: String,
    pub basis_size: usize,
    pub total_pairs: usize,
    pub pairs_coprime_skipped: usize,
    pub pairs_chain_skipped: usize,
    pub pairs_spoly_reduced: usize,
    pub spoly_nonzero_remainders: usize,
    pub cert_field_ops: u64,
    pub cert_ms: f64,
}

/// Pair-pruning discipline for [`certify_groebner_basis`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CertPruneMode {
    /// Uses `FirstCriterionOnly` when `|G| <= 600`, else exact Gebauer-Möller.
    AutoExact,
    /// Reduces 100% of non-coprime S-polynomials (Buchberger's First Criterion only; zero chain skips).
    FirstCriterionOnly,
    /// Exact Gebauer-Möller (First + Second/Chain Criterion).
    GebauerMoller,
}

struct IndexedGb<'a> {
    gb: &'a [GPoly],
    lms: Vec<Mono32>,
    buckets: Vec<Vec<(usize, u32, u32)>>,
    active_words: usize,
    fp: Barrett,
}

impl<'a> IndexedGb<'a> {
    fn new(gb: &'a [GPoly], n_vars: usize, p: u64) -> Self {
        let active_words = n_vars.div_ceil(4).max(1);
        let fp = Barrett::new(p);
        let lms: Vec<Mono32> = gb.iter().map(|g| g[0].0).collect();
        let mut buckets: Vec<Vec<(usize, u32, u32)>> = vec![Vec::new(); MAX_GREVLEX_VARS];
        for (i, lm) in lms.iter().enumerate() {
            if lm.supp != 0 {
                let anchor = 31 - (lm.supp.leading_zeros() as usize);
                buckets[anchor].push((i, lm.supp, lm.deg));
            }
        }
        for b in &mut buckets {
            b.sort_by_key(|x| (x.2, x.0));
        }
        Self {
            gb,
            lms,
            buckets,
            active_words,
            fp,
        }
    }

    #[inline(always)]
    fn find_divisor(&self, m: &Mono32) -> Option<usize> {
        if self.lms.len() == 1 && self.lms[0].deg == 0 {
            return Some(0);
        }
        let m_supp = m.supp;
        let m_deg = m.deg;
        let mut rem = m_supp;
        while rem != 0 {
            let v = 31 - (rem.leading_zeros() as usize);
            rem &= !(1u32 << v);
            for &(idx, g_supp, g_deg) in &self.buckets[v] {
                if g_deg > m_deg {
                    break;
                }
                if (g_supp & !m_supp) == 0 && self.lms[idx].divides(m, self.active_words) {
                    return Some(idx);
                }
            }
        }
        None
    }

    fn reduces_poly_to_zero(
        &self,
        poly: &GPoly,
        map: &mut FastMap<Mono32, u32>,
        heap: &mut BinaryHeap<Mono32>,
        ops: &mut u64,
    ) -> bool {
        if poly.is_empty() {
            return true;
        }
        if self.lms.len() == 1 && self.lms[0].deg == 0 {
            return true;
        }
        let p = self.fp.p as u32;
        map.clear();
        heap.clear();
        for &(m, c) in poly {
            let c = c % p;
            if c != 0 {
                map.insert(m, c);
                heap.push(m);
            }
        }
        self.drain_to_zero(map, heap, ops)
    }

    fn spoly_reduces_to_zero(
        &self,
        i: usize,
        j: usize,
        lcm: Mono32,
        map: &mut FastMap<Mono32, u32>,
        heap: &mut BinaryHeap<Mono32>,
        ops: &mut u64,
    ) -> bool {
        let p = self.fp.p as u32;
        let aw = self.active_words;
        let mi = lcm.div_exact(self.lms[i], aw);
        let mj = lcm.div_exact(self.lms[j], aw);
        let gi_tail = &self.gb[i][1..];
        let gj_tail = &self.gb[j][1..];
        if gi_tail.is_empty() && gj_tail.is_empty() {
            return true;
        }

        map.clear();
        heap.clear();
        for &(m, c) in gi_tail {
            let nm = m.mul(mi, aw);
            map.insert(nm, c);
            heap.push(nm);
        }
        for &(m, c) in gj_tail {
            let nm = m.mul(mj, aw);
            let neg_c = p - c;
            match map.get_mut(&nm) {
                Some(slot) => {
                    let s = *slot + neg_c;
                    *slot = if s >= p { s - p } else { s };
                }
                None => {
                    map.insert(nm, neg_c);
                    heap.push(nm);
                }
            }
        }
        self.drain_to_zero(map, heap, ops)
    }

    #[inline]
    fn drain_to_zero(
        &self,
        map: &mut FastMap<Mono32, u32>,
        heap: &mut BinaryHeap<Mono32>,
        ops: &mut u64,
    ) -> bool {
        let p = self.fp.p as u32;
        let aw = self.active_words;
        while let Some(lm) = heap.pop() {
            let Some(lc) = map.remove(&lm) else { continue };
            if lc == 0 {
                continue;
            }
            let Some(red_idx) = self.find_divisor(&lm) else {
                map.clear();
                heap.clear();
                return false;
            };
            let red = &self.gb[red_idx];
            if red.len() > 1 {
                let mult = lm.div_exact(self.lms[red_idx], aw);
                let neg = p - lc;
                for &(rm, rc) in &red[1..] {
                    let v = self.fp.mul(neg as u64, rc as u64) as u32;
                    if v != 0 {
                        *ops += 1;
                        let nm = rm.mul(mult, aw);
                        match map.get_mut(&nm) {
                            Some(slot) => {
                                let s = *slot + v;
                                *slot = if s >= p { s - p } else { s };
                            }
                            None => {
                                map.insert(nm, v);
                                heap.push(nm);
                            }
                        }
                    }
                }
            }
        }
        true
    }
}

/// Certifies that `gb` is the exact reduced Gröbner basis of `<input_eqs>` over `F_p` under
/// standard `grevlex` (checking minimal/tail-reducedness, `NF_G(f_k) == 0` for all inputs, and
/// `NF_G(S(g_i, g_j)) == 0` for every surviving S-polynomial).
pub fn certify_groebner_basis(
    input_eqs: &[MPoly],
    gb: &[GPoly],
    n_vars: usize,
    p: u64,
    mode: CertPruneMode,
) -> BuchbergerCertReport {
    let t0 = Instant::now();
    let aw = n_vars.div_ceil(4).max(1);
    let m_len = gb.len();
    let total_pairs = m_len.saturating_mul(m_len.saturating_sub(1)) / 2;

    if gb.is_empty() {
        let all_zero = input_eqs
            .iter()
            .all(|f| f.terms.values().all(|&c| c.is_multiple_of(p)));
        return BuchbergerCertReport {
            buchberger_certified: all_zero,
            is_minimal_and_tail_reduced: all_zero,
            all_inputs_reduce_to_zero: all_zero,
            prune_mode: "empty".into(),
            basis_size: 0,
            total_pairs: 0,
            pairs_coprime_skipped: 0,
            pairs_chain_skipped: 0,
            pairs_spoly_reduced: 0,
            spoly_nonzero_remainders: 0,
            cert_field_ops: 0,
            cert_ms: t0.elapsed().as_secs_f64() * 1e3,
        };
    }

    // Unit ideal `G == [1]`
    if gb.len() == 1 && gb[0].len() == 1 && gb[0][0].0.deg == 0 && gb[0][0].1 == 1 {
        return BuchbergerCertReport {
            buchberger_certified: true,
            is_minimal_and_tail_reduced: true,
            all_inputs_reduce_to_zero: true,
            prune_mode: "unit_ideal_1".into(),
            basis_size: 1,
            total_pairs: 0,
            pairs_coprime_skipped: 0,
            pairs_chain_skipped: 0,
            pairs_spoly_reduced: 0,
            spoly_nonzero_remainders: 0,
            cert_field_ops: 0,
            cert_ms: t0.elapsed().as_secs_f64() * 1e3,
        };
    }

    let mut is_reduced = true;
    'red_chk: for (i, gi) in gb.iter().enumerate() {
        if gi.is_empty() || gi[0].1 != 1 || gi[0].0.deg == 0 {
            is_reduced = false;
            break;
        }
        for w in gi.windows(2) {
            if w[0].0.cmp_grevlex(&w[1].0, aw) != Ordering::Greater || w[1].1 == 0 {
                is_reduced = false;
                break 'red_chk;
            }
        }
        for &(tm, _) in gi {
            for (j, gj) in gb.iter().enumerate() {
                if i != j && gj[0].0.divides(&tm, aw) {
                    is_reduced = false;
                    break 'red_chk;
                }
            }
        }
    }

    let idx_gb = IndexedGb::new(gb, n_vars, p);
    let mut map: FastMap<Mono32, u32> = FastMap::default();
    let mut heap: BinaryHeap<Mono32> = BinaryHeap::new();
    let mut total_ops = 0u64;

    let mut inputs_ok = true;
    for f in input_eqs {
        let gf = mpoly_to_gpoly(f, p, aw);
        if !idx_gb.reduces_poly_to_zero(&gf, &mut map, &mut heap, &mut total_ops) {
            inputs_ok = false;
            break;
        }
    }

    let use_first_only = match mode {
        CertPruneMode::FirstCriterionOnly => true,
        CertPruneMode::GebauerMoller => false,
        CertPruneMode::AutoExact => m_len <= 600,
    };

    let mut pairs_coprime = 0usize;
    let mut pairs_to_reduce: Vec<(usize, usize, Mono32)> = Vec::new();
    let prune_label: String;

    if use_first_only {
        prune_label = "buchberger_first_criterion_only".into();
        for i in 0..m_len {
            let lmi = idx_gb.lms[i];
            for j in (i + 1)..m_len {
                let lmj = idx_gb.lms[j];
                if (lmi.supp & lmj.supp) == 0 {
                    pairs_coprime += 1;
                } else {
                    pairs_to_reduce.push((i, j, lmi.lcm(&lmj, aw)));
                }
            }
        }
    } else {
        prune_label = "gebauer_moller_first_and_chain".into();
        for i in 0..m_len {
            let lmi = idx_gb.lms[i];
            for j in (i + 1)..m_len {
                if (lmi.supp & idx_gb.lms[j].supp) == 0 {
                    pairs_coprime += 1;
                }
            }
        }
        let mut gm_pairs = Vec::new();
        let mut refcnt = Vec::with_capacity(m_len);
        let mut alive = Vec::with_capacity(m_len);
        let mut div_buckets: Vec<Vec<(usize, u32, u32)>> = vec![Vec::new(); MAX_GREVLEX_VARS];
        let mut seq = 0u64;
        for k in 0..m_len {
            let h = idx_gb.lms[k];
            let new_p = gm_update_32(
                h,
                &idx_gb.lms[..k],
                &mut gm_pairs,
                &mut refcnt,
                &mut alive,
                k,
                aw,
                &mut div_buckets,
            );
            refcnt.push(0);
            alive.push(true);
            for (i, l) in new_p {
                refcnt[i] += 1;
                refcnt[k] += 1;
                gm_pairs.push(CritPair32 {
                    seq,
                    i,
                    j: k,
                    lcm: l,
                });
                seq += 1;
            }
        }
        for pr in gm_pairs {
            pairs_to_reduce.push((pr.i, pr.j, pr.lcm));
        }
    }

    let pairs_spoly_reduced = pairs_to_reduce.len();
    let non_coprime_total = total_pairs - pairs_coprime;
    let pairs_chain_skipped = non_coprime_total.saturating_sub(pairs_spoly_reduced);

    let mut spoly_nonzero = 0usize;
    for &(i, j, lcm) in &pairs_to_reduce {
        if !idx_gb.spoly_reduces_to_zero(i, j, lcm, &mut map, &mut heap, &mut total_ops) {
            spoly_nonzero += 1;
        }
    }

    let certified = is_reduced && inputs_ok && spoly_nonzero == 0;
    BuchbergerCertReport {
        buchberger_certified: certified,
        is_minimal_and_tail_reduced: is_reduced,
        all_inputs_reduce_to_zero: inputs_ok,
        prune_mode: prune_label,
        basis_size: m_len,
        total_pairs,
        pairs_coprime_skipped: pairs_coprime,
        pairs_chain_skipped,
        pairs_spoly_reduced,
        spoly_nonzero_remainders: spoly_nonzero,
        cert_field_ops: total_ops,
        cert_ms: t0.elapsed().as_secs_f64() * 1e3,
    }
}

// ── Branch-1 PKM (`G_m`-Kummer & `T_2`-Dickson) Systems & `.ms` Parser ──

/// Degree-2 abscissa tower family for PKM solving-degree staircases.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TowerFamily {
    Kummer,
    DicksonT2,
}

impl TowerFamily {
    pub fn name(self) -> &'static str {
        match self {
            Self::Kummer => "kummer",
            Self::DicksonT2 => "dickson_t2",
        }
    }
}

/// Summation presentation for `m`-point Semaev decomposition over a degree-2 tower.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PresentationKind {
    RawChain,
    BalRootSlopeQuad,
}

impl PresentationKind {
    pub fn name(self) -> &'static str {
        match self {
            Self::RawChain => "RAW_Chain_S3",
            Self::BalRootSlopeQuad => "BAL_RootSlopeQuad",
        }
    }
}

/// Tower vs support-matched random-coefficient null control.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ControlKind {
    Tower,
    Null,
}

impl ControlKind {
    pub fn name(self) -> &'static str {
        match self {
            Self::Tower => "tower",
            Self::Null => "null",
        }
    }
}

/// Unified `G_m`-Kummer (`y_{l+1} = y_l^2`) and `T_2`-Dickson (`y_{l+1} = y_l^2 - 2`) tower descriptor.
#[derive(Clone, Debug)]
pub struct PkmTower {
    pub family: TowerFamily,
    pub p: u64,
    pub t: usize,
    pub alpha: u64,
    pub beta: u64,
    pub c_top: u64,
    pub v_abscissae: Vec<u64>,
}

impl PkmTower {
    /// Builds a `G_m`-Kummer tower `V_t = g * mu_{2^t}` (`2^t | (p - 1)`).
    pub fn build_kummer(p: u64, t: usize, g: u64) -> Result<Self, String> {
        let g = g % p;
        if g == 0 {
            return Err("Kummer coset g cannot be 0".into());
        }
        let zeta = gm_primitive_2pow_root(p, t)?;
        let n_v = 1usize << t;
        let mut v = Vec::with_capacity(n_v);
        let mut cur = 1u64;
        for _ in 0..n_v {
            v.push(mulm(g, cur, p));
            cur = mulm(cur, zeta, p);
        }
        v.sort_unstable();
        v.dedup();
        if v.len() != n_v {
            return Err(format!("Kummer V_t collapsed: len={} != {n_v}", v.len()));
        }
        let tw = Self {
            family: TowerFamily::Kummer,
            p,
            t,
            alpha: g,
            beta: 0,
            c_top: 1,
            v_abscissae: v,
        };
        tw.verify_equations();
        Ok(tw)
    }

    /// Deterministically selects a `G_m`-Kummer coset `g` with maximal curve lifts on `curve`.
    pub fn find_good_kummer(curve: &CurveFp, t: usize, seed: u64) -> Result<Self, String> {
        curve.assert_rules();
        let p = curve.p;
        let mut rng = SplitMix64::new(seed ^ ((t as u64) << 24) ^ p);
        let mut best: Option<(usize, Self)> = None;
        for attempt in 0..512u64 {
            let g = if attempt < 64 {
                (attempt + 2) % p
            } else {
                rng.range(2, p)
            };
            if g == 0 {
                continue;
            }
            let tw = Self::build_kummer(p, t, g)?;
            let lifts = tw.factor_base_lifts(curve).len();
            if (t == 2 && lifts == 4) || (t >= 3 && lifts >= 8.min(1 << t)) {
                return Ok(tw);
            }
            if best.as_ref().is_none_or(|(bl, _)| lifts > *bl) {
                best = Some((lifts, tw));
            }
        }
        best.map(|(_, tw)| tw)
            .ok_or_else(|| format!("failed to build Kummer tower on F_{p}"))
    }

    /// Builds a `T_2(F_p)`-Dickson tower `y_{l+1} = y_l^2 - 2`, `y_{t-1}^2 - 2 = c_top`, `x = alpha y_0 + beta`
    /// over a P-256-congruence prime (`p == 7 mod 12`, `v_2(p - 1) == 1`, `2^{t+2} | (p + 1)`).
    pub fn build_dickson_t2(
        p: u64,
        t: usize,
        gamma0: Fp2,
        alpha: u64,
        beta: u64,
    ) -> Result<Self, String> {
        if p % 12 != 7 || (p - 1).is_multiple_of(4) {
            return Err(format!(
                "p={p} must satisfy p == 7 (mod 12) and v_2(p-1) == 1"
            ));
        }
        if t == 0 || !(p + 1).is_multiple_of(1u64 << (t + 2)) {
            return Err(format!("2^{} must divide p + 1 = {}", t + 2, p + 1));
        }
        let alpha = alpha % p;
        let beta = beta % p;
        if alpha == 0 || gamma0.norm(p) != 1 {
            return Err("invalid alpha or gamma0 norm".into());
        }
        let omega_t = t2_primitive_2pow_root(p, t)?;
        let top = gamma0.pow(1u64 << t, p);
        if top == Fp2::ONE || top == Fp2::new(p - 1, 0, p) {
            return Err("ramified Dickson fiber c_top == +-2".into());
        }
        let c_top = top.trace_t2(p);
        let n_v = 1usize << t;
        let mut v = Vec::with_capacity(n_v);
        let mut cur = gamma0;
        for _ in 0..n_v {
            let z0 = cur.trace_t2(p);
            v.push(addm(mulm(alpha, z0, p), beta, p));
            cur = cur.mul(omega_t, p);
        }
        v.sort_unstable();
        v.dedup();
        if v.len() != n_v {
            return Err(format!("Dickson V_t collapsed: len={} != {n_v}", v.len()));
        }
        let tw = Self {
            family: TowerFamily::DicksonT2,
            p,
            t,
            alpha,
            beta,
            c_top,
            v_abscissae: v,
        };
        tw.verify_equations();
        Ok(tw)
    }

    /// Builds nested `T_2`-Dickson [`PkmTower`] instances for `t = 2..=t_max` on `curve`.
    pub fn build_nested_dickson_t2(
        curve: &CurveFp,
        t_max: usize,
    ) -> Result<BTreeMap<usize, Self>, String> {
        curve.assert_rules();
        let p = curve.p;
        let mut best_params: Option<(Fp2, u64, u64)> = None;
        let mut best_l3 = 0usize;

        'search: for g_seed in 1..96u64 {
            let Some(gamma0) = hilbert90_t2(g_seed, p) else {
                continue;
            };
            let top = gamma0.pow(1u64 << t_max, p);
            if top == Fp2::ONE || top == Fp2::new(p - 1, 0, p) || top.u == 0 {
                continue;
            }
            for alpha in [1u64, 2, 3, 5] {
                if alpha >= p {
                    continue;
                }
                for beta in 0..p.min(256) {
                    let Ok(tw2) = Self::build_dickson_t2(p, 2, gamma0, alpha, beta) else {
                        continue;
                    };
                    if tw2.factor_base_lifts(curve).len() < 4 {
                        continue;
                    }
                    let t3 = 3.min(t_max);
                    let Ok(tw3) = Self::build_dickson_t2(p, t3, gamma0, alpha, beta) else {
                        continue;
                    };
                    let l3 = tw3.factor_base_lifts(curve).len();
                    if l3 > best_l3 {
                        best_l3 = l3;
                        best_params = Some((gamma0, alpha, beta));
                    }
                    if (t_max >= 3 && l3 == 8) || (t_max == 2) {
                        break 'search;
                    }
                }
            }
        }

        let (gamma0, alpha, beta) =
            best_params.ok_or_else(|| format!("no valid T_2-Dickson tower over F_{p}"))?;
        let mut map = BTreeMap::new();
        for t in 2..=t_max {
            map.insert(t, Self::build_dickson_t2(p, t, gamma0, alpha, beta)?);
        }
        Ok(map)
    }

    pub fn tower_values(&self, x: u64) -> Vec<u64> {
        let p = self.p;
        let mut y = vec![0u64; self.t];
        y[0] = mulm(subm(x, self.beta, p), invm(self.alpha, p), p);
        for j in 0..(self.t - 1) {
            y[j + 1] = match self.family {
                TowerFamily::Kummer => mulm(y[j], y[j], p),
                TowerFamily::DicksonT2 => subm(mulm(y[j], y[j], p), 2 % p, p),
            };
        }
        y
    }

    #[inline]
    pub fn x_from_y0(&self, y0: u64) -> u64 {
        addm(mulm(self.alpha, y0, self.p), self.beta, self.p)
    }

    pub fn block_equations(&self, n_vars: usize, base_var: usize) -> Vec<MPoly> {
        let p = self.p;
        (0..self.t)
            .map(|j| {
                let yj = MPoly::var(n_vars, base_var + j);
                let sq = yj.mul(&yj, p);
                let top = j + 1 == self.t;
                match (self.family, top) {
                    (TowerFamily::Kummer, false) => {
                        MPoly::var(n_vars, base_var + j + 1).sub(&sq, p)
                    }
                    (TowerFamily::Kummer, true) => {
                        sq.sub(&MPoly::constant(n_vars, self.c_top, p), p)
                    }
                    (TowerFamily::DicksonT2, false) => {
                        let rhs = sq.sub(&MPoly::constant(n_vars, 2 % p, p), p);
                        MPoly::var(n_vars, base_var + j + 1).sub(&rhs, p)
                    }
                    (TowerFamily::DicksonT2, true) => {
                        sq.sub(&MPoly::constant(n_vars, addm(self.c_top, 2 % p, p), p), p)
                    }
                }
            })
            .collect()
    }

    pub fn verify_equations(&self) {
        assert_eq!(self.v_abscissae.len(), 1usize << self.t);
        let eqs = self.block_equations(self.t, 0);
        for &x in &self.v_abscissae {
            let y = self.tower_values(x);
            for (j, eq) in eqs.iter().enumerate() {
                assert_eq!(
                    eq.eval(&y, self.p),
                    0,
                    "{:?} tower eq {j} failed at x={x}",
                    self.family
                );
            }
            if self.family == TowerFamily::DicksonT2 {
                assert_eq!(eval_dickson_2pow(y[0], self.t, self.p), self.c_top);
            }
        }
    }

    pub fn factor_base_lifts(&self, curve: &CurveFp) -> Vec<AffinePt> {
        curve.assert_rules();
        assert_eq!(curve.p, self.p);
        let mut pts: Vec<AffinePt> = self
            .v_abscissae
            .iter()
            .filter_map(|&x| curve.lift_x(x))
            .filter(|pt| !pt.infinity && pt.y != 0)
            .collect();
        pts.sort();
        pts
    }
}

/// Semaev's third summation polynomial `S_3(X_1, X_2, X_3)` on `y^2 = x^3 + a x + b`.
pub fn semaev_s3(x1: &MPoly, x2: &MPoly, x3: &MPoly, a: u64, b: u64, p: u64) -> MPoly {
    let n = x1.n_vars;
    let d = x1.sub(x2, p);
    let t1 = d.mul(&d, p).mul(x3, p).mul(x3, p);
    let s = x1.add(x2, p);
    let pr = x1.mul(x2, p);
    let inner = s
        .mul(&pr.add(&MPoly::constant(n, a, p), p), p)
        .add(&MPoly::constant(n, mulm(2, b, p), p), p);
    let t2 = inner.mul(x3, p).scale(p - (2 % p), p);
    let q = pr.sub(&MPoly::constant(n, a, p), p);
    let t3 = q.mul(&q, p).sub(&s.scale(mulm(4 % p, b, p), p), p);
    t1.add(&t2, p).add(&t3, p)
}

/// Root-slope quadratic split at the balanced root merge `Q_L + Q_R = R = (x_R, y_R)` (`y_R != 0`).
pub fn root_slope_quads(
    ul_t: &MPoly,
    ur_t: &MPoly,
    lam: &MPoly,
    x_r: u64,
    y_r: u64,
    a: u64,
    p: u64,
) -> [MPoly; 2] {
    assert!(!y_r.is_multiple_of(p), "root_slope_quads requires y_R != 0");
    let n = ul_t.n_vars;
    let a2 = mulm(3 % p, x_r, p);
    let a4 = addm(mulm(3 % p, mulm(x_r, x_r, p), p), a, p);
    let q1 = ul_t
        .add(ur_t, p)
        .sub(&lam.mul(lam, p), p)
        .add(&MPoly::constant(n, a2, p), p);
    let q2 = ul_t
        .mul(ur_t, p)
        .sub(&lam.scale(mulm(2 % p, y_r, p), p), p)
        .sub(&MPoly::constant(n, a4, p), p);
    [q1, q2]
}

fn root_slope_lambda_val(u_l: u64, u_r: u64, x_r: u64, y_r: u64, a: u64, p: u64) -> u64 {
    let ul_t = subm(u_l, x_r, p);
    let ur_t = subm(u_r, x_r, p);
    let a4 = addm(mulm(3 % p, mulm(x_r, x_r, p), p), a, p);
    mulm(
        subm(mulm(ul_t, ur_t, p), a4, p),
        invm(mulm(2 % p, y_r, p), p),
        p,
    )
}

/// Constructed Branch-1 PKM polynomial system (`RAW_Chain_S3` or `BAL_RootSlopeQuad`, `Tower` or `Null`).
#[derive(Clone, Debug)]
pub struct BuiltPkmSystem {
    pub family: TowerFamily,
    pub presentation: PresentationKind,
    pub control: ControlKind,
    pub m: usize,
    pub t: usize,
    pub n_vars: usize,
    pub p: u64,
    pub target: AffinePt,
    pub planted: bool,
    pub eqs: Vec<MPoly>,
    pub planted_pts: Option<Vec<AffinePt>>,
    pub planted_sol: Option<Vec<u64>>,
}

/// Computes the `(m - 1)` internal free witness values for `BAL_RootSlopeQuad` on a planted tuple.
pub fn balanced_free_witness(curve: &CurveFp, pts: &[AffinePt], r: AffinePt) -> Option<Vec<u64>> {
    let p = curve.p;
    let a = curve.a;
    let m = pts.len();
    if r.infinity || r.y == 0 {
        return None;
    }
    let add_checked = |p1: AffinePt, p2: AffinePt| -> Option<AffinePt> {
        if p1.infinity || p2.infinity || (p1.x == p2.x && p1.y != p2.y) {
            return None;
        }
        let s = curve.add(p1, p2);
        (!s.infinity).then_some(s)
    };

    match m {
        3 => {
            let q_l = add_checked(pts[0], pts[1])?;
            let q_r = pts[2];
            let tot = add_checked(q_l, q_r)?;
            if tot != r || q_l.x == r.x || q_r.x == r.x {
                return None;
            }
            let u0_t = subm(q_l.x, r.x, p);
            let lam = root_slope_lambda_val(q_l.x, q_r.x, r.x, r.y, a, p);
            Some(vec![u0_t, lam])
        }
        4 => {
            let q_l = add_checked(pts[0], pts[1])?;
            let q_r = add_checked(pts[2], pts[3])?;
            let tot = add_checked(q_l, q_r)?;
            if tot != r {
                return None;
            }
            let ul_t = subm(q_l.x, r.x, p);
            let ur_t = subm(q_r.x, r.x, p);
            let lam = root_slope_lambda_val(q_l.x, q_r.x, r.x, r.y, a, p);
            Some(vec![ul_t, ur_t, lam])
        }
        5 => {
            let q0 = add_checked(pts[0], pts[1])?;
            let q_l = add_checked(q0, pts[2])?;
            let q_r = add_checked(pts[3], pts[4])?;
            let tot = add_checked(q_l, q_r)?;
            if tot != r {
                return None;
            }
            let ul_t = subm(q_l.x, r.x, p);
            let ur_t = subm(q_r.x, r.x, p);
            let lam = root_slope_lambda_val(q_l.x, q_r.x, r.x, r.y, a, p);
            Some(vec![q0.x, ul_t, ur_t, lam])
        }
        6 => {
            let q0 = add_checked(pts[0], pts[1])?;
            let q1 = add_checked(pts[2], pts[3])?;
            let q_l = add_checked(q0, q1)?;
            let q_r = add_checked(pts[4], pts[5])?;
            let tot = add_checked(q_l, q_r)?;
            if tot != r {
                return None;
            }
            let ul_t = subm(q_l.x, r.x, p);
            let ur_t = subm(q_r.x, r.x, p);
            let lam = root_slope_lambda_val(q_l.x, q_r.x, r.x, r.y, a, p);
            Some(vec![q0.x, q1.x, ul_t, ur_t, lam])
        }
        7 => {
            let q0 = add_checked(pts[0], pts[1])?;
            let q1 = add_checked(pts[2], pts[3])?;
            let q_l = add_checked(q0, q1)?;
            let q2 = add_checked(pts[4], pts[5])?;
            let q_r = add_checked(q2, pts[6])?;
            let tot = add_checked(q_l, q_r)?;
            if tot != r {
                return None;
            }
            let ul_t = subm(q_l.x, r.x, p);
            let ur_t = subm(q_r.x, r.x, p);
            let lam = root_slope_lambda_val(q_l.x, q_r.x, r.x, r.y, a, p);
            Some(vec![q0.x, q1.x, q2.x, ul_t, ur_t, lam])
        }
        8 => {
            let q0 = add_checked(pts[0], pts[1])?;
            let q1 = add_checked(pts[2], pts[3])?;
            let q_l = add_checked(q0, q1)?;
            let q3 = add_checked(pts[4], pts[5])?;
            let q4 = add_checked(pts[6], pts[7])?;
            let q_r = add_checked(q3, q4)?;
            let tot = add_checked(q_l, q_r)?;
            if tot != r {
                return None;
            }
            let ul_t = subm(q_l.x, r.x, p);
            let ur_t = subm(q_r.x, r.x, p);
            let lam = root_slope_lambda_val(q_l.x, q_r.x, r.x, r.y, a, p);
            Some(vec![q0.x, q1.x, ul_t, q3.x, q4.x, ur_t, lam])
        }
        _ => None,
    }
}

/// Samples a non-degenerate planted `m`-tuple over `tower` valid on both chain and balanced trees.
pub fn sample_planted_pkm_tuple(
    curve: &CurveFp,
    tower: &PkmTower,
    m: usize,
    seed: u64,
) -> Result<(AffinePt, Vec<AffinePt>), String> {
    curve.assert_rules();
    let lifts = tower.factor_base_lifts(curve);
    if lifts.is_empty() {
        return Err("empty factor base lifts".into());
    }
    let mut rng = SplitMix64::new(seed ^ ((m as u64) << 36) ^ ((tower.t as u64) << 16) ^ curve.p);

    for _attempt in 0..2048 {
        let mut pts = Vec::with_capacity(m);
        if lifts.len() >= m {
            let mut idxs: Vec<usize> = (0..lifts.len()).collect();
            for i in (1..idxs.len()).rev() {
                let j = rng.range(0, (i + 1) as u64) as usize;
                idxs.swap(i, j);
            }
            for &id in &idxs[..m] {
                let mut pt = lifts[id];
                if (rng.next_u64() & 1) == 1 {
                    pt = curve.neg(pt);
                }
                pts.push(pt);
            }
        } else {
            for k in 0..m {
                let base_idx = (k + (rng.next_u64() as usize % lifts.len())) % lifts.len();
                let mut pt = lifts[base_idx];
                if (rng.next_u64() & 1) == 1 {
                    pt = curve.neg(pt);
                }
                pts.push(pt);
            }
        }

        let mut chain_ok = true;
        let mut acc = pts[0];
        for pt in &pts[1..] {
            if acc.x == pt.x && acc.y != pt.y {
                chain_ok = false;
                break;
            }
            acc = curve.add(acc, *pt);
            if acc.infinity {
                chain_ok = false;
                break;
            }
        }
        if !chain_ok || acc.infinity || acc.y == 0 {
            continue;
        }
        let r = acc;
        if pts.iter().any(|pt| pt.x == r.x) {
            continue;
        }
        if m >= 3 && balanced_free_witness(curve, &pts, r).is_none() {
            continue;
        }
        return Ok((r, pts));
    }
    Err(format!(
        "failed to sample non-degenerate planted m={m}, t={} tuple over F_{}",
        tower.t, curve.p
    ))
}

/// Builds the Branch-1 PKM polynomial system for `(curve, tower, presentation, control, m, target)`.
pub fn build_pkm_system(
    curve: &CurveFp,
    tower: &PkmTower,
    presentation: PresentationKind,
    control: ControlKind,
    m: usize,
    target: AffinePt,
    planted_pts: Option<&[AffinePt]>,
    null_seed: u64,
) -> Result<BuiltPkmSystem, String> {
    curve.assert_rules();
    assert_eq!(curve.p, tower.p);
    assert!(m >= 2);
    if target.infinity || target.y == 0 {
        return Err("target must be affine with y_R != 0".into());
    }
    if presentation == PresentationKind::BalRootSlopeQuad && m < 3 {
        return Err("BalRootSlopeQuad requires m >= 3".into());
    }

    let p = curve.p;
    let (a, b) = (curve.a, curve.b);
    let t = tower.t;
    let n_tower = m * t;
    let n_free = match presentation {
        PresentationKind::RawChain => m - 2,
        PresentationKind::BalRootSlopeQuad => m - 1,
    };
    let n_vars = n_tower + n_free;

    let leaf_x = |i: usize| -> MPoly {
        let y0 = MPoly::var(n_vars, i * t);
        let scaled = y0.scale(tower.alpha, p);
        if tower.beta == 0 {
            scaled
        } else {
            scaled.add(&MPoly::constant(n_vars, tower.beta, p), p)
        }
    };
    let free_u = |k: usize| -> MPoly { MPoly::var(n_vars, n_tower + k) };
    let xr_c = MPoly::constant(n_vars, target.x, p);

    let mut sum_eqs: Vec<MPoly> = match presentation {
        PresentationKind::RawChain => {
            if m == 2 {
                vec![semaev_s3(&leaf_x(0), &leaf_x(1), &xr_c, a, b, p)]
            } else {
                let mut v = vec![semaev_s3(&leaf_x(0), &leaf_x(1), &free_u(0), a, b, p)];
                for k in 1..(m - 2) {
                    v.push(semaev_s3(
                        &free_u(k - 1),
                        &leaf_x(k + 1),
                        &free_u(k),
                        a,
                        b,
                        p,
                    ));
                }
                v.push(semaev_s3(&free_u(m - 3), &leaf_x(m - 1), &xr_c, a, b, p));
                v
            }
        }
        PresentationKind::BalRootSlopeQuad => match m {
            3 => {
                let (u0_t, lam) = (free_u(0), free_u(1));
                let x2_t = leaf_x(2).sub(&xr_c, p);
                let [q1, q2] = root_slope_quads(&u0_t, &x2_t, &lam, target.x, target.y, a, p);
                vec![
                    semaev_s3(&leaf_x(0), &leaf_x(1), &u0_t.add(&xr_c, p), a, b, p),
                    q1,
                    q2,
                ]
            }
            4 => {
                let (ul_t, ur_t, lam) = (free_u(0), free_u(1), free_u(2));
                let [q1, q2] = root_slope_quads(&ul_t, &ur_t, &lam, target.x, target.y, a, p);
                vec![
                    semaev_s3(&leaf_x(0), &leaf_x(1), &ul_t.add(&xr_c, p), a, b, p),
                    semaev_s3(&leaf_x(2), &leaf_x(3), &ur_t.add(&xr_c, p), a, b, p),
                    q1,
                    q2,
                ]
            }
            5 => {
                let (u0, ul_t, ur_t, lam) = (free_u(0), free_u(1), free_u(2), free_u(3));
                let [q1, q2] = root_slope_quads(&ul_t, &ur_t, &lam, target.x, target.y, a, p);
                vec![
                    semaev_s3(&leaf_x(0), &leaf_x(1), &u0, a, b, p),
                    semaev_s3(&u0, &leaf_x(2), &ul_t.add(&xr_c, p), a, b, p),
                    semaev_s3(&leaf_x(3), &leaf_x(4), &ur_t.add(&xr_c, p), a, b, p),
                    q1,
                    q2,
                ]
            }
            6 => {
                let (u0, u1, ul_t, ur_t, lam) =
                    (free_u(0), free_u(1), free_u(2), free_u(3), free_u(4));
                let [q1, q2] = root_slope_quads(&ul_t, &ur_t, &lam, target.x, target.y, a, p);
                vec![
                    semaev_s3(&leaf_x(0), &leaf_x(1), &u0, a, b, p),
                    semaev_s3(&leaf_x(2), &leaf_x(3), &u1, a, b, p),
                    semaev_s3(&u0, &u1, &ul_t.add(&xr_c, p), a, b, p),
                    semaev_s3(&leaf_x(4), &leaf_x(5), &ur_t.add(&xr_c, p), a, b, p),
                    q1,
                    q2,
                ]
            }
            7 => {
                let (u0, u1, u2, ul_t, ur_t, lam) = (
                    free_u(0),
                    free_u(1),
                    free_u(2),
                    free_u(3),
                    free_u(4),
                    free_u(5),
                );
                let [q1, q2] = root_slope_quads(&ul_t, &ur_t, &lam, target.x, target.y, a, p);
                vec![
                    semaev_s3(&leaf_x(0), &leaf_x(1), &u0, a, b, p),
                    semaev_s3(&leaf_x(2), &leaf_x(3), &u1, a, b, p),
                    semaev_s3(&u0, &u1, &ul_t.add(&xr_c, p), a, b, p),
                    semaev_s3(&leaf_x(4), &leaf_x(5), &u2, a, b, p),
                    semaev_s3(&u2, &leaf_x(6), &ur_t.add(&xr_c, p), a, b, p),
                    q1,
                    q2,
                ]
            }
            8 => {
                let (u0, u1, ul_t, u3, u4, ur_t, lam) = (
                    free_u(0),
                    free_u(1),
                    free_u(2),
                    free_u(3),
                    free_u(4),
                    free_u(5),
                    free_u(6),
                );
                let [q1, q2] = root_slope_quads(&ul_t, &ur_t, &lam, target.x, target.y, a, p);
                vec![
                    semaev_s3(&leaf_x(0), &leaf_x(1), &u0, a, b, p),
                    semaev_s3(&leaf_x(2), &leaf_x(3), &u1, a, b, p),
                    semaev_s3(&u0, &u1, &ul_t.add(&xr_c, p), a, b, p),
                    semaev_s3(&leaf_x(4), &leaf_x(5), &u3, a, b, p),
                    semaev_s3(&leaf_x(6), &leaf_x(7), &u4, a, b, p),
                    semaev_s3(&u3, &u4, &ur_t.add(&xr_c, p), a, b, p),
                    q1,
                    q2,
                ]
            }
            _ => return Err(format!("BalRootSlopeQuad unsupported for m={m}")),
        },
    };

    let planted_sol = if let Some(pts) = planted_pts {
        assert_eq!(pts.len(), m);
        let mut sol = vec![0u64; n_vars];
        for (i, pt) in pts.iter().enumerate() {
            let tv = tower.tower_values(pt.x);
            sol[(i * t)..((i + 1) * t)].copy_from_slice(&tv);
        }
        match presentation {
            PresentationKind::RawChain => {
                let mut acc = pts[0];
                for k in 0..(m - 2) {
                    acc = curve.add(acc, pts[k + 1]);
                    assert!(!acc.infinity, "planted chain partial sum hit infinity");
                    sol[n_tower + k] = acc.x;
                }
                acc = curve.add(acc, pts[m - 1]);
                assert_eq!(acc, target, "planted tuple does not sum to target");
            }
            PresentationKind::BalRootSlopeQuad => {
                let fw = balanced_free_witness(curve, pts, target)
                    .ok_or_else(|| "planted tuple degenerate on balanced tree".to_string())?;
                sol[n_tower..].copy_from_slice(&fw);
            }
        }
        Some(sol)
    } else {
        None
    };

    if control == ControlKind::Null {
        let mut rng = SplitMix64::new(
            null_seed
                ^ ((m as u64) << 44)
                ^ ((t as u64) << 20)
                ^ (p << 3)
                ^ (planted_pts.is_some() as u64),
        );
        let zero_exp = vec![0u16; n_vars];
        for eq in &mut sum_eqs {
            let mut rnd = MPoly::zero(n_vars);
            for e in eq.terms.keys() {
                rnd.terms.insert(e.clone(), rng.range(1, p));
            }
            if let Some(ref sol) = planted_sol {
                let val = rnd.eval(sol, p);
                let cur_c0 = rnd.terms.get(&zero_exp).copied().unwrap_or(0);
                let new_c0 = subm(cur_c0, val, p);
                if new_c0 == 0 {
                    rnd.terms.remove(&zero_exp);
                } else {
                    rnd.terms.insert(zero_exp.clone(), new_c0);
                }
            }
            *eq = rnd;
        }
    }

    let mut eqs = sum_eqs;
    for i in 0..m {
        eqs.extend(tower.block_equations(n_vars, i * t));
    }

    if let Some(ref sol) = planted_sol {
        for (idx, eq) in eqs.iter().enumerate() {
            let v = eq.eval(sol, p);
            assert_eq!(v, 0, "planted witness failed on eq {idx}: val={v}");
        }
    }

    Ok(BuiltPkmSystem {
        family: tower.family,
        presentation,
        control,
        m,
        t,
        n_vars,
        p,
        target,
        planted: planted_pts.is_some(),
        eqs,
        planted_pts: planted_pts.map(|s| s.to_vec()),
        planted_sol,
    })
}

/// Lifts an algebraically extracted root `sol` of [`BuiltPkmSystem`] (`ControlKind::Tower`)
/// onto `curve` and verifies `sum_{i=0}^{m-1} +-P_i == target`.
pub fn verify_and_lift_pkm_solution(
    curve: &CurveFp,
    tower: &PkmTower,
    m: usize,
    target: AffinePt,
    sol: &[u64],
) -> Option<Vec<AffinePt>> {
    let t = tower.t;
    let mut base_pts = Vec::with_capacity(m);
    for i in 0..m {
        let x = tower.x_from_y0(sol[i * t]);
        if tower.v_abscissae.binary_search(&x).is_err() {
            return None;
        }
        let pt = curve.lift_x(x)?;
        base_pts.push(pt);
    }
    for mask in 0..(1u64 << m) {
        let mut acc = AffinePt::INFINITY;
        let mut signed = Vec::with_capacity(m);
        for (i, &pt) in base_pts.iter().enumerate() {
            let spt = if ((mask >> i) & 1) == 1 {
                curve.neg(pt)
            } else {
                pt
            };
            signed.push(spt);
            acc = curve.add(acc, spt);
        }
        if acc == target {
            return Some(signed);
        }
    }
    None
}

/// Parsed `msolve` `.ms` polynomial system over `F_p`.
#[derive(Clone, Debug)]
pub struct ParsedMsSystem {
    pub var_names: Vec<String>,
    pub p: u64,
    pub eqs: Vec<MPoly>,
}

/// Parses an `msolve`-format `.ms` file into [`ParsedMsSystem`].
pub fn parse_ms_text(text: &str) -> Result<ParsedMsSystem, String> {
    let mut lines = text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'));
    let vars_line = lines.next().ok_or("missing variable header line")?;
    let var_names: Vec<String> = vars_line
        .split(',')
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .collect();
    let n_vars = var_names.len();
    let mut var_idx = BTreeMap::new();
    for (i, name) in var_names.iter().enumerate() {
        var_idx.insert(name.as_str(), i);
    }

    let p_line = lines.next().ok_or("missing characteristic line")?;
    let p: u64 = p_line
        .parse()
        .map_err(|e| format!("invalid prime `{p_line}`: {e}"))?;

    let body: String = lines.collect::<Vec<_>>().join("");
    let mut eqs = Vec::new();
    for raw_poly in body.split(',') {
        let s = raw_poly.trim();
        if s.is_empty() {
            continue;
        }
        let norm = s.replace('-', "+-");
        let mut poly = MPoly::zero(n_vars);
        for raw_term in norm.split('+') {
            let t_str = raw_term.trim();
            if t_str.is_empty() {
                continue;
            }
            let (neg, body_t) = if let Some(rest) = t_str.strip_prefix('-') {
                (true, rest.trim())
            } else {
                (false, t_str)
            };
            let mut coeff = 1u64;
            let mut exps = vec![0u16; n_vars];
            for factor in body_t.split('*') {
                let f = factor.trim();
                if f.is_empty() {
                    continue;
                }
                if f.chars().all(|c| c.is_ascii_digit()) {
                    let c_val: u64 = f.parse().map_err(|e| format!("bad coeff `{f}`: {e}"))?;
                    coeff = mulm(coeff, c_val % p, p);
                } else if let Some((vname, exp_str)) = f.split_once('^') {
                    let idx = *var_idx
                        .get(vname.trim())
                        .ok_or_else(|| format!("unknown var `{vname}`"))?;
                    let e_val: u16 = exp_str
                        .trim()
                        .parse()
                        .map_err(|e| format!("bad exp `{exp_str}`: {e}"))?;
                    exps[idx] += e_val;
                } else {
                    let idx = *var_idx.get(f).ok_or_else(|| format!("unknown var `{f}`"))?;
                    exps[idx] += 1;
                }
            }
            if neg && coeff != 0 {
                coeff = p - coeff;
            }
            if coeff != 0 {
                let slot = poly.terms.entry(exps).or_insert(0);
                *slot = addm(*slot, coeff, p);
            }
        }
        poly.terms.retain(|_, &mut c| c != 0);
        eqs.push(poly);
    }

    Ok(ParsedMsSystem { var_names, p, eqs })
}

// ============================================================================
// Section 5: Deterministic Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    fn curve_from_target_j(p: u64, j_target: u64) -> (u64, u64) {
        let j = j_target % p;
        let denom = subm(1728 % p, j, p);
        let k = mulm(j, invm(denom, p), p);
        (mulm(3 % p, k, p), mulm(2 % p, k, p))
    }

    fn sample_non_fb_unsat_target(
        curve: &CurveFp,
        gen_g: AffinePt,
        tower: &PkmTower,
        seed: u64,
    ) -> AffinePt {
        let mut rng = SplitMix64::new(seed ^ curve.p);
        loop {
            let k = rng.range(50, curve.order_n - 10);
            let r = curve.mul(gen_g, k);
            if !r.infinity && r.y != 0 && tower.v_abscissae.binary_search(&r.x).is_err() {
                return r;
            }
        }
    }

    #[test]
    fn rejects_j0_and_j1728_and_isogenous_curves() {
        let p = 786_433u64;
        // 1. Reject j == 0 (y^2 = x^3 + b)
        assert!(verify_ordinary_non_special_curve(p, 0, 7, None).is_err());
        // 2. Reject j == 1728 (y^2 = x^3 + a x)
        assert!(verify_ordinary_non_special_curve(p, 5, 0, None).is_err());
        // 3. Reject singular Delta == 0 (a = -3, b = 2 => 4(-27) + 27(4) = 0)
        assert!(verify_ordinary_non_special_curve(p, p - 3, 2, None).is_err());
        // 4. Reject 2-isogenous to j == 0 (Phi_2(j, 0) => j == 54_000 mod p)
        let (a_iso0, b_iso0) = curve_from_target_j(p, 54_000);
        assert!(verify_ordinary_non_special_curve(p, a_iso0, b_iso0, None).is_err());
        // 5. Reject 2-isogenous to j == 1728 (Phi_2(j, 1728) => j == 287_496 mod p)
        let (a_iso1728, b_iso1728) = curve_from_target_j(p, 287_496);
        assert!(verify_ordinary_non_special_curve(p, a_iso1728, b_iso1728, None).is_err());
        // 6. Reject oversized factor base |B| >= 0.45 * sqrt(n)
        let (curve, _) = CurveFp::find_a_minus_3_curve(p, 1).expect("ordinary curve");
        assert!(verify_ordinary_non_special_curve(p, curve.a, curve.b, Some(500)).is_err());
        // 7. Accept valid ordinary non-special curve with sub-sqrt factor base
        let cert = verify_ordinary_non_special_curve(p, curve.a, curve.b, Some(64))
            .expect("valid ordinary curve must pass");
        assert!(cert.delta_nonzero && cert.j_not_0_or_1728 && cert.prime_order);
    }

    #[test]
    fn accepts_real_256bit_nist_p256_ordinary_guard() {
        let cert = verify_nist_p256_ordinary_guard().expect("NIST P-256 must pass ordinary guard");
        assert!(cert.delta_nonzero);
        assert!(cert.j_not_0_or_1728);
        assert!(cert.non_2_3_modpoly_isogenous_to_0_1728);
        assert!(cert.non_tate_fp_isogenous_to_0_1728);
        assert!(cert.non_supersingular);
        assert!(cert.non_anomalous);
        assert!(cert.embedding_deg_gt_64);
        assert!(cert.generator_on_curve_and_order_r256);

        let p256 = CurveP256::nist_p256_checked();
        let g2 = p256.add(p256.gen_g, p256.gen_g);
        let g3 = p256.add(g2, p256.gen_g);
        assert_eq!(p256.mul(p256.gen_g, U256::from_u64(3)), g3);
        assert!(p256.mul(p256.gen_g, U256::R).infinity);
    }

    #[test]
    fn kaarelson_m6_pure_ic_recovers_verified_dlog() {
        let (curve, gen_g) =
            CurveFp::find_a_minus_3_curve(1327, 1).expect("ordinary prime-order curve mod 1327");
        curve.assert_rules();
        let secret_x = 719u64 % curve.order_n;
        let target_q = curve.mul(gen_g, secret_x);
        let receipt = solve_kaarelson_m6_pure_ic(&curve, gen_g, target_q, 14, 0x2026_1209_CA60)
            .expect("Kaarelson m=6 Pure-IC solve");
        assert!(receipt.verified_xg_eq_q);
        assert_eq!(receipt.recovered_x, secret_x);
        assert_eq!(curve.mul(gen_g, receipt.recovered_x), target_q);
        assert!(receipt.signed_fb_over_sqrt_n < 0.45);
    }

    #[test]
    fn learn_once_refutation_cone_zero_false_negatives_sat_unsat_parity() {
        let (curve, gen_g) = CurveFp::find_a_minus_3_curve(4159, 1)
            .expect("ordinary P-256-congruence curve mod 4159");
        let towers = build_nested_dickson_t2_towers(&curve, 3).expect("nested T_2-Dickson towers");
        let tw2 = &towers[&2];
        let cfg = WF4Config::default();

        for form in [
            FormulationKind::DicksonT2RRPoleTowerExact,
            FormulationKind::DicksonT2BALRootSlopeQuad,
        ] {
            let param =
                build_parametric_for_tower_fp64(&curve, tw2, 3, form).expect("parametric system");
            let (planted_pts, random_pts) =
                sample_planted_and_random_targets(&curve, gen_g, tw2, 3, 24, 64, 0xE1C0_2026);
            assert!(planted_pts.len() >= 16);

            let mut learned_opt = None;
            let mut eval_start = 0usize;
            for pair_idx in 0..16usize {
                let p0 = random_pts[2 * pair_idx];
                let p1 = random_pts[2 * pair_idx + 1];
                if p0.x == p1.x {
                    continue;
                }
                if let Ok(rt) = learn_raw_f4_trace_2pt(&param, p0.x, p0.y, p1.x, p1.y, &cfg) {
                    learned_opt = Some(rt);
                    eval_start = 2 * pair_idx + 2;
                    break;
                }
            }
            let raw_tr = learned_opt.expect("2-point Stage-0 trace learn");
            let cone_slp = compile_minimal_refutation_cone(&raw_tr);
            assert!(cone_slp.stats.active_cone_rows <= cone_slp.stats.total_macaulay_rows);
            if form == FormulationKind::DicksonT2BALRootSlopeQuad {
                assert!(cone_slp.stats.active_cone_rows < cone_slp.stats.total_macaulay_rows);
            }
            let mut ws = ConeReplayWorkspace::for_slp(&cone_slp);

            // Zero false negatives on planted SAT targets
            for &sat_pt in &planted_pts {
                let (verdict, _) = replay_compiled_slp(&cone_slp, &mut ws, sat_pt.x, sat_pt.y);
                assert!(
                    matches!(verdict, ReplayVerdict::NeedsFallback(_)),
                    "false negative CertifiedUnsat on planted SAT point for {form:?}"
                );
            }

            // Exact soundness against cold F4 on random query targets
            let mut certified_unsat = 0usize;
            for &q_pt in &random_pts[eval_start..(eval_start + 32)] {
                let (verdict, _) = replay_compiled_slp(&cone_slp, &mut ws, q_pt.x, q_pt.y);
                let sys =
                    instantiate_built_system_from_param(&param, &curve, tw2, q_pt).expect("sys");
                let cold = wf4_solve_gb(&sys.eqs, &sys.weights, sys.p, &cfg);
                if matches!(verdict, ReplayVerdict::CertifiedUnsat { .. }) {
                    assert!(
                        cold.metrics.inconsistent,
                        "unsound CertifiedUnsat on decomposable target for {form:?}"
                    );
                    certified_unsat += 1;
                }
            }
            assert!(certified_unsat >= 20);
        }
    }

    #[test]
    fn paired_cold_vs_cone_pure_ic_end_to_end_solve_parity() {
        let (curve, gen_g) =
            CurveFp::find_a_minus_3_curve(607, 1).expect("ordinary P-256-congruence curve mod 607");
        let towers = build_nested_dickson_t2_towers(&curve, 3).expect("nested T_2-Dickson towers");
        let secret_x = 265u64 % curve.order_n;
        let target_q = curve.mul(gen_g, secret_x);

        let (cold_pt, cone_pt) = solve_paired_cold_vs_cone_pure_ic(
            &curve,
            gen_g,
            target_q,
            &towers[&2],
            3,
            FormulationKind::DicksonT2RRPoleTowerExact,
            0x2026_1209_E1E4,
        )
        .expect("paired Cold vs Learn-Once Cone Pure-IC solve (PoleTower)");

        assert!(cold_pt.verified_xg_eq_q && cone_pt.verified_xg_eq_q);
        assert_eq!(cold_pt.recovered_x, secret_x);
        assert_eq!(cone_pt.recovered_x, secret_x);
        assert!(cone_pt.stage0_learn_ops > 0);
        assert!(cone_pt.active_cone_rows <= cone_pt.total_cone_rows);
        assert!(cone_pt.rel_cone_certified_unsat > 0);

        let (cold_bal, cone_bal) = solve_paired_cold_vs_cone_pure_ic(
            &curve,
            gen_g,
            target_q,
            &towers[&2],
            3,
            FormulationKind::DicksonT2BALRootSlopeQuad,
            0x2026_1209_E1E4,
        )
        .expect("paired Cold vs Learn-Once Cone Pure-IC solve (BALRootSlopeQuad)");

        assert!(cold_bal.verified_xg_eq_q && cone_bal.verified_xg_eq_q);
        assert_eq!(cold_bal.recovered_x, secret_x);
        assert_eq!(cone_bal.recovered_x, secret_x);
        assert!(cone_bal.active_cone_rows < cone_bal.total_cone_rows);
        assert!(cone_bal.rel_cone_certified_unsat > 0);
        assert!(cone_bal.total_cold_ops < cold_bal.total_cold_ops);
    }

    #[test]
    fn early_abort_d_minus_1_dirac_delta_socle_zero_refutations() {
        let (curve, gen_g) =
            CurveFp::find_a_minus_3_curve(607, 1).expect("ordinary P-256-congruence curve mod 607");
        let towers = build_nested_dickson_t2_towers(&curve, 3).expect("nested T_2-Dickson towers");
        let report = audit_early_abort_degree_cdf(
            &curve,
            gen_g,
            &towers[&2],
            3,
            FormulationKind::DicksonT2RRPoleTowerExact,
            24,
            8,
            0xEA24_1209,
        )
        .expect("early-abort CDF audit");

        assert_eq!(report.unsat_confirmed, 24);
        assert_eq!(report.sat_confirmed, 8);
        assert_eq!(report.unsat_wdeg_hist.len(), 1);
        assert_eq!(report.early_abort_frac_d_minus_1, 0.0);
        assert_eq!(report.early_abort_frac_u_d_minus_1, 0.0);
    }

    #[test]
    fn branch1_raw_pkm_buchberger_certifies_4_2_and_3_3() {
        let p = 786_433u64;
        let (curve, _) = CurveFp::find_a_minus_3_curve(p, 1).expect("Kummer prime curve");
        let cfg = F4Config::default();

        for (m, t, expected_d) in [(4usize, 2usize, 6u32), (3usize, 3usize, 6u32)] {
            let tower =
                PkmTower::find_good_kummer(&curve, t, 0xB1_2026).expect("build Kummer tower");
            let (target, pts) =
                sample_planted_pkm_tuple(&curve, &tower, m, 0x5A7_2026).expect("planted tuple");
            let sys = build_pkm_system(
                &curve,
                &tower,
                PresentationKind::RawChain,
                ControlKind::Tower,
                m,
                target,
                Some(&pts),
                0x4E55_4C4C,
            )
            .expect("build PKM system");

            let res = f4_solve_grevlex(&sys.eqs, sys.n_vars, p, &cfg);
            assert!(!res.metrics.timed_out && !res.metrics.capped && !res.metrics.inconsistent);
            assert_eq!(res.metrics.solving_degree_max, expected_d);

            let cert = certify_groebner_basis(
                &sys.eqs,
                &res.basis,
                sys.n_vars,
                p,
                CertPruneMode::FirstCriterionOnly,
            );
            assert!(cert.buchberger_certified);
            assert_eq!(cert.spoly_nonzero_remainders, 0);
            assert_eq!(cert.pairs_chain_skipped, 0);

            let (_qdim, sols, _) = extract_fp_solutions_from_gb(&res.basis, sys.n_vars, p);
            assert!(
                sols.iter().any(|s| {
                    verify_and_lift_pkm_solution(&curve, &tower, m, target, s).is_some()
                }),
                "failed to lift algebraic GB witness on ({m}, {t})"
            );
        }
    }

    #[test]
    fn branch1_pkm_5_2_finite_fiber_tower_below_null() {
        let p = 786_433u64;
        let (curve, gen_g) = CurveFp::find_a_minus_3_curve(p, 1).expect("Kummer prime curve");
        let tower = PkmTower::find_good_kummer(&curve, 2, 0x52_2026).expect("Kummer t=2 tower");
        let target = sample_non_fb_unsat_target(&curve, gen_g, &tower, 0x52_9999);
        let cfg = F4Config::default();

        let sys_tower = build_pkm_system(
            &curve,
            &tower,
            PresentationKind::RawChain,
            ControlKind::Tower,
            5,
            target,
            None,
            0x4E55_5201,
        )
        .expect("build (5,2) tower");
        let res_tower = f4_solve_grevlex(&sys_tower.eqs, sys_tower.n_vars, p, &cfg);
        assert!(!res_tower.metrics.timed_out && !res_tower.metrics.capped);
        let cert_tower = certify_groebner_basis(
            &sys_tower.eqs,
            &res_tower.basis,
            sys_tower.n_vars,
            p,
            CertPruneMode::FirstCriterionOnly,
        );
        assert!(cert_tower.buchberger_certified);
        assert_eq!(res_tower.metrics.solving_degree_max, 6);

        let sys_null = build_pkm_system(
            &curve,
            &tower,
            PresentationKind::RawChain,
            ControlKind::Null,
            5,
            target,
            None,
            0x4E55_5201,
        )
        .expect("build (5,2) null");
        let res_null = f4_solve_grevlex(&sys_null.eqs, sys_null.n_vars, p, &cfg);
        assert!(!res_null.metrics.timed_out && !res_null.metrics.capped);
        let cert_null = certify_groebner_basis(
            &sys_null.eqs,
            &res_null.basis,
            sys_null.n_vars,
            p,
            CertPruneMode::FirstCriterionOnly,
        );
        assert!(cert_null.buchberger_certified);
        assert_eq!(res_null.metrics.solving_degree_max, 7);
        assert!(res_tower.metrics.solving_degree_max < res_null.metrics.solving_degree_max);
    }

    #[test]
    fn bal_rootslope_drops_degree_on_4_2() {
        let p = 786_433u64;
        let (curve, _) = CurveFp::find_a_minus_3_curve(p, 1).expect("Kummer prime curve");
        let tower = PkmTower::find_good_kummer(&curve, 2, 0x42_2026).expect("Kummer t=2 tower");
        let (target, pts) =
            sample_planted_pkm_tuple(&curve, &tower, 4, 0x42_5A70).expect("planted (4,2) tuple");
        let cfg = F4Config::default();

        let sys_raw = build_pkm_system(
            &curve,
            &tower,
            PresentationKind::RawChain,
            ControlKind::Tower,
            4,
            target,
            Some(&pts),
            0,
        )
        .expect("raw (4,2)");
        let res_raw = f4_solve_grevlex(&sys_raw.eqs, sys_raw.n_vars, p, &cfg);
        let cert_raw = certify_groebner_basis(
            &sys_raw.eqs,
            &res_raw.basis,
            sys_raw.n_vars,
            p,
            CertPruneMode::FirstCriterionOnly,
        );
        assert!(cert_raw.buchberger_certified);
        assert_eq!(res_raw.metrics.solving_degree_max, 6);

        let sys_bal = build_pkm_system(
            &curve,
            &tower,
            PresentationKind::BalRootSlopeQuad,
            ControlKind::Tower,
            4,
            target,
            Some(&pts),
            0,
        )
        .expect("bal (4,2)");
        let res_bal = f4_solve_grevlex(&sys_bal.eqs, sys_bal.n_vars, p, &cfg);
        let cert_bal = certify_groebner_basis(
            &sys_bal.eqs,
            &res_bal.basis,
            sys_bal.n_vars,
            p,
            CertPruneMode::FirstCriterionOnly,
        );
        assert!(cert_bal.buchberger_certified);
        assert_eq!(res_bal.metrics.solving_degree_max, 5);
        assert!(res_bal.metrics.solving_degree_max < res_raw.metrics.solving_degree_max);
        assert!(res_bal.metrics.field_ops < res_raw.metrics.field_ops);
    }

    #[test]
    fn deployed_prime_dickson_t2_matches_kummer_staircase() {
        let p_k = 786_433u64;
        let p_d = 788_479u64;
        let (curve_k, _) = CurveFp::find_a_minus_3_curve(p_k, 1).expect("Kummer curve");
        let (curve_d, _) = CurveFp::find_a_minus_3_curve(p_d, 1).expect("DicksonT2 curve");
        let dickson_map =
            PkmTower::build_nested_dickson_t2(&curve_d, 3).expect("nested DicksonT2 towers");
        let cfg = F4Config::default();

        for (m, t, expected_d) in [
            (2usize, 2usize, 4u32),
            (2usize, 3usize, 4u32),
            (3usize, 2usize, 5u32),
            (3usize, 3usize, 6u32),
            (4usize, 2usize, 6u32),
        ] {
            let tw_k = PkmTower::find_good_kummer(&curve_k, t, 0xE3_2026).expect("Kummer tower");
            let (tgt_k, pts_k) =
                sample_planted_pkm_tuple(&curve_k, &tw_k, m, 0xE3_1111).expect("Kummer tuple");
            let sys_k = build_pkm_system(
                &curve_k,
                &tw_k,
                PresentationKind::RawChain,
                ControlKind::Tower,
                m,
                tgt_k,
                Some(&pts_k),
                0,
            )
            .expect("Kummer sys");
            let res_k = f4_solve_grevlex(&sys_k.eqs, sys_k.n_vars, p_k, &cfg);
            let cert_k = certify_groebner_basis(
                &sys_k.eqs,
                &res_k.basis,
                sys_k.n_vars,
                p_k,
                CertPruneMode::FirstCriterionOnly,
            );
            assert!(cert_k.buchberger_certified);

            let tw_d = &dickson_map[&t];
            let (tgt_d, pts_d) =
                sample_planted_pkm_tuple(&curve_d, tw_d, m, 0xE3_2222).expect("Dickson tuple");
            let sys_d = build_pkm_system(
                &curve_d,
                tw_d,
                PresentationKind::RawChain,
                ControlKind::Tower,
                m,
                tgt_d,
                Some(&pts_d),
                0,
            )
            .expect("Dickson sys");
            let res_d = f4_solve_grevlex(&sys_d.eqs, sys_d.n_vars, p_d, &cfg);
            let cert_d = certify_groebner_basis(
                &sys_d.eqs,
                &res_d.basis,
                sys_d.n_vars,
                p_d,
                CertPruneMode::FirstCriterionOnly,
            );
            assert!(cert_d.buchberger_certified);

            assert_eq!(res_k.metrics.solving_degree_max, expected_d);
            assert_eq!(
                res_d.metrics.solving_degree_max,
                res_k.metrics.solving_degree_max
            );
        }
    }
}
