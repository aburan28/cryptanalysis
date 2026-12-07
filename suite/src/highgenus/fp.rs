//! Finite fields `F_q`, `q < 2^256`: prime fields `F_p` for odd and even
//! primes, binary fields `F_{2^k}` (`k ≤ 256`) and odd extension fields
//! `F_{p^k}` (`p < 2^64`, `k·⌈log₂ p⌉ ≤ 256`).
//!
//! Elements are [`Fe`] values stored as four little-endian 64-bit limbs:
//! canonical residues in `[0, p)` for a prime field, and for an extension
//! field the coefficients of a polynomial basis packed in fixed-width slots
//! ([`super::fpext`]; for `F_{2^k}` an element is its bit string). `p()` is
//! the characteristic and `q()` the field size. Prime fields have three
//! arithmetic paths, chosen once per field:
//!
//! - `p < 2^32` (the engine's historical range, and still where index
//!   calculus runs): a product of two residues fits in a `u64`, reduced with
//!   a precomputed reciprocal `m = floor(2^64/p)` (Barrett; one conditional
//!   subtraction, no hardware division);
//! - `2^32 ≤ p < 2^64`: `u128` products reduced by division;
//! - `2^64 ≤ p < 2^256`: four-limb Montgomery multiplication (CIOS); a plain
//!   product is `REDC(REDC(a·b)·R²)` with `R = 2^256`, and exponentiation
//!   stays in the Montgomery domain.
//!
//! Large fields serve instance generation, group arithmetic, verification
//! and rho; whether index calculus is feasible there is decided by the
//! caller's cost plan, not here.

use super::HgError;
use num_bigint::BigUint;
use num_traits::{One, ToPrimitive};
use rand::{Rng, RngCore};
use std::cmp::Ordering;
use std::collections::HashMap;
use std::fmt;

// ── Fe: a 256-bit unsigned integer / field element ───────────────────────

/// An unsigned integer below `2^256`, four little-endian 64-bit limbs; as a
/// field element, a canonical residue in `[0, p)`.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct Fe(pub [u64; 4]);

impl Fe {
    pub const ZERO: Fe = Fe([0; 4]);
    pub const ONE: Fe = Fe([1, 0, 0, 0]);

    #[inline(always)]
    pub const fn from_u64(v: u64) -> Fe {
        Fe([v, 0, 0, 0])
    }

    /// The low limb (the whole value when it fits in a `u64`).
    #[inline(always)]
    pub fn lo(self) -> u64 {
        self.0[0]
    }

    #[inline(always)]
    pub fn is_zero(self) -> bool {
        self.0 == [0; 4]
    }

    #[inline(always)]
    pub fn is_one(self) -> bool {
        self.0 == [1, 0, 0, 0]
    }

    #[inline(always)]
    pub fn fits_u64(self) -> bool {
        self.0[1] == 0 && self.0[2] == 0 && self.0[3] == 0
    }

    pub fn to_u64(self) -> Option<u64> {
        self.fits_u64().then_some(self.0[0])
    }

    /// Number of significant bits (`0` for zero).
    pub fn bits(self) -> u32 {
        for i in (0..4).rev() {
            if self.0[i] != 0 {
                return 64 * i as u32 + 64 - self.0[i].leading_zeros();
            }
        }
        0
    }

    #[inline]
    pub fn bit(self, i: u32) -> bool {
        i < 256 && (self.0[(i / 64) as usize] >> (i % 64)) & 1 == 1
    }

    pub fn trailing_zeros(self) -> u32 {
        for i in 0..4 {
            if self.0[i] != 0 {
                return 64 * i as u32 + self.0[i].trailing_zeros();
            }
        }
        256
    }

    pub fn to_biguint(self) -> BigUint {
        let mut bytes = Vec::with_capacity(32);
        for limb in self.0 {
            bytes.extend_from_slice(&limb.to_le_bytes());
        }
        BigUint::from_bytes_le(&bytes)
    }

    /// `None` when `v ≥ 2^256`.
    pub fn from_biguint(v: &BigUint) -> Option<Fe> {
        if v.bits() > 256 {
            return None;
        }
        let digits = v.to_u64_digits();
        let mut l = [0u64; 4];
        for (i, d) in digits.into_iter().enumerate() {
            l[i] = d;
        }
        Some(Fe(l))
    }

    /// Wrapping `a + b` with the carry out.
    #[inline]
    pub fn adc(self, b: Fe) -> (Fe, bool) {
        let mut r = [0u64; 4];
        let mut carry = 0u64;
        for i in 0..4 {
            let s = self.0[i] as u128 + b.0[i] as u128 + carry as u128;
            r[i] = s as u64;
            carry = (s >> 64) as u64;
        }
        (Fe(r), carry != 0)
    }

    /// Wrapping `a − b` with the borrow out.
    #[inline]
    pub fn sbb(self, b: Fe) -> (Fe, bool) {
        let mut r = [0u64; 4];
        let mut borrow = 0u64;
        for i in 0..4 {
            let (d1, o1) = self.0[i].overflowing_sub(b.0[i]);
            let (d2, o2) = d1.overflowing_sub(borrow);
            r[i] = d2;
            borrow = (o1 || o2) as u64;
        }
        (Fe(r), borrow != 0)
    }

    /// `self >> k` for `k < 256`.
    pub fn shr_bits(self, k: u32) -> Fe {
        if k == 0 {
            return self;
        }
        let (w, b) = ((k / 64) as usize, k % 64);
        let mut r = [0u64; 4];
        for i in 0..4 {
            if i + w < 4 {
                r[i] = self.0[i + w] >> b;
                if b > 0 && i + w + 1 < 4 {
                    r[i] |= self.0[i + w + 1] << (64 - b);
                }
            }
        }
        Fe(r)
    }

    /// Parse a decimal or `0x` hexadecimal integer below `2^256`.
    pub fn parse(text: &str) -> Option<Fe> {
        let t = text.trim();
        let v = if let Some(h) = t.strip_prefix("0x").or_else(|| t.strip_prefix("0X")) {
            BigUint::parse_bytes(h.as_bytes(), 16)?
        } else {
            BigUint::parse_bytes(t.as_bytes(), 10)?
        };
        Fe::from_biguint(&v)
    }
}

impl From<u64> for Fe {
    #[inline(always)]
    fn from(v: u64) -> Fe {
        Fe::from_u64(v)
    }
}

impl PartialEq<u64> for Fe {
    #[inline(always)]
    fn eq(&self, other: &u64) -> bool {
        self.0 == [*other, 0, 0, 0]
    }
}

impl Ord for Fe {
    fn cmp(&self, other: &Fe) -> Ordering {
        for i in (0..4).rev() {
            match self.0[i].cmp(&other.0[i]) {
                Ordering::Equal => continue,
                o => return o,
            }
        }
        Ordering::Equal
    }
}

impl PartialOrd for Fe {
    fn partial_cmp(&self, other: &Fe) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl fmt::Display for Fe {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.to_u64() {
            Some(v) => write!(out, "{v}"),
            None => write!(out, "{}", self.to_biguint()),
        }
    }
}

impl fmt::Debug for Fe {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(self, out)
    }
}

/// JSON: a number when it fits in a `u64`, a decimal string otherwise.
impl serde::Serialize for Fe {
    fn serialize<S: serde::Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        match self.to_u64() {
            Some(v) => s.serialize_u64(v),
            None => s.serialize_str(&self.to_biguint().to_string()),
        }
    }
}

// ── u64 helpers ─────────────────────────────────────────────────────────

#[inline(always)]
fn xor(a: Fe, b: Fe) -> Fe {
    Fe([
        a.0[0] ^ b.0[0],
        a.0[1] ^ b.0[1],
        a.0[2] ^ b.0[2],
        a.0[3] ^ b.0[3],
    ])
}

fn mulmod_u128(a: u64, b: u64, n: u64) -> u64 {
    ((a as u128 * b as u128) % n as u128) as u64
}

fn powmod_u128(mut a: u64, mut e: u64, n: u64) -> u64 {
    let mut r = 1 % n;
    a %= n;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod_u128(r, a, n);
        }
        a = mulmod_u128(a, a, n);
        e >>= 1;
    }
    r
}

/// Deterministic Miller-Rabin primality test, exact for every `u64`
/// (bases 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37).
pub fn is_prime_u64(n: u64) -> bool {
    const BASES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    if n < 2 {
        return false;
    }
    for &b in &BASES {
        if n == b {
            return true;
        }
        if n.rem_euclid(b) == 0 {
            return false;
        }
    }
    let s = (n - 1).trailing_zeros();
    let d = (n - 1) >> s;
    'bases: for &b in &BASES {
        let mut x = powmod_u128(b, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mulmod_u128(x, x, n);
            if x == n - 1 {
                continue 'bases;
            }
        }
        return false;
    }
    true
}

/// Smallest prime `>= start` with `prime ≡ residue (mod modulus)` and
/// `prime < 2^32`; `None` if there is none (or `modulus == 0`).
pub fn next_prime_congruent(start: u64, modulus: u64, residue: u64) -> Option<u64> {
    const LIMIT: u64 = 1 << 32;
    if modulus == 0 || start >= LIMIT {
        return None;
    }
    let residue = residue % modulus;
    let adj = (residue + modulus - start % modulus) % modulus;
    let mut c = start.checked_add(adj)?;
    while c < LIMIT {
        if is_prime_u64(c) {
            return Some(c);
        }
        c = c.checked_add(modulus)?;
    }
    None
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Inverse of `a` modulo `n` (`n >= 2`), or `None` if not coprime.
fn modinv_i128(a: u64, n: u64) -> Option<u64> {
    let (mut r0, mut r1) = (n as i128, (a % n) as i128);
    let (mut t0, mut t1) = (0i128, 1i128);
    while r1 != 0 {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (t0, t1) = (t1, t0 - q * t1);
    }
    if r0 != 1 {
        return None;
    }
    Some(t0.rem_euclid(n as i128) as u64)
}

/// Miller–Rabin with 32 fixed and seeded bases for a `BigUint`.
pub fn is_probable_prime(n: &BigUint) -> bool {
    if let Some(v) = n.to_u64() {
        return is_prime_u64(v);
    }
    super::jacobi::is_probable_prime_big(n)
}

// ── Fp ──────────────────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Kind {
    /// `p < 2^32`: Barrett on `u64` products.
    Small,
    /// `2^32 ≤ p < 2^64`: `u128` products.
    Medium,
    /// `p ≥ 2^64`: four-limb Montgomery.
    Wide,
    /// `F_{2^k}`, `k ≥ 2`: carry-less products.
    Binary,
    /// `F_{p^k}`, odd `p < 2^64`, `k ≥ 2`: packed coefficients.
    Ext,
}

/// Field operations counted on the calling thread: every product in `F_q`
/// ([`Fp::mul`], [`Fp::sqr`], [`Fp::mul_add`], the lazily reduced terms of a
/// schoolbook product, exponentiation steps) and every inversion.
///
/// The count is per thread, so it is exact and deterministic for the
/// single-threaded phases (factor base, relations, descent, rho) and does
/// not see work done on rayon workers (point counting, lattice minors).
/// An inversion by Fermat (prime `q ≥ 2^64`) also adds its products to
/// `mul`; the other inversions (extended Euclid, Itoh–Tsujii in `F_{2^k}`,
/// the extension-field inverse) count in `inv` only. Squarings in
/// `F_{2^k}` (Frobenius, square roots, traces) count as products.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize)]
pub struct FieldOps {
    pub mul: u64,
    pub inv: u64,
}

impl FieldOps {
    /// The operations since `earlier` (a snapshot from the same thread).
    pub fn since(self, earlier: FieldOps) -> FieldOps {
        FieldOps {
            mul: self.mul.wrapping_sub(earlier.mul),
            inv: self.inv.wrapping_sub(earlier.inv),
        }
    }

    pub fn plus(self, other: FieldOps) -> FieldOps {
        FieldOps {
            mul: self.mul + other.mul,
            inv: self.inv + other.inv,
        }
    }
}

thread_local! {
    static FIELD_MULS: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
    static FIELD_INVS: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

/// Snapshot of this thread's [`FieldOps`] counters.
pub fn field_ops() -> FieldOps {
    FieldOps {
        mul: FIELD_MULS.with(|c| c.get()),
        inv: FIELD_INVS.with(|c| c.get()),
    }
}

/// Run `f` without charging its field operations to this thread's counters
/// (report formatting, such as a target's `(u, v)`, is not measured work).
pub fn uncounted<T>(f: impl FnOnce() -> T) -> T {
    let before = field_ops();
    let out = f();
    FIELD_MULS.with(|c| c.set(before.mul));
    FIELD_INVS.with(|c| c.set(before.inv));
    out
}

/// Add `n` products to this thread's count.
#[inline(always)]
pub(crate) fn count_muls(n: u64) {
    FIELD_MULS.with(|c| c.set(c.get().wrapping_add(n)));
}

#[inline(always)]
fn count_inv() {
    FIELD_INVS.with(|c| c.set(c.get().wrapping_add(1)));
}

/// A finite field `F_q`, `q = p^k < 2^256` (the name is historical: it
/// began as the prime field).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp {
    /// The characteristic.
    p: Fe,
    /// The field size `p^k`.
    q: Fe,
    /// Extension degree (1 for a prime field).
    k: u32,
    /// Bits per packed coefficient (extension fields).
    w: u32,
    /// Reduction rule `t^k = r(t)` of the modulus (extension fields).
    rmod: Fe,
    kind: Kind,
    /// Small: `floor(2^64 / p)`.
    m: u64,
    /// Small: `2^64 mod p`.
    r64: u64,
    /// Wide: `−p^{-1} mod 2^64`.
    n0: u64,
    /// Wide: `R² mod p`, `R = 2^256`.
    r2: Fe,
}

#[inline(always)]
fn mac(acc: u64, a: u64, b: u64, carry: u64) -> (u64, u64) {
    let t = acc as u128 + a as u128 * b as u128 + carry as u128;
    (t as u64, (t >> 64) as u64)
}

impl Fp {
    /// The field `F_p`; requires `p` prime with `2 <= p < 2^64`,
    /// otherwise `Err(HgError::BadPrime(p))`. See [`Fp::new_big`] for wider
    /// primes.
    pub fn new(p: u64) -> Result<Fp, HgError> {
        if p < 2 || !is_prime_u64(p) {
            return Err(HgError::BadPrime(p.to_string()));
        }
        Ok(Self::build(Fe::from_u64(p)))
    }

    /// The field `F_p` for a prime `p < 2^256` (probable prime by
    /// Miller–Rabin above `2^64`).
    pub fn new_big(p: &BigUint) -> Result<Fp, HgError> {
        let fe = Fe::from_biguint(p).ok_or_else(|| HgError::BadPrime(p.to_string()))?;
        if p < &BigUint::from(2u32) || !is_probable_prime(p) {
            return Err(HgError::BadPrime(p.to_string()));
        }
        Ok(Self::build(fe))
    }

    fn build(p: Fe) -> Fp {
        let mut f = Fp {
            p,
            q: p,
            k: 1,
            w: p.bits(),
            rmod: Fe::ZERO,
            kind: Kind::Small,
            m: 0,
            r64: 0,
            n0: 0,
            r2: Fe::ZERO,
        };
        match p.to_u64() {
            Some(v) if v < (1 << 32) => {
                f.m = ((1u128 << 64) / v as u128) as u64;
                f.r64 = (u64::MAX % v + 1) % v;
            }
            Some(_) => f.kind = Kind::Medium,
            None => {
                f.kind = Kind::Wide;
                // −p^{-1} mod 2^64 by Newton iteration (p odd).
                let p0 = p.0[0];
                let mut inv = 1u64;
                for _ in 0..6 {
                    inv = inv.wrapping_mul(2u64.wrapping_sub(p0.wrapping_mul(inv)));
                }
                f.n0 = inv.wrapping_neg();
                let r2 = (BigUint::one() << 512u32) % p.to_biguint();
                f.r2 = Fe::from_biguint(&r2).expect("below p");
            }
        }
        f
    }

    /// The extension field `F_{p^k}` (`k = 1` gives the prime field):
    /// `F_{2^k}` for `2 ≤ k ≤ 256`, or odd `p < 2^64` with
    /// `k·⌈log₂ p⌉ ≤ 256`. The modulus is the sparsest irreducible the
    /// search in [`super::fpext`] finds.
    pub fn new_ext(p: &BigUint, k: u32) -> Result<Fp, HgError> {
        if k == 1 {
            return Self::new_big(p);
        }
        let bad = || HgError::BadPrime(format!("{p}^{k}"));
        if k == 0 {
            return Err(bad());
        }
        let pv = p.to_u64().ok_or_else(bad)?;
        if !is_prime_u64(pv) {
            return Err(bad());
        }
        let mut f = Self::build(Fe::from_u64(pv));
        f.k = k;
        if pv == 2 {
            if k > 256 {
                return Err(bad());
            }
            f.kind = Kind::Binary;
            f.w = 1;
            f.rmod = super::fpext::binary_modulus_cached(k);
            f.q = if k == 256 {
                // 2^256 does not fit; q is used as 2^k − 1 + 1 only through
                // q_big(), which is exact. Keep the largest value here.
                Fe([u64::MAX; 4])
            } else {
                let mut q = Fe::ZERO;
                q.0[(k / 64) as usize] = 1u64 << (k % 64);
                q
            };
        } else {
            let e = super::fpext::odd_modulus(pv, k).ok_or_else(bad)?;
            f.kind = Kind::Ext;
            f.w = e.w;
            f.rmod = e.r;
            f.q = Fe::from_biguint(&BigUint::from(pv).pow(k)).ok_or_else(bad)?;
        }
        Ok(f)
    }

    /// The characteristic `p`.
    #[inline]
    pub fn p(&self) -> Fe {
        self.p
    }

    /// The field size `q = p^k` (for `F_{2^256}`, `2^256 − 1`; use
    /// [`Fp::q_big`] for exact arithmetic).
    #[inline]
    pub fn q(&self) -> Fe {
        self.q
    }

    /// The field size, exactly.
    pub fn q_big(&self) -> BigUint {
        if self.kind == Kind::Binary {
            BigUint::one() << self.k
        } else {
            self.q.to_biguint()
        }
    }

    /// `q` when it fits in a `u64`.
    pub fn q_u64(&self) -> Option<u64> {
        if self.kind == Kind::Binary && self.k >= 64 {
            None
        } else {
            self.q.to_u64()
        }
    }

    /// `q` as a float (for size estimates).
    pub fn q_f64(&self) -> f64 {
        if self.kind == Kind::Binary {
            2f64.powi(self.k as i32)
        } else {
            self.q.to_biguint().to_f64().unwrap_or(f64::INFINITY)
        }
    }

    /// Extension degree over the prime field.
    #[inline]
    pub fn degree(&self) -> u32 {
        self.k
    }

    /// Whether this is a prime field.
    #[inline]
    pub fn is_prime_field(&self) -> bool {
        self.k == 1
    }

    /// Whether the characteristic is 2.
    #[inline]
    pub fn char_two(&self) -> bool {
        self.p == 2
    }

    /// The modulus as ascending coefficients `m_0 … m_k` (monic), for
    /// reports; `[0, 1]` for a prime field.
    pub fn modulus_coeffs(&self) -> Vec<u64> {
        if self.k == 1 {
            return vec![0, 1];
        }
        let mut r = vec![0u64; self.k as usize];
        super::fpext::unpack(self.rmod, self.k, self.w, &mut r);
        let mut m: Vec<u64> = match self.kind {
            Kind::Binary => r,
            _ => r
                .iter()
                .map(|&v| if v == 0 { 0 } else { self.p.0[0] - v })
                .collect(),
        };
        m.push(1);
        m
    }

    /// A short name: `F_p`, `F_2^k`, `F_p^k`.
    pub fn name(&self) -> String {
        if self.k == 1 {
            format!("F_{}", self.p)
        } else {
            format!("F_{}^{}", self.p, self.k)
        }
    }

    /// The coefficients `c_0 … c_{k−1}` of `a` in the polynomial basis over
    /// the prime field, into `out[..k]` (`k` = [`Fp::degree`]; a prime field
    /// below `2^64` gives `a` itself). Not for primes of `2^64` or more.
    pub(crate) fn prime_coeffs(&self, a: Fe, out: &mut [u64]) {
        match self.kind {
            Kind::Binary | Kind::Ext => super::fpext::unpack(a, self.k, self.w, out),
            Kind::Small | Kind::Medium => out[0] = a.0[0],
            Kind::Wide => panic!("prime_coeffs needs p < 2^64"),
        }
    }
    /// The element with prime-field coefficients `c` (each below `p`), the
    /// inverse of [`Fp::prime_coeffs`].
    pub(crate) fn fe_from_prime_coeffs(&self, c: &[u64]) -> Fe {
        match self.kind {
            Kind::Binary | Kind::Ext => super::fpext::pack(c, self.w),
            Kind::Small | Kind::Medium => Fe::from_u64(c[0]),
            Kind::Wide => panic!("fe_from_prime_coeffs needs p < 2^64"),
        }
    }
    fn odd_ext(&self) -> super::fpext::OddExt {
        super::fpext::OddExt {
            sp: super::fpext::SmallPrime {
                p: self.p.0[0],
                m: self.m,
            },
            k: self.k,
            w: self.w,
            r: self.rmod,
        }
    }

    /// The canonical element for an integer read as packed coefficients:
    /// residues mod `p` for a prime field; each slot mod `p` and bits above
    /// the top slot dropped for an extension field.
    pub fn canon(&self, a: Fe) -> Fe {
        match self.kind {
            Kind::Binary => {
                let mut v = a;
                for b in self.k..256 {
                    v.0[(b / 64) as usize] &= !(1u64 << (b % 64));
                }
                v
            }
            Kind::Ext => self.odd_ext().canon(a),
            _ => {
                if a < self.p {
                    a
                } else {
                    self.reduce_big(&a.to_biguint())
                }
            }
        }
    }

    /// Whether `a` is already canonical.
    pub fn is_canonical(&self, a: Fe) -> bool {
        self.canon(a) == a
    }

    /// The element with index `i` (`0 ≤ i < q`): `i` itself for a prime or
    /// binary field, the base-`p` digits of `i` as coefficients otherwise.
    /// Index 0 is zero, 1 is one.
    pub fn element(&self, i: u64) -> Fe {
        match self.kind {
            Kind::Ext => {
                let p = self.p.0[0];
                let mut c = [0u64; super::fpext::MAX_K];
                let mut v = i;
                let mut n = 0;
                while v > 0 && n < self.k as usize {
                    c[n] = v % p;
                    v /= p;
                    n += 1;
                }
                super::fpext::pack(&c[..n], self.w)
            }
            _ => Fe::from_u64(i),
        }
    }

    /// The index of `a` (inverse of [`Fp::element`]); needs `q < 2^64`.
    pub fn index(&self, a: Fe) -> u64 {
        match self.kind {
            Kind::Ext => {
                let p = self.p.0[0];
                let mut c = [0u64; super::fpext::MAX_K];
                super::fpext::unpack(a, self.k, self.w, &mut c);
                c[..self.k as usize]
                    .iter()
                    .rev()
                    .fold(0u64, |acc, &d| acc.wrapping_mul(p).wrapping_add(d))
            }
            _ => a.0[0],
        }
    }

    /// The `p`-th root `a^{q/p}` (the inverse of the Frobenius `a ↦ a^p`).
    pub fn pth_root(&self, a: Fe) -> Fe {
        match self.kind {
            Kind::Binary => {
                count_muls(u64::from(self.k - 1));
                super::fpext::binary_pow2k(a, self.k - 1, self.k, &self.rmod)
            }
            Kind::Ext => self.pow_big(a, &BigUint::from(self.p.0[0]).pow(self.k - 1)),
            _ => a,
        }
    }

    /// The Frobenius `a ↦ a^p` (the identity on a prime field).
    pub fn frobenius(&self, a: Fe) -> Fe {
        match self.kind {
            Kind::Binary => {
                count_muls(1);
                super::fpext::binary_mul(a, a, self.k, &self.rmod)
            }
            Kind::Ext => self.pow(a, self.p.0[0]),
            _ => a,
        }
    }

    /// The absolute trace `Tr_{F_q/F_2}(a)` in characteristic 2 (`0` or
    /// `1`); panics in odd characteristic.
    pub fn trace2(&self, a: Fe) -> Fe {
        match self.kind {
            Kind::Binary => {
                count_muls(u64::from(self.k));
                super::fpext::binary_trace(a, self.k, &self.rmod)
            }
            _ => {
                assert!(self.p == 2, "trace2 needs characteristic 2");
                a
            }
        }
    }

    /// `p` when it fits in a `u64`.
    #[inline]
    pub fn p_u64(&self) -> Option<u64> {
        self.p.to_u64()
    }

    pub fn p_big(&self) -> BigUint {
        self.p.to_biguint()
    }

    /// `p` as a float (rounded; for size estimates).
    pub fn p_f64(&self) -> f64 {
        self.p_big().to_f64().unwrap_or(f64::INFINITY)
    }

    /// `p` for code that only runs on fields below `2^64` (enumeration,
    /// charts, tables); panics on a wider field.
    pub fn p_small(&self) -> u64 {
        self.p.to_u64().expect("this needs a field with p < 2^64")
    }

    /// Bits of the field size `q` (of `p` for a prime field).
    pub fn bits(&self) -> u32 {
        if self.kind == Kind::Binary {
            self.k + 1
        } else {
            self.q.bits()
        }
    }

    /// Whether `p` is odd.
    #[inline]
    pub fn is_odd(&self) -> bool {
        self.p != 2
    }

    /// Whether the fast `p < 2^32` path is in use.
    #[inline(always)]
    pub fn is_small(&self) -> bool {
        self.kind == Kind::Small
    }

    /// Barrett reduction of any `x < 2^64` (small fields).
    #[inline(always)]
    fn red64(&self, x: u64) -> u64 {
        let p = self.p.0[0];
        let q = ((x as u128 * self.m as u128) >> 64) as u64;
        let r = x - q * p;
        if r >= p {
            r - p
        } else {
            r
        }
    }

    /// Canonical representative of a signed integer.
    pub fn reduce_i64(&self, a: i64) -> Fe {
        match self.p.to_u64() {
            Some(p) => Fe::from_u64((a as i128).rem_euclid(p as i128) as u64),
            None => {
                if a >= 0 {
                    Fe::from_u64(a as u64)
                } else {
                    self.neg(Fe::from_u64(a.unsigned_abs()))
                }
            }
        }
    }

    /// Canonical representative of a `u64`.
    #[inline]
    pub fn reduce_u64(&self, a: u64) -> Fe {
        match self.p.to_u64() {
            Some(p) => Fe::from_u64(a % p),
            None => Fe::from_u64(a),
        }
    }

    /// Canonical representative of a `u128`.
    pub fn reduce_u128(&self, a: u128) -> Fe {
        match self.kind {
            Kind::Small => {
                let hi = self.red64((a >> 64) as u64);
                let t = self.red64(hi * self.r64);
                let lo = self.red64(a as u64);
                Fe::from_u64(self.add_u64(t, lo))
            }
            Kind::Medium | Kind::Binary | Kind::Ext => {
                Fe::from_u64((a % self.p.0[0] as u128) as u64)
            }
            Kind::Wide => self.reduce_big(&BigUint::from(a)),
        }
    }

    /// Canonical representative of an arbitrary non-negative integer.
    pub fn reduce_big(&self, a: &BigUint) -> Fe {
        Fe::from_biguint(&(a % self.p_big())).expect("below p")
    }

    #[inline(always)]
    fn add_u64(&self, a: u64, b: u64) -> u64 {
        let p = self.p.0[0];
        let (s, o) = a.overflowing_add(b);
        if o || s >= p {
            s.wrapping_sub(p)
        } else {
            s
        }
    }

    /// Small-field `a·b + c` on raw residues (`p < 2^32`; no dispatch).
    #[inline(always)]
    pub(crate) fn mul_add_small(&self, a: u64, b: u64, c: u64) -> u64 {
        count_muls(1);
        self.red64(a * b + c)
    }

    /// Small/medium-field `a ± b` on raw residues (`p < 2^64`; no dispatch).
    #[inline(always)]
    pub(crate) fn add_small(&self, a: u64, b: u64) -> u64 {
        self.add_u64(a, b)
    }

    #[inline(always)]
    pub(crate) fn sub_small(&self, a: u64, b: u64) -> u64 {
        let p = self.p.0[0];
        if a >= b {
            a - b
        } else {
            a.wrapping_sub(b).wrapping_add(p)
        }
    }

    /// Whether `p < 2^64` (residues live in the low limb).
    #[inline(always)]
    pub fn is_single_limb(&self) -> bool {
        matches!(self.kind, Kind::Small | Kind::Medium)
    }

    /// `a + b` (canonical inputs).
    #[inline(always)]
    pub fn add(&self, a: impl Into<Fe>, b: impl Into<Fe>) -> Fe {
        let (a, b) = (a.into(), b.into());
        match self.kind {
            Kind::Wide => {
                let (s, carry) = a.adc(b);
                if carry || s >= self.p {
                    s.sbb(self.p).0
                } else {
                    s
                }
            }
            Kind::Binary => xor(a, b),
            Kind::Ext => self.odd_ext().add(a, b),
            _ => Fe::from_u64(self.add_u64(a.0[0], b.0[0])),
        }
    }

    /// `a - b` (canonical inputs).
    #[inline(always)]
    pub fn sub(&self, a: impl Into<Fe>, b: impl Into<Fe>) -> Fe {
        let (a, b) = (a.into(), b.into());
        match self.kind {
            Kind::Wide => {
                let (d, borrow) = a.sbb(b);
                if borrow {
                    d.adc(self.p).0
                } else {
                    d
                }
            }
            Kind::Binary => xor(a, b),
            Kind::Ext => self.odd_ext().sub(a, b),
            _ => {
                let (a, b, p) = (a.0[0], b.0[0], self.p.0[0]);
                Fe::from_u64(if a >= b {
                    a - b
                } else {
                    a.wrapping_sub(b).wrapping_add(p)
                })
            }
        }
    }

    /// `-a` (canonical input).
    #[inline(always)]
    pub fn neg(&self, a: impl Into<Fe>) -> Fe {
        let a = a.into();
        match self.kind {
            Kind::Binary => a,
            Kind::Ext => self.odd_ext().neg(a),
            _ => {
                if a.is_zero() {
                    Fe::ZERO
                } else {
                    self.p.sbb(a).0
                }
            }
        }
    }

    /// Montgomery product `a·b·R^{-1} mod p` (wide fields).
    #[inline]
    fn montmul(&self, a: Fe, b: Fe) -> Fe {
        let p = self.p.0;
        let mut t = [0u64; 6];
        for i in 0..4 {
            let mut carry = 0u64;
            for j in 0..4 {
                let (lo, hi) = mac(t[j], a.0[j], b.0[i], carry);
                t[j] = lo;
                carry = hi;
            }
            let s = t[4] as u128 + carry as u128;
            t[4] = s as u64;
            t[5] = (s >> 64) as u64;
            let m = t[0].wrapping_mul(self.n0);
            let (_, mut carry) = mac(t[0], m, p[0], 0);
            for j in 1..4 {
                let (lo, hi) = mac(t[j], m, p[j], carry);
                t[j - 1] = lo;
                carry = hi;
            }
            let s = t[4] as u128 + carry as u128;
            t[3] = s as u64;
            t[4] = t[5] + (s >> 64) as u64;
        }
        let r = Fe([t[0], t[1], t[2], t[3]]);
        if t[4] != 0 || r >= self.p {
            r.sbb(self.p).0
        } else {
            r
        }
    }

    /// `a * b` (canonical inputs).
    #[inline(always)]
    pub fn mul(&self, a: impl Into<Fe>, b: impl Into<Fe>) -> Fe {
        let (a, b) = (a.into(), b.into());
        count_muls(1);
        match self.kind {
            Kind::Small => Fe::from_u64(self.red64(a.0[0] * b.0[0])),
            Kind::Medium => Fe::from_u64(mulmod_u128(a.0[0], b.0[0], self.p.0[0])),
            Kind::Wide => self.montmul(self.montmul(a, b), self.r2),
            Kind::Binary => super::fpext::binary_mul(a, b, self.k, &self.rmod),
            Kind::Ext => self.odd_ext().mul(a, b),
        }
    }

    /// `a * b + c` (canonical inputs).
    #[inline(always)]
    pub fn mul_add(&self, a: impl Into<Fe>, b: impl Into<Fe>, c: impl Into<Fe>) -> Fe {
        let (a, b, c) = (a.into(), b.into(), c.into());
        match self.kind {
            // (p-1)^2 + (p-1) < 2^64 for p < 2^32.
            Kind::Small => {
                count_muls(1);
                Fe::from_u64(self.red64(a.0[0] * b.0[0] + c.0[0]))
            }
            Kind::Medium => {
                count_muls(1);
                Fe::from_u64(
                    ((a.0[0] as u128 * b.0[0] as u128 + c.0[0] as u128) % self.p.0[0] as u128)
                        as u64,
                )
            }
            Kind::Wide | Kind::Binary | Kind::Ext => self.add(self.mul(a, b), c),
        }
    }

    /// `a^2`.
    #[inline(always)]
    pub fn sqr(&self, a: impl Into<Fe>) -> Fe {
        let a = a.into();
        self.mul(a, a)
    }

    /// `a^e` for an exponent given by its bits, most significant first.
    fn pow_bits(&self, a: Fe, nbits: u32, bit: impl Fn(u32) -> bool) -> Fe {
        if nbits == 0 {
            return self.reduce_u64(1);
        }
        match self.kind {
            Kind::Wide => {
                // In the Montgomery domain: x̃ = x·R. Counted: one product
                // per squaring and per multiplication by `a`.
                let am = self.montmul(a, self.r2);
                let one_m = self.montmul(Fe::ONE, self.r2);
                let mut r = one_m;
                let mut n = 0u64;
                for i in (0..nbits).rev() {
                    r = self.montmul(r, r);
                    n += 1;
                    if bit(i) {
                        r = self.montmul(r, am);
                        n += 1;
                    }
                }
                count_muls(n);
                self.montmul(r, Fe::ONE)
            }
            _ => {
                let mut r = self.reduce_u64(1);
                for i in (0..nbits).rev() {
                    r = self.sqr(r);
                    if bit(i) {
                        r = self.mul(r, a);
                    }
                }
                r
            }
        }
    }

    /// `a^e` (`0^0 = 1`).
    pub fn pow(&self, a: impl Into<Fe>, e: u64) -> Fe {
        let a = a.into();
        self.pow_bits(a, 64 - e.leading_zeros(), |i| (e >> i) & 1 == 1)
    }

    /// `a^e` for a 256-bit exponent.
    pub fn pow_fe(&self, a: Fe, e: Fe) -> Fe {
        self.pow_bits(a, e.bits(), |i| e.bit(i))
    }

    /// `a^e` for an arbitrary exponent.
    pub fn pow_big(&self, a: Fe, e: &BigUint) -> Fe {
        self.pow_bits(a, e.bits() as u32, |i| e.bit(i as u64))
    }

    /// Multiplicative inverse; `None` for `0`.
    pub fn inv(&self, a: impl Into<Fe>) -> Option<Fe> {
        let a = a.into();
        if a.is_zero() {
            return None;
        }
        count_inv();
        match self.kind {
            Kind::Binary => super::fpext::binary_inv(a, self.k, &self.rmod),
            Kind::Ext => self.odd_ext().inv(a),
            _ => match self.p.to_u64() {
                Some(p) => modinv_i128(a.0[0], p).map(Fe::from_u64),
                None => Some(self.pow_fe(a, self.p.sbb(Fe::from_u64(2)).0)),
            },
        }
    }

    /// `a / b`; `None` if `b == 0`.
    pub fn div(&self, a: impl Into<Fe>, b: impl Into<Fe>) -> Option<Fe> {
        let a = a.into();
        self.inv(b).map(|bi| self.mul(a, bi))
    }

    /// `(q − 1)/2` (odd `q`).
    fn half_order(&self) -> Fe {
        self.q.sbb(Fe::ONE).0.shr_bits(1)
    }

    /// Whether `a` is a square (Euler's criterion); `0` and everything in
    /// characteristic 2 are squares.
    pub fn is_square(&self, a: impl Into<Fe>) -> bool {
        let a = a.into();
        if a.is_zero() || self.p == 2 {
            return true;
        }
        self.pow_fe(a, self.half_order()) == Fe::ONE
    }

    /// Legendre symbol `0, 1, -1` (in characteristic 2 returns `0` for
    /// `0` and `1` otherwise).
    pub fn legendre(&self, a: impl Into<Fe>) -> i8 {
        let a = a.into();
        if a.is_zero() {
            0
        } else if self.is_square(a) {
            1
        } else {
            -1
        }
    }

    /// Some square root of `a` (Tonelli-Shanks), or `None` for a
    /// non-square. The root returned is not canonicalised; see
    /// [`Fp::sqrt_canonical`].
    pub fn sqrt(&self, a: impl Into<Fe>) -> Option<Fe> {
        let a = a.into();
        if a.is_zero() {
            return Some(Fe::ZERO);
        }
        if self.kind == Kind::Binary {
            count_muls(u64::from(self.k - 1));
            return Some(super::fpext::binary_pow2k(
                a,
                self.k - 1,
                self.k,
                &self.rmod,
            ));
        }
        if self.p == 2 {
            return Some(a);
        }
        if !self.is_square(a) {
            return None;
        }
        let pm1 = self.q.sbb(Fe::ONE).0;
        if self.q.0[0] & 3 == 3 {
            // (q + 1)/4 = ((q − 1) >> 2) + 1.
            let e = pm1.shr_bits(2).adc(Fe::ONE).0;
            return Some(self.pow_fe(a, e));
        }
        let s = pm1.trailing_zeros();
        let q = pm1.shr_bits(s);
        // A non-square: 2, 3, … in a prime field; t + c in an extension
        // (constants of F_p are all squares in F_{p^k} for even k).
        let mut zi = if self.k == 1 { 2u64 } else { self.p.0[0] };
        let mut z = self.element(zi);
        while self.is_square(z) {
            zi += 1;
            z = self.element(zi);
        }
        let mut c = self.pow_fe(z, q);
        let mut r = self.pow_fe(a, q.adc(Fe::ONE).0.shr_bits(1));
        let mut t = self.pow_fe(a, q);
        let mut m = s;
        while !t.is_one() {
            let mut i = 0;
            let mut tt = t;
            while !tt.is_one() {
                tt = self.sqr(tt);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b);
            }
            r = self.mul(r, b);
            c = self.sqr(b);
            t = self.mul(t, c);
            m = i;
        }
        Some(r)
    }

    /// The smaller of the two square roots, `min(r, p - r)`.
    pub fn sqrt_canonical(&self, a: impl Into<Fe>) -> Option<Fe> {
        let a = a.into();
        self.sqrt(a).map(|r| r.min(self.neg(r)))
    }

    /// A uniformly random element.
    pub fn random(&self, rng: &mut impl RngCore) -> Fe {
        match self.kind {
            Kind::Binary => {
                let mut a = Fe::ZERO;
                for (i, limb) in a.0.iter_mut().enumerate() {
                    let lo = 64 * i as u32;
                    if lo >= self.k {
                        break;
                    }
                    let mut v = rng.next_u64();
                    if self.k - lo < 64 {
                        v &= (1u64 << (self.k - lo)) - 1;
                    }
                    *limb = v;
                }
                return a;
            }
            Kind::Ext => {
                let p = self.p.0[0];
                let c: Vec<u64> = (0..self.k).map(|_| rng.gen_range(0..p)).collect();
                return super::fpext::pack(&c, self.w);
            }
            _ => {}
        }
        match self.p.to_u64() {
            Some(p) => Fe::from_u64(rng.gen_range(0..p)),
            None => {
                let bits = self.p.bits();
                loop {
                    let mut l = [0u64; 4];
                    for (i, limb) in l.iter_mut().enumerate() {
                        let lo_bit = 64 * i as u32;
                        if lo_bit >= bits {
                            break;
                        }
                        let mut v = rng.next_u64();
                        let top = bits - lo_bit;
                        if top < 64 {
                            v &= (1u64 << top) - 1;
                        }
                        *limb = v;
                    }
                    let c = Fe(l);
                    if c < self.p {
                        return c;
                    }
                }
            }
        }
    }

    /// A uniformly random nonzero element (`p = 2` gives `1`).
    pub fn random_nonzero(&self, rng: &mut impl RngCore) -> Fe {
        loop {
            let v = self.random(rng);
            if !v.is_zero() {
                return v;
            }
        }
    }

    /// The small-field characteristic; panics above `2^64`.
    fn small_p(&self, what: &str) -> u64 {
        self.p
            .to_u64()
            .unwrap_or_else(|| panic!("{what} needs p < 2^64"))
    }

    /// A generator of `F_p^*` (the smallest one); factors `p − 1` by trial
    /// division, so it is meant for `p < 2^40` or so.
    pub fn primitive_root(&self) -> Fe {
        let p = self.small_p("primitive_root");
        if p == 2 {
            return Fe::ONE;
        }
        let mut n = p - 1;
        let mut primes = Vec::new();
        let mut q = 2;
        while q * q <= n {
            if n.rem_euclid(q) == 0 {
                primes.push(q);
                while n.rem_euclid(q) == 0 {
                    n /= q;
                }
            }
            q += 1;
        }
        if n > 1 {
            primes.push(n);
        }
        let mut g = 2;
        loop {
            if primes
                .iter()
                .all(|&q| !self.pow(Fe::from_u64(g), (p - 1) / q).is_one())
            {
                return Fe::from_u64(g);
            }
            g += 1;
        }
    }

    /// Discrete log of nonzero `a` to base `g` by baby-step giant-step.
    fn dlog_bsgs(&self, a: Fe, g: Fe) -> Option<u64> {
        let order = self.small_p("dlog") - 1;
        let mut m = (order as f64).sqrt() as u64;
        while m * m < order {
            m += 1;
        }
        let mut table: HashMap<Fe, u64> = HashMap::with_capacity(m as usize);
        let mut cur = Fe::ONE;
        for j in 0..m {
            table.entry(cur).or_insert(j);
            cur = self.mul(cur, g);
        }
        let giant = self.inv(self.pow(g, m))?;
        let mut gamma = a;
        for i in 0..=m {
            if let Some(&j) = table.get(&gamma) {
                return Some((i * m + j) % order);
            }
            gamma = self.mul(gamma, giant);
        }
        None
    }

    /// Some `x` with `x^n = a`, or `None` if none exists (small fields).
    ///
    /// `n = 0` returns `Some(1)` iff `a = 1`. Otherwise, when
    /// `gcd(n, p-1) = 1` this is `a^(n^{-1} mod p-1)`; else a discrete
    /// logarithm of `a` (baby-step giant-step) is solved against `n`.
    pub fn nth_root(&self, a: Fe, n: u64) -> Option<Fe> {
        let p = self.small_p("nth_root");
        if n == 0 {
            return if a.is_one() { Some(Fe::ONE) } else { None };
        }
        if a.is_zero() {
            return Some(Fe::ZERO);
        }
        if p == 2 {
            return Some(Fe::ONE);
        }
        let order = p - 1;
        let nn = n % order;
        let g = gcd_u64(nn, order);
        if g == 1 {
            let e = modinv_i128(nn, order)?;
            return Some(self.pow(a, e));
        }
        let g0 = self.primitive_root();
        let d = self.dlog_bsgs(a, g0)?;
        if d % g != 0 {
            return None;
        }
        let m2 = order / g;
        let x = if m2 == 1 {
            0
        } else {
            let inv = modinv_i128((nn / g) % m2, m2)?;
            ((d / g) as u128 * inv as u128 % m2 as u128) as u64
        };
        Some(self.pow(g0, x))
    }

    /// For `p <= 2^24`: `(g, t)` with `g` a generator, `g^{t[a]} = a` for
    /// `a` in `1..p` and `t[0] = u32::MAX`. `None` for larger `p`.
    pub fn elements_dlog_table(&self) -> Option<(Fe, Vec<u32>)> {
        let p = self.p.to_u64().filter(|&p| p <= (1 << 24))?;
        let g = self.primitive_root();
        let mut t = vec![u32::MAX; p as usize];
        let mut x = Fe::ONE;
        for k in 0..(p - 1) {
            t[x.0[0] as usize] = k as u32;
            x = self.mul(x, g);
        }
        Some((g, t))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    const PRIMES: [u64; 8] = [2, 3, 5, 7, 65537, 2147483647, 4294967291, 1579];
    /// Primes above 2^32 and 2^64 for the medium and wide paths.
    const MEDIUM: [u64; 3] = [4294967311, 18446744073709551557, 1000000000000000003];

    fn fe(v: u64) -> Fe {
        Fe::from_u64(v)
    }

    fn wide_primes() -> Vec<BigUint> {
        [
            // 2^127 − 1, 2^255 − 19, the P-256 prime, a 65-bit prime.
            "170141183460469231731687303715884105727",
            "57896044618658097711785492504343953926634992332820282019728792003956564819949",
            "115792089210356248762697446949407573530086143415290314195533631308867097853951",
            "36893488147419103363",
        ]
        .iter()
        .map(|s| s.parse().unwrap())
        .collect()
    }

    #[test]
    fn bad_primes() {
        for p in [0u64, 1, 4, 9, 561, 4294967297] {
            assert_eq!(Fp::new(p), Err(HgError::BadPrime(p.to_string())));
        }
        assert!(Fp::new(4294967291).is_ok());
        assert!(Fp::new(4294967311).is_ok());
        let not_prime: BigUint = (BigUint::one() << 200u32) + 1u32;
        assert!(Fp::new_big(&not_prime).is_err());
        assert!(Fp::new_big(&(BigUint::one() << 300u32)).is_err());
    }

    #[test]
    fn primality_and_next_prime() {
        let mut sieve = vec![true; 100000];
        sieve[0] = false;
        sieve[1] = false;
        for i in 2..100000 {
            if sieve[i] {
                let mut j = i * i;
                while j < 100000 {
                    sieve[j] = false;
                    j += i;
                }
            }
        }
        for (n, &s) in sieve.iter().enumerate() {
            assert_eq!(is_prime_u64(n as u64), s, "{n}");
        }
        assert!(is_prime_u64(18446744073709551557));
        assert!(!is_prime_u64(18446744073709551557 - 2));
        assert!(!is_prime_u64(3825123056546413051));
        let q = next_prime_congruent(1000, 8, 1).unwrap();
        assert!(is_prime_u64(q) && q >= 1000 && q % 8 == 1);
        for c in 1000..q {
            assert!(c % 8 != 1 || !is_prime_u64(c));
        }
        assert_eq!(next_prime_congruent(10, 1, 0), Some(11));
        assert_eq!(next_prime_congruent(4294967296, 2, 1), None);
        assert_eq!(next_prime_congruent(4294967292, 4, 0), None);
        assert_eq!(next_prime_congruent(5, 0, 0), None);
    }

    #[test]
    fn mul_vs_u128() {
        let mut rng = StdRng::seed_from_u64(1);
        for &p in PRIMES.iter().chain(MEDIUM.iter()) {
            let f = Fp::new(p).unwrap();
            for _ in 0..200_000 {
                let a = rng.gen_range(0..p);
                let b = rng.gen_range(0..p);
                assert_eq!(f.mul(fe(a), fe(b)), mulmod_u128(a, b, p));
            }
            for &a in &[0, 1, p - 1] {
                for &b in &[0, 1, p - 1] {
                    assert_eq!(f.mul(fe(a), fe(b)), mulmod_u128(a, b, p));
                }
            }
        }
    }

    #[test]
    fn wide_arithmetic_matches_biguint() {
        let mut rng = StdRng::seed_from_u64(9);
        for p in wide_primes() {
            let f = Fp::new_big(&p).unwrap();
            for _ in 0..2000 {
                let a = f.random(&mut rng);
                let b = f.random(&mut rng);
                let (ab, bb) = (a.to_biguint(), b.to_biguint());
                assert_eq!(f.add(a, b).to_biguint(), (&ab + &bb) % &p);
                assert_eq!(f.sub(a, b).to_biguint(), (&ab + &p - &bb) % &p);
                assert_eq!(f.mul(a, b).to_biguint(), (&ab * &bb) % &p);
                assert_eq!(f.mul_add(a, b, a).to_biguint(), (&ab * &bb + &ab) % &p);
                assert!(f.add(f.neg(a), a).is_zero());
                let e: u64 = rng.gen();
                assert_eq!(f.pow(a, e).to_biguint(), ab.modpow(&BigUint::from(e), &p));
            }
            // Extremes.
            let pm1 = Fe::from_biguint(&(&p - 1u32)).unwrap();
            assert_eq!(f.mul(pm1, pm1), Fe::ONE);
            assert_eq!(f.add(pm1, Fe::ONE), Fe::ZERO);
        }
    }

    #[test]
    fn arithmetic_and_reductions() {
        let mut rng = StdRng::seed_from_u64(2);
        for &p in PRIMES.iter().chain(MEDIUM.iter()) {
            let f = Fp::new(p).unwrap();
            for _ in 0..2000 {
                let a = f.random(&mut rng);
                let b = f.random(&mut rng);
                let (ai, bi) = (a.lo() as u128, b.lo() as u128);
                assert_eq!(f.add(a, b), ((ai + bi) % p as u128) as u64);
                assert_eq!(f.sub(a, b), ((ai + p as u128 - bi) % p as u128) as u64);
                assert!(f.add(f.neg(a), a).is_zero());
                assert_eq!(f.sqr(a), f.mul(a, a));
                let w: u128 = rng.gen();
                assert_eq!(f.reduce_u128(w), (w % p as u128) as u64);
                let s: i64 = rng.gen();
                assert_eq!(f.reduce_i64(s), (s as i128).rem_euclid(p as i128) as u64);
                assert_eq!(f.reduce_u128(u128::MAX), (u128::MAX % p as u128) as u64);
                assert_eq!(
                    f.reduce_i64(i64::MIN),
                    (i64::MIN as i128).rem_euclid(p as i128) as u64
                );
                assert!(f.pow(a, 0).is_one() || p == 1);
                assert_eq!(f.pow(a, 5), f.mul(f.sqr(f.sqr(a)), a));
            }
        }
    }

    #[test]
    fn inverses() {
        let mut rng = StdRng::seed_from_u64(3);
        for &p in PRIMES.iter().chain(MEDIUM.iter()) {
            let f = Fp::new(p).unwrap();
            assert_eq!(f.inv(Fe::ZERO), None);
            assert_eq!(f.div(Fe::ONE, Fe::ZERO), None);
            for _ in 0..2000 {
                let a = f.random_nonzero(&mut rng);
                let b = f.random_nonzero(&mut rng);
                let ai = f.inv(a).unwrap();
                assert!(f.mul(a, ai).is_one());
                assert_eq!(f.mul(f.div(a, b).unwrap(), b), a);
                if p > 2 {
                    assert_eq!(f.pow(a, p - 2), ai);
                }
            }
        }
        for p in wide_primes() {
            let f = Fp::new_big(&p).unwrap();
            for _ in 0..200 {
                let a = f.random_nonzero(&mut rng);
                assert!(f.mul(a, f.inv(a).unwrap()).is_one());
            }
        }
    }

    #[test]
    fn sqrt_roundtrip() {
        // exhaustively in small fields (including p = 1 mod 4, 1 mod 8, 1 mod 16)
        for &p in &[2u64, 3, 5, 7, 13, 17, 41, 97, 193, 257, 1009, 65537] {
            let f = Fp::new(p).unwrap();
            let mut squares = 0;
            for a in 0..p {
                let a = fe(a);
                match f.sqrt(a) {
                    Some(r) => {
                        assert_eq!(f.sqr(r), a);
                        assert!(f.is_square(a));
                        let c = f.sqrt_canonical(a).unwrap();
                        assert!(c <= f.neg(c) || c.is_zero());
                        assert_eq!(f.sqr(c), a);
                        squares += 1;
                    }
                    None => assert!(!f.is_square(a)),
                }
                if p > 2 {
                    assert_eq!(f.legendre(a) == -1, !f.is_square(a));
                }
            }
            assert_eq!(squares, if p == 2 { 2 } else { (p as usize - 1) / 2 + 1 });
        }
        let mut rng = StdRng::seed_from_u64(4);
        let mut fields: Vec<Fp> = [4294967291u64, 2147483647, 3221225473, 4293918721]
            .iter()
            .chain(MEDIUM.iter())
            .filter(|&&p| is_prime_u64(p))
            .map(|&p| Fp::new(p).unwrap())
            .collect();
        fields.extend(wide_primes().iter().map(|p| Fp::new_big(p).unwrap()));
        // 2^224 − 2^96 + 1 (P-224, p ≡ 1 mod 2^96: a long Tonelli–Shanks).
        let p224: BigUint = "26959946667150639794667015087019630673557916260026308143510066298881"
            .parse()
            .unwrap();
        fields.push(Fp::new_big(&p224).unwrap());
        for f in fields {
            for _ in 0..100 {
                let a = f.random(&mut rng);
                if let Some(r) = f.sqrt(a) {
                    assert_eq!(f.sqr(r), a);
                } else {
                    assert_eq!(f.legendre(a), -1);
                }
                let r = f.random(&mut rng);
                let s = f.sqr(r);
                assert_eq!(f.sqr(f.sqrt(s).unwrap()), s);
            }
        }
    }

    #[test]
    fn primitive_roots_and_tables() {
        for &p in &[
            2u64, 3, 5, 7, 13, 97, 1009, 65537, 1579, 2147483647, 4294967291,
        ] {
            let f = Fp::new(p).unwrap();
            let g = f.primitive_root();
            if p == 2 {
                assert_eq!(g, Fe::ONE);
                continue;
            }
            assert!(f.pow(g, p - 1).is_one());
            let mut n = p - 1;
            let mut q = 2;
            while q * q <= n {
                if n % q == 0 {
                    assert!(!f.pow(g, (p - 1) / q).is_one());
                    while n % q == 0 {
                        n /= q;
                    }
                }
                q += 1;
            }
            if n > 1 {
                assert!(!f.pow(g, (p - 1) / n).is_one());
            }
        }
        let f = Fp::new(65537).unwrap();
        let (g, t) = f.elements_dlog_table().unwrap();
        assert_eq!(t[0], u32::MAX);
        for a in 1..65537u64 {
            assert_eq!(f.pow(g, t[a as usize] as u64), a);
        }
        let f2 = Fp::new(2).unwrap();
        let (g2, t2) = f2.elements_dlog_table().unwrap();
        assert_eq!((g2, t2), (Fe::ONE, vec![u32::MAX, 0]));
        assert!(Fp::new(4294967291).unwrap().elements_dlog_table().is_none());
    }

    #[test]
    fn nth_roots() {
        let mut rng = StdRng::seed_from_u64(5);
        for &p in &[
            2u64, 3, 5, 7, 13, 97, 1009, 65537, 1000003, 4294967291, 2147483647,
        ] {
            let f = Fp::new(p).unwrap();
            for &n in &[1u64, 2, 3, 4, 5, 6, 7, 12, 30, 64, 1 << 20, 1_000_000_007] {
                for _ in 0..6 {
                    let x = f.random(&mut rng);
                    let a = f.pow(x, n);
                    let r = f.nth_root(a, n).expect("root of an n-th power");
                    assert_eq!(f.pow(r, n), a, "p={p} n={n} a={a}");
                }
            }
            if p <= 1009 {
                for n in 1..20u64 {
                    for a in 0..p {
                        let a = fe(a);
                        let exists = (0..p).any(|x| f.pow(fe(x), n) == a);
                        match f.nth_root(a, n) {
                            Some(r) => assert_eq!(f.pow(r, n), a),
                            None => assert!(!exists, "p={p} n={n} a={a}"),
                        }
                    }
                }
            }
        }
        let f = Fp::new(7).unwrap();
        assert_eq!(f.nth_root(Fe::ONE, 0), Some(Fe::ONE));
        assert_eq!(f.nth_root(fe(2), 0), None);
    }

    #[test]
    fn fe_conversions_and_order() {
        let v: BigUint =
            "57896044618658097711785492504343953926634992332820282019728792003956564819949"
                .parse()
                .unwrap();
        let f = Fe::from_biguint(&v).unwrap();
        assert_eq!(f.to_biguint(), v);
        assert_eq!(f.bits(), 255);
        assert_eq!(Fe::parse(&v.to_string()), Some(f));
        assert_eq!(Fe::parse("0x10"), Some(fe(16)));
        assert!(Fe::from_u64(3) < f && f > Fe::from_u64(u64::MAX));
        assert_eq!(f.shr_bits(250).to_biguint(), &v >> 250u32);
        assert_eq!(format!("{f}"), v.to_string());
    }

    /// The counting rules of [`FieldOps`]: one per product, one per
    /// lazily reduced schoolbook term, one per inversion, nothing for
    /// additions; per thread.
    #[test]
    fn field_ops_count_products_and_inversions() {
        let f = Fp::new(1009).unwrap();
        let a = Fe::from_u64(17);
        let b = Fe::from_u64(123);
        let f0 = field_ops();
        let _ = f.add(a, b);
        let _ = f.sub(a, b);
        assert_eq!(field_ops().since(f0), FieldOps::default());
        let _ = f.mul(a, b);
        let _ = f.sqr(a);
        let _ = f.mul_add(a, b, a);
        assert_eq!(field_ops().since(f0), FieldOps { mul: 3, inv: 0 });
        let _ = f.inv(a);
        let _ = f.inv(Fe::ZERO);
        assert_eq!(field_ops().since(f0), FieldOps { mul: 3, inv: 1 });
        // a^13: 4 squarings and 3 multiplications (bits 1101).
        let f1 = field_ops();
        let _ = f.pow(a, 13);
        assert_eq!(field_ops().since(f1).mul, 7);
        // A 3 × 4 schoolbook product has 12 terms.
        let x = super::super::poly::Poly::from_coeffs(vec![1, 2, 3], &f);
        let y = super::super::poly::Poly::from_coeffs(vec![4, 5, 6, 7], &f);
        let f2 = field_ops();
        let _ = x.mul_schoolbook(&y, &f);
        assert_eq!(field_ops().since(f2).mul, 12);
        // Another thread starts from its own count.
        let other = std::thread::spawn(|| {
            let f = Fp::new(1009).unwrap();
            let _ = f.mul(Fe::from_u64(2), Fe::from_u64(3));
            field_ops()
        })
        .join()
        .unwrap();
        assert_eq!(other, FieldOps { mul: 1, inv: 0 });
        // Wide fields: a product counts once (two Montgomery steps inside);
        // a Fermat inversion counts its products as well.
        let big = Fp::new_big(&((BigUint::one() << 127u32) - BigUint::from(1u32))).unwrap();
        let f3 = field_ops();
        let _ = big.mul(a, b);
        assert_eq!(field_ops().since(f3), FieldOps { mul: 1, inv: 0 });
        let f4 = field_ops();
        let _ = big.inv(a);
        let d = field_ops().since(f4);
        assert_eq!(d.inv, 1);
        assert!(d.mul >= 126 && d.mul <= 2 * 127, "{d:?}");
    }
}
