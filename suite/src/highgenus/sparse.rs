//! Sparse logarithm solve modulo a prime `n < 2^256` for the higher-genus
//! index calculus: structured Gaussian elimination with a dense fallback.
//!
//! The system is the one [`super::ic::solve_log_mod_n`] solves,
//! `Σ_P r_{iP} y_P − β_i x ≡ α_i (mod n)`, one row per relation, with the
//! factor-base logarithms `y_P` and the target logarithm `x` unknown. Only
//! `x` is wanted, so a factor-base column is eliminated with the lightest
//! live row that carries it and that row is then dropped: it fixes `y_P`
//! and nothing else. The column with the fewest live rows goes first
//! (Markowitz-lite), which keeps fill-in low while rows stay short. When
//! the live part has become dense — the pivot row is long, or the live
//! rows times their mean length passes a cap — the rest is copied to a
//! dense matrix and finished by ordinary Gaussian elimination. A live row
//! that ends with only the `x` column gives `x`; every such row must
//! agree, or the system is reported inconsistent.
//!
//! Arithmetic runs in one of two rings with the same algorithm: `u64`
//! residues with 128-bit products for `n < 2^64`, and the 256-bit
//! [`Fp`] (Montgomery above `2^64`) for `2^64 ≤ n < 2^256`. The wide ring
//! stores 32 bytes per entry instead of 8, so the dense switch caps scale
//! down by the same factor.
//!
//! The dense solver costs `O(rows · cols²)` whatever the sparsity; rows
//! from line relations carry `≤ g + 2` entries and walk rows a few dozen,
//! so the elimination phase usually removes most columns at a cost of a
//! few multiplications per entry. Multiplications modulo `n` are counted.
//! The caller verifies `x` by a scalar multiplication; this module only
//! solves.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};

use num_bigint::BigUint;
use num_traits::{One, ToPrimitive};
use rand::rngs::StdRng;
use rand::{RngCore, SeedableRng};
use rayon::prelude::*;

use super::fp::{Fe, Fp};
use super::ic::Relation;

/// Counters and shape of one sparse solve.
#[derive(Clone, Debug, Default, PartialEq, Eq, serde::Serialize)]
pub struct SparseStats {
    /// Rows and factor-base columns that entered (columns: those that occur).
    pub rows_in: usize,
    pub columns_in: usize,
    /// Rows removed with a singleton column before elimination.
    pub singleton_rows: usize,
    /// Columns eliminated by sparse pivoting.
    pub eliminated_columns: usize,
    /// Dense core handed to Gaussian elimination (`0 × 0` when none).
    pub dense_rows: usize,
    pub dense_columns: usize,
    /// Multiplications modulo `n` (sparse merges plus the dense phase).
    pub mulmods: u64,
    /// Largest live row length seen.
    pub max_row_len: usize,
    /// Nonzeros in the input matrix before any elimination (sum of input row
    /// lengths); `input_nonzeros / rows_in` is the mean row weight, which sets
    /// the cost of a sparse iterative solve (matrix-vector products).
    pub input_nonzeros: u64,
    /// Rows that ended with only the `x` column, and whether they agreed.
    pub x_rows: usize,
    pub consistent: bool,
    /// Bits of the modulus `n`.
    pub modulus_bits: u32,
    /// Iterative phase (large systems): the square system handed to
    /// Wiedemann's algorithm after structured elimination (`0` when the
    /// dense core or the elimination alone finished).
    pub wiedemann_dim: usize,
    /// Live rows of that system (more than `wiedemann_dim`: solved through
    /// the normal equations).
    pub wiedemann_rows: usize,
    pub wiedemann_nnz: usize,
    pub wiedemann_matvecs: u64,
    pub wiedemann_attempts: u32,
}

/// Result of [`solve_log_sparse`].
#[derive(Clone, Debug)]
pub struct SparseSolve {
    pub x: Option<BigUint>,
    pub stats: SparseStats,
}

/// Residues modulo the prime `n`: what the elimination needs.
trait Ring: Sync {
    type E: Copy + Eq + Send + Sync + std::fmt::Debug;
    /// Bytes per stored element (for the dense switch caps).
    const BYTES: usize;
    fn zero(&self) -> Self::E;
    fn is_zero(&self, a: Self::E) -> bool;
    fn add(&self, a: Self::E, b: Self::E) -> Self::E;
    fn sub(&self, a: Self::E, b: Self::E) -> Self::E;
    fn neg(&self, a: Self::E) -> Self::E;
    fn mul(&self, a: Self::E, b: Self::E) -> Self::E;
    /// Inverse of a nonzero element.
    fn inv(&self, a: Self::E) -> Self::E;
    fn reduce_i64(&self, v: i64) -> Self::E;
    fn reduce_big(&self, v: &BigUint) -> Self::E;
    fn to_big(&self, a: Self::E) -> BigUint;
    fn is_one(&self, a: Self::E) -> bool;
}

/// `Z/n` for `n < 2^64` on `u64` residues.
struct Mod64 {
    n: u64,
}

impl Mod64 {
    fn powmod(&self, mut a: u64, mut e: u64) -> u64 {
        let mut r = 1u64 % self.n;
        a %= self.n;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        r
    }
}

impl Ring for Mod64 {
    type E = u64;
    const BYTES: usize = 8;
    #[inline]
    fn zero(&self) -> u64 {
        0
    }
    #[inline]
    fn is_zero(&self, a: u64) -> bool {
        a == 0
    }
    #[inline]
    fn add(&self, a: u64, b: u64) -> u64 {
        ((a as u128 + b as u128) % self.n as u128) as u64
    }
    #[inline]
    fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            self.n - (b - a)
        }
    }
    #[inline]
    fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.n - a
        }
    }
    #[inline]
    fn mul(&self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.n as u128) as u64
    }
    fn inv(&self, a: u64) -> u64 {
        self.powmod(a, self.n - 2)
    }
    fn reduce_i64(&self, v: i64) -> u64 {
        (v as i128).rem_euclid(self.n as i128) as u64
    }
    fn reduce_big(&self, v: &BigUint) -> u64 {
        (v % self.n).to_u64().expect("below n")
    }
    fn to_big(&self, a: u64) -> BigUint {
        BigUint::from(a)
    }
    #[inline]
    fn is_one(&self, a: u64) -> bool {
        a == 1
    }
}

/// `F_n` for any prime `n < 2^256` on 256-bit residues.
struct ModWide {
    f: Fp,
}

impl Ring for ModWide {
    type E = Fe;
    const BYTES: usize = 32;
    #[inline]
    fn zero(&self) -> Fe {
        Fe::ZERO
    }
    #[inline]
    fn is_zero(&self, a: Fe) -> bool {
        a.is_zero()
    }
    #[inline]
    fn add(&self, a: Fe, b: Fe) -> Fe {
        self.f.add(a, b)
    }
    #[inline]
    fn sub(&self, a: Fe, b: Fe) -> Fe {
        self.f.sub(a, b)
    }
    #[inline]
    fn neg(&self, a: Fe) -> Fe {
        self.f.neg(a)
    }
    #[inline]
    fn mul(&self, a: Fe, b: Fe) -> Fe {
        self.f.mul(a, b)
    }
    fn inv(&self, a: Fe) -> Fe {
        self.f.inv(a).expect("nonzero pivot")
    }
    fn reduce_i64(&self, v: i64) -> Fe {
        self.f.reduce_i64(v)
    }
    fn reduce_big(&self, v: &BigUint) -> Fe {
        self.f.reduce_big(v)
    }
    fn to_big(&self, a: Fe) -> BigUint {
        a.to_biguint()
    }
    #[inline]
    fn is_one(&self, a: Fe) -> bool {
        a.is_one()
    }
}

/// `F_n` for an odd prime `2^64 ≤ n < 2^127` on Montgomery residues
/// (`R = 2^128`): two-limb products instead of the four-limb [`ModWide`].
struct Mod128 {
    n: u128,
    /// `−n^{-1} mod 2^128`.
    ninv: u128,
    /// `R² mod n`.
    r2: u128,
    /// `R mod n` (Montgomery one).
    one: u128,
}

#[inline(always)]
fn mul_wide(a: u128, b: u128) -> (u128, u128) {
    // 128 × 128 → 256 bits as (hi, lo).
    let (a0, a1) = (a as u64 as u128, a >> 64);
    let (b0, b1) = (b as u64 as u128, b >> 64);
    let p00 = a0 * b0;
    let p01 = a0 * b1;
    let p10 = a1 * b0;
    let p11 = a1 * b1;
    let mid = (p00 >> 64) + (p01 as u64 as u128) + (p10 as u64 as u128);
    let lo = (p00 as u64 as u128) | (mid << 64);
    let hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);
    (hi, lo)
}

impl Mod128 {
    fn new(n: &BigUint) -> Option<Mod128> {
        if n.bits() > 127 || n.bits() < 2 || !n.bit(0) {
            return None;
        }
        let n128 = n.to_u128()?;
        // Newton iteration for n^{-1} mod 2^128.
        let mut inv: u128 = 1;
        for _ in 0..7 {
            inv = inv.wrapping_mul(2u128.wrapping_sub(n128.wrapping_mul(inv)));
        }
        let r = (BigUint::one() << 128u32) % n;
        let r2 = (&r * &r) % n;
        Some(Mod128 {
            n: n128,
            ninv: inv.wrapping_neg(),
            r2: r2.to_u128()?,
            one: r.to_u128()?,
        })
    }

    #[inline(always)]
    fn redc(&self, hi: u128, lo: u128) -> u128 {
        let m = lo.wrapping_mul(self.ninv);
        let (mh, ml) = mul_wide(m, self.n);
        let (_, carry) = lo.overflowing_add(ml);
        // hi + mh + carry < 2n < 2^128 since n < 2^127.
        let t = hi + mh + carry as u128;
        if t >= self.n {
            t - self.n
        } else {
            t
        }
    }

    fn pow(&self, mut a: u128, mut e: u128) -> u128 {
        let mut r = self.one;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        r
    }
}

impl Ring for Mod128 {
    type E = u128;
    const BYTES: usize = 16;
    #[inline]
    fn zero(&self) -> u128 {
        0
    }
    #[inline]
    fn is_zero(&self, a: u128) -> bool {
        a == 0
    }
    #[inline]
    fn add(&self, a: u128, b: u128) -> u128 {
        let t = a + b;
        if t >= self.n {
            t - self.n
        } else {
            t
        }
    }
    #[inline]
    fn sub(&self, a: u128, b: u128) -> u128 {
        if a >= b {
            a - b
        } else {
            self.n - (b - a)
        }
    }
    #[inline]
    fn neg(&self, a: u128) -> u128 {
        if a == 0 {
            0
        } else {
            self.n - a
        }
    }
    #[inline]
    fn mul(&self, a: u128, b: u128) -> u128 {
        let (hi, lo) = mul_wide(a, b);
        self.redc(hi, lo)
    }
    fn inv(&self, a: u128) -> u128 {
        self.pow(a, self.n - 2)
    }
    fn reduce_i64(&self, v: i64) -> u128 {
        let m = (v as i128).rem_euclid(self.n as i128) as u128;
        self.mul(m, self.r2)
    }
    fn reduce_big(&self, v: &BigUint) -> u128 {
        let m = (v % self.n).to_u128().expect("below n");
        self.mul(m, self.r2)
    }
    fn to_big(&self, a: u128) -> BigUint {
        BigUint::from(self.redc(0, a))
    }
    #[inline]
    fn is_one(&self, a: u128) -> bool {
        a == self.one
    }
}

/// Little-endian 3-limb (192-bit) helpers for [`Mod192`].
#[inline(always)]
fn ge3(a: &[u64; 3], b: &[u64; 3]) -> bool {
    for i in (0..3).rev() {
        if a[i] != b[i] {
            return a[i] > b[i];
        }
    }
    true
}

#[inline(always)]
fn sub3(a: &[u64; 3], b: &[u64; 3]) -> [u64; 3] {
    let mut r = [0u64; 3];
    let mut borrow = 0u64;
    for i in 0..3 {
        let (d, b1) = a[i].overflowing_sub(b[i]);
        let (d, b2) = d.overflowing_sub(borrow);
        r[i] = d;
        borrow = (b1 | b2) as u64;
    }
    r
}

/// `F_n` for an odd prime `2^127 ≤ n < 2^191` on three-limb Montgomery
/// residues (`R = 2^192`, CIOS reduction): 24-byte elements and fixed
/// three-limb products, instead of the heap-backed four-limb [`ModWide`].
/// This is the linear-algebra ring for the C155 subgroup (155-bit `r`).
struct Mod192 {
    n: [u64; 3],
    n_big: BigUint,
    /// `n − 2`, the Fermat inverse exponent.
    n_minus_2: BigUint,
    /// `−n[0]^{-1} mod 2^64`.
    n0inv: u64,
    /// `R² mod n`.
    r2: [u64; 3],
    /// `R mod n` (Montgomery one).
    one: [u64; 3],
}

impl Mod192 {
    fn new(n: &BigUint) -> Option<Mod192> {
        let bits = n.bits();
        if !(128..=191).contains(&bits) || !n.bit(0) {
            return None;
        }
        let limbs = |v: &BigUint| -> [u64; 3] {
            let d = v.to_u64_digits();
            let mut r = [0u64; 3];
            r[..d.len().min(3)].copy_from_slice(&d[..d.len().min(3)]);
            r
        };
        let n_limbs = limbs(n);
        // Newton iteration for n[0]^{-1} mod 2^64 (6 steps: 1→2→…→64 bits).
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(n_limbs[0].wrapping_mul(inv)));
        }
        let r = (BigUint::one() << 192u32) % n;
        let r2 = (&r * &r) % n;
        Some(Mod192 {
            n: n_limbs,
            n_big: n.clone(),
            n_minus_2: n - 2u32,
            n0inv: inv.wrapping_neg(),
            r2: limbs(&r2),
            one: limbs(&r),
        })
    }

    /// CIOS Montgomery product: `a·b·R^{-1} mod n`, result in `[0, n)`.
    #[inline]
    fn mont_mul(&self, a: [u64; 3], b: [u64; 3]) -> [u64; 3] {
        let nn = self.n;
        let mut t = [0u64; 4]; // three limbs plus one carry limb
        for &bi in &b {
            // t += a · bᵢ
            let mut carry = 0u64;
            for j in 0..3 {
                let s = t[j] as u128 + a[j] as u128 * bi as u128 + carry as u128;
                t[j] = s as u64;
                carry = (s >> 64) as u64;
            }
            let s = t[3] as u128 + carry as u128;
            t[3] = s as u64;
            let t_ext = (s >> 64) as u64;
            // m = t[0]·(−n⁻¹) mod 2^64; t = (t + m·n) >> 64.
            let m = t[0].wrapping_mul(self.n0inv);
            let s0 = t[0] as u128 + m as u128 * nn[0] as u128;
            let mut carry = (s0 >> 64) as u64;
            for j in 1..3 {
                let s = t[j] as u128 + m as u128 * nn[j] as u128 + carry as u128;
                t[j - 1] = s as u64;
                carry = (s >> 64) as u64;
            }
            let s = t[3] as u128 + carry as u128;
            t[2] = s as u64;
            t[3] = t_ext + (s >> 64) as u64;
        }
        let r = [t[0], t[1], t[2]];
        // The CIOS result is < 2n < 2^192, so t[3] = 0 and one subtract suffices.
        if t[3] != 0 || ge3(&r, &nn) {
            sub3(&r, &nn)
        } else {
            r
        }
    }

    fn pow(&self, a: [u64; 3], e: &BigUint) -> [u64; 3] {
        let mut r = self.one;
        let mut base = a;
        for i in 0..e.bits() {
            if e.bit(i) {
                r = self.mont_mul(r, base);
            }
            base = self.mont_mul(base, base);
        }
        r
    }

    fn to_mont(&self, v: &BigUint) -> [u64; 3] {
        let m = v % &self.n_big;
        let d = m.to_u64_digits();
        let mut limbs = [0u64; 3];
        limbs[..d.len().min(3)].copy_from_slice(&d[..d.len().min(3)]);
        self.mont_mul(limbs, self.r2)
    }
}

impl Ring for Mod192 {
    type E = [u64; 3];
    const BYTES: usize = 24;
    #[inline]
    fn zero(&self) -> [u64; 3] {
        [0; 3]
    }
    #[inline]
    fn is_zero(&self, a: [u64; 3]) -> bool {
        a == [0; 3]
    }
    #[inline]
    fn add(&self, a: [u64; 3], b: [u64; 3]) -> [u64; 3] {
        let mut s = [0u64; 3];
        let mut carry = 0u64;
        for i in 0..3 {
            let (v, c1) = a[i].overflowing_add(b[i]);
            let (v, c2) = v.overflowing_add(carry);
            s[i] = v;
            carry = (c1 | c2) as u64;
        }
        // a, b < n < 2^191 ⇒ a+b < 2^192, no carry out of three limbs.
        if ge3(&s, &self.n) {
            sub3(&s, &self.n)
        } else {
            s
        }
    }
    #[inline]
    fn sub(&self, a: [u64; 3], b: [u64; 3]) -> [u64; 3] {
        if ge3(&a, &b) {
            sub3(&a, &b)
        } else {
            sub3(&self.n, &sub3(&b, &a))
        }
    }
    #[inline]
    fn neg(&self, a: [u64; 3]) -> [u64; 3] {
        if a == [0; 3] {
            a
        } else {
            sub3(&self.n, &a)
        }
    }
    #[inline]
    fn mul(&self, a: [u64; 3], b: [u64; 3]) -> [u64; 3] {
        self.mont_mul(a, b)
    }
    fn inv(&self, a: [u64; 3]) -> [u64; 3] {
        self.pow(a, &self.n_minus_2)
    }
    fn reduce_i64(&self, v: i64) -> [u64; 3] {
        // |v| < 2^63 < n, so v mod n is v or n − |v|.
        let mag = [v.unsigned_abs(), 0, 0];
        let m = if v >= 0 { mag } else { sub3(&self.n, &mag) };
        self.mont_mul(m, self.r2)
    }
    fn reduce_big(&self, v: &BigUint) -> [u64; 3] {
        self.to_mont(v)
    }
    fn to_big(&self, a: [u64; 3]) -> BigUint {
        // Leave Montgomery form: a·1·R^{-1} = a·R^{-1}.
        let r = self.mont_mul(a, [1, 0, 0]);
        BigUint::from(r[0]) + (BigUint::from(r[1]) << 64u32) + (BigUint::from(r[2]) << 128u32)
    }
    #[inline]
    fn is_one(&self, a: [u64; 3]) -> bool {
        a == self.one
    }
}

/// A row: sorted `(column, value)` with nonzero values, plus its right side.
#[derive(Clone, Debug)]
struct Row<E> {
    entries: Vec<(u32, E)>,
    rhs: E,
}

impl<E: Copy> Row<E> {
    fn coeff(&self, c: u32) -> Option<E> {
        self.entries
            .binary_search_by_key(&c, |&(j, _)| j)
            .ok()
            .map(|i| self.entries[i].1)
    }
}

/// `target ← target − f · pivot` over sorted sparse rows.
fn axpy<R: Ring>(
    ring: &R,
    target: &Row<R::E>,
    f: R::E,
    pivot: &Row<R::E>,
    mulmods: &mut u64,
) -> Row<R::E> {
    let mut out = Vec::with_capacity(target.entries.len() + pivot.entries.len());
    let (a, b) = (&target.entries, &pivot.entries);
    let (mut i, mut j) = (0, 0);
    while i < a.len() || j < b.len() {
        let take_a = j >= b.len() || (i < a.len() && a[i].0 < b[j].0);
        let take_b = i >= a.len() || (j < b.len() && b[j].0 < a[i].0);
        if take_a {
            out.push(a[i]);
            i += 1;
        } else if take_b {
            *mulmods += 1;
            let v = ring.mul(f, b[j].1);
            if !ring.is_zero(v) {
                out.push((b[j].0, ring.neg(v)));
            }
            j += 1;
        } else {
            *mulmods += 1;
            let v = ring.sub(a[i].1, ring.mul(f, b[j].1));
            if !ring.is_zero(v) {
                out.push((a[i].0, v));
            }
            i += 1;
            j += 1;
        }
    }
    *mulmods += 1;
    let rhs = ring.sub(target.rhs, ring.mul(f, pivot.rhs));
    Row { entries: out, rhs }
}

/// Live entries (at 8 bytes each) above which the rest goes dense; the
/// cap is divided by the element size ratio for wider moduli.
const DENSE_SWITCH_ENTRIES: usize = 40_000_000;
/// A pivot row longer than this, with the live core small enough to fit,
/// sends the rest to the dense phase.
const DENSE_SWITCH_ROW: usize = 400;

/// Columns from which the solve finishes with Wiedemann's algorithm
/// instead of a dense core (`HG_SPARSE_ITERATIVE_MIN` overrides).
pub const ITERATIVE_MIN_COLUMNS: usize = 20_000;

fn iterative_min_columns() -> usize {
    std::env::var("HG_SPARSE_ITERATIVE_MIN")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(ITERATIVE_MIN_COLUMNS)
}

/// Solve for `x = log D₂` from `relations` over `fb_size` factor-base
/// columns, modulo the prime `n < 2^256`. A modulus that is not a prime
/// below `2^256` gives `x = None` and `consistent = false`.
///
/// Systems with at least [`ITERATIVE_MIN_COLUMNS`] columns stop the
/// structured elimination where `live columns × live entries` is smallest
/// and finish the remaining square system with Wiedemann's algorithm
/// (Berlekamp–Massey on `uᵀAⁱb`), verified against every live row.
pub fn solve_log_sparse(relations: &[Relation], fb_size: usize, n: &BigUint) -> SparseSolve {
    solve_log_sparse_with(relations, fb_size, n, iterative_min_columns())
}

/// [`solve_log_sparse`] with an explicit threshold for the iterative finish.
pub fn solve_log_sparse_with(
    relations: &[Relation],
    fb_size: usize,
    n: &BigUint,
    iterative_min: usize,
) -> SparseSolve {
    let iterative = fb_size >= iterative_min;
    let bits = n.bits() as u32;
    let (x, mut stats) = if let Some(n64) = n.to_u64() {
        if n64 < 2 {
            (None, bad_modulus(relations.len()))
        } else {
            let ring = Mod64 { n: n64 };
            let rows = rows_from_relations(&ring, relations, fb_size);
            let (x, s) = solve_core(&ring, rows, fb_size, iterative);
            (x.map(|v| ring.to_big(v)), s)
        }
    } else {
        let prime = crate::highgenus::fp::is_probable_prime(n);
        if let Some(ring) = Mod128::new(n).filter(|_| prime) {
            let rows = rows_from_relations(&ring, relations, fb_size);
            let (x, s) = solve_core(&ring, rows, fb_size, iterative);
            let mut s = s;
            s.modulus_bits = bits;
            return SparseSolve {
                x: x.map(|v| ring.to_big(v)),
                stats: s,
            };
        }
        if let Some(ring) = Mod192::new(n).filter(|_| prime) {
            let rows = rows_from_relations(&ring, relations, fb_size);
            let (x, s) = solve_core(&ring, rows, fb_size, iterative);
            let mut s = s;
            s.modulus_bits = bits;
            return SparseSolve {
                x: x.map(|v| ring.to_big(v)),
                stats: s,
            };
        }
        match Fp::new_big(n) {
            Ok(f) => {
                let ring = ModWide { f };
                let rows = rows_from_relations(&ring, relations, fb_size);
                let (x, s) = solve_core(&ring, rows, fb_size, iterative);
                (x.map(|v| ring.to_big(v)), s)
            }
            Err(_) => (None, bad_modulus(relations.len())),
        }
    };
    stats.modulus_bits = bits;
    SparseSolve { x, stats }
}

/// A relation whose factor-base coefficients are residues modulo `n`,
/// produced by folding a curve automorphism into the columns
/// (`y_{σ^i P} = λ^i y_P`): the entry for the orbit representative carries
/// `Σ c · λ^i mod n`.
#[derive(Clone, Debug)]
pub struct WeightedRelation {
    pub coeffs: Vec<(usize, BigUint)>,
    pub alpha: BigUint,
    pub beta: BigUint,
}

/// [`solve_log_sparse`] for folded relations (coefficients already reduced
/// modulo `n`). `fb_size` is the number of orbit-representative columns.
pub fn solve_log_sparse_weighted(
    relations: &[WeightedRelation],
    fb_size: usize,
    n: &BigUint,
) -> SparseSolve {
    let bits = n.bits() as u32;
    let (x, mut stats) = if let Some(n64) = n.to_u64() {
        if n64 < 2 {
            (None, bad_modulus(relations.len()))
        } else {
            let ring = Mod64 { n: n64 };
            let rows = rows_from_weighted(&ring, relations, fb_size);
            let (x, s) = solve_core(&ring, rows, fb_size, false);
            (x.map(|v| ring.to_big(v)), s)
        }
    } else {
        match Fp::new_big(n) {
            Ok(f) => {
                let ring = ModWide { f };
                let rows = rows_from_weighted(&ring, relations, fb_size);
                let (x, s) = solve_core(&ring, rows, fb_size, false);
                (x.map(|v| ring.to_big(v)), s)
            }
            Err(_) => (None, bad_modulus(relations.len())),
        }
    };
    stats.modulus_bits = bits;
    SparseSolve { x, stats }
}

fn bad_modulus(rows_in: usize) -> SparseStats {
    SparseStats {
        rows_in,
        consistent: false,
        ..Default::default()
    }
}

/// Iterative sparse solve by scalar Wiedemann over `F_n`, as an alternative
/// to the structured Gaussian elimination of [`solve_log_sparse`]. It forms
/// only matrix-vector products on the *original* sparse matrix (no pivoting,
/// no fill-in, no dense core), solving the normal equations `MᵀM u = Mᵀ b`
/// with `M` the relation matrix. Cost is ~`3·ncols` applications of `MᵀM`
/// (two sparse mat-vecs each), i.e. ~`6·ncols·input_nonzeros` multiplications
/// plus an `O(ncols²)` Berlekamp–Massey; it therefore pays for *every* column,
/// unlike the elimination, which cheaply removes the sparse ones and pays the
/// cubic price only on the dense core. On a breakdown (singular projection,
/// `MᵀM` singular) it returns `None` so the caller can fall back to the dense
/// path; the recovered `x` is verified in the group regardless. `[pcc:unverified]`.
pub fn solve_log_wiedemann(relations: &[Relation], fb_size: usize, n: &BigUint) -> SparseSolve {
    let bits = n.bits() as u32;
    let (x, mut stats) = if let Some(n64) = n.to_u64() {
        if n64 < 2 {
            (None, bad_modulus(relations.len()))
        } else {
            let ring = Mod64 { n: n64 };
            let rows = rows_from_relations(&ring, relations, fb_size);
            let (x, s) = wiedemann_core(&ring, &rows, fb_size);
            (x.map(|v| ring.to_big(v)), s)
        }
    } else {
        match Fp::new_big(n) {
            Ok(f) => {
                let ring = ModWide { f };
                let rows = rows_from_relations(&ring, relations, fb_size);
                let (x, s) = wiedemann_core(&ring, &rows, fb_size);
                (x.map(|v| ring.to_big(v)), s)
            }
            Err(_) => (None, bad_modulus(relations.len())),
        }
    };
    stats.modulus_bits = bits;
    SparseSolve { x, stats }
}

/// `A·u`: for each row, `Σ value·u[col]` (length `rows.len()`).
fn mv_a<R: Ring>(ring: &R, rows: &[Row<R::E>], u: &[R::E], mulmods: &mut u64) -> Vec<R::E> {
    rows.iter()
        .map(|r| {
            let mut acc = ring.zero();
            for &(c, v) in &r.entries {
                acc = ring.add(acc, ring.mul(v, u[c as usize]));
            }
            *mulmods += r.entries.len() as u64;
            acc
        })
        .collect()
}

/// `Aᵀ·w`: scatter each row's entries weighted by `w[row]` (length `ncols`).
fn mv_at<R: Ring>(
    ring: &R,
    rows: &[Row<R::E>],
    w: &[R::E],
    ncols: usize,
    mulmods: &mut u64,
) -> Vec<R::E> {
    let mut out = vec![ring.zero(); ncols];
    for (i, r) in rows.iter().enumerate() {
        let wi = w[i];
        if ring.is_zero(wi) {
            continue;
        }
        for &(c, v) in &r.entries {
            out[c as usize] = ring.add(out[c as usize], ring.mul(v, wi));
        }
        *mulmods += r.entries.len() as u64;
    }
    out
}

/// `(AᵀA)·u` via two sparse mat-vecs.
fn mv_ata<R: Ring>(
    ring: &R,
    rows: &[Row<R::E>],
    u: &[R::E],
    ncols: usize,
    mulmods: &mut u64,
) -> Vec<R::E> {
    let au = mv_a(ring, rows, u, mulmods);
    mv_at(ring, rows, &au, ncols, mulmods)
}

fn dot<R: Ring>(ring: &R, a: &[R::E], b: &[R::E], mulmods: &mut u64) -> R::E {
    let mut acc = ring.zero();
    for (&x, &y) in a.iter().zip(b) {
        acc = ring.add(acc, ring.mul(x, y));
    }
    *mulmods += a.len() as u64;
    acc
}

/// Berlekamp–Massey over `F`: shortest connection polynomial
/// `c = [1, c₁, …, c_L]` with `Σ_{j=0}^{L} c_j·s_{i-j} = 0` for `i ≥ L`.
/// Mulmod-counting variant used by the full iterative [`solve_log_wiedemann`]
/// diagnostic arm (distinct from the dense-core finish's `berlekamp_massey`).
fn berlekamp_massey_counted<R: Ring>(ring: &R, s: &[R::E], mulmods: &mut u64) -> Vec<R::E> {
    let one = ring.reduce_i64(1);
    let mut c = vec![one];
    let mut b = vec![one];
    let mut ll = 0usize;
    let mut m = 1usize;
    let mut bb = one;
    for i in 0..s.len() {
        let mut d = s[i];
        for j in 1..=ll {
            d = ring.add(d, ring.mul(c[j], s[i - j]));
        }
        *mulmods += ll as u64;
        if ring.is_zero(d) {
            m += 1;
        } else if 2 * ll <= i {
            let t = c.clone();
            let coef = ring.mul(d, ring.inv(bb));
            if c.len() < b.len() + m {
                c.resize(b.len() + m, ring.zero());
            }
            for (k, &bk) in b.iter().enumerate() {
                c[k + m] = ring.sub(c[k + m], ring.mul(coef, bk));
            }
            *mulmods += b.len() as u64;
            ll = i + 1 - ll;
            b = t;
            bb = d;
            m = 1;
        } else {
            let coef = ring.mul(d, ring.inv(bb));
            if c.len() < b.len() + m {
                c.resize(b.len() + m, ring.zero());
            }
            for (k, &bk) in b.iter().enumerate() {
                c[k + m] = ring.sub(c[k + m], ring.mul(coef, bk));
            }
            *mulmods += b.len() as u64;
            m += 1;
        }
    }
    c.truncate(ll + 1);
    c
}

fn wiedemann_core<R: Ring>(
    ring: &R,
    rows: &[Row<R::E>],
    fb_size: usize,
) -> (Option<R::E>, SparseStats) {
    let ncols = fb_size + 1;
    let mut stats = SparseStats {
        rows_in: rows.len(),
        input_nonzeros: rows.iter().map(|r| r.entries.len() as u64).sum(),
        columns_in: {
            let mut seen = vec![false; fb_size];
            for r in rows {
                for &(c, _) in &r.entries {
                    if (c as usize) < fb_size {
                        seen[c as usize] = true;
                    }
                }
            }
            seen.iter().filter(|&&b| b).count()
        },
        consistent: true,
        ..Default::default()
    };
    let mut mm = 0u64;
    // Right side b' = Aᵀ·rhs of the normal equations.
    let rhs_vec: Vec<R::E> = rows.iter().map(|r| r.rhs).collect();
    let bprime = mv_at(ring, rows, &rhs_vec, ncols, &mut mm);
    // A pseudo-random projection (splitmix64 → field), deterministic.
    let mut z = 0x1234_5678_9abc_def0u64;
    let mut next = || {
        z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut x = z;
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        x ^ (x >> 31)
    };
    let proj: Vec<R::E> = (0..ncols).map(|_| ring.reduce_i64(next() as i64)).collect();
    // Scalar Krylov sequence s_k = proj·(MᵀM)^k b', k = 0..2·ncols.
    let mut cur = bprime.clone();
    let mut seq = Vec::with_capacity(2 * ncols + 1);
    for _ in 0..(2 * ncols) {
        seq.push(dot(ring, &proj, &cur, &mut mm));
        cur = mv_ata(ring, rows, &cur, ncols, &mut mm);
    }
    let c = berlekamp_massey_counted(ring, &seq, &mut mm);
    let l = c.len() - 1;
    stats.max_row_len = l; // reuse: Krylov / min-poly degree
    stats.eliminated_columns = 0;
    // Solution: u = -c_L^{-1} · Σ_{t=0}^{L-1} c_t (MᵀM)^{L-1-t} b' (Horner).
    if l == 0 || ring.is_zero(c[l]) {
        stats.consistent = false;
        stats.mulmods = mm;
        return (None, stats);
    }
    let mut acc = bprime.clone(); // c[0] = 1
    for &ck in c.iter().take(l).skip(1) {
        acc = mv_ata(ring, rows, &acc, ncols, &mut mm);
        for (a, &bp) in acc.iter_mut().zip(&bprime) {
            *a = ring.add(*a, ring.mul(ck, bp));
            mm += 1;
        }
    }
    let scale = ring.neg(ring.inv(c[l]));
    let u: Vec<R::E> = acc.iter().map(|&a| ring.mul(scale, a)).collect();
    mm += u.len() as u64;
    // Verify the normal-equation solution: (MᵀM) u == b'.
    let check = mv_ata(ring, rows, &u, ncols, &mut mm);
    let ok = check.iter().zip(&bprime).all(|(&a, &b)| a == b);
    stats.mulmods = mm;
    if !ok {
        stats.consistent = false;
        return (None, stats);
    }
    stats.x_rows = 1;
    (Some(u[fb_size]), stats)
}

/// Build the solver rows for ordinary relations (integer factor-base
/// coefficients, reduced modulo `n`).
fn rows_from_relations<R: Ring>(
    ring: &R,
    relations: &[Relation],
    fb_size: usize,
) -> Vec<Row<R::E>> {
    let xcol = fb_size as u32;
    relations
        .iter()
        .map(|r| {
            let mut m = BTreeMap::<u32, R::E>::new();
            for &(i, c) in &r.coeffs {
                let e = m.entry(i as u32).or_insert_with(|| ring.zero());
                *e = ring.add(*e, ring.reduce_i64(c));
            }
            let beta = ring.reduce_big(&r.beta);
            if !ring.is_zero(beta) {
                let e = m.entry(xcol).or_insert_with(|| ring.zero());
                *e = ring.sub(*e, beta);
            }
            Row {
                entries: m.into_iter().filter(|&(_, v)| !ring.is_zero(v)).collect(),
                rhs: ring.reduce_big(&r.alpha),
            }
        })
        .collect()
}

/// Build the solver rows for folded relations, whose factor-base
/// coefficients are residues modulo `n` (an automorphism multiplier
/// `λ^i` has been folded in).
fn rows_from_weighted<R: Ring>(
    ring: &R,
    relations: &[WeightedRelation],
    fb_size: usize,
) -> Vec<Row<R::E>> {
    let xcol = fb_size as u32;
    relations
        .iter()
        .map(|r| {
            let mut m = BTreeMap::<u32, R::E>::new();
            for (i, c) in &r.coeffs {
                let e = m.entry(*i as u32).or_insert_with(|| ring.zero());
                *e = ring.add(*e, ring.reduce_big(c));
            }
            let beta = ring.reduce_big(&r.beta);
            if !ring.is_zero(beta) {
                let e = m.entry(xcol).or_insert_with(|| ring.zero());
                *e = ring.sub(*e, beta);
            }
            Row {
                entries: m.into_iter().filter(|&(_, v)| !ring.is_zero(v)).collect(),
                rhs: ring.reduce_big(&r.alpha),
            }
        })
        .collect()
}

fn solve_core<R: Ring>(
    ring: &R,
    rows: Vec<Row<R::E>>,
    fb_size: usize,
    iterative: bool,
) -> (Option<R::E>, SparseStats) {
    let mut stats = SparseStats {
        rows_in: rows.len(),
        input_nonzeros: rows.iter().map(|r| r.entries.len() as u64).sum(),
        consistent: true,
        ..Default::default()
    };
    let switch_entries = DENSE_SWITCH_ENTRIES * 8 / R::BYTES;
    let xcol = fb_size as u32;
    let mut rows = rows;
    let mut alive: Vec<bool> = rows.iter().map(|r| !r.entries.is_empty()).collect();
    // A row 0 = rhs with rhs ≠ 0 is a contradiction in the input.
    if rows
        .iter()
        .any(|r| r.entries.is_empty() && !ring.is_zero(r.rhs))
    {
        stats.consistent = false;
    }
    let ncols = fb_size + 1;
    let mut col_rows: Vec<Vec<u32>> = vec![Vec::new(); ncols];
    for (ri, r) in rows.iter().enumerate() {
        for &(c, _) in &r.entries {
            col_rows[c as usize].push(ri as u32);
        }
    }
    stats.columns_in = col_rows[..fb_size].iter().filter(|v| !v.is_empty()).count();
    let mut weight: Vec<usize> = col_rows.iter().map(Vec::len).collect();
    let mut done = vec![false; ncols];
    done[fb_size] = true; // never pivot on x

    // Singletons: a factor-base column in exactly one live row frees that row.
    let mut stack: Vec<usize> = (0..fb_size).filter(|&c| weight[c] == 1).collect();
    while let Some(c) = stack.pop() {
        if done[c] || weight[c] != 1 {
            continue;
        }
        let Some(&ri) = col_rows[c]
            .iter()
            .find(|&&ri| alive[ri as usize] && rows[ri as usize].coeff(c as u32).is_some())
        else {
            continue;
        };
        alive[ri as usize] = false;
        stats.singleton_rows += 1;
        done[c] = true;
        for &(cc, _) in &rows[ri as usize].entries {
            let cc = cc as usize;
            weight[cc] -= 1;
            if cc < fb_size && weight[cc] == 1 && !done[cc] {
                stack.push(cc);
            }
        }
    }

    // Markowitz-lite elimination.
    let mut heap: BinaryHeap<Reverse<(usize, u32)>> = (0..fb_size)
        .filter(|&c| !done[c] && weight[c] > 0)
        .map(|c| Reverse((weight[c], c as u32)))
        .collect();
    let mut live_entries: usize = rows
        .iter()
        .zip(&alive)
        .filter(|(_, &a)| a)
        .map(|(r, _)| r.entries.len())
        .sum();
    let mut dense = false;
    // Iterative finish: stop where live columns × live entries is smallest.
    let mut live_cols = (0..fb_size).filter(|&c| !done[c] && weight[c] > 0).count();
    let mut best_cost = f64::INFINITY;
    let mut to_iterative = false;
    while let Some(Reverse((w, c))) = heap.pop() {
        let cu = c as usize;
        if done[cu] || w != weight[cu] {
            continue;
        }
        if weight[cu] == 0 {
            done[cu] = true;
            live_cols = live_cols.saturating_sub(1);
            continue;
        }
        if iterative {
            let cost = live_cols as f64 * live_entries as f64;
            if cost < best_cost {
                best_cost = cost;
            } else if w >= 3 && cost > 1.02 * best_cost {
                to_iterative = true;
                break;
            }
        }
        // Live rows carrying c.
        let holders: Vec<u32> = {
            let mut v: Vec<u32> = col_rows[cu]
                .iter()
                .copied()
                .filter(|&ri| alive[ri as usize] && rows[ri as usize].coeff(c).is_some())
                .collect();
            v.sort_unstable();
            v.dedup();
            v
        };
        col_rows[cu] = holders.clone();
        if holders.is_empty() {
            done[cu] = true;
            weight[cu] = 0;
            live_cols = live_cols.saturating_sub(1);
            continue;
        }
        let pivot = *holders
            .iter()
            .min_by_key(|&&ri| rows[ri as usize].entries.len())
            .expect("non-empty");
        let plen = rows[pivot as usize].entries.len();
        if plen > DENSE_SWITCH_ROW && holders.len() > 1 {
            dense = true;
            heap.push(Reverse((w, c)));
            break;
        }
        if live_entries > switch_entries {
            dense = true;
            heap.push(Reverse((w, c)));
            break;
        }
        let _ = w;
        // Normalize the pivot row so its c-entry is 1.
        let pc = rows[pivot as usize].coeff(c).expect("pivot carries c");
        let pinv = ring.inv(pc);
        let prow = {
            let r = &rows[pivot as usize];
            stats.mulmods += r.entries.len() as u64 + 1;
            Row {
                entries: r
                    .entries
                    .iter()
                    .map(|&(j, v)| (j, ring.mul(v, pinv)))
                    .collect(),
                rhs: ring.mul(r.rhs, pinv),
            }
        };
        alive[pivot as usize] = false;
        live_entries -= plen;
        for &(cc, _) in &prow.entries {
            weight[cc as usize] -= 1;
            if !done[cc as usize] && cc != c {
                heap.push(Reverse((weight[cc as usize], cc)));
            }
        }
        done[cu] = true;
        live_cols = live_cols.saturating_sub(1);
        stats.eliminated_columns += 1;
        for &ri in &holders {
            if ri == pivot {
                continue;
            }
            let rio = ri as usize;
            let f = rows[rio].coeff(c).expect("holder carries c");
            let old_len = rows[rio].entries.len();
            let old_cols: Vec<u32> = rows[rio].entries.iter().map(|&(j, _)| j).collect();
            let new = axpy(ring, &rows[rio], f, &prow, &mut stats.mulmods);
            if new.entries.is_empty() && !ring.is_zero(new.rhs) {
                stats.consistent = false;
            }
            // Column bookkeeping: removed and added columns.
            for &j in &old_cols {
                if new.coeff(j).is_none() {
                    weight[j as usize] -= 1;
                    if !done[j as usize] {
                        heap.push(Reverse((weight[j as usize], j)));
                    }
                }
            }
            for &(j, _) in &new.entries {
                if old_cols.binary_search(&j).is_err() {
                    weight[j as usize] += 1;
                    col_rows[j as usize].push(ri);
                    if !done[j as usize] {
                        heap.push(Reverse((weight[j as usize], j)));
                    }
                }
            }
            live_entries = live_entries + new.entries.len() - old_len;
            stats.max_row_len = stats.max_row_len.max(new.entries.len());
            if new.entries.is_empty() {
                alive[rio] = false;
            }
            rows[rio] = new;
        }
    }

    if to_iterative || (iterative && dense) {
        return iterative_finish(ring, &rows, &alive, xcol, ncols, stats);
    }
    if dense {
        let live: Vec<usize> = (0..rows.len()).filter(|&i| alive[i]).collect();
        let mut cols: Vec<u32> = Vec::new();
        let mut seen = vec![false; ncols];
        for &ri in &live {
            for &(j, _) in &rows[ri].entries {
                if !seen[j as usize] && j != xcol {
                    seen[j as usize] = true;
                    cols.push(j);
                }
            }
        }
        cols.sort_unstable();
        let mut pos = vec![usize::MAX; ncols];
        for (k, &j) in cols.iter().enumerate() {
            pos[j as usize] = k;
        }
        let xpos = cols.len();
        let width = xpos + 2;
        stats.dense_rows = live.len();
        stats.dense_columns = xpos + 1;
        let mut mat: Vec<Vec<R::E>> = live
            .iter()
            .map(|&ri| {
                let mut row = vec![ring.zero(); width];
                for &(j, v) in &rows[ri].entries {
                    let k = if j == xcol { xpos } else { pos[j as usize] };
                    row[k] = v;
                }
                row[xpos + 1] = rows[ri].rhs;
                row
            })
            .collect();
        let (x, ops, consistent) = dense_solve_last(ring, &mut mat, xpos);
        stats.mulmods += ops;
        stats.consistent &= consistent;
        if x.is_some() {
            stats.x_rows = 1;
        }
        let x = if stats.consistent { x } else { None };
        return (x, stats);
    }

    // Every factor-base column is gone: rows left carry x only.
    let mut x: Option<R::E> = None;
    for (ri, r) in rows.iter().enumerate() {
        if !alive[ri] {
            continue;
        }
        if r.entries.len() == 1 && r.entries[0].0 == xcol {
            stats.x_rows += 1;
            let v = ring.mul(r.rhs, ring.inv(r.entries[0].1));
            stats.mulmods += 2;
            match x {
                None => x = Some(v),
                Some(old) if old != v => stats.consistent = false,
                _ => {}
            }
        }
    }
    let x = if stats.consistent { x } else { None };
    (x, stats)
}

/// Finish a partly eliminated system with Wiedemann's algorithm. The live
/// rows over their live columns (and `x`, last) form `A z = b` with at least
/// as many rows as unknowns. A square `A` is solved as it is; an
/// overdetermined one through the normal equations `Aᵀ D A z = Aᵀ D b` with a
/// random diagonal `D`. By Cauchy–Binet, `det(Aᵀ D A) = Σ_S det(A_S)² Π_{i∈S} dᵢ`
/// over the square row subsets `S`, a polynomial of degree `dim` in the `dᵢ`
/// that is nonzero when `A` has full column rank, so the normal equations are
/// then singular with probability at most `dim / 2⁶²` (Schwartz–Zippel; the
/// `dᵢ` are drawn below `2⁶²`). Cutting `A` to a square system by dropping
/// rows, as an earlier version did, can leave it singular however the rows
/// are chosen. The solution is checked against every live row.
fn iterative_finish<R: Ring>(
    ring: &R,
    rows: &[Row<R::E>],
    alive: &[bool],
    xcol: u32,
    ncols: usize,
    mut stats: SparseStats,
) -> (Option<R::E>, SparseStats) {
    let live: Vec<usize> = (0..rows.len())
        .filter(|&i| alive[i] && !rows[i].entries.is_empty())
        .collect();
    let mut pos = vec![u32::MAX; ncols];
    let mut cols = 0u32;
    for &ri in &live {
        for &(j, _) in &rows[ri].entries {
            if j != xcol && pos[j as usize] == u32::MAX {
                pos[j as usize] = cols;
                cols += 1;
            }
        }
    }
    let xpos = cols;
    pos[xcol as usize] = xpos;
    let dim = cols as usize + 1;
    stats.wiedemann_dim = dim;
    stats.wiedemann_rows = live.len();
    if live.len() < dim {
        // Fewer live rows than unknowns: more relations are needed.
        return (None, stats);
    }
    let a: Vec<Vec<(u32, R::E)>> = live
        .par_iter()
        .map(|&ri| {
            let mut v: Vec<(u32, R::E)> = rows[ri]
                .entries
                .iter()
                .map(|&(j, val)| (pos[j as usize], val))
                .collect();
            v.sort_unstable_by_key(|&(j, _)| j);
            v
        })
        .collect();
    let b: Vec<R::E> = live.iter().map(|&ri| rows[ri].rhs).collect();
    let nnz: usize = a.iter().map(Vec::len).sum();
    stats.wiedemann_nnz = nnz;
    let square = live.len() == dim;
    let at: Vec<Vec<(u32, R::E)>> = if square {
        Vec::new()
    } else {
        let mut at = vec![Vec::new(); dim];
        for (i, row) in a.iter().enumerate() {
            for &(j, v) in row {
                at[j as usize].push((i as u32, v));
            }
        }
        at
    };
    if std::env::var_os("HG_VERBOSE").is_some() {
        eprintln!(
            "[wiedemann] {} live rows, {dim} unknowns, {nnz} entries ({})",
            live.len(),
            if square { "square" } else { "normal equations" }
        );
    }
    for attempt in 0..3u64 {
        stats.wiedemann_attempts += 1;
        let seed = 0x5eed_0000 + attempt;
        let z = if square {
            let apply = |v: &[R::E]| matvec(ring, &a, v);
            wiedemann(ring, &apply, &b, nnz as u64, seed, &mut stats)
        } else {
            let mut rng = StdRng::seed_from_u64(seed ^ 0xd1a6_0000_0000_0000);
            let d: Vec<R::E> = (0..live.len())
                .map(|_| loop {
                    let v = ring.reduce_i64((rng.next_u64() >> 2) as i64);
                    if !ring.is_zero(v) {
                        break v;
                    }
                })
                .collect();
            let scale = |y: Vec<R::E>| -> Vec<R::E> {
                y.into_par_iter()
                    .with_min_len(4096)
                    .zip(d.par_iter())
                    .map(|(p, &q)| ring.mul(p, q))
                    .collect()
            };
            let apply = |v: &[R::E]| matvec(ring, &at, &scale(matvec(ring, &a, v)));
            let c = matvec(ring, &at, &scale(b.clone()));
            stats.mulmods += (nnz + live.len()) as u64;
            let per = 2 * nnz as u64 + live.len() as u64;
            wiedemann(ring, &apply, &c, per, seed, &mut stats)
        };
        let Some(z) = z else {
            continue;
        };
        let ok = live.par_iter().all(|&ri| {
            let r = &rows[ri];
            let acc = r.entries.iter().fold(ring.zero(), |acc, &(j, v)| {
                ring.add(acc, ring.mul(v, z[pos[j as usize] as usize]))
            });
            acc == r.rhs
        });
        if ok {
            stats.x_rows = 1;
            return (Some(z[xpos as usize]), stats);
        }
        // The unique solution of a nonsingular system misses a live row:
        // the rows contradict each other.
        stats.consistent = false;
        return (None, stats);
    }
    (None, stats)
}

fn matvec<R: Ring>(ring: &R, a: &[Vec<(u32, R::E)>], v: &[R::E]) -> Vec<R::E> {
    a.par_iter()
        .with_min_len(256)
        .map(|row| {
            row.iter().fold(ring.zero(), |acc, &(j, c)| {
                ring.add(acc, ring.mul(c, v[j as usize]))
            })
        })
        .collect()
}

/// Solve the square system `A z = b` by Wiedemann's algorithm, with `A`
/// given by `apply` (`v ↦ A v`, costing `apply_mulmods`): the sequence
/// `sᵢ = uᵀAⁱb` (`i < 2·dim + 2`, `u` random), its minimal polynomial `P` by
/// Berlekamp–Massey, and `z = −P(0)⁻¹ Σ_{k≥1} p_k A^{k−1} b`; `None` when
/// `P(0) = 0` or `Az ≠ b` (a degenerate projection or a singular `A`).
fn wiedemann<R: Ring, F: Fn(&[R::E]) -> Vec<R::E>>(
    ring: &R,
    apply: &F,
    b: &[R::E],
    apply_mulmods: u64,
    seed: u64,
    stats: &mut SparseStats,
) -> Option<Vec<R::E>> {
    let dim = b.len();
    let mut rng = StdRng::seed_from_u64(seed);
    let u: Vec<R::E> = (0..dim)
        .map(|_| ring.reduce_i64((rng.next_u64() >> 2) as i64))
        .collect();
    let dot = |x: &[R::E]| -> R::E {
        x.par_iter()
            .with_min_len(4096)
            .zip(u.par_iter())
            .map(|(&p, &q)| ring.mul(p, q))
            .reduce(|| ring.zero(), |s, t| ring.add(s, t))
    };
    let len = 2 * dim + 2;
    let mut seq = Vec::with_capacity(len);
    let mut v = b.to_vec();
    let verbose = std::env::var_os("HG_VERBOSE").is_some();
    let t0 = std::time::Instant::now();
    for i in 0..len {
        seq.push(dot(&v));
        stats.mulmods += dim as u64;
        if i + 1 < len {
            v = apply(&v);
            stats.wiedemann_matvecs += 1;
            stats.mulmods += apply_mulmods;
        }
        if verbose && i % 20_000 == 0 && i > 0 {
            eprintln!(
                "[wiedemann] sequence {i}/{len} ({:.0}s)",
                t0.elapsed().as_secs_f64()
            );
        }
    }
    let (c, l) = berlekamp_massey(ring, &seq);
    stats.mulmods += (len as u64) * (l as u64) * 2;
    if verbose {
        eprintln!(
            "[wiedemann] minimal polynomial degree {l} of {dim} ({:.0}s)",
            t0.elapsed().as_secs_f64()
        );
    }
    // P(t) = Σ_k p_k t^k with p_k = C_{L−k}.
    let p0 = c[l];
    if l == 0 || ring.is_zero(p0) {
        return None;
    }
    let mut z = vec![ring.zero(); dim];
    let mut w = b.to_vec();
    for k in 1..=l {
        let pk = c[l - k];
        if !ring.is_zero(pk) {
            z.par_iter_mut()
                .with_min_len(4096)
                .zip(w.par_iter())
                .for_each(|(zi, &wi)| *zi = ring.add(*zi, ring.mul(pk, wi)));
            stats.mulmods += dim as u64;
        }
        if k < l {
            w = apply(&w);
            stats.wiedemann_matvecs += 1;
            stats.mulmods += apply_mulmods;
        }
    }
    let s = ring.neg(ring.inv(p0));
    z.par_iter_mut().for_each(|zi| *zi = ring.mul(*zi, s));
    let az = apply(&z);
    stats.wiedemann_matvecs += 1;
    if az != b {
        return None;
    }
    Some(z)
}

/// Berlekamp–Massey over the field: the connection polynomial
/// `C = 1 + C₁t + … + C_L t^L` (as a vector of length `L + 1`) of the
/// shortest linear recurrence `s_n + Σ Cᵢ s_{n−i} = 0` (`n ≥ L`).
fn berlekamp_massey<R: Ring>(ring: &R, s: &[R::E]) -> (Vec<R::E>, usize) {
    let one = ring.reduce_i64(1);
    let mut c: Vec<R::E> = vec![one];
    let mut bpoly: Vec<R::E> = vec![one];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bd = one;
    for nn in 0..s.len() {
        let top = l.min(c.len() - 1);
        let d = if top > 2048 {
            let tail = (1..top + 1)
                .into_par_iter()
                .with_min_len(1024)
                .map(|i| ring.mul(c[i], s[nn - i]))
                .reduce(|| ring.zero(), |x, y| ring.add(x, y));
            ring.add(s[nn], tail)
        } else {
            (1..=top).fold(s[nn], |acc, i| ring.add(acc, ring.mul(c[i], s[nn - i])))
        };
        if ring.is_zero(d) {
            m += 1;
            continue;
        }
        let coef = ring.mul(d, ring.inv(bd));
        let mut next = c.clone();
        if next.len() < bpoly.len() + m {
            next.resize(bpoly.len() + m, ring.zero());
        }
        for (i, &bv) in bpoly.iter().enumerate() {
            next[i + m] = ring.sub(next[i + m], ring.mul(coef, bv));
        }
        if 2 * l <= nn {
            l = nn + 1 - l;
            bpoly = std::mem::replace(&mut c, next);
            bd = d;
            m = 1;
        } else {
            c = next;
            m += 1;
        }
    }
    c.resize(l + 1, ring.zero());
    (c, l)
}

/// Gaussian elimination on a dense `rows × (xpos + 2)` matrix whose last
/// column is the right side; returns `x` (column `xpos`) when some row
/// reduces to `x = c`, the multiplication count, and consistency.
fn dense_solve_last<R: Ring>(
    ring: &R,
    mat: &mut [Vec<R::E>],
    xpos: usize,
) -> (Option<R::E>, u64, bool) {
    let rows = mat.len();
    let width = xpos + 2;
    let mut ops = 0u64;
    let mut pivot_row = 0usize;
    for c in 0..=xpos {
        if pivot_row >= rows {
            break;
        }
        let Some(piv) = (pivot_row..rows).find(|&r| !ring.is_zero(mat[r][c])) else {
            continue;
        };
        mat.swap(piv, pivot_row);
        let pinv = ring.inv(mat[pivot_row][c]);
        for k in c..width {
            mat[pivot_row][k] = ring.mul(mat[pivot_row][k], pinv);
        }
        ops += (width - c) as u64;
        let prow = mat[pivot_row].clone();
        let (above, rest) = mat.split_at_mut(pivot_row);
        let below = &mut rest[1..];
        let eliminate = |row: &mut Vec<R::E>| -> u64 {
            if ring.is_zero(row[c]) {
                return 0;
            }
            let f = row[c];
            let mut local = 0u64;
            for k in c..width {
                if ring.is_zero(prow[k]) {
                    continue;
                }
                local += 1;
                row[k] = ring.sub(row[k], ring.mul(f, prow[k]));
            }
            local
        };
        if c == xpos {
            ops += above.par_iter_mut().map(eliminate).sum::<u64>();
        }
        ops += below.par_iter_mut().map(eliminate).sum::<u64>();
        pivot_row += 1;
    }
    let consistent = mat
        .iter()
        .all(|row| row[..=xpos].iter().any(|&v| !ring.is_zero(v)) || ring.is_zero(row[xpos + 1]));
    for row in mat.iter() {
        if ring.is_one(row[xpos]) && row[..xpos].iter().all(|&v| ring.is_zero(v)) {
            return (Some(row[xpos + 1]), ops, consistent);
        }
    }
    (None, ops, consistent)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::highgenus::ic::solve_log_mod_n;
    use rand::rngs::StdRng;
    use rand::{RngCore, SeedableRng};

    /// A planted consistent system over `F_n`: random logs `ys`, `x`;
    /// sparse rows with small coefficients, every ninth row anchored
    /// (`β ≠ 0`), the rest with `β = 0`.
    fn planted(field: &Fp, fb: usize, seed: u64) -> (Vec<Relation>, Fe) {
        let mut rng = StdRng::seed_from_u64(seed);
        let ys: Vec<Fe> = (0..fb).map(|_| field.random(&mut rng)).collect();
        let x = field.random(&mut rng);
        let mut rels = Vec::new();
        for i in 0..fb + 12 {
            let w = 2 + (rng.next_u64() % 5) as usize;
            let mut coeffs = Vec::new();
            let mut lhs = Fe::ZERO;
            for _ in 0..w {
                let j = (rng.next_u64() % fb as u64) as usize;
                let c = 1 + (rng.next_u64() % 3) as i64;
                let c = if rng.next_u64() % 2 == 0 { c } else { -c };
                coeffs.push((j, c));
                lhs = field.add(lhs, field.mul(field.reduce_i64(c), ys[j]));
            }
            // Σ c y − β x = α  ⇒  α = lhs − β x.
            let beta = if i % 9 == 0 {
                field.random(&mut rng)
            } else {
                Fe::ZERO
            };
            let alpha = field.sub(lhs, field.mul(beta, x));
            coeffs.sort_unstable();
            rels.push(Relation {
                coeffs,
                alpha: alpha.to_biguint(),
                beta: beta.to_biguint(),
            });
        }
        (rels, x)
    }

    /// Random consistent sparse systems: the sparse solve agrees with the
    /// dense reference and with the planted logarithm.
    #[test]
    fn agrees_with_the_dense_reference_on_planted_systems() {
        let n = 1_000_003u64;
        let field = Fp::new(n).unwrap();
        for seed in 0..20u64 {
            let fb = 60 + (seed as usize % 5) * 40;
            let (rels, x) = planted(&field, fb, seed);
            let sparse = solve_log_sparse(&rels, fb, &BigUint::from(n));
            let (dense, _) = solve_log_mod_n(&rels, fb, n);
            assert_eq!(
                sparse.x.as_ref().map(|v| v.to_u64().unwrap()),
                dense,
                "seed {seed}: {:?}",
                sparse.stats
            );
            if let Some(v) = sparse.x {
                assert_eq!(v, x.to_biguint(), "seed {seed}");
            }
            assert!(sparse.stats.consistent);
        }
    }

    /// The Wiedemann solver recovers the same `x` as the dense reference and
    /// the planted logarithm, over a narrow and a wide prime.
    #[test]
    fn wiedemann_agrees_with_dense_on_planted_systems() {
        for n in [
            BigUint::from(1_000_003u64),
            (BigUint::from(1u32) << 127u32) - 1u32,
        ] {
            let field = Fp::new_big(&n).unwrap();
            let mut solved = 0;
            for seed in 0..12u64 {
                let fb = 40 + (seed as usize % 6) * 25;
                let (rels, x) = planted(&field, fb, seed);
                let w = solve_log_wiedemann(&rels, fb, &n);
                let dense = solve_log_sparse(&rels, fb, &n);
                // When Wiedemann returns a value it must match dense and the plant.
                if let Some(v) = w.x.clone() {
                    assert!(w.stats.consistent, "n={n} seed={seed}: {:?}", w.stats);
                    assert_eq!(Some(v.clone()), dense.x, "n={n} seed={seed} vs dense");
                    assert_eq!(v, x.to_biguint(), "n={n} seed={seed} vs plant");
                    assert_eq!(w.stats.modulus_bits, n.bits() as u32);
                    solved += 1;
                }
            }
            assert!(
                solved >= 9,
                "n={n}: Wiedemann determined x in only {solved}/12"
            );
        }
    }

    /// Both rings give the same answer on moduli below `2^64`, including
    /// the top of the old range and a prime just under `2^64`.
    #[test]
    fn narrow_and_wide_rings_agree_below_2p64() {
        for n in [101u64, 1_000_003, (1u64 << 63) - 25, u64::MAX - 58] {
            let field = Fp::new(n).unwrap();
            for seed in 0..4u64 {
                let (rels, x) = planted(&field, 80, seed);
                let (a, sa) = solve_core(
                    &Mod64 { n },
                    rows_from_relations(&Mod64 { n }, &rels, 80),
                    80,
                    false,
                );
                let (b, sb) = solve_core(
                    &ModWide { f: field },
                    rows_from_relations(&ModWide { f: field }, &rels, 80),
                    80,
                    false,
                );
                assert_eq!(a.map(Fe::from_u64), b, "n = {n}, seed {seed}");
                assert_eq!(sa, sb, "n = {n}, seed {seed}");
                if n > 1_000 {
                    assert_eq!(b, Some(x), "n = {n}, seed {seed}");
                }
            }
        }
    }

    /// Planted systems modulo 127-, 155- (C155, via `Mod192`), 255- and
    /// 256-bit primes recover `x` through the public dispatch.
    #[test]
    fn recovers_planted_logs_modulo_wide_primes() {
        let primes = [
            (BigUint::from(1u32) << 127u32) - 1u32,
            BigUint::parse_bytes(b"22835963083295358096932727763065266972881541089", 10)
                .unwrap(),
            (BigUint::from(1u32) << 255u32) - 19u32,
            // P-256 group order (prime, 256 bits).
            BigUint::parse_bytes(
                b"ffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551",
                16,
            )
            .unwrap(),
        ];
        for n in &primes {
            let field = Fp::new_big(n).unwrap();
            let mut solved = 0;
            for seed in 0..6u64 {
                let fb = 50 + 30 * seed as usize;
                let (rels, x) = planted(&field, fb, 100 + seed);
                let s = solve_log_sparse(&rels, fb, n);
                assert!(s.stats.consistent, "{n}: {:?}", s.stats);
                assert_eq!(s.stats.modulus_bits, n.bits() as u32);
                if let Some(v) = s.x {
                    assert_eq!(v, x.to_biguint(), "{n}, seed {seed}");
                    solved += 1;
                }
            }
            assert!(solved >= 4, "{n}: only {solved} of 6 determined x");
        }
    }

    /// The dense phase over a wide modulus: a fully dense planted system.
    #[test]
    fn dense_phase_modulo_a_wide_prime() {
        let n = (BigUint::from(1u32) << 255u32) - 19u32;
        let field = Fp::new_big(&n).unwrap();
        let mut rng = StdRng::seed_from_u64(7);
        let fb = 30usize;
        let ys: Vec<Fe> = (0..fb).map(|_| field.random(&mut rng)).collect();
        let x = field.random(&mut rng);
        let ring = ModWide { f: field };
        let mut mat: Vec<Vec<Fe>> = (0..fb + 4)
            .map(|_| {
                let mut row: Vec<Fe> = (0..fb).map(|_| field.random(&mut rng)).collect();
                let beta = field.random(&mut rng);
                let mut lhs = Fe::ZERO;
                for j in 0..fb {
                    lhs = field.add(lhs, field.mul(row[j], ys[j]));
                }
                let alpha = field.sub(lhs, field.mul(beta, x));
                row.push(field.neg(beta));
                row.push(alpha);
                row
            })
            .collect();
        let (got, ops, consistent) = dense_solve_last(&ring, &mut mat, fb);
        assert!(consistent);
        assert!(ops > 0);
        assert_eq!(got, Some(x));
    }

    #[test]
    fn detects_an_inconsistent_system() {
        let rels = vec![
            Relation {
                coeffs: vec![(0, 1)],
                alpha: BigUint::from(3u32),
                beta: BigUint::from(1u32),
            },
            Relation {
                coeffs: vec![(0, 1)],
                alpha: BigUint::from(5u32),
                beta: BigUint::from(1u32),
            },
        ];
        for n in [
            BigUint::from(101u32),
            (BigUint::from(1u32) << 127u32) - 1u32,
        ] {
            let s = solve_log_sparse(&rels, 1, &n);
            assert_eq!(s.x, None);
            assert!(!s.stats.consistent);
        }
    }

    #[test]
    fn refuses_a_composite_wide_modulus() {
        let n = (BigUint::from(1u32) << 128u32) + 1u32; // composite
        let rels = vec![Relation {
            coeffs: vec![(0, 1)],
            alpha: BigUint::from(3u32),
            beta: BigUint::from(1u32),
        }];
        let s = solve_log_sparse(&rels, 1, &n);
        assert_eq!(s.x, None);
        assert!(!s.stats.consistent);
    }

    /// The Montgomery ring below `2^127` agrees with the generic wide ring,
    /// including on the 124-bit prime order of the JMS C124 Jacobian.
    #[test]
    fn mod128_agrees_with_the_wide_ring() {
        let primes = [
            (BigUint::from(1u32) << 127u32) - 1u32,
            BigUint::parse_bytes(b"10633823966279326985483775888689817121", 10).unwrap(),
            BigUint::parse_bytes(b"4951760157141611728579495009", 10).unwrap(),
            BigUint::from((1u64 << 61) - 1),
        ];
        for n in &primes {
            let field = Fp::new_big(n).unwrap();
            let ring = Mod128::new(n).expect("odd modulus below 2^127");
            let mut rng = StdRng::seed_from_u64(11);
            for _ in 0..200 {
                let a = field.random(&mut rng);
                let b = field.random(&mut rng);
                let (ma, mb) = (
                    ring.reduce_big(&a.to_biguint()),
                    ring.reduce_big(&b.to_biguint()),
                );
                assert_eq!(ring.to_big(ring.mul(ma, mb)), field.mul(a, b).to_biguint());
                assert_eq!(ring.to_big(ring.add(ma, mb)), field.add(a, b).to_biguint());
                assert_eq!(ring.to_big(ring.sub(ma, mb)), field.sub(a, b).to_biguint());
                if !ring.is_zero(ma) {
                    assert_eq!(ring.to_big(ring.mul(ring.inv(ma), ma)), BigUint::one());
                }
            }
            for seed in 0..3u64 {
                let (rels, _) = planted(&field, 90, 300 + seed);
                let (a, sa) = solve_core(&ring, rows_from_relations(&ring, &rels, 90), 90, false);
                let (b, sb) = solve_core(
                    &ModWide { f: field },
                    rows_from_relations(&ModWide { f: field }, &rels, 90),
                    90,
                    false,
                );
                assert_eq!(a.map(|v| ring.to_big(v)), b.map(|v| v.to_biguint()));
                assert_eq!(sa, sb, "{n}, seed {seed}");
            }
        }
    }

    /// `Mod192` (three-limb Montgomery) agrees with the four-limb `ModWide`
    /// on arithmetic and on a planted solve, across the 128–191-bit range
    /// and on the C155 subgroup prime `r`.
    #[test]
    fn mod192_agrees_with_the_wide_ring() {
        use crate::highgenus::fp::is_probable_prime;
        let next_prime = |start: BigUint| -> BigUint {
            let mut c = start | BigUint::one();
            while !is_probable_prime(&c) {
                c += 2u32;
            }
            c
        };
        let c155_r =
            BigUint::parse_bytes(b"22835963083295358096932727763065266972881541089", 10).unwrap();
        let primes = [
            next_prime(BigUint::one() << 128u32), // low end (128 bits)
            c155_r,                               // the C155 subgroup (155 bits)
            next_prime((BigUint::one() << 190u32) + 3u32), // high end (190 bits)
        ];
        for n in &primes {
            assert!((128..=191).contains(&n.bits()), "{} bits", n.bits());
            let field = Fp::new_big(n).unwrap();
            let ring = Mod192::new(n).expect("odd prime in 2^127..2^191");
            assert!(
                Mod128::new(n).is_none(),
                "Mod192 range must not overlap Mod128"
            );
            let mut rng = StdRng::seed_from_u64(23);
            for _ in 0..200 {
                let a = field.random(&mut rng);
                let b = field.random(&mut rng);
                let (ma, mb) = (
                    ring.reduce_big(&a.to_biguint()),
                    ring.reduce_big(&b.to_biguint()),
                );
                assert_eq!(ring.to_big(ring.mul(ma, mb)), field.mul(a, b).to_biguint());
                assert_eq!(ring.to_big(ring.add(ma, mb)), field.add(a, b).to_biguint());
                assert_eq!(ring.to_big(ring.sub(ma, mb)), field.sub(a, b).to_biguint());
                assert_eq!(ring.to_big(ring.neg(ma)), field.neg(a).to_biguint());
                if !ring.is_zero(ma) {
                    assert_eq!(ring.to_big(ring.mul(ring.inv(ma), ma)), BigUint::one());
                }
            }
            assert!(ring.is_one(ring.reduce_i64(1)));
            assert_eq!(ring.to_big(ring.reduce_i64(-1)), n - 1u32);
            for seed in 0..3u64 {
                let (rels, _) = planted(&field, 90, 400 + seed);
                let (a, sa) = solve_core(&ring, rows_from_relations(&ring, &rels, 90), 90, false);
                let (b, sb) = solve_core(
                    &ModWide { f: field },
                    rows_from_relations(&ModWide { f: field }, &rels, 90),
                    90,
                    false,
                );
                assert_eq!(a.map(|v| ring.to_big(v)), b.map(|v| v.to_biguint()));
                assert_eq!(sa, sb, "{n}, seed {seed}");
            }
        }
    }

    /// Seeded A/B of the three-limb `Mod192` ring against the four-limb
    /// `ModWide`, on identical planted systems modulo the C155 subgroup
    /// prime. The elimination path is fixed by sparsity (not by the field
    /// values), so both rings do the same mulmods and the wall-time ratio is
    /// the ring speedup. Ignored by default; run with
    /// `cargo test --release --lib mod192_vs_modwide -- --ignored --nocapture`.
    #[test]
    #[ignore = "benchmark; run explicitly with --ignored --nocapture"]
    fn mod192_vs_modwide_bench() {
        let n =
            BigUint::parse_bytes(b"22835963083295358096932727763065266972881541089", 10).unwrap();
        let field = Fp::new_big(&n).unwrap();
        let ring = Mod192::new(&n).unwrap();
        let wide = ModWide { f: field };
        println!("C155 subgroup, {} bits; Mod192 vs ModWide", n.bits());
        for &(fb, iterative) in &[(400usize, false), (3000usize, true), (8000usize, true)] {
            let (rels, _) = planted(&field, fb, 900 + fb as u64);
            let t = std::time::Instant::now();
            let (x192, s192) =
                solve_core(&ring, rows_from_relations(&ring, &rels, fb), fb, iterative);
            let dt192 = t.elapsed().as_secs_f64();
            let t = std::time::Instant::now();
            let (xw, sw) = solve_core(&wide, rows_from_relations(&wide, &rels, fb), fb, iterative);
            let dtw = t.elapsed().as_secs_f64();
            assert_eq!(x192.map(|v| ring.to_big(v)), xw.map(|v| v.to_biguint()));
            assert_eq!(s192.mulmods, sw.mulmods);
            let path = if s192.wiedemann_dim > 0 {
                format!("wiedemann dim {}", s192.wiedemann_dim)
            } else if s192.dense_rows > 0 {
                format!("dense {}×{}", s192.dense_rows, s192.dense_columns)
            } else {
                "elimination".into()
            };
            println!(
                "fb {fb:>5} [{path}] mulmods {:>12}  Mod192 {dt192:7.3}s  ModWide {dtw:7.3}s  speedup {:.2}x",
                s192.mulmods,
                dtw / dt192.max(1e-9)
            );
        }
    }

    /// Berlekamp–Massey finds the recurrence `s_n = s_{n−1} + s_{n−2}`.
    #[test]
    fn berlekamp_massey_finds_fibonacci() {
        let ring = Mod64 { n: 1_000_003 };
        let mut s = vec![ring.reduce_i64(1), ring.reduce_i64(1)];
        for i in 2..20 {
            s.push(ring.add(s[i - 1], s[i - 2]));
        }
        let (c, l) = berlekamp_massey(&ring, &s);
        assert_eq!(l, 2);
        let m1 = ring.neg(ring.reduce_i64(1));
        assert_eq!(c, vec![ring.reduce_i64(1), m1, m1]);
    }

    /// The Wiedemann finish (forced from 1 column) recovers planted logs
    /// modulo 61-, 93-, 124- and 255-bit primes and agrees with the dense
    /// core whenever both determine `x`.
    #[test]
    fn wiedemann_finish_recovers_planted_logs() {
        let primes = [
            BigUint::from((1u64 << 61) - 1),
            BigUint::parse_bytes(b"4951760157141611728579495009", 10).unwrap(),
            BigUint::parse_bytes(b"10633823966279326985483775888689817121", 10).unwrap(),
            (BigUint::from(1u32) << 255u32) - 19u32,
        ];
        for n in &primes {
            let field = Fp::new_big(n).unwrap();
            let (mut solved, mut iterated) = (0, 0);
            for seed in 0..6u64 {
                let fb = 600 + 200 * seed as usize;
                let (rels, x) = planted(&field, fb, 500 + seed);
                let it = solve_log_sparse_with(&rels, fb, n, 1);
                let de = solve_log_sparse_with(&rels, fb, n, usize::MAX);
                assert!(it.stats.consistent, "{n}: {:?}", it.stats);
                if let Some(v) = &it.x {
                    assert_eq!(v, &x.to_biguint(), "{n}, seed {seed}");
                    solved += 1;
                    if it.stats.wiedemann_dim > 0 {
                        iterated += 1;
                    }
                }
                // The iterative finish solves whatever the dense core solves.
                if let Some(b) = &de.x {
                    assert_eq!(it.x.as_ref(), Some(b), "{n}, seed {seed}: {:?}", it.stats);
                }
            }
            assert!(solved >= 4, "{n}: determined x in {solved} of 6");
            assert!(iterated >= 3, "{n}: Wiedemann finished {iterated} of 6");
        }
    }
}
