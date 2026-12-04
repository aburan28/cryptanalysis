//! Sparse logarithm solve modulo a prime `n < 2^256` for the higher-genus
//! index calculus: structured Gaussian elimination, then a dense or a
//! Wiedemann finish on the core it leaves.
//!
//! The system is the one [`super::ic::solve_log_mod_n`] solves,
//! `Σ_P r_{iP} y_P − β_i x ≡ α_i (mod n)`, one row per relation, with the
//! factor-base logarithms `y_P` and the target logarithm `x` unknown. Only
//! `x` is wanted, so a factor-base column is eliminated with the lightest
//! live row that carries it and that row is then dropped: it fixes `y_P`
//! and nothing else. The column with the fewest live rows goes first
//! (Markowitz-lite), which keeps fill-in low while rows stay short. A live
//! row that ends with only the `x` column gives `x`; every such row must
//! agree, or the system is reported inconsistent.
//!
//! # The core
//!
//! Elimination stops early in two cases, and the live rows left (the
//! *core*: `R` rows, `C` columns counting `x`, `E` nonzeros) are finished
//! by another method:
//!
//! - the live part has become dense: the pivot row is long, or the live
//!   entries pass a cap (as before Wiedemann was added);
//! - the live part is large (`C ≥` [`WIEDEMANN_MIN_DIM`]) and fill-in now
//!   makes it heavier faster than it shrinks: the Wiedemann cost estimate
//!   `W` below has risen [`WIEDEMANN_STOP_RISE`] above the smallest value
//!   seen, while still below the dense estimate `D`. This is the usual
//!   filtering rule before an iterative solver (stop merging near the
//!   minimum of dimension × weight).
//!
//! The estimates are multiplications modulo `n`: `D = Σ_{k<m}(R−k)(C−k)`
//! (`m = min(R, C)`, about `R·C²/2 − C³/6`) for Gaussian elimination, and
//! `W = 4·C·E + 5·C²` for Wiedemann: `C` products with the preconditioned
//! core for the Krylov sequence and about `C` more to rebuild the solution,
//! `2E` each, plus the dot products, Berlekamp–Massey and the vector
//! updates. A core with `C <` [`WIEDEMANN_MIN_DIM`], or with `D ≤ W`, goes
//! to dense Gaussian elimination (`O(R·C²)` whatever the sparsity); a
//! larger and sparser one to Wiedemann.
//!
//! # Wiedemann
//!
//! The core `N` (`R × C`, `x` last, right-hand side `c`) is overdetermined,
//! consistent, and may be rank deficient in the `y` columns; `x` alone must
//! be shown forced. Each attempt draws fresh randomness and
//!
//! 1. preconditions to the symmetric `A = D·Nᵀ·Δ·N·D` (`C × C`, applied
//!    as two passes over `N`, never formed): `D` and `Δ` are random
//!    nonzero diagonals, `d_x = 1`. With random `D` and `Δ`, `ker A =
//!    D^{-1}·ker N` and `A` has no nilpotent Jordan block longer than one
//!    with high probability, so `A·z = b` is solvable through the
//!    invertible part of `A` whenever `b` lies in its image;
//! 2. computes `wᵀ·A^i·w` for `i < 2C` (random `w`; `A` is symmetric, so
//!    `C` products give all `2C` terms as `(A^k·w)ᵀ·(A^k·w)` and
//!    `(A^k·w)ᵀ·(A^{k+1}·w)`) and its minimal polynomial `f = λ^s·g`,
//!    `g(0) ≠ 0`, by Berlekamp–Massey; `f` divides the minimal polynomial
//!    of `A`;
//! 3. solves `A·z = b`, `b = D·Nᵀ·Δ·c`, as
//!    `z = −g(0)^{-1}·Σ_{i≥1} g_i·A^{i−1}·b` and checks `N·D·z = c` on
//!    **every** core row. A failed check retries, except when `deg f = C`
//!    and `s = 0`: then `f` is the characteristic polynomial with
//!    `f(0) ≠ 0`, `A` is nonsingular, `z` is the only candidate, and the
//!    core is proven inconsistent;
//! 4. proves `x` forced, in one of two ways. If `deg f = C` and `s = 0`,
//!    `A` is nonsingular, so `N` has full column rank and the solution is
//!    unique. Otherwise it solves `A·v = e_x` with the same `g` and checks
//!    it exactly: `ω = Δ·N·D·v` is then a combination of core rows equal
//!    to `x` alone (`ωᵀ·N·D = (A·v)ᵀ = e_xᵀ`, and `d_x = 1`), which forces
//!    `x` in every solution;
//! 5. when no proof came, looks for the opposite one: `t = g(A)·w'` for a
//!    random `w'` (then `A·t`, …, up to `s` steps) is a kernel vector of
//!    `A` when the attempt went well; if `N·D·t = 0` exactly and
//!    `t_x ≠ 0`, adding `D·t` to a solution moves `x`, so `x` is not
//!    determined and the solve returns `x = None` (as the elimination does
//!    for an `x` that no row pins down).
//!
//! Every outcome that is reported is checked on the original core rows, so
//! the method never returns a wrong `x`: a failure only costs another
//! attempt. After [`WIEDEMANN_ATTEMPTS`] failed attempts (more likely over
//! tiny fields, where the random choices lose a factor of the minimal
//! polynomial or meet a self-orthogonal Krylov vector with probability
//! about `C/n`), a core whose dense cost is below [`DENSE_FALLBACK_COST`]
//! is finished densely; a larger one gives `x = None`, with
//! `consistent = false` when no attempt found a solution of every core
//! row. The randomness is a [`StdRng`] seeded from [`WIEDEMANN_SEED`], the
//! core shape and the attempt number, so a run is reproducible; the
//! products with the core run their rows in parallel.
//!
//! # Arithmetic
//!
//! Arithmetic runs in one of two rings with the same algorithm: `u64`
//! residues with 128-bit products for `n < 2^64`, and the 256-bit
//! [`Fp`] (Montgomery above `2^64`) for `2^64 ≤ n < 2^256`. The wide ring
//! stores 32 bytes per entry instead of 8, so the dense switch caps scale
//! down by the same factor. In the `u64` ring the Wiedemann dot products
//! accumulate unreduced 128-bit products in 192 bits and reduce once (the
//! stored core entries are in Montgomery form, so a row of a product
//! costs one Barrett and one Montgomery reduction), and the vector updates
//! use Shoup's precomputed quotient.
//!
//! Rows from line relations carry `≤ g + 2` entries and walk rows a few
//! dozen, so the elimination phase usually removes most columns at a cost
//! of a few multiplications per entry. Multiplications modulo `n` are
//! counted (a Wiedemann product counts one per stored entry). The caller
//! verifies `x` by a scalar multiplication; this module only solves.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};

use num_bigint::BigUint;
use num_traits::ToPrimitive;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;

use super::fp::{Fe, Fp};
use super::ic::Relation;

/// Which phase finished the solve.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum SolveMethod {
    /// Sparse elimination removed every factor-base column.
    #[default]
    Elimination,
    /// Gaussian elimination on the dense core.
    Dense,
    /// Wiedemann on the sparse core.
    Wiedemann,
}

/// What the Wiedemann phase established (see the module documentation).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum WiedemannOutcome {
    /// Wiedemann did not run.
    #[default]
    NotRun,
    /// The preconditioned core is nonsingular: the solution, and `x`, are
    /// unique.
    Nonsingular,
    /// A checked combination of core rows equals `x` alone: `x` is forced.
    Certificate,
    /// A checked kernel vector moves `x`: `x` is not determined.
    Undetermined,
    /// The preconditioned core is nonsingular and its unique solution
    /// misses a row: the system is inconsistent.
    Inconsistent,
    /// No attempt proved anything.
    Failed,
}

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
    /// Multiplications modulo `n` (sparse merges plus the dense or
    /// Wiedemann phase).
    pub mulmods: u64,
    /// Largest live row length seen.
    pub max_row_len: usize,
    /// Rows that ended with only the `x` column (1 when a dense or
    /// Wiedemann core gave `x`), and whether the rows agreed. On a
    /// Wiedemann core, `consistent` is false when inconsistency was proven
    /// or when no attempt found a solution of every core row.
    pub x_rows: usize,
    pub consistent: bool,
    /// Bits of the modulus `n`.
    pub modulus_bits: u32,
    /// Which phase finished the solve.
    pub method: SolveMethod,
    /// Core handed to Wiedemann: rows, columns (`x` included) and nonzeros
    /// (zero when Wiedemann did not run).
    pub wiedemann_rows: usize,
    pub wiedemann_dim: usize,
    pub wiedemann_nonzeros: usize,
    /// Products with the preconditioned core `A` (two passes over the core
    /// each), and checks against the core rows (one pass each).
    pub wiedemann_matvecs: u64,
    /// Attempts with fresh randomness.
    pub wiedemann_attempts: u32,
    /// What the last attempt established.
    pub wiedemann_outcome: WiedemannOutcome,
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
    fn one(&self) -> Self::E;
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
    /// A uniform residue.
    fn random(&self, rng: &mut StdRng) -> Self::E;
    /// `Σ a_i·b_i`.
    fn dot(&self, a: &[Self::E], b: &[Self::E]) -> Self::E {
        a.iter()
            .zip(b)
            .fold(self.zero(), |s, (&x, &y)| self.add(s, self.mul(x, y)))
    }
    /// `a` as a stored matrix entry for [`Ring::sparse_dot`]: a fixed
    /// multiple of `a`, linear in `a` (the identity by default).
    fn matrix_form(&self, a: Self::E) -> Self::E {
        a
    }
    /// `Σ_k a_k·v[idx_k]` for entries `vals_k = matrix_form(a_k)`.
    fn sparse_dot(&self, idx: &[u32], vals: &[Self::E], v: &[Self::E]) -> Self::E {
        idx.iter().zip(vals).fold(self.zero(), |s, (&j, &a)| {
            self.add(s, self.mul(a, v[j as usize]))
        })
    }
    /// `y ← y + f·x`.
    fn axpy(&self, y: &mut [Self::E], f: Self::E, x: &[Self::E]) {
        if self.is_zero(f) {
            return;
        }
        for (a, &b) in y.iter_mut().zip(x) {
            *a = self.add(*a, self.mul(f, b));
        }
    }
}

/// `Z/n` for `n < 2^64` on `u64` residues.
struct Mod64 {
    n: u64,
    /// `2^64`, `2^128` and `2^192 mod n`, to reduce a 192-bit sum.
    r64: u64,
    r128: u64,
    r192: u64,
    /// `⌊(2^64 − 1)/n⌋` (Barrett) and `−n^{-1} mod 2^64` (Montgomery, odd
    /// `n`; 0 for `n = 2`).
    mu: u64,
    ninv: u64,
}

impl Mod64 {
    fn new(n: u64) -> Mod64 {
        let n128 = n as u128;
        let r64 = (u64::MAX % n + 1) % n;
        let r128 = (r64 as u128 * r64 as u128 % n128) as u64;
        let r192 = (r128 as u128 * r64 as u128 % n128) as u64;
        let ninv = if n % 2 == 1 {
            // n^{-1} mod 2^64 by Newton iteration, negated.
            let mut inv = 1u64;
            for _ in 0..6 {
                inv = inv.wrapping_mul(2u64.wrapping_sub(n.wrapping_mul(inv)));
            }
            inv.wrapping_neg()
        } else {
            0
        };
        Mod64 {
            n,
            r64,
            r128,
            r192,
            mu: u64::MAX / n,
            ninv,
        }
    }

    /// `x mod n` (Barrett: the estimate is at most two short).
    #[inline]
    fn red(&self, x: u64) -> u64 {
        let q = ((x as u128 * self.mu as u128) >> 64) as u64;
        let mut r = x - q * self.n;
        while r >= self.n {
            r -= self.n;
        }
        r
    }

    /// `t·2^{-64} mod n` for `t < n·2^64`, odd `n` (Montgomery).
    #[inline]
    fn redc(&self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.ninv);
        let (s, carry) = t.overflowing_add(m as u128 * self.n as u128);
        // s ≡ 0 mod 2^64 and (s + carry·2^128)/2^64 < 2n.
        let q = (s >> 64) as u64;
        if carry || q >= self.n {
            q.wrapping_sub(self.n)
        } else {
            q
        }
    }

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

    /// `(hi·2^128 + lo) mod n`.
    #[inline]
    fn fold(&self, hi: u64, lo: u128) -> u64 {
        if self.ninv == 0 {
            let n = self.n as u128;
            // hi·r128 ≤ (2^64 − 1)², plus lo mod n < 2^64: no overflow.
            return ((hi as u128 * self.r128 as u128 + lo % n) % n) as u64;
        }
        // lo ≡ lo' = (lo_hi mod n)·2^64 + lo_lo < n·2^64, and
        // lo' mod n = redc(redc(lo')·2^128) as redc divides by 2^64.
        let t = ((self.red((lo >> 64) as u64) as u128) << 64) | (lo as u64 as u128);
        let mut r = self.redc(self.redc(t) as u128 * self.r128 as u128);
        if hi != 0 {
            // hi·2^128 = redc((hi mod n)·2^192).
            let h = self.redc(self.red(hi) as u128 * self.r192 as u128);
            r = self.add(r, h);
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
    fn one(&self) -> u64 {
        1 % self.n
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
    fn random(&self, rng: &mut StdRng) -> u64 {
        rng.gen_range(0..self.n)
    }
    fn dot(&self, a: &[u64], b: &[u64]) -> u64 {
        let (mut lo, mut hi) = (0u128, 0u64);
        for (&x, &y) in a.iter().zip(b) {
            let (s, o) = lo.overflowing_add(x as u128 * y as u128);
            lo = s;
            hi += o as u64;
        }
        self.fold(hi, lo)
    }
    /// `a·2^64 mod n` for odd `n` (Montgomery form), so that one
    /// Montgomery reduction finishes a sparse dot product.
    fn matrix_form(&self, a: u64) -> u64 {
        if self.ninv == 0 {
            a
        } else {
            self.mul(a, self.r64)
        }
    }
    fn sparse_dot(&self, idx: &[u32], vals: &[u64], v: &[u64]) -> u64 {
        let (mut lo, mut hi) = (0u128, 0u64);
        for (&j, &a) in idx.iter().zip(vals) {
            let (s, o) = lo.overflowing_add(a as u128 * v[j as usize] as u128);
            lo = s;
            hi += o as u64;
        }
        if self.ninv == 0 {
            return self.fold(hi, lo);
        }
        // (hi·2^128 + lo)·2^{-64} = redc(lo') + hi·2^64, lo' ≡ lo below n·2^64.
        let t = ((self.red((lo >> 64) as u64) as u128) << 64) | (lo as u64 as u128);
        let r = self.redc(t);
        if hi == 0 {
            r
        } else {
            self.add(r, self.mul(self.red(hi), self.r64))
        }
    }
    fn axpy(&self, y: &mut [u64], f: u64, x: &[u64]) {
        if f == 0 {
            return;
        }
        // Shoup: with f' = ⌊f·2^64/n⌋ and q = ⌊b·f'/2^64⌋, b·f − q·n ∈ [0, 2n).
        let n = self.n as u128;
        let fs = (((f as u128) << 64) / n) as u64;
        for (a, &b) in y.iter_mut().zip(x) {
            let q = (b as u128 * fs as u128) >> 64;
            let mut t = b as u128 * f as u128 - q * n;
            if t >= n {
                t -= n;
            }
            let s = *a as u128 + t;
            *a = if s >= n { (s - n) as u64 } else { s as u64 };
        }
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
    fn one(&self) -> Fe {
        Fe::ONE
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
    fn random(&self, rng: &mut StdRng) -> Fe {
        self.f.random(rng)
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

/// Live entries (at 8 bytes each) above which elimination stops; the cap
/// is divided by the element size ratio for wider moduli.
const DENSE_SWITCH_ENTRIES: usize = 40_000_000;
/// A pivot row longer than this, with other live rows carrying its column,
/// stops elimination.
const DENSE_SWITCH_ROW: usize = 400;
/// Smallest core (columns, `x` included) that Wiedemann takes, and below
/// which elimination never stops early for it.
const WIEDEMANN_MIN_DIM: usize = 1_000;
/// Elimination stops for Wiedemann once the Wiedemann cost estimate of the
/// live part has risen by this factor above the smallest value seen.
const WIEDEMANN_STOP_RISE: f64 = 1.05;
/// Wiedemann attempts with fresh randomness before giving up.
const WIEDEMANN_ATTEMPTS: u32 = 6;
/// Largest dense cost estimate taken as a fallback when every Wiedemann
/// attempt fails (about a 1,800-column core).
const DENSE_FALLBACK_COST: f64 = 2e9;
/// Seed of the Wiedemann randomness (mixed with the core shape and the
/// attempt number).
const WIEDEMANN_SEED: u64 = 0x5749_4544_454d_414e;

/// Which method finishes a core.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum CoreChoice {
    /// By the cost estimates (the default).
    Cost,
    /// Always dense (no early stop either): the solver before Wiedemann.
    Dense,
    /// Always Wiedemann.
    #[cfg_attr(not(test), allow(dead_code))]
    Wiedemann,
}

/// Switches between the phases. [`solve_log_sparse`] uses the defaults;
/// tests pass their own to force a path.
#[derive(Clone, Copy, Debug)]
pub(crate) struct SolveConfig {
    /// Live entries (at 8 bytes each) above which elimination stops.
    pub dense_switch_entries: usize,
    /// Pivot row length above which elimination stops (0: stop at the
    /// first column held by two live rows).
    pub dense_switch_row: usize,
    /// Smallest core Wiedemann takes under [`CoreChoice::Cost`], and the
    /// live dimension from which elimination may stop early for it.
    pub wiedemann_min_dim: usize,
    pub core: CoreChoice,
    /// Wiedemann attempts with fresh randomness.
    pub wiedemann_attempts: u32,
    /// Largest dense cost taken as a fallback after Wiedemann fails.
    pub dense_fallback_cost: f64,
    pub seed: u64,
}

impl Default for SolveConfig {
    fn default() -> Self {
        SolveConfig {
            dense_switch_entries: DENSE_SWITCH_ENTRIES,
            dense_switch_row: DENSE_SWITCH_ROW,
            wiedemann_min_dim: WIEDEMANN_MIN_DIM,
            core: CoreChoice::Cost,
            wiedemann_attempts: WIEDEMANN_ATTEMPTS,
            dense_fallback_cost: DENSE_FALLBACK_COST,
            seed: WIEDEMANN_SEED,
        }
    }
}

/// Multiplications of Gaussian elimination on a dense `rows × cols` core.
fn dense_cost(rows: usize, cols: usize) -> f64 {
    let (r, c) = (rows as f64, cols as f64);
    let m = r.min(c);
    m * r * c - (r + c) * m * m / 2.0 + m * m * m / 3.0
}

/// Multiplications of a Wiedemann solve on a core with `cols` columns and
/// `nnz` entries (see the module documentation).
fn wiedemann_cost(cols: usize, nnz: usize) -> f64 {
    let (c, e) = (cols as f64, nnz as f64);
    4.0 * c * e + 5.0 * c * c
}

/// Solve for `x = log D₂` from `relations` over `fb_size` factor-base
/// columns, modulo the prime `n < 2^256`. A modulus that is not a prime
/// below `2^256` gives `x = None` and `consistent = false`.
pub fn solve_log_sparse(relations: &[Relation], fb_size: usize, n: &BigUint) -> SparseSolve {
    solve_log_sparse_with(relations, fb_size, n, &SolveConfig::default())
}

/// [`solve_log_sparse`] with explicit switches.
pub(crate) fn solve_log_sparse_with(
    relations: &[Relation],
    fb_size: usize,
    n: &BigUint,
    cfg: &SolveConfig,
) -> SparseSolve {
    let bits = n.bits() as u32;
    let (x, mut stats) = if let Some(n64) = n.to_u64() {
        if n64 < 2 {
            (None, bad_modulus(relations.len()))
        } else {
            let ring = Mod64::new(n64);
            let rows = rows_from_relations(&ring, relations, fb_size);
            let (x, s) = solve_core(&ring, rows, fb_size, cfg);
            (x.map(|v| ring.to_big(v)), s)
        }
    } else {
        match Fp::new_big(n) {
            Ok(f) => {
                let ring = ModWide { f };
                let rows = rows_from_relations(&ring, relations, fb_size);
                let (x, s) = solve_core(&ring, rows, fb_size, cfg);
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
            let ring = Mod64::new(n64);
            let rows = rows_from_weighted(&ring, relations, fb_size);
            let (x, s) = solve_core(&ring, rows, fb_size, &SolveConfig::default());
            (x.map(|v| ring.to_big(v)), s)
        }
    } else {
        match Fp::new_big(n) {
            Ok(f) => {
                let ring = ModWide { f };
                let rows = rows_from_weighted(&ring, relations, fb_size);
                let (x, s) = solve_core(&ring, rows, fb_size, &SolveConfig::default());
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
    cfg: &SolveConfig,
) -> (Option<R::E>, SparseStats) {
    let mut stats = SparseStats {
        rows_in: rows.len(),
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
    // Live rows, and factor-base columns not yet done (a column whose
    // weight drops to zero is popped, and counted out, on the next step).
    let mut live_rows = alive.iter().filter(|&&a| a).count();
    let mut live_cols = heap.len();
    let early_stop = cfg.core != CoreChoice::Dense;
    let mut w_min = f64::INFINITY;
    let mut stopped = false;
    while let Some(Reverse((w, c))) = heap.pop() {
        let cu = c as usize;
        if done[cu] || w != weight[cu] {
            continue;
        }
        if weight[cu] == 0 {
            done[cu] = true;
            live_cols -= 1;
            continue;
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
            live_cols -= 1;
            weight[cu] = 0;
            continue;
        }
        let pivot = *holders
            .iter()
            .min_by_key(|&&ri| rows[ri as usize].entries.len())
            .expect("non-empty");
        let plen = rows[pivot as usize].entries.len();
        if early_stop && live_cols + 1 >= cfg.wiedemann_min_dim {
            let wc = wiedemann_cost(live_cols + 1, live_entries);
            w_min = w_min.min(wc);
            if wc > WIEDEMANN_STOP_RISE * w_min && wc < dense_cost(live_rows, live_cols + 1) {
                stopped = true;
                break;
            }
        }
        if plen > cfg.dense_switch_row && holders.len() > 1 {
            stopped = true;
            break;
        }
        if live_entries > switch_entries {
            stopped = true;
            break;
        }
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
        live_rows -= 1;
        live_entries -= plen;
        for &(cc, _) in &prow.entries {
            weight[cc as usize] -= 1;
            if !done[cc as usize] && cc != c {
                heap.push(Reverse((weight[cc as usize], cc)));
            }
        }
        done[cu] = true;
        live_cols -= 1;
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
                live_rows -= 1;
            }
            rows[rio] = new;
        }
    }

    if stopped {
        let core = Core::new(&rows, &alive, xcol);
        let (r, c, e) = (core.m.nrows(), core.dim, core.m.nnz());
        let dcost = dense_cost(r, c);
        let use_wiedemann = match cfg.core {
            CoreChoice::Dense => false,
            CoreChoice::Wiedemann => true,
            CoreChoice::Cost => c >= cfg.wiedemann_min_dim && wiedemann_cost(c, e) < dcost,
        };
        if use_wiedemann {
            stats.method = SolveMethod::Wiedemann;
            if !stats.consistent {
                return (None, stats);
            }
            match wiedemann_core(ring, &core, cfg, &mut stats) {
                Wsolve::X(x) => {
                    stats.x_rows = 1;
                    return (Some(x), stats);
                }
                Wsolve::Undetermined => return (None, stats),
                Wsolve::Inconsistent => {
                    stats.consistent = false;
                    return (None, stats);
                }
                Wsolve::Failed { solved } => {
                    if dcost > cfg.dense_fallback_cost {
                        stats.consistent &= solved;
                        return (None, stats);
                    }
                }
            }
        }
        stats.method = SolveMethod::Dense;
        let xpos = c - 1;
        stats.dense_rows = r;
        stats.dense_columns = c;
        let mut mat: Vec<Vec<R::E>> = (0..r)
            .map(|i| {
                let mut row = vec![ring.zero(); c + 1];
                let (idx, val) = core.m.row(i);
                for (&j, &v) in idx.iter().zip(val) {
                    row[j as usize] = v;
                }
                row[c] = core.rhs[i];
                row
            })
            .collect();
        drop(core);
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

// ── Wiedemann ──────────────────────────────────────────────────────────

/// Compressed sparse rows: row `i` is `idx/val[ptr[i]..ptr[i + 1]]`.
struct Csr<E> {
    ptr: Vec<usize>,
    idx: Vec<u32>,
    val: Vec<E>,
}

impl<E: Copy> Csr<E> {
    fn nrows(&self) -> usize {
        self.ptr.len() - 1
    }

    fn nnz(&self) -> usize {
        self.idx.len()
    }

    fn row(&self, i: usize) -> (&[u32], &[E]) {
        let (a, b) = (self.ptr[i], self.ptr[i + 1]);
        (&self.idx[a..b], &self.val[a..b])
    }

    /// The transpose, a matrix with `ncols` rows.
    fn transpose(&self, ncols: usize, zero: E) -> Csr<E> {
        let mut ptr = vec![0usize; ncols + 1];
        for &j in &self.idx {
            ptr[j as usize + 1] += 1;
        }
        for c in 0..ncols {
            ptr[c + 1] += ptr[c];
        }
        let mut next = ptr.clone();
        let mut idx = vec![0u32; self.nnz()];
        let mut val = vec![zero; self.nnz()];
        for i in 0..self.nrows() {
            let (cols, vals) = self.row(i);
            for (&j, &v) in cols.iter().zip(vals) {
                let at = &mut next[j as usize];
                idx[*at] = i as u32;
                val[*at] = v;
                *at += 1;
            }
        }
        Csr { ptr, idx, val }
    }
}

/// The live rows left by elimination, columns renumbered `0..dim` in
/// increasing order with `x` last.
struct Core<E> {
    m: Csr<E>,
    rhs: Vec<E>,
    dim: usize,
}

impl<E: Copy> Core<E> {
    fn new(rows: &[Row<E>], alive: &[bool], xcol: u32) -> Core<E> {
        let ncols = xcol as usize + 1;
        let live: Vec<usize> = (0..rows.len()).filter(|&i| alive[i]).collect();
        let mut seen = vec![false; ncols];
        let mut cols: Vec<u32> = Vec::new();
        for &ri in &live {
            for &(j, _) in &rows[ri].entries {
                if !seen[j as usize] && j != xcol {
                    seen[j as usize] = true;
                    cols.push(j);
                }
            }
        }
        cols.sort_unstable();
        let mut pos = vec![u32::MAX; ncols];
        for (k, &j) in cols.iter().enumerate() {
            pos[j as usize] = k as u32;
        }
        pos[xcol as usize] = cols.len() as u32;
        let mut m = Csr {
            ptr: Vec::with_capacity(live.len() + 1),
            idx: Vec::new(),
            val: Vec::new(),
        };
        m.ptr.push(0);
        let mut rhs = Vec::with_capacity(live.len());
        for &ri in &live {
            for &(j, v) in &rows[ri].entries {
                m.idx.push(pos[j as usize]);
                m.val.push(v);
            }
            m.ptr.push(m.idx.len());
            rhs.push(rows[ri].rhs);
        }
        Core {
            m,
            rhs,
            dim: cols.len() + 1,
        }
    }
}

/// Vector length from which dot products and updates run in parallel.
const PAR_LEN: usize = 1 << 16;
/// Chunk length of a parallel dot product or update.
const PAR_CHUNK: usize = 1 << 12;
/// Stored entries from which a sparse product runs its rows in parallel.
const PAR_NNZ: usize = 1 << 15;

fn par_dot<R: Ring>(ring: &R, a: &[R::E], b: &[R::E]) -> R::E {
    if a.len() < PAR_LEN {
        return ring.dot(a, b);
    }
    a.par_chunks(PAR_CHUNK)
        .zip(b.par_chunks(PAR_CHUNK))
        .map(|(x, y)| ring.dot(x, y))
        .reduce(|| ring.zero(), |p, q| ring.add(p, q))
}

fn par_axpy<R: Ring>(ring: &R, y: &mut [R::E], f: R::E, x: &[R::E]) {
    if y.len() < PAR_LEN {
        ring.axpy(y, f, x);
        return;
    }
    y.par_chunks_mut(PAR_CHUNK)
        .zip(x.par_chunks(PAR_CHUNK))
        .for_each(|(yc, xc)| ring.axpy(yc, f, xc));
}

/// `out = m·v`; a large `m` in four row blocks of about equal entries per
/// thread.
fn spmv<R: Ring>(ring: &R, m: &Csr<R::E>, v: &[R::E], out: &mut [R::E]) {
    let block = |first: usize, out: &mut [R::E]| {
        for (k, o) in out.iter_mut().enumerate() {
            let (idx, val) = m.row(first + k);
            *o = ring.sparse_dot(idx, val, v);
        }
    };
    if m.nnz() < PAR_NNZ {
        block(0, out);
        return;
    }
    let parts = 4 * rayon::current_num_threads();
    let mut blocks = Vec::with_capacity(parts);
    let (mut rest, mut first) = (out, 0);
    for k in 1..=parts {
        let end = if k == parts {
            m.nrows()
        } else {
            let target = m.nnz() * k / parts;
            m.ptr
                .partition_point(|&p| p < target)
                .clamp(first, m.nrows())
        };
        let (head, tail) = rest.split_at_mut(end - first);
        blocks.push((first, head));
        (rest, first) = (tail, end);
    }
    blocks
        .into_par_iter()
        .for_each(|(first, o)| block(first, o));
}

fn random_nonzero<R: Ring>(ring: &R, rng: &mut StdRng) -> R::E {
    loop {
        let v = ring.random(rng);
        if !ring.is_zero(v) {
            return v;
        }
    }
}

fn splitmix(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// The preconditioned core `A = D·Nᵀ·Δ·N·D` (symmetric, `dim × dim`) as
/// an operator: `D` and `Δ` random nonzero diagonals, `d_x = 1`.
struct Precond<'a, R: Ring> {
    ring: &'a R,
    /// `N·D`, by rows, entries in [`Ring::matrix_form`].
    nd: Csr<R::E>,
    /// `(Δ·N·D)ᵀ`, by columns of the core (`A = (Δ·N·D)ᵀ·(N·D)`), entries
    /// in [`Ring::matrix_form`].
    dndt: Csr<R::E>,
    /// `N·D·v` of the last product (length `rows`).
    scratch: Vec<R::E>,
    ops: u64,
    matvecs: u64,
}

impl<'a, R: Ring> Precond<'a, R> {
    fn new(ring: &'a R, core: &Core<R::E>, rng: &mut StdRng) -> Self {
        let (rows, dim) = (core.m.nrows(), core.dim);
        let mut d: Vec<R::E> = (0..dim).map(|_| random_nonzero(ring, rng)).collect();
        d[dim - 1] = ring.one();
        let delta: Vec<R::E> = (0..rows).map(|_| random_nonzero(ring, rng)).collect();
        let nd = Csr {
            ptr: core.m.ptr.clone(),
            idx: core.m.idx.clone(),
            val: core
                .m
                .idx
                .iter()
                .zip(&core.m.val)
                .map(|(&j, &v)| ring.matrix_form(ring.mul(v, d[j as usize])))
                .collect(),
        };
        let mut dndt = nd.transpose(dim, ring.zero());
        for (v, &i) in dndt.val.iter_mut().zip(&dndt.idx) {
            *v = ring.mul(*v, delta[i as usize]);
        }
        Precond {
            ring,
            nd,
            dndt,
            scratch: vec![ring.zero(); rows],
            ops: 2 * core.m.nnz() as u64,
            matvecs: 0,
        }
    }

    /// `out = A·v`.
    fn apply(&mut self, v: &[R::E], out: &mut [R::E]) {
        spmv(self.ring, &self.nd, v, &mut self.scratch);
        spmv(self.ring, &self.dndt, &self.scratch, out);
        self.ops += 2 * self.nd.nnz() as u64;
        self.matvecs += 1;
    }

    /// `scratch = N·D·v`; whether it is zero.
    fn core_product_is_zero(&mut self, v: &[R::E]) -> bool {
        spmv(self.ring, &self.nd, v, &mut self.scratch);
        self.ops += self.nd.nnz() as u64;
        self.matvecs += 1;
        self.scratch.iter().all(|&a| self.ring.is_zero(a))
    }

    /// `Σ_{i ≥ lo} g_i·A^{i−lo}·b` by Horner's rule (`deg g − lo`
    /// products; zero when `deg g < lo`).
    fn horner(&mut self, g: &[R::E], lo: usize, b: &[R::E]) -> Vec<R::E> {
        let ring = self.ring;
        let deg = g.len() - 1;
        let mut t = vec![ring.zero(); b.len()];
        if deg < lo {
            return t;
        }
        par_axpy(ring, &mut t, g[deg], b);
        let mut tmp = vec![ring.zero(); b.len()];
        for i in (lo..deg).rev() {
            self.apply(&t, &mut tmp);
            std::mem::swap(&mut t, &mut tmp);
            par_axpy(ring, &mut t, g[i], b);
        }
        self.ops += ((deg - lo + 1) * b.len()) as u64;
        t
    }
}

/// Berlekamp–Massey: the minimal polynomial (monic, lowest degree first)
/// of a linearly recurrent sequence whose linear complexity is at most
/// half its length.
fn berlekamp_massey<R: Ring>(ring: &R, s: &[R::E], ops: &mut u64) -> Vec<R::E> {
    let n = s.len();
    let zero = ring.zero();
    // srev[k] = s[n − 1 − k], so s[i − j] for j = 1..=l is srev[n − i..n − i + l].
    let srev: Vec<R::E> = s.iter().rev().copied().collect();
    let mut c = vec![ring.one()];
    let mut b = vec![ring.one()];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut binv = ring.one();
    for i in 0..n {
        let mut d = s[i];
        if l > 0 {
            d = ring.add(d, par_dot(ring, &c[1..=l], &srev[n - i..n - i + l]));
            *ops += l as u64;
        }
        if ring.is_zero(d) {
            m += 1;
            continue;
        }
        let coef = ring.neg(ring.mul(d, binv));
        let need = b.len() + m;
        if c.len() < need {
            c.resize(need, zero);
        }
        *ops += 1 + b.len() as u64;
        if 2 * l <= i {
            let t = c.clone();
            par_axpy(ring, &mut c[m..need], coef, &b);
            l = i + 1 - l;
            b = t;
            binv = ring.inv(d);
            m = 1;
        } else {
            par_axpy(ring, &mut c[m..need], coef, &b);
            m += 1;
        }
    }
    debug_assert!(c[(l + 1).min(c.len())..].iter().all(|&a| ring.is_zero(a)));
    // The connection polynomial C has degree ≤ l; the minimal polynomial
    // is its reciprocal λ^l·C(1/λ).
    c.resize(l + 1, zero);
    c.reverse();
    c
}

/// What a Wiedemann solve of a core established.
enum Wsolve<E> {
    /// `x`, forced, from a solution of every core row.
    X(E),
    /// A checked kernel vector moves `x` (the core has a solution).
    Undetermined,
    /// The nonsingular preconditioned core's unique solution misses a row.
    Inconsistent,
    /// No attempt proved anything; `solved`: one found a solution.
    Failed { solved: bool },
}

fn wiedemann_core<R: Ring>(
    ring: &R,
    core: &Core<R::E>,
    cfg: &SolveConfig,
    stats: &mut SparseStats,
) -> Wsolve<R::E> {
    let (rows, dim, nnz) = (core.m.nrows(), core.dim, core.m.nnz());
    stats.wiedemann_rows = rows;
    stats.wiedemann_dim = dim;
    stats.wiedemann_nonzeros = nnz;
    if rows == 0 {
        // Nothing constrains x.
        stats.wiedemann_outcome = WiedemannOutcome::Undetermined;
        return Wsolve::Undetermined;
    }
    let mut solved = false;
    for attempt in 0..cfg.wiedemann_attempts.max(1) {
        stats.wiedemann_attempts = attempt + 1;
        let seed = [rows, dim, nnz, attempt as usize]
            .iter()
            .fold(splitmix(cfg.seed), |h, &v| splitmix(h ^ v as u64));
        let mut rng = StdRng::seed_from_u64(seed);
        let mut op = Precond::new(ring, core, &mut rng);
        let got = wiedemann_attempt(&mut op, core, &mut rng);
        stats.mulmods += op.ops;
        stats.wiedemann_matvecs += op.matvecs;
        match got {
            Attempt::X(x, how) => {
                stats.wiedemann_outcome = how;
                return Wsolve::X(x);
            }
            Attempt::Undetermined => {
                stats.wiedemann_outcome = WiedemannOutcome::Undetermined;
                return Wsolve::Undetermined;
            }
            Attempt::Inconsistent => {
                stats.wiedemann_outcome = WiedemannOutcome::Inconsistent;
                return Wsolve::Inconsistent;
            }
            Attempt::Retry { solved: s } => solved |= s,
        }
    }
    stats.wiedemann_outcome = WiedemannOutcome::Failed;
    Wsolve::Failed { solved }
}

enum Attempt<E> {
    X(E, WiedemannOutcome),
    Undetermined,
    Inconsistent,
    Retry { solved: bool },
}

/// One Wiedemann attempt (steps 2–5 of the module documentation).
fn wiedemann_attempt<R: Ring>(
    op: &mut Precond<R>,
    core: &Core<R::E>,
    rng: &mut StdRng,
) -> Attempt<R::E> {
    let ring = op.ring;
    let dim = core.dim;
    let zero = ring.zero();
    let random_vec =
        |rng: &mut StdRng| -> Vec<R::E> { (0..dim).map(|_| ring.random(rng)).collect() };

    // The sequence wᵀ·A^i·w, i < 2·dim, and its minimal polynomial λ^s·g.
    // A is symmetric, so wᵀ·A^{2k}·w = (A^k·w)ᵀ·(A^k·w) and
    // wᵀ·A^{2k+1}·w = (A^k·w)ᵀ·(A^{k+1}·w): dim products give 2·dim terms.
    let mut v = random_vec(rng);
    let mut tmp = vec![zero; dim];
    let mut seq = Vec::with_capacity(2 * dim);
    for _ in 0..dim {
        seq.push(par_dot(ring, &v, &v));
        op.apply(&v, &mut tmp);
        seq.push(par_dot(ring, &v, &tmp));
        std::mem::swap(&mut v, &mut tmp);
    }
    op.ops += (2 * dim * dim) as u64;
    let f = berlekamp_massey(ring, &seq, &mut op.ops);
    drop(seq);
    let s = f.iter().take_while(|&&a| ring.is_zero(a)).count();
    let g = &f[s..];
    // deg f = dim with f(0) ≠ 0: f is the characteristic polynomial of A,
    // and A is invertible.
    let nonsingular = s == 0 && f.len() == dim + 1;
    let neg_g0_inv = ring.neg(ring.inv(g[0]));
    let scale = |t: &mut Vec<R::E>| {
        for a in t.iter_mut() {
            *a = ring.mul(*a, neg_g0_inv);
        }
    };

    // A·z = (Δ·N·D)ᵀ·c, checked on every core row.
    let mut b = vec![zero; dim];
    spmv(ring, &op.dndt, &core.rhs, &mut b);
    op.ops += op.dndt.nnz() as u64;
    let mut z = op.horner(g, 1, &b);
    scale(&mut z);
    op.ops += dim as u64;
    op.core_product_is_zero(&z);
    if op.scratch != core.rhs {
        return if nonsingular {
            Attempt::Inconsistent
        } else {
            Attempt::Retry { solved: false }
        };
    }
    let x = z[dim - 1];
    if nonsingular {
        return Attempt::X(x, WiedemannOutcome::Nonsingular);
    }

    // A·v = e_x, checked exactly: ω = Δ·N·D·v combines the core rows into
    // x alone (ωᵀ·N·D = (A·v)ᵀ = e_xᵀ, and d_x = 1).
    let mut ex = vec![zero; dim];
    ex[dim - 1] = ring.one();
    let mut cert = op.horner(g, 1, &ex);
    scale(&mut cert);
    op.ops += dim as u64;
    op.apply(&cert, &mut tmp);
    if tmp == ex {
        return Attempt::X(x, WiedemannOutcome::Certificate);
    }

    // A kernel vector of N·D that moves x: g(A)·w', then A·(…) up to s times.
    let w = random_vec(rng);
    let mut t = op.horner(g, 0, &w);
    for _ in 0..=s {
        if t.iter().all(|&a| ring.is_zero(a)) {
            break;
        }
        if op.core_product_is_zero(&t) {
            if !ring.is_zero(t[dim - 1]) {
                return Attempt::Undetermined;
            }
            break;
        }
        spmv(ring, &op.dndt, &op.scratch, &mut t);
        op.ops += op.dndt.nnz() as u64;
    }
    Attempt::Retry { solved: true }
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
        planted_rows(field, fb, fb + 12, 2, 6, seed)
    }

    /// [`planted`] with `rows` rows of `wmin..=wmax` entries each.
    fn planted_rows(
        field: &Fp,
        fb: usize,
        rows: usize,
        wmin: u64,
        wmax: u64,
        seed: u64,
    ) -> (Vec<Relation>, Fe) {
        let mut rng = StdRng::seed_from_u64(seed);
        let ys: Vec<Fe> = (0..fb).map(|_| field.random(&mut rng)).collect();
        let x = field.random(&mut rng);
        let mut rels = Vec::new();
        for i in 0..rows {
            let w = wmin + rng.next_u64() % (wmax - wmin + 1);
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

    /// Stop elimination at the first column held by two rows and finish
    /// with `core`; no dense fallback after a failed Wiedemann.
    fn forced(core: CoreChoice) -> SolveConfig {
        SolveConfig {
            dense_switch_row: 0,
            wiedemann_min_dim: 0,
            core,
            dense_fallback_cost: 0.0,
            ..SolveConfig::default()
        }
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

    /// Both rings give the same answer on moduli below `2^64`, including
    /// the top of the old range and a prime just under `2^64`.
    #[test]
    fn narrow_and_wide_rings_agree_below_2p64() {
        let cfg = SolveConfig::default();
        for n in [101u64, 1_000_003, (1u64 << 63) - 25, u64::MAX - 58] {
            let field = Fp::new(n).unwrap();
            for seed in 0..4u64 {
                let (rels, x) = planted(&field, 80, seed);
                let (a, sa) = solve_core(
                    &Mod64 { n },
                    rows_from_relations(&Mod64 { n }, &rels, 80),
                    80,
                    &cfg,
                );
                let (b, sb) = solve_core(
                    &ModWide { f: field },
                    rows_from_relations(&ModWide { f: field }, &rels, 80),
                    80,
                    &cfg,
                );
                assert_eq!(a.map(Fe::from_u64), b, "n = {n}, seed {seed}");
                assert_eq!(sa, sb, "n = {n}, seed {seed}");
                if n > 1_000 {
                    assert_eq!(b, Some(x), "n = {n}, seed {seed}");
                }
            }
        }
    }

    /// Planted systems modulo 128-, 255- and 256-bit primes recover `x`.
    #[test]
    fn recovers_planted_logs_modulo_wide_primes() {
        let primes = [
            (BigUint::from(1u32) << 127u32) - 1u32,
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

    /// The `u64` ring's lazy dot products (192-bit sums folded by Barrett
    /// and Montgomery steps) and Shoup updates match plain arithmetic.
    #[test]
    fn mod64_kernels_match_plain_arithmetic() {
        let mut rng = StdRng::seed_from_u64(5);
        for n in [
            2u64,
            3,
            5,
            1_000_003,
            (1 << 61) - 1,
            (1 << 63) - 25,
            u64::MAX - 58,
        ] {
            let ring = Mod64::new(n);
            for len in [0usize, 1, 2, 7, 64, 1000] {
                let a: Vec<u64> = (0..len).map(|_| ring.random(&mut rng)).collect();
                let b: Vec<u64> = (0..len).map(|_| ring.random(&mut rng)).collect();
                let plain = a
                    .iter()
                    .zip(&b)
                    .fold(0, |s, (&x, &y)| ring.add(s, ring.mul(x, y)));
                assert_eq!(ring.dot(&a, &b), plain, "n = {n}, len {len}");
                let idx: Vec<u32> = (0..len as u32).rev().collect();
                let brev: Vec<u64> = b.iter().rev().copied().collect();
                let am: Vec<u64> = a.iter().map(|&x| ring.matrix_form(x)).collect();
                assert_eq!(ring.sparse_dot(&idx, &am, &brev), plain, "n = {n}");
                let f = ring.random(&mut rng);
                let mut y = a.clone();
                ring.axpy(&mut y, f, &b);
                for i in 0..len {
                    assert_eq!(y[i], ring.add(a[i], ring.mul(f, b[i])), "n = {n}");
                }
            }
            // Sums of products near n² overflow 128 bits many times.
            let top = vec![n - 1; 5000];
            let expect = ring.mul(ring.mul(n - 1, n - 1), 5000 % n);
            assert_eq!(ring.dot(&top, &top), expect, "n = {n}");
            let idx: Vec<u32> = (0..5000).collect();
            let topm = vec![ring.matrix_form(n - 1); 5000];
            assert_eq!(ring.sparse_dot(&idx, &topm, &top), expect, "n = {n}");
        }
    }

    /// The same system finished densely and by Wiedemann (no fallback) on
    /// the same core: both must agree, and Wiedemann must have proved its
    /// answer.
    fn dense_and_wiedemann(
        rels: &[Relation],
        fb: usize,
        n: &BigUint,
    ) -> (SparseSolve, SparseSolve) {
        let d = solve_log_sparse_with(rels, fb, n, &forced(CoreChoice::Dense));
        let w = solve_log_sparse_with(rels, fb, n, &forced(CoreChoice::Wiedemann));
        assert_eq!(d.stats.method, SolveMethod::Dense, "{:?}", d.stats);
        assert_eq!(w.stats.method, SolveMethod::Wiedemann, "{:?}", w.stats);
        assert_eq!(
            (w.stats.wiedemann_rows, w.stats.wiedemann_dim),
            (d.stats.dense_rows, d.stats.dense_columns)
        );
        assert_eq!(w.x, d.x, "dense {:?}\nwiedemann {:?}", d.stats, w.stats);
        assert_eq!(w.stats.consistent, d.stats.consistent);
        (d, w)
    }

    /// Planted cores forced through Wiedemann agree with the dense finish
    /// and the planted `x`, modulo a 20-bit and a 61-bit prime.
    #[test]
    fn wiedemann_agrees_with_dense_on_planted_cores() {
        for n in [1_000_003u64, (1u64 << 61) - 1] {
            let field = Fp::new(n).unwrap();
            for (seed, fb) in [(1u64, 300usize), (2, 600), (3, 1000), (4, 1500)] {
                let (rels, x) = planted(&field, fb, seed);
                let (_, w) = dense_and_wiedemann(&rels, fb, &BigUint::from(n));
                println!("n = {n}, fb = {fb}: {:?}", w.stats);
                assert!(w.stats.consistent);
                assert!(w.stats.wiedemann_dim > fb / 2);
                match w.stats.wiedemann_outcome {
                    WiedemannOutcome::Nonsingular | WiedemannOutcome::Certificate => {
                        assert_eq!(w.x, Some(x.to_biguint()), "n = {n}, fb = {fb}")
                    }
                    WiedemannOutcome::Undetermined => assert_eq!(w.x, None),
                    other => panic!("n = {n}, fb = {fb}: {other:?}"),
                }
            }
        }
    }

    /// The same modulo 127- and 255-bit primes (the 256-bit ring).
    #[test]
    fn wiedemann_agrees_with_dense_modulo_wide_primes() {
        for n in [
            (BigUint::from(1u32) << 127u32) - 1u32,
            (BigUint::from(1u32) << 255u32) - 19u32,
        ] {
            let field = Fp::new_big(&n).unwrap();
            for (seed, fb) in [(11u64, 150usize), (12, 400)] {
                let (rels, x) = planted(&field, fb, seed);
                let (_, w) = dense_and_wiedemann(&rels, fb, &n);
                println!("n = {n}, fb = {fb}: {:?}", w.stats);
                assert!(w.stats.consistent);
                if w.x.is_some() {
                    assert_eq!(w.x, Some(x.to_biguint()));
                }
                assert!(matches!(
                    w.stats.wiedemann_outcome,
                    WiedemannOutcome::Nonsingular
                        | WiedemannOutcome::Certificate
                        | WiedemannOutcome::Undetermined
                ));
            }
        }
    }

    /// Both rings take the same Wiedemann path to the same `x` below 2^64.
    #[test]
    fn wiedemann_in_both_rings_below_2p64() {
        let cfg = forced(CoreChoice::Wiedemann);
        for n in [1_000_003u64, u64::MAX - 58] {
            let field = Fp::new(n).unwrap();
            let (rels, x) = planted(&field, 300, 21);
            let (a, sa) = solve_core(
                &Mod64 { n },
                rows_from_relations(&Mod64 { n }, &rels, 300),
                300,
                &cfg,
            );
            let (b, sb) = solve_core(
                &ModWide { f: field },
                rows_from_relations(&ModWide { f: field }, &rels, 300),
                300,
                &cfg,
            );
            assert_eq!(sa.method, SolveMethod::Wiedemann);
            assert_eq!(sb.method, SolveMethod::Wiedemann);
            assert_eq!(a.map(Fe::from_u64), b, "n = {n}");
            assert_eq!(b, Some(x), "n = {n}: {sa:?}");
        }
    }

    /// Fixed seeds: two runs give the same answer and the same counters.
    #[test]
    fn wiedemann_is_reproducible() {
        let n = (1u64 << 61) - 1;
        let field = Fp::new(n).unwrap();
        let (rels, _) = planted(&field, 800, 31);
        let cfg = forced(CoreChoice::Wiedemann);
        let a = solve_log_sparse_with(&rels, 800, &BigUint::from(n), &cfg);
        let b = solve_log_sparse_with(&rels, 800, &BigUint::from(n), &cfg);
        assert_eq!(a.x, b.x);
        assert_eq!(a.stats, b.stats);
        assert!(a.stats.wiedemann_matvecs > 0);
    }

    /// 20,000 factor-base columns, rows of 5 to 8 small entries: elimination
    /// stops early near the smallest Wiedemann estimate, and Wiedemann
    /// solves a core of more than 10,000 columns whose dense elimination
    /// would cost about 5·10^11 multiplications (and a gigabyte of matrix).
    /// Rows of 5 to 30 entries solve the same way, at three times the
    /// work.
    #[test]
    fn wiedemann_solves_a_large_sparse_system() {
        let n = (1u64 << 61) - 1;
        let field = Fp::new(n).unwrap();
        let fb = 20_000;
        let (rels, x) = planted_rows(&field, fb, fb + 40, 5, 8, 41);
        let t = std::time::Instant::now();
        let s = solve_log_sparse(&rels, fb, &BigUint::from(n));
        let secs = t.elapsed().as_secs_f64();
        println!("{secs:.2} s: {:?}", s.stats);
        assert_eq!(s.stats.method, SolveMethod::Wiedemann, "{:?}", s.stats);
        assert_eq!(s.x, Some(x.to_biguint()));
        assert!(s.stats.consistent);
        let (r, c) = (s.stats.wiedemann_rows, s.stats.wiedemann_dim);
        assert!(c > 10_000);
        assert!(dense_cost(r, c) > 4e11);
        assert!(dense_cost(r, c) > 20.0 * wiedemann_cost(c, s.stats.wiedemann_nonzeros));
    }

    /// Copies of factor-base columns leave those `y` undetermined while
    /// `x` stays forced: the core is singular and Wiedemann proves `x` with
    /// a row combination.
    #[test]
    fn wiedemann_proves_x_with_rank_deficient_y() {
        let primes = [
            BigUint::from((1u64 << 61) - 1),
            (BigUint::from(1u32) << 127u32) - 1u32,
        ];
        for n in &primes {
            let field = Fp::new_big(n).unwrap();
            let fb = 400;
            let dups = 40;
            let (mut rels, x) = planted(&field, fb, 51);
            // Column fb + k repeats column k (planted y = 0): y_k and
            // y_{fb+k} are fixed only through their sum.
            for r in rels.iter_mut() {
                let extra: Vec<(usize, i64)> = r
                    .coeffs
                    .iter()
                    .filter(|&&(j, _)| j < dups)
                    .map(|&(j, c)| (fb + j, c))
                    .collect();
                r.coeffs.extend(extra);
            }
            let (_, w) = dense_and_wiedemann(&rels, fb + dups, n);
            println!("{n}: {:?}", w.stats);
            assert_eq!(w.x, Some(x.to_biguint()));
            assert_eq!(w.stats.wiedemann_outcome, WiedemannOutcome::Certificate);
        }
    }

    /// A column equal to the anchored rows' `β` lets `x` and that `y`
    /// trade off: `x` is not determined, and Wiedemann shows it with a
    /// kernel vector.
    #[test]
    fn wiedemann_reports_an_undetermined_x() {
        let primes = [
            BigUint::from(1_000_003u64),
            (BigUint::from(1u32) << 127u32) - 1u32,
        ];
        for n in &primes {
            let field = Fp::new_big(n).unwrap();
            let fb = 400;
            let (mut rels, x) = planted(&field, fb, 61);
            for (i, r) in rels.iter_mut().enumerate() {
                if r.beta.bits() == 0 {
                    continue;
                }
                // β ← b small, α ← α + (β − b)·x, and column fb with b.
                let b = 1 + (i % 3) as i64;
                let shift = field.mul(field.sub(field.reduce_big(&r.beta), field.reduce_i64(b)), x);
                r.alpha = field.add(field.reduce_big(&r.alpha), shift).to_biguint();
                r.beta = BigUint::from(b as u64);
                r.coeffs.push((fb, b));
            }
            let (d, w) = dense_and_wiedemann(&rels, fb + 1, n);
            println!("{n}: {:?}", w.stats);
            assert_eq!(d.x, None);
            assert_eq!(w.x, None);
            assert!(w.stats.consistent);
            assert_eq!(w.stats.wiedemann_outcome, WiedemannOutcome::Undetermined);
            assert_eq!(solve_log_sparse(&rels, fb + 1, n).x, None);
        }
    }

    /// Rows repeated with a different right side make the system
    /// inconsistent; Wiedemann never reports an `x` for it.
    #[test]
    fn wiedemann_never_returns_x_for_an_inconsistent_system() {
        for n in [
            BigUint::from((1u64 << 61) - 1),
            (BigUint::from(1u32) << 127u32) - 1u32,
        ] {
            let field = Fp::new_big(&n).unwrap();
            let fb = 300;
            let (mut rels, _) = planted(&field, fb, 71);
            for k in [3usize, 50, 120] {
                let mut r = rels[k].clone();
                r.alpha = field.add(field.reduce_big(&r.alpha), Fe::ONE).to_biguint();
                rels.push(r);
            }
            let (_, w) = dense_and_wiedemann(&rels, fb, &n);
            println!("{n}: {:?}", w.stats);
            assert_eq!(w.x, None);
            assert!(!w.stats.consistent);
            assert!(matches!(
                w.stats.wiedemann_outcome,
                WiedemannOutcome::Inconsistent | WiedemannOutcome::Failed
            ));
            // With the dense fallback the inconsistency is certain.
            let cfg = SolveConfig {
                dense_fallback_cost: f64::INFINITY,
                ..forced(CoreChoice::Wiedemann)
            };
            let s = solve_log_sparse_with(&rels, fb, &n, &cfg);
            assert_eq!(s.x, None);
            assert!(!s.stats.consistent);
        }
    }

    /// Over `F_5`, `F_7` and `F_11` random projections often lose factors
    /// of the minimal polynomial: Wiedemann alone may fail, but what it
    /// reports is right, and with retries and the dense fallback the
    /// answer always matches the dense finish.
    #[test]
    fn wiedemann_over_tiny_fields() {
        let (mut runs, mut failed) = (0, 0);
        for n in [5u64, 7, 11] {
            let field = Fp::new(n).unwrap();
            let nb = BigUint::from(n);
            for seed in 0..12u64 {
                let fb = 40 + 30 * (seed as usize % 4);
                let (rels, _) = planted(&field, fb, 1000 + seed);
                let d = solve_log_sparse_with(&rels, fb, &nb, &forced(CoreChoice::Dense));
                let alone = solve_log_sparse_with(&rels, fb, &nb, &forced(CoreChoice::Wiedemann));
                runs += 1;
                match alone.stats.wiedemann_outcome {
                    WiedemannOutcome::Nonsingular | WiedemannOutcome::Certificate => {
                        assert_eq!(alone.x, d.x, "n = {n}, seed {seed}")
                    }
                    WiedemannOutcome::Undetermined => {
                        assert_eq!(d.x, None, "n = {n}, seed {seed}");
                        assert_eq!(alone.x, None);
                    }
                    WiedemannOutcome::Inconsistent => panic!("n = {n}, seed {seed}"),
                    WiedemannOutcome::Failed => {
                        failed += 1;
                        assert_eq!(alone.x, None);
                    }
                    WiedemannOutcome::NotRun => panic!("not run"),
                }
                let cfg = SolveConfig {
                    dense_fallback_cost: f64::INFINITY,
                    ..forced(CoreChoice::Wiedemann)
                };
                let s = solve_log_sparse_with(&rels, fb, &nb, &cfg);
                assert_eq!(s.x, d.x, "n = {n}, seed {seed}: {:?}", s.stats);
                assert_eq!(s.stats.consistent, d.stats.consistent);
            }
        }
        println!("tiny fields: {failed} of {runs} Wiedemann runs failed every attempt");
        assert!(failed * 4 < runs, "{failed} of {runs}");
    }

    /// Under the default switches a small core is finished densely even
    /// when elimination stops early.
    #[test]
    fn small_cores_stay_dense() {
        let n = 1_000_003u64;
        let field = Fp::new(n).unwrap();
        let (rels, x) = planted(&field, 300, 81);
        let cfg = SolveConfig {
            dense_switch_row: 0,
            ..SolveConfig::default()
        };
        let s = solve_log_sparse_with(&rels, 300, &BigUint::from(n), &cfg);
        assert_eq!(s.stats.method, SolveMethod::Dense);
        assert_eq!(s.stats.wiedemann_attempts, 0);
        assert_eq!(s.x, Some(x.to_biguint()));
    }
}
