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
use num_traits::ToPrimitive;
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
    /// Rows that ended with only the `x` column, and whether they agreed.
    pub x_rows: usize,
    pub consistent: bool,
    /// Bits of the modulus `n`.
    pub modulus_bits: u32,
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

/// Solve for `x = log D₂` from `relations` over `fb_size` factor-base
/// columns, modulo the prime `n < 2^256`. A modulus that is not a prime
/// below `2^256` gives `x = None` and `consistent = false`.
pub fn solve_log_sparse(relations: &[Relation], fb_size: usize, n: &BigUint) -> SparseSolve {
    let bits = n.bits() as u32;
    let (x, mut stats) = if let Some(n64) = n.to_u64() {
        if n64 < 2 {
            (None, bad_modulus(relations.len()))
        } else {
            let ring = Mod64 { n: n64 };
            let rows = rows_from_relations(&ring, relations, fb_size);
            let (x, s) = solve_core(&ring, rows, fb_size);
            (x.map(|v| ring.to_big(v)), s)
        }
    } else {
        match Fp::new_big(n) {
            Ok(f) => {
                let ring = ModWide { f };
                let rows = rows_from_relations(&ring, relations, fb_size);
                let (x, s) = solve_core(&ring, rows, fb_size);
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
            let (x, s) = solve_core(&ring, rows, fb_size);
            (x.map(|v| ring.to_big(v)), s)
        }
    } else {
        match Fp::new_big(n) {
            Ok(f) => {
                let ring = ModWide { f };
                let rows = rows_from_weighted(&ring, relations, fb_size);
                let (x, s) = solve_core(&ring, rows, fb_size);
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
    let mut dense = false;
    while let Some(Reverse((w, c))) = heap.pop() {
        let cu = c as usize;
        if done[cu] || w != weight[cu] {
            continue;
        }
        if weight[cu] == 0 {
            done[cu] = true;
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
            weight[cu] = 0;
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

    /// Both rings give the same answer on moduli below `2^64`, including
    /// the top of the old range and a prime just under `2^64`.
    #[test]
    fn narrow_and_wide_rings_agree_below_2p64() {
        for n in [101u64, 1_000_003, (1u64 << 63) - 25, u64::MAX - 58] {
            let field = Fp::new(n).unwrap();
            for seed in 0..4u64 {
                let (rels, x) = planted(&field, 80, seed);
                let (a, sa) = solve_core(&Mod64 { n }, rows_from_relations(&Mod64 { n }, &rels, 80), 80);
                let (b, sb) =
                    solve_core(&ModWide { f: field }, rows_from_relations(&ModWide { f: field }, &rels, 80), 80);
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
}
