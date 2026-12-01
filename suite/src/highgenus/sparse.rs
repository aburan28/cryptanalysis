//! Sparse logarithm solve modulo a prime `n < 2^63` for the higher-genus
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
//! The dense solver costs `O(rows · cols²)` whatever the sparsity; rows
//! from line relations carry `≤ g + 2` entries and walk rows a few dozen,
//! so the elimination phase usually removes most columns at a cost of a
//! few multiplications per entry. Multiplications modulo `n` are counted.
//! The caller verifies `x` by a scalar multiplication; this module only
//! solves.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};

use num_traits::ToPrimitive;
use rayon::prelude::*;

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
}

/// Result of [`solve_log_sparse`].
#[derive(Clone, Debug)]
pub struct SparseSolve {
    pub x: Option<u64>,
    pub stats: SparseStats,
}

#[inline]
fn mulmod(a: u64, b: u64, n: u64) -> u64 {
    ((a as u128 * b as u128) % n as u128) as u64
}

fn powmod(mut a: u64, mut e: u64, n: u64) -> u64 {
    let mut r = 1u64 % n;
    a %= n;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, a, n);
        }
        a = mulmod(a, a, n);
        e >>= 1;
    }
    r
}

#[inline]
fn inv(a: u64, n: u64) -> u64 {
    powmod(a, n - 2, n)
}

/// A row: sorted `(column, value)` with nonzero values, plus its right side.
#[derive(Clone, Debug)]
struct Row {
    entries: Vec<(u32, u64)>,
    rhs: u64,
}

impl Row {
    fn coeff(&self, c: u32) -> Option<u64> {
        self.entries
            .binary_search_by_key(&c, |&(j, _)| j)
            .ok()
            .map(|i| self.entries[i].1)
    }
}

/// `target ← target − f · pivot` over sorted sparse rows.
fn axpy(target: &Row, f: u64, pivot: &Row, n: u64, mulmods: &mut u64) -> Row {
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
            let v = mulmod(f, b[j].1, n);
            if v != 0 {
                out.push((b[j].0, n - v));
            }
            j += 1;
        } else {
            *mulmods += 1;
            let sub = mulmod(f, b[j].1, n);
            let v = if a[i].1 >= sub {
                a[i].1 - sub
            } else {
                a[i].1 + n - sub
            };
            if v != 0 {
                out.push((a[i].0, v));
            }
            i += 1;
            j += 1;
        }
    }
    *mulmods += 1;
    let s = mulmod(f, pivot.rhs, n);
    let rhs = if target.rhs >= s {
        target.rhs - s
    } else {
        target.rhs + n - s
    };
    Row { entries: out, rhs }
}

/// Live rows times mean row length above which the rest goes dense.
const DENSE_SWITCH_ENTRIES: usize = 40_000_000;
/// A pivot row longer than this, with the live core small enough to fit,
/// sends the rest to the dense phase.
const DENSE_SWITCH_ROW: usize = 400;

/// Solve for `x = log D₂` from `relations` over `fb_size` factor-base
/// columns, modulo the prime `n < 2^63`.
pub fn solve_log_sparse(relations: &[Relation], fb_size: usize, n: u64) -> SparseSolve {
    let mut stats = SparseStats {
        rows_in: relations.len(),
        consistent: true,
        ..Default::default()
    };
    let xcol = fb_size as u32;
    let red = |v: i64| -> u64 { (v as i128).rem_euclid(n as i128) as u64 };
    let mut rows: Vec<Row> = relations
        .iter()
        .map(|r| {
            let mut m = BTreeMap::<u32, u64>::new();
            for &(i, c) in &r.coeffs {
                let e = m.entry(i as u32).or_default();
                *e = ((*e as u128 + red(c) as u128) % n as u128) as u64;
            }
            let beta = (&r.beta % n).to_u64().unwrap_or(0);
            if beta != 0 {
                m.insert(xcol, n - beta);
            }
            Row {
                entries: m.into_iter().filter(|&(_, v)| v != 0).collect(),
                rhs: (&r.alpha % n).to_u64().unwrap_or(0),
            }
        })
        .collect();
    let mut alive: Vec<bool> = rows.iter().map(|r| !r.entries.is_empty()).collect();
    // A row 0 = rhs with rhs ≠ 0 is a contradiction in the input.
    if rows.iter().any(|r| r.entries.is_empty() && r.rhs != 0) {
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
        if live_entries > DENSE_SWITCH_ENTRIES {
            dense = true;
            heap.push(Reverse((w, c)));
            break;
        }
        // Normalize the pivot row so its c-entry is 1.
        let pc = rows[pivot as usize].coeff(c).expect("pivot carries c");
        let pinv = inv(pc, n);
        let prow = {
            let r = &rows[pivot as usize];
            stats.mulmods += r.entries.len() as u64 + 1;
            Row {
                entries: r
                    .entries
                    .iter()
                    .map(|&(j, v)| (j, mulmod(v, pinv, n)))
                    .collect(),
                rhs: mulmod(r.rhs, pinv, n),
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
            let new = axpy(&rows[rio], f, &prow, n, &mut stats.mulmods);
            if new.entries.is_empty() && new.rhs != 0 {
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
        let mut mat: Vec<Vec<u64>> = live
            .iter()
            .map(|&ri| {
                let mut row = vec![0u64; width];
                for &(j, v) in &rows[ri].entries {
                    let k = if j == xcol { xpos } else { pos[j as usize] };
                    row[k] = v;
                }
                row[xpos + 1] = rows[ri].rhs;
                row
            })
            .collect();
        let (x, ops, consistent) = dense_solve_last(&mut mat, xpos, n);
        stats.mulmods += ops;
        stats.consistent &= consistent;
        if x.is_some() {
            stats.x_rows = 1;
        }
        return SparseSolve {
            x: if stats.consistent { x } else { None },
            stats,
        };
    }

    // Every factor-base column is gone: rows left carry x only.
    let mut x: Option<u64> = None;
    for (ri, r) in rows.iter().enumerate() {
        if !alive[ri] {
            continue;
        }
        if r.entries.len() == 1 && r.entries[0].0 == xcol {
            stats.x_rows += 1;
            let v = mulmod(r.rhs, inv(r.entries[0].1, n), n);
            stats.mulmods += 2;
            match x {
                None => x = Some(v),
                Some(old) if old != v => stats.consistent = false,
                _ => {}
            }
        }
    }
    SparseSolve {
        x: if stats.consistent { x } else { None },
        stats,
    }
}

/// Gaussian elimination on a dense `rows × (xpos + 2)` matrix whose last
/// column is the right side; returns `x` (column `xpos`) when some row
/// reduces to `x = c`, the multiplication count, and consistency.
fn dense_solve_last(mat: &mut [Vec<u64>], xpos: usize, n: u64) -> (Option<u64>, u64, bool) {
    let rows = mat.len();
    let width = xpos + 2;
    let mut ops = 0u64;
    let mut pivot_row = 0usize;
    for c in 0..=xpos {
        if pivot_row >= rows {
            break;
        }
        let Some(piv) = (pivot_row..rows).find(|&r| mat[r][c] != 0) else {
            continue;
        };
        mat.swap(piv, pivot_row);
        let pinv = inv(mat[pivot_row][c], n);
        for k in c..width {
            mat[pivot_row][k] = mulmod(mat[pivot_row][k], pinv, n);
        }
        ops += (width - c) as u64;
        let prow = mat[pivot_row].clone();
        let (above, rest) = mat.split_at_mut(pivot_row);
        let below = &mut rest[1..];
        let eliminate = |row: &mut Vec<u64>| -> u64 {
            if row[c] == 0 {
                return 0;
            }
            let f = row[c];
            let mut local = 0u64;
            for k in c..width {
                if prow[k] == 0 {
                    continue;
                }
                local += 1;
                let sub = mulmod(f, prow[k], n);
                row[k] = if row[k] >= sub {
                    row[k] - sub
                } else {
                    row[k] + n - sub
                };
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
        .all(|row| row[..=xpos].iter().any(|&v| v != 0) || row[xpos + 1] == 0);
    for row in mat.iter() {
        if row[xpos] == 1 && row[..xpos].iter().all(|&v| v == 0) {
            return (Some(row[xpos + 1]), ops, consistent);
        }
    }
    (None, ops, consistent)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::highgenus::ic::solve_log_mod_n;
    use num_bigint::BigUint;
    use rand::rngs::StdRng;
    use rand::{RngCore, SeedableRng};

    /// Random consistent sparse systems: planted logs, sparse rows, a few
    /// anchored rows; the sparse solve agrees with the dense reference.
    #[test]
    fn agrees_with_the_dense_reference_on_planted_systems() {
        let n = 1_000_003u64;
        for seed in 0..20u64 {
            let mut rng = StdRng::seed_from_u64(seed);
            let fb = 60 + (seed as usize % 5) * 40;
            let ys: Vec<u64> = (0..fb).map(|_| rng.next_u64() % n).collect();
            let x = rng.next_u64() % n;
            let mut rels = Vec::new();
            for i in 0..fb + 12 {
                let w = 2 + (rng.next_u64() % 5) as usize;
                let mut coeffs = Vec::new();
                let mut lhs = 0u64;
                for _ in 0..w {
                    let j = (rng.next_u64() % fb as u64) as usize;
                    let c = 1 + (rng.next_u64() % 3) as i64;
                    let c = if rng.next_u64() % 2 == 0 { c } else { -c };
                    coeffs.push((j, c));
                    let cm = (c as i128).rem_euclid(n as i128) as u64;
                    lhs = (lhs + mulmod(cm, ys[j], n)) % n;
                }
                // Anchored rows: Σ c y − β x = α  ⇒  α = lhs − β x.
                let (alpha, beta) = if i % 9 == 0 {
                    let b = rng.next_u64() % n;
                    let a = (lhs + n - mulmod(b, x, n)) % n;
                    (a, b)
                } else {
                    // Homogeneous rows are relations: choose y so lhs = 0
                    // by adding a fresh column with the right coefficient
                    // is awkward; use α = lhs, β = 0 instead (still a
                    // valid row of the same system).
                    (lhs, 0)
                };
                coeffs.sort_unstable();
                rels.push(Relation {
                    coeffs,
                    alpha: BigUint::from(alpha),
                    beta: BigUint::from(beta),
                });
            }
            let sparse = solve_log_sparse(&rels, fb, n);
            let (dense, _) = solve_log_mod_n(&rels, fb, n);
            assert_eq!(sparse.x, dense, "seed {seed}: {:?}", sparse.stats);
            if let Some(v) = sparse.x {
                assert_eq!(v, x, "seed {seed}");
            }
            assert!(sparse.stats.consistent);
        }
    }

    #[test]
    fn detects_an_inconsistent_system() {
        let n = 101u64;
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
        let s = solve_log_sparse(&rels, 1, n);
        assert_eq!(s.x, None);
        assert!(!s.stats.consistent);
    }
}
