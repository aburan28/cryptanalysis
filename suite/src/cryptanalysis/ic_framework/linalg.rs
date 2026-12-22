//! # Relation matrices, as plug-ins.
//!
//! The relation loop takes any [`RelationSolver`]; this module ships a
//! second one so the linear-algebra stage is a real lever rather than a
//! fixed cost.
//!
//! | name | method | storage | pivot | work unit |
//! |:--|:--|:--|:--|:--|
//! | `incremental-gauss` | dense reduced row echelon, maintained as rows arrive | `rank × |F|` entries | leftmost non-zero | `row_ops` |
//! | `structured-gauss` | sparse reduced row echelon, maintained as rows arrive | the non-zeros | lightest column (Markowitz) | `row_ops` |
//!
//! Both count a multiply-subtract on a **non-zero** entry as one
//! `row_op`, so the two `work` figures are directly comparable and
//! differ only through the pivot choice: pivoting on the lightest
//! column limits fill-in, which on the `m`-non-zero rows an
//! index-calculus relation phase produces is worth a few per cent, not
//! a factor (538 against 582 `row_ops` on 63 two-summand rows over 121
//! columns, same rank, same answer).  What the dense matrix pays and
//! does not count is the scan of every column of every pivot row, and
//! `rank × |F|` words of storage against the sparse one's non-zeros;
//! that is the cost a structured elimination exists to avoid, and it
//! shows in `wall_ns` and `peak` before it shows in `row_ops`.
//!
//! ## The contract both obey
//!
//! `add_row` reduces the new row against the pivots held so far, and
//! either adopts it as a new pivot (`Independent`), finds it reduces to
//! `0 = 0` (`Dependent`) or to `0 = c ≠ 0` (`Inconsistent`).  `pinned`
//! answers whether the matrix determines one column on its own.  The
//! relation loop calls them in that order after every relation, so an
//! implementation must answer incrementally; a batch method would have
//! to re-solve on every call and is not what this trait is for.

use crate::cryptanalysis::ic_boundary::{IncrementalGauss, RelationSolver, RowStatus};

#[cfg(test)]
fn addmod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}
fn submod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + m as u128 - b as u128) % m as u128) as u64
}
fn mulmod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

// ── Increment 50: division-free products by a fixed multiplier ──────
//
// The same Shoup scheme `koblitz_sparse_la` uses — this file keeps its
// own add/sub/mul/inv helpers, so it keeps its own fixed-multiplier
// helper too.  `mulmod` divides a `u128` by the modulus (`__umodti3`),
// and that division was the LA's per-entry cost: the pivot
// normalization scales every entry by one fixed inverse, and
// `sparse_sub_scaled` scales every merged entry by one fixed factor.
// With `ws = ⌊w·2⁶⁴/m⌋`, each product becomes a multiply, a shift and
// a conditional fold.  Needs `m < 2⁶³` (the Shoup bound); wider
// moduli keep the plain division inside `FixedMul::mul`.

/// `x mod m` for `x < 2m`: `x − m` wraps past `x` exactly when `x < m`,
/// so the smaller of the two is the residue.  Written as `min` it
/// compiles to a conditional move.
#[inline(always)]
fn fold_once(x: u64, m: u64) -> u64 {
    x.min(x.wrapping_sub(m))
}

/// `w·t mod m` for a fixed `w < m < 2⁶³` and any `t`, by Shoup's method
/// with `ws = ⌊w·2⁶⁴/m⌋`: writing `ws = (w·2⁶⁴ − e)/m` with `0 ≤ e < m`,
/// `q = ⌊ws·t/2⁶⁴⌋` is `⌊w·t/m⌋` or one less, so `w·t − q·m` lies in
/// `[0, 2m)` and one conditional subtraction makes it canonical.
#[inline]
fn mulmod_shoup(w: u64, ws: u64, t: u64, m: u64) -> u64 {
    let q = ((ws as u128 * t as u128) >> 64) as u64;
    fold_once(w.wrapping_mul(t).wrapping_sub(q.wrapping_mul(m)), m)
}

/// Multiplication by one fixed residue: Shoup's method when `m < 2⁶³`,
/// the `u128` division otherwise.  Its set-up costs one division, so it
/// pays wherever the same factor scales more than a couple of entries.
#[derive(Clone, Copy, Debug)]
struct FixedMul {
    w: u64,
    /// `⌊w·2⁶⁴/m⌋`, or `None` when the modulus is too wide for it.
    ws: Option<u64>,
}

impl FixedMul {
    #[inline]
    fn new(w: u64, m: u64) -> Self {
        debug_assert!(w < m, "a fixed multiplier must be reduced");
        let ws = (m >> 63 == 0).then(|| (((w as u128) << 64) / m as u128) as u64);
        Self { w, ws }
    }

    #[inline]
    fn mul(self, t: u64, m: u64) -> u64 {
        match self.ws {
            Some(ws) => mulmod_shoup(self.w, ws, t, m),
            None => mulmod(self.w, t, m),
        }
    }
}
fn invmod(a: u64, m: u64) -> Option<u64> {
    // Extended Euclid over i128; `m` is prime, so any non-zero `a` inverts.
    let (mut r0, mut r1) = (m as i128, (a % m) as i128);
    let (mut t0, mut t1) = (0i128, 1i128);
    while r1 != 0 {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (t0, t1) = (t1, t0 - q * t1);
    }
    if r0 != 1 {
        return None;
    }
    Some(((t0 % m as i128 + m as i128) % m as i128) as u64)
}

/// A sparse row: `(column, coefficient)` sorted by column, no zeros.
type Sparse = Vec<(usize, u64)>;

/// `a − f·b`, both sparse and sorted, counting one `row_op` per
/// non-zero touched.
fn sparse_sub_scaled(a: &Sparse, f: u64, b: &Sparse, m: u64, ops: &mut u64) -> Sparse {
    // Increment 50: the scaling factor is fixed across the merge —
    // Shoup's fixed-multiplier product (or the plain division for a
    // modulus >= 2⁶³) instead of a u128 division per merged entry.
    let fm = FixedMul::new(f, m);
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() || j < b.len() {
        match (a.get(i), b.get(j)) {
            (Some(&(ca, va)), Some(&(cb, vb))) if ca == cb => {
                let v = submod(va, fm.mul(vb, m), m);
                *ops += 1;
                if v != 0 {
                    out.push((ca, v));
                }
                i += 1;
                j += 1;
            }
            (Some(&(ca, va)), Some(&(cb, _))) if ca < cb => {
                out.push((ca, va));
                i += 1;
            }
            (Some(&(ca, va)), None) => {
                out.push((ca, va));
                i += 1;
            }
            (_, Some(&(cb, vb))) => {
                let v = submod(0, fm.mul(vb, m), m);
                *ops += 1;
                if v != 0 {
                    out.push((cb, v));
                }
                j += 1;
            }
            (None, None) => break,
        }
    }
    out
}

/// Sparse incremental elimination, pivoting on the lightest column.
///
/// Rows are kept sparse and the pivot of a new row is its non-zero
/// column of least global weight — the Markowitz-style choice that
/// keeps fill-in down.  Every multiply-subtract on a stored non-zero is
/// one `row_op`; nothing is charged for the zeros the dense method
/// walks over.  On relation rows with `m` non-zeros in `|F|` columns
/// that is the difference between `O(|F|)` and `O(m)` per reduction
/// step, which is where a real index-calculus linear algebra spends its
/// time and its memory.
pub struct StructuredGauss {
    modulus: u64,
    cols: usize,
    rows: Vec<Sparse>,
    rhs: Vec<u64>,
    pivot_of_row: Vec<usize>,
    row_of_pivot: Vec<Option<usize>>,
    /// Non-zeros per column across stored rows, for the pivot choice.
    weight: Vec<u32>,
    /// Flat column→rows bitset, increment 19: with
    /// `col_bits_stride > 0`, `col_rows[c * col_bits_stride + (i >> 6)]`
    /// bit `i & 63` set ⟺ stored row `i` holds a non-zero in column `c`.
    /// Maintained by diff (clear the old columns, set the new ones) on
    /// every stored-row mutation, so the elimination of a new pivot only
    /// touches the rows that actually hold the pivot column instead of
    /// binary-searching every stored row. The run profile put this scan
    /// at the bulk of `add_row_sparse_inner`: with rank 622 and only
    /// 4828 total row-ops, the arithmetic is tiny and the per-insertion
    /// O(rows) scan dominates. Zeroed (scan fallback) when `cols`
    /// exceeds `BITSET_MAX_COLS`, where the flat layout would be large.
    col_rows: Vec<u64>,
    col_bits_stride: usize,
    pub row_ops: u64,
    pub dependent: u64,
    pub inconsistent: u64,
    /// Total non-zeros stored: the method's footprint, which the dense
    /// method cannot report because it has none to speak of.
    pub nonzeros: u64,
    pub peak_nonzeros: u64,
}

/// Largest `cols` for which the flat column→rows bitset is built; the
/// layout costs `cols * ceil(cols/64)` u64s (≤ 8 MiB at this bound).
const BITSET_MAX_COLS: usize = 8192;

impl StructuredGauss {
    pub fn new(cols: usize, modulus: u64) -> Self {
        // Increment 19: the column→rows bitset stride is a bound on the
        // words per column (a stored row's index is always < rows.len()
        // ≤ cols, since every stored row claims a distinct pivot column).
        let stride = if cols <= BITSET_MAX_COLS {
            cols.div_ceil(64)
        } else {
            0
        };
        Self {
            modulus,
            cols,
            rows: Vec::new(),
            rhs: Vec::new(),
            pivot_of_row: Vec::new(),
            row_of_pivot: vec![None; cols],
            weight: vec![0; cols],
            col_rows: if stride > 0 {
                vec![0u64; cols * stride]
            } else {
                Vec::new()
            },
            col_bits_stride: stride,
            row_ops: 0,
            dependent: 0,
            inconsistent: 0,
            nonzeros: 0,
            peak_nonzeros: 0,
        }
    }

    /// Set the bits of every column `row` holds, for stored row `i`.
    fn bitset_set(&mut self, i: usize, row: &Sparse) {
        let s = self.col_bits_stride;
        if s == 0 {
            return;
        }
        let w = i >> 6;
        let b = 1u64 << (i & 63);
        for &(c, _) in row {
            self.col_rows[c * s + w] |= b;
        }
    }

    /// Clear the bits of every column `row` holds, for stored row `i`.
    fn bitset_clear(&mut self, i: usize, row: &Sparse) {
        let s = self.col_bits_stride;
        if s == 0 {
            return;
        }
        let w = i >> 6;
        let b = !(1u64 << (i & 63));
        for &(c, _) in row {
            self.col_rows[c * s + w] &= b;
        }
    }

    fn note_weight(&mut self, row: &Sparse, delta: i32) {
        for &(c, _) in row {
            let w = &mut self.weight[c];
            *w = (*w as i32 + delta).max(0) as u32;
        }
    }
}

impl RelationSolver for StructuredGauss {
    fn add_row(&mut self, dense: Vec<u64>, rhs: u64) -> RowStatus {
        let m = self.modulus;
        debug_assert_eq!(dense.len(), self.cols);
        let row: Sparse = dense
            .iter()
            .enumerate()
            .filter(|(_, &v)| v != 0)
            .map(|(c, &v)| (c, v % m))
            .collect();
        self.add_row_sparse_inner(row, rhs)
    }

    fn add_row_sparse(&mut self, entries: &[(usize, u64)], rhs: u64) -> RowStatus {
        // The contract is distinct columns in increasing order with
        // reduced values; sort defensively and merge duplicates so the
        // binary searches below stay valid for any caller.
        let mut row: Sparse = entries.to_vec();
        row.sort_unstable_by_key(|&(c, _)| c);
        let m = self.modulus;
        let mut merged: Sparse = Vec::with_capacity(row.len());
        for (c, v) in row {
            match merged.last_mut() {
                Some((ec, ev)) if *ec == c => {
                    let s = (*ev + v) % m;
                    if s != 0 {
                        *ev = s;
                    } else {
                        // Cancelled: drop the entry, the row never held it.
                        merged.pop();
                    }
                }
                _ => {
                    let s = v % m;
                    if s != 0 {
                        merged.push((c, s));
                    }
                }
            }
        }
        self.add_row_sparse_inner(merged, rhs)
    }

    fn columns(&self) -> usize {
        self.cols
    }

    fn pinned(&self, col: usize) -> Option<u64> {
        let i = self.row_of_pivot[col]?;
        let row = &self.rows[i];
        (row.len() == 1 && row[0].0 == col).then_some(self.rhs[i])
    }

    fn rank(&self) -> usize {
        self.rows.len()
    }

    fn dependent(&self) -> u64 {
        self.dependent
    }

    fn work(&self) -> (u64, &'static str) {
        (self.row_ops, "row_ops")
    }
}

impl StructuredGauss {
    /// The body both entry points share: reduce a sparse row against
    /// the pivots it touches, then pivot, normalise and eliminate.
    fn add_row_sparse_inner(&mut self, mut row: Sparse, mut rhs: u64) -> RowStatus {
        let m = self.modulus;
        // Reduce against every pivot the new row touches.  A sparse row
        // touches few, and the reduction adds only the pivot row's
        // non-zeros, so this is the step the structure pays for.
        loop {
            let hit = row
                .iter()
                .find_map(|&(c, f)| self.row_of_pivot[c].map(|i| (i, f)));
            let Some((i, f)) = hit else { break };
            // No clone: the subtraction only reads `self.rows[i]` and writes
            // the disjoint field `self.row_ops`, so borrow the pivot row
            // directly (the result is a fresh row assigned back to `row`).
            row = sparse_sub_scaled(&row, f, &self.rows[i], m, &mut self.row_ops);
            rhs = submod(rhs, mulmod(f, self.rhs[i], m), m);
            self.row_ops += 1;
        }
        if row.is_empty() {
            if rhs == 0 {
                self.dependent += 1;
                return RowStatus::Dependent;
            }
            self.inconsistent += 1;
            return RowStatus::Inconsistent;
        }
        // Pivot on the lightest column the row touches.
        let (pc, pv) = row
            .iter()
            .copied()
            .min_by_key(|&(c, _)| (self.weight[c], c))
            .expect("non-empty row");
        let inv = invmod(pv, m).expect("prime modulus");
        // Increment 50: the pivot inverse is fixed across the row —
        // Shoup's fixed-multiplier product (or the plain division for a
        // modulus >= 2⁶³) instead of a u128 division per entry.
        let fm = FixedMul::new(inv, m);
        for (_, v) in row.iter_mut() {
            *v = fm.mul(*v, m);
            self.row_ops += 1;
        }
        rhs = fm.mul(rhs, m);
        self.row_ops += 1;
        // Eliminate the new pivot column from every stored row that
        // holds it; only those rows are touched.  With the bitset, the
        // holder list is read straight from it; without it (huge bases),
        // the original per-row binary search remains the fallback.
        if self.col_bits_stride > 0 {
            let s = self.col_bits_stride;
            // Copy the holder words out first: the loop mutates
            // `self.rows` (and the bitset) while iterating.
            let words: Vec<u64> = self.col_rows[pc * s..pc * s + s].to_vec();
            for (wi, &wv0) in words.iter().enumerate() {
                let mut wv = wv0;
                while wv != 0 {
                    let bit = wv.trailing_zeros() as usize;
                    wv &= wv - 1;
                    let i = wi * 64 + bit;
                    if i >= self.rows.len() {
                        continue;
                    }
                    let f = match self.rows[i].binary_search_by_key(&pc, |&(c, _)| c) {
                        Ok(k) => self.rows[i][k].1,
                        // The bitset says the row holds it; the search
                        // staying exact is what keeps a missed maintenance
                        // bit from ever subtracting the wrong row.
                        Err(_) => continue,
                    };
                    // Move the old row out (O(1), no clone); the slot is
                    // overwritten with `after` at the end of this
                    // iteration, and nothing reads `self.rows[i]` in
                    // between.
                    let before = std::mem::take(&mut self.rows[i]);
                    let after = sparse_sub_scaled(&before, f, &row, m, &mut self.row_ops);
                    self.rhs[i] = submod(self.rhs[i], mulmod(f, rhs, m), m);
                    self.row_ops += 1;
                    self.nonzeros = self.nonzeros - before.len() as u64 + after.len() as u64;
                    self.note_weight(&before, -1);
                    self.note_weight(&after, 1);
                    self.bitset_clear(i, &before);
                    self.bitset_set(i, &after);
                    self.rows[i] = after;
                }
            }
        } else {
            for i in 0..self.rows.len() {
                let f = match self.rows[i].binary_search_by_key(&pc, |&(c, _)| c) {
                    Ok(k) => self.rows[i][k].1,
                    Err(_) => continue,
                };
                // Move the old row out (O(1), no clone); the slot is
                // overwritten with `after` at the end of this iteration,
                // and nothing reads `self.rows[i]` in between.
                let before = std::mem::take(&mut self.rows[i]);
                let after = sparse_sub_scaled(&before, f, &row, m, &mut self.row_ops);
                self.rhs[i] = submod(self.rhs[i], mulmod(f, rhs, m), m);
                self.row_ops += 1;
                self.nonzeros = self.nonzeros - before.len() as u64 + after.len() as u64;
                self.note_weight(&before, -1);
                self.note_weight(&after, 1);
                self.rows[i] = after;
            }
        }
        self.row_of_pivot[pc] = Some(self.rows.len());
        self.pivot_of_row.push(pc);
        self.nonzeros += row.len() as u64;
        self.note_weight(&row, 1);
        self.peak_nonzeros = self.peak_nonzeros.max(self.nonzeros);
        self.bitset_set(self.rows.len(), &row);
        self.rows.push(row);
        self.rhs.push(rhs);
        RowStatus::Independent
    }
}

/// The matrices the framework knows, by name.
pub const MATRIX_NAMES: &[(&str, &str)] = &[
    ("incremental-gauss-u32", "opt-in dense Gauss with exact precomputed reciprocal products for 32-bit moduli; generic fallback, same pivot order and work"),
    (
        "incremental-gauss",
        "dense reduced row echelon maintained as rows arrive, pivot on the leftmost non-zero; one row_op per non-zero multiply-subtract",
    ),
    (
        "structured-gauss",
        "sparse reduced row echelon maintained as rows arrive, pivot on the lightest column; one row_op per non-zero multiply-subtract, so the two are comparable",
    ),
];

/// Build one by name, for a matrix with `cols` columns over `Z/rZ`.
pub fn matrix_by_name(
    name: &str,
    cols: usize,
    modulus: u64,
) -> Result<Box<dyn RelationSolver>, String> {
    match name {
        "incremental-gauss" => Ok(Box::new(IncrementalGauss::new(cols, modulus))),
        "incremental-gauss-u32" => Ok(Box::new(IncrementalGauss::new_u32_reciprocal(
            cols, modulus,
        ))),
        "structured-gauss" => Ok(Box::new(StructuredGauss::new(cols, modulus))),
        other => Err(format!(
            "unknown relation matrix `{other}`; known: {}",
            MATRIX_NAMES
                .iter()
                .map(|(n, _)| *n)
                .collect::<Vec<_>>()
                .join(", ")
        )),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::{Rng, SeedableRng};

    /// **Both matrices must pin the same unknown to the same value on
    /// the same rows, at the same moment.**  A second implementation
    /// that agreed on the answer but pinned it a row later would change
    /// every trial count downstream while looking correct.
    #[test]
    fn structured_and_dense_agree_row_by_row() {
        let modulus = 1_000_003u64;
        let cols = 12usize;
        let target = cols - 1;
        let mut rng = StdRng::seed_from_u64(20260922);
        // A planted solution, so every row is consistent and the value
        // pinned can be checked against something.
        let x: Vec<u64> = (0..cols).map(|_| rng.gen_range(0..modulus)).collect();
        let mut dense = IncrementalGauss::new(cols, modulus);
        let mut sparse = StructuredGauss::new(cols, modulus);
        let mut pinned_at = None;
        for row_no in 0..40 {
            // Sparse relation rows: two or three non-zeros plus the target.
            let mut row = vec![0u64; cols];
            for _ in 0..rng.gen_range(2..=3) {
                row[rng.gen_range(0..cols)] = rng.gen_range(1..modulus);
            }
            row[target] = rng.gen_range(1..modulus);
            let rhs = row.iter().zip(&x).fold(0u64, |acc, (&a, &b)| {
                addmod(acc, mulmod(a, b, modulus), modulus)
            });
            let a = dense.add_row(row.clone(), rhs);
            let b = sparse.add_row(row, rhs);
            assert_eq!(
                std::mem::discriminant(&a),
                std::mem::discriminant(&b),
                "row {row_no}: the two matrices classified it differently"
            );
            assert_eq!(
                dense.rank(),
                RelationSolver::rank(&sparse),
                "row {row_no}: rank"
            );
            let pd = dense.pinned(target);
            let ps = sparse.pinned(target);
            assert_eq!(pd, ps, "row {row_no}: pinned value");
            if let Some(v) = ps {
                assert_eq!(v, x[target], "pinned the wrong value");
                pinned_at.get_or_insert(row_no);
            }
        }
        assert!(
            pinned_at.is_some(),
            "forty rows on twelve columns must pin the target"
        );
        // And the structure must have bought something: fewer
        // multiply-subtracts than the dense walk over every column.
        assert!(
            sparse.row_ops < dense.row_ops,
            "structured {} vs dense {} row_ops",
            sparse.row_ops,
            dense.row_ops
        );
    }

    /// An inconsistent row must be reported, not absorbed.
    #[test]
    fn an_inconsistent_row_is_reported() {
        let modulus = 101u64;
        let mut m = StructuredGauss::new(3, modulus);
        assert!(matches!(
            m.add_row(vec![1, 0, 0], 5),
            RowStatus::Independent
        ));
        assert!(matches!(m.add_row(vec![1, 0, 0], 5), RowStatus::Dependent));
        assert!(matches!(
            m.add_row(vec![2, 0, 0], 11),
            RowStatus::Inconsistent
        ));
        assert_eq!(m.pinned(0), Some(5));
    }

    #[test]
    fn the_registry_resolves_every_matrix_it_advertises() {
        for (name, _) in MATRIX_NAMES {
            assert!(matrix_by_name(name, 4, 101).is_ok(), "{name}");
        }
        assert!(matrix_by_name("wiedemann", 4, 101).is_err());
    }
}
