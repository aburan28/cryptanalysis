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
//! differ only through the pivot choice.

use crate::cryptanalysis::ic_boundary::{IncrementalGauss, RelationSolver, RowStatus};
use crate::cryptanalysis::ic_framework::u32_reciprocal::U32Reciprocal;

#[cfg(test)]
fn addmod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}

#[inline(always)]
fn submod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

#[inline(always)]
fn mulmod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

#[inline(always)]
fn mul_with_recip(a: u64, b: u64, m: u64, recip: Option<U32Reciprocal>) -> u64 {
    if let Some(r) = recip {
        r.mul(a as u32, b as u32)
    } else {
        mulmod(a, b, m)
    }
}

fn invmod(a: u64, m: u64) -> Option<u64> {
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

/// `a − f·b` into `out` (reusing `out`'s allocation), counting one `row_op` per non-zero touched.
#[inline]
fn sparse_sub_scaled_into(
    a: &[(usize, u64)],
    f: u64,
    b: &[(usize, u64)],
    m: u64,
    recip: Option<U32Reciprocal>,
    ops: &mut u64,
    out: &mut Sparse,
) {
    out.clear();
    out.reserve(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        let (ca, va) = a[i];
        let (cb, vb) = b[j];
        if ca == cb {
            let v = submod(va, mul_with_recip(f, vb, m, recip), m);
            *ops += 1;
            if v != 0 {
                out.push((ca, v));
            }
            i += 1;
            j += 1;
        } else if ca < cb {
            out.push((ca, va));
            i += 1;
        } else {
            let v = submod(0, mul_with_recip(f, vb, m, recip), m);
            *ops += 1;
            if v != 0 {
                out.push((cb, v));
            }
            j += 1;
        }
    }
    if i < a.len() {
        out.extend_from_slice(&a[i..]);
    }
    while j < b.len() {
        let (cb, vb) = b[j];
        let v = submod(0, mul_with_recip(f, vb, m, recip), m);
        *ops += 1;
        if v != 0 {
            out.push((cb, v));
        }
        j += 1;
    }
}

/// Sparse incremental elimination, pivoting on the lightest column.
///
/// Uses double-buffered `Sparse` scratch storage, exact `U32Reciprocal` multiplication
/// for `modulus < 2^32`, and column-weight early-exit during backward elimination,
/// preserving exact `row_ops` and Markowitz pivot choices bit-for-bit.
pub struct StructuredGauss {
    modulus: u64,
    reciprocal: Option<U32Reciprocal>,
    cols: usize,
    rows: Vec<Sparse>,
    rhs: Vec<u64>,
    pivot_of_row: Vec<usize>,
    row_of_pivot: Vec<Option<usize>>,
    /// Non-zeros per column across stored rows, for the pivot choice and early-exit scan.
    weight: Vec<u32>,
    /// Flat column->rows bitset, increment 19: with
    /// `col_bits_stride > 0`, `col_rows[c * col_bits_stride + (i >> 6)]`
    /// bit `i & 63` set iff stored row `i` holds a non-zero in column `c`.
    /// Maintained by diff (clear the old columns, set the new ones) on
    /// every stored-row mutation, so the elimination of a new pivot only
    /// touches the rows that actually hold the pivot column instead of
    /// binary-searching every stored row. Zeroed (scan fallback) when
    /// `cols` exceeds `BITSET_MAX_COLS`.
    col_rows: Vec<u64>,
    col_bits_stride: usize,
    scratch_a: Sparse,
    scratch_b: Sparse,
    pub row_ops: u64,
    pub dependent: u64,
    pub inconsistent: u64,
    pub nonzeros: u64,
    pub peak_nonzeros: u64,
}

/// Largest `cols` for which the flat column->rows bitset is built; the
/// layout costs `cols * ceil(cols/64)` u64s (<= 8 MiB at this bound).
const BITSET_MAX_COLS: usize = 8192;

impl StructuredGauss {
    pub fn new(cols: usize, modulus: u64) -> Self {
        // Increment 19: the column->rows bitset stride is a bound on the
        // words per column (a stored row's index is always < rows.len()
        // <= cols, since every stored row claims a distinct pivot column).
        let stride = if cols <= BITSET_MAX_COLS {
            cols.div_ceil(64)
        } else {
            0
        };
        Self {
            modulus,
            reciprocal: U32Reciprocal::new(modulus),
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
            scratch_a: Vec::new(),
            scratch_b: Vec::new(),
            row_ops: 0,
            dependent: 0,
            inconsistent: 0,
            nonzeros: 0,
            peak_nonzeros: 0,
        }
    }

    #[inline]
    fn note_weight(weight: &mut [u32], row: &[(usize, u64)], delta: i32) {
        for &(c, _) in row {
            let w = &mut weight[c];
            *w = (*w as i32 + delta).max(0) as u32;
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
}

impl RelationSolver for StructuredGauss {
    fn add_row(&mut self, dense: Vec<u64>, rhs: u64) -> RowStatus {
        let m = self.modulus;
        debug_assert_eq!(dense.len(), self.cols);
        let row: Sparse = dense
            .iter()
            .enumerate()
            .filter(|(_, &v)| v != 0)
            .map(|(c, &v)| (c, if v < m { v } else { v % m }))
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
    /// Reduction and elimination run through the grow-only scratch
    /// buffers (increment 13 / #3140 sizing) with the exact reciprocal.
    fn add_row_sparse_inner(&mut self, mut row: Sparse, mut rhs: u64) -> RowStatus {
        let m = self.modulus;
        let recip = self.reciprocal;
        rhs %= m;
        self.scratch_a.clear();
        self.scratch_a.append(&mut row);
        loop {
            let hit = self
                .scratch_a
                .iter()
                .find_map(|&(c, f)| self.row_of_pivot[c].map(|i| (i, f)));
            let Some((i, f)) = hit else { break };
            sparse_sub_scaled_into(
                &self.scratch_a,
                f,
                &self.rows[i],
                m,
                recip,
                &mut self.row_ops,
                &mut self.scratch_b,
            );
            std::mem::swap(&mut self.scratch_a, &mut self.scratch_b);
            rhs = submod(rhs, mul_with_recip(f, self.rhs[i], m, recip), m);
            self.row_ops += 1;
        }
        if self.scratch_a.is_empty() {
            if rhs == 0 {
                self.dependent += 1;
                return RowStatus::Dependent;
            }
            self.inconsistent += 1;
            return RowStatus::Inconsistent;
        }

        // Pivot on the lightest column the row touches.
        let (pc, pv) = self
            .scratch_a
            .iter()
            .copied()
            .min_by_key(|&(c, _)| (self.weight[c], c))
            .expect("non-empty row");
        let inv = invmod(pv, m).expect("prime modulus");
        for (_, v) in self.scratch_a.iter_mut() {
            *v = mul_with_recip(*v, inv, m, recip);
            self.row_ops += 1;
        }
        rhs = mul_with_recip(rhs, inv, m, recip);
        self.row_ops += 1;

        let mut row = Vec::with_capacity(self.scratch_a.len());
        row.extend_from_slice(&self.scratch_a);

        // Eliminate the new pivot column from every stored row that holds
        // it.  With the column->rows bitset (increment 19) the holder list
        // is read straight from it; without it (huge bases, where the flat
        // layout would be large) the weight-count early-exit scan remains.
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
                    let mut before = std::mem::take(&mut self.rows[i]);
                    sparse_sub_scaled_into(
                        &before,
                        f,
                        &row,
                        m,
                        recip,
                        &mut self.row_ops,
                        &mut self.scratch_b,
                    );
                    self.rhs[i] = submod(self.rhs[i], mul_with_recip(f, rhs, m, recip), m);
                    self.row_ops += 1;
                    let after = std::mem::take(&mut self.scratch_b);
                    self.nonzeros = self.nonzeros - before.len() as u64 + after.len() as u64;
                    Self::note_weight(&mut self.weight, &before, -1);
                    Self::note_weight(&mut self.weight, &after, 1);
                    self.bitset_clear(i, &before);
                    self.bitset_set(i, &after);
                    self.rows[i] = after;
                }
            }
        } else {
            let mut rem = self.weight[pc];
            if rem > 0 {
                for i in 0..self.rows.len() {
                    let f = match self.rows[i].binary_search_by_key(&pc, |&(c, _)| c) {
                        Ok(k) => self.rows[i][k].1,
                        Err(_) => continue,
                    };
                    let mut before = std::mem::take(&mut self.rows[i]);
                    sparse_sub_scaled_into(
                        &before,
                        f,
                        &row,
                        m,
                        recip,
                        &mut self.row_ops,
                        &mut self.scratch_b,
                    );
                    self.rhs[i] = submod(self.rhs[i], mul_with_recip(f, rhs, m, recip), m);
                    self.row_ops += 1;
                    let after = std::mem::take(&mut self.scratch_b);
                    self.nonzeros = self.nonzeros - before.len() as u64 + after.len() as u64;
                    Self::note_weight(&mut self.weight, &before, -1);
                    Self::note_weight(&mut self.weight, &after, 1);
                    self.bitset_clear(i, &before);
                    self.bitset_set(i, &after);
                    self.rows[i] = after;
                    rem -= 1;
                    if rem == 0 {
                        break;
                    }
                }
            }
        }

        self.row_of_pivot[pc] = Some(self.rows.len());
        self.pivot_of_row.push(pc);
        self.nonzeros += row.len() as u64;
        Self::note_weight(&mut self.weight, &row, 1);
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

    #[test]
    fn structured_and_dense_agree_row_by_row() {
        let modulus = 1_000_003u64;
        let cols = 12usize;
        let target = cols - 1;
        let mut rng = StdRng::seed_from_u64(20260922);
        let x: Vec<u64> = (0..cols).map(|_| rng.gen_range(0..modulus)).collect();
        let mut dense = IncrementalGauss::new(cols, modulus);
        let mut sparse = StructuredGauss::new(cols, modulus);
        let mut pinned_at = None;
        for row_no in 0..40 {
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
        assert!(
            sparse.row_ops < dense.row_ops,
            "structured {} vs dense {} row_ops",
            sparse.row_ops,
            dense.row_ops
        );
    }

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
