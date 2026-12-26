use std::cmp::Ordering;
use std::collections::BTreeSet;

use crate::ec::{Curve, FactorBase};
use crate::fp::{fp_add, fp_inv, fp_mul, fp_sub, FpCounter};
use crate::orbit::{indicator_var, normalize_clause, Lit};

/// Square-free Boolean monomial of multilinear degree `0 <= len <= 3`,
/// ordered in graded-descending order (`deg 3 > deg 2 > deg 1 > deg 0`)
/// so RREF eliminates high-degree terms into low-degree Boolean implications.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Monom {
    pub len: u8,
    pub vars: [u16; 3],
}

impl Monom {
    pub const fn one() -> Self {
        Self {
            len: 0,
            vars: [0, 0, 0],
        }
    }

    pub const fn var1(v0: u16) -> Self {
        Self {
            len: 1,
            vars: [v0, 0, 0],
        }
    }

    pub fn from_slice(vs: &[u16]) -> Self {
        let mut buf = [0u16; 6];
        let mut k = 0usize;
        for &v in vs {
            buf[k] = v;
            k += 1;
        }
        buf[..k].sort_unstable();
        let mut out = [0u16; 3];
        let mut u = 0usize;
        for i in 0..k {
            if i == 0 || buf[i] != buf[i - 1] {
                assert!(u < 3, "monomial degree exceeds 3");
                out[u] = buf[i];
                u += 1;
            }
        }
        Self {
            len: u as u8,
            vars: out,
        }
    }

    /// Multiply two square-free monomials in `F_p[z] / (z^2 - z)`, returning `None` if degree `> max_deg`.
    pub fn mul_boolean(self, other: Self, max_deg: usize) -> Option<Self> {
        let mut tmp = [0u16; 6];
        let mut k = 0usize;
        for i in 0..(self.len as usize) {
            tmp[k] = self.vars[i];
            k += 1;
        }
        for i in 0..(other.len as usize) {
            tmp[k] = other.vars[i];
            k += 1;
        }
        tmp[..k].sort_unstable();
        let mut out = [0u16; 3];
        let mut u = 0usize;
        for i in 0..k {
            if i == 0 || tmp[i] != tmp[i - 1] {
                if u >= max_deg || u >= 3 {
                    return None;
                }
                out[u] = tmp[i];
                u += 1;
            }
        }
        Some(Self {
            len: u as u8,
            vars: out,
        })
    }

    pub fn as_slice(&self) -> &[u16] {
        &self.vars[..(self.len as usize)]
    }
}

impl Ord for Monom {
    fn cmp(&self, other: &Self) -> Ordering {
        // Higher degree comes FIRST (smaller index = earlier pivot column in RREF).
        match other.len.cmp(&self.len) {
            Ordering::Equal => self.as_slice().cmp(other.as_slice()),
            non_eq => non_eq,
        }
    }
}

impl PartialOrd for Monom {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

pub fn enumerate_monomials(n_vars: usize, max_deg: usize) -> Vec<Monom> {
    let mut list = Vec::new();
    if max_deg >= 3 {
        for i in 0..n_vars {
            for j in (i + 1)..n_vars {
                for k in (j + 1)..n_vars {
                    list.push(Monom {
                        len: 3,
                        vars: [i as u16, j as u16, k as u16],
                    });
                }
            }
        }
    }
    if max_deg >= 2 {
        for i in 0..n_vars {
            for j in (i + 1)..n_vars {
                list.push(Monom {
                    len: 2,
                    vars: [i as u16, j as u16, 0],
                });
            }
        }
    }
    if max_deg >= 1 {
        for i in 0..n_vars {
            list.push(Monom {
                len: 1,
                vars: [i as u16, 0, 0],
            });
        }
    }
    list.push(Monom::one());
    list
}

pub type SparseRow = Vec<(u32, u64)>;

fn canonicalize_row(mut terms: Vec<(u32, u64)>, p: u64, ctr: &mut FpCounter) -> SparseRow {
    terms.sort_unstable_by_key(|&(col, _)| col);
    let mut out: SparseRow = Vec::with_capacity(terms.len());
    for (col, coeff) in terms {
        let c = coeff % p;
        if c == 0 {
            continue;
        }
        if let Some(last) = out.last_mut() {
            if last.0 == col {
                last.1 = fp_add(last.1, c, p, ctr);
                if last.1 == 0 {
                    out.pop();
                }
                continue;
            }
        }
        out.push((col, c));
    }
    out
}

/// Eliminates `pivot_row` (whose leading entry is `(pcol, 1)`) from `row` at `pcol` with factor `factor`.
fn row_axpy_sub(row: &SparseRow, pivot_row: &SparseRow, factor: u64, p: u64, ctr: &mut FpCounter) -> SparseRow {
    let mut out = Vec::with_capacity(row.len() + pivot_row.len());
    let mut i = 0usize;
    let mut j = 0usize;
    while i < row.len() && j < pivot_row.len() {
        let (ci, vi) = row[i];
        let (cj, vj) = pivot_row[j];
        match ci.cmp(&cj) {
            Ordering::Less => {
                out.push((ci, vi));
                i += 1;
            }
            Ordering::Greater => {
                let prod = fp_mul(factor, vj, p, ctr);
                let neg = fp_sub(0, prod, p, ctr);
                if neg != 0 {
                    out.push((cj, neg));
                }
                j += 1;
            }
            Ordering::Equal => {
                let prod = fp_mul(factor, vj, p, ctr);
                let diff = fp_sub(vi, prod, p, ctr);
                if diff != 0 {
                    out.push((ci, diff));
                }
                i += 1;
                j += 1;
            }
        }
    }
    while i < row.len() {
        out.push(row[i]);
        i += 1;
    }
    while j < pivot_row.len() {
        let (cj, vj) = pivot_row[j];
        let prod = fp_mul(factor, vj, p, ctr);
        let neg = fp_sub(0, prod, p, ctr);
        if neg != 0 {
            out.push((cj, neg));
        }
        j += 1;
    }
    out
}

/// Computes exact sparse Reduced Row Echelon Form (RREF) over `F_p`.
pub fn sparse_rref(rows: Vec<SparseRow>, ncols: usize, p: u64, ctr: &mut FpCounter) -> Vec<SparseRow> {
    let mut pivots: Vec<Option<SparseRow>> = vec![None; ncols];

    for mut r in rows {
        let mut head = 0usize;
        while head < r.len() {
            let (lead_col, lead_val) = r[head];
            let col_idx = lead_col as usize;
            if let Some(piv) = &pivots[col_idx] {
                if piv.len() == 1 {
                    // Single-monomial pivot `m = 0`: advance cursor in O(1), charging 1 mul + 1 sub.
                    let _ = fp_mul(lead_val, 1, p, ctr);
                    let _ = fp_sub(lead_val, lead_val, p, ctr);
                    head += 1;
                } else {
                    r = row_axpy_sub(&r[head..].to_vec(), piv, lead_val, p, ctr);
                    head = 0;
                }
            } else {
                if head > 0 {
                    r.drain(0..head);
                }
                if lead_val != 1 {
                    let inv = fp_inv(lead_val, p, ctr).expect("nonzero mod prime");
                    for entry in &mut r {
                        entry.1 = fp_mul(entry.1, inv, p, ctr);
                    }
                }
                pivots[col_idx] = Some(r);
                break;
            }
        }
    }

    // Back-substitution from right (lowest degree / largest column index) to left.
    for col in (0..ncols).rev() {
        let Some(mut r) = pivots[col].take() else {
            continue;
        };
        if r.len() > 1 {
            // Fast single-pass removal of any 1-term pivots to the right of `col`.
            let lead = r[0];
            let mut filtered = Vec::with_capacity(r.len());
            filtered.push(lead);
            for &(oc, coeff) in r.iter().skip(1) {
                if let Some(opiv) = &pivots[oc as usize] {
                    if opiv.len() == 1 {
                        let _ = fp_mul(coeff, 1, p, ctr);
                        let _ = fp_sub(coeff, coeff, p, ctr);
                        continue;
                    }
                }
                filtered.push((oc, coeff));
            }
            r = filtered;

            let mut idx = 1usize;
            while idx < r.len() {
                let (other_col, coeff) = r[idx];
                let oidx = other_col as usize;
                if let Some(other_piv) = &pivots[oidx] {
                    if other_piv.len() == 1 {
                        let _ = fp_mul(coeff, 1, p, ctr);
                        let _ = fp_sub(coeff, coeff, p, ctr);
                        r.remove(idx);
                        continue;
                    }
                    r = row_axpy_sub(&r, other_piv, coeff, p, ctr);
                    idx = 1;
                    continue;
                }
                idx += 1;
            }
        }
        pivots[col] = Some(r);
    }

    pivots.into_iter().flatten().collect()
}

#[derive(Clone, Debug)]
pub struct MacaulayExtraction {
    pub clauses: BTreeSet<Vec<Lit>>,
    pub unsat_one_eq_zero: bool,
    pub num_columns: usize,
    pub num_input_rows: usize,
    pub num_pivot_rows: usize,
    pub fp_ops: u64,
}

/// Extracts all algebraically implied Boolean clauses of width `<= D` from RREF rows over `F_p`.
pub fn extract_boolean_clauses(
    rref_rows: &[SparseRow],
    monomials: &[Monom],
    p: u64,
) -> (BTreeSet<Vec<Lit>>, bool) {
    let mut clauses = BTreeSet::new();
    let mut unsat = false;
    let minus_one = p - 1;

    for r in rref_rows {
        if r.is_empty() {
            continue;
        }
        if r.len() == 1 {
            let m = monomials[r[0].0 as usize];
            if m.len == 0 {
                unsat = true;
            } else {
                // `z_{v_1} ... z_{v_k} = 0` => `~z_{v_1} v ... v ~z_{v_k}`
                let lits: Vec<Lit> = m.as_slice().iter().map(|&v| Lit::neg(v)).collect();
                if let Some(c) = normalize_clause(lits) {
                    clauses.insert(c);
                }
            }
        } else if r.len() == 2 {
            let (c0, v0) = r[0];
            let (c1, v1) = r[1];
            debug_assert_eq!(v0, 1);
            let m0 = monomials[c0 as usize];
            let m1 = monomials[c1 as usize];
            if m1.len == 0 {
                if v1 == minus_one {
                    // `m0 - 1 = 0` => `m0 = 1`, so every variable in `m0` must be `true`.
                    for &v in m0.as_slice() {
                        clauses.insert(vec![Lit::pos(v)]);
                    }
                } else {
                    // `m0 = -v1 not in {0, 1}` => impossible on `{0, 1}^n`!
                    unsat = true;
                }
            } else if v1 == minus_one {
                // `m0 - m1 = 0` => `m0 == m1` on `{0, 1}^n`.
                // Direction 1: `m0 = 1 => m1 = 1` (for each `u in m1 \ m0`, `~m0 v z_u`).
                for &u in m1.as_slice() {
                    if !m0.as_slice().contains(&u) {
                        let mut lits: Vec<Lit> = m0.as_slice().iter().map(|&v| Lit::neg(v)).collect();
                        lits.push(Lit::pos(u));
                        if let Some(c) = normalize_clause(lits) {
                            clauses.insert(c);
                        }
                    }
                }
                // Direction 2: `m1 = 1 => m0 = 1` (for each `u in m0 \ m1`, `~m1 v z_u`).
                for &u in m0.as_slice() {
                    if !m1.as_slice().contains(&u) {
                        let mut lits: Vec<Lit> = m1.as_slice().iter().map(|&v| Lit::neg(v)).collect();
                        lits.push(Lit::pos(u));
                        if let Some(c) = normalize_clause(lits) {
                            clauses.insert(c);
                        }
                    }
                }
            }
        } else if r.len() == 3 {
            let m0 = monomials[r[0].0 as usize];
            let m1 = monomials[r[1].0 as usize];
            let m2 = monomials[r[2].0 as usize];
            if m0.len == 1 && m1.len == 1 && m2.len == 0 && r[1].1 == 1 && r[2].1 == minus_one {
                // `z_a + z_b - 1 = 0` => `z_a xor z_b`
                let va = m0.vars[0];
                let vb = m1.vars[0];
                if let Some(c1) = normalize_clause(vec![Lit::neg(va), Lit::neg(vb)]) {
                    clauses.insert(c1);
                }
                if let Some(c2) = normalize_clause(vec![Lit::pos(va), Lit::pos(vb)]) {
                    clauses.insert(c2);
                }
            }
        }
    }

    (clauses, unsat)
}

/// Removes width-2/3 clauses strictly subsumed by shorter clauses in the same set.
pub fn prune_subsumed_clauses(clauses: BTreeSet<Vec<Lit>>) -> BTreeSet<Vec<Lit>> {
    let units: BTreeSet<Lit> = clauses
        .iter()
        .filter(|c| c.len() == 1)
        .map(|c| c[0])
        .collect();
    let binaries: BTreeSet<(Lit, Lit)> = clauses
        .iter()
        .filter(|c| c.len() == 2 && !units.contains(&c[0]) && !units.contains(&c[1]))
        .map(|c| (c[0], c[1]))
        .collect();
    clauses
        .into_iter()
        .filter(|c| match c.len() {
            0 | 1 => true,
            2 => !units.contains(&c[0]) && !units.contains(&c[1]),
            3 => {
                !units.contains(&c[0])
                    && !units.contains(&c[1])
                    && !units.contains(&c[2])
                    && !binaries.contains(&(c[0], c[1]))
                    && !binaries.contains(&(c[0], c[2]))
                    && !binaries.contains(&(c[1], c[2]))
            }
            _ => true,
        })
        .collect()
}

/// Builds and row-reduces the exact Boolean quotient Macaulay matrix `M_D` over `F_p`
/// for the `m = 3` Semaev one-hot indicator system (`x_r = None` builds the universal
/// symbolic-target matrix `M_D^(univ)` with `x_R`-independent generators only).
pub fn run_semaev_macaulay(
    curve: &Curve,
    fb: &FactorBase,
    x_r: Option<u64>,
    degree: usize,
) -> MacaulayExtraction {
    assert!(degree == 2 || degree == 3);
    let b = fb.xs.len();
    let n_vars = 3 * b;
    let p = curve.p;
    let monomials = enumerate_monomials(n_vars, degree);
    let col_of = |m: Monom| -> u32 {
        monomials
            .binary_search(&m)
            .expect("monomial present in basis") as u32
    };

    let mut ctr = FpCounter::default();
    let mut rows: Vec<SparseRow> = Vec::new();
    let minus_one = p - 1;

    // 1. Degree-1 slot partition-of-unity generators `sum_{j=0}^{B-1} z_{s,j} - 1 = 0`
    //    multiplied by all square-free shifts of degree `<= degree - 1`.
    let shift_monoms = enumerate_monomials(n_vars, degree - 1);
    for slot in 0..3 {
        let mut gen_terms: Vec<(Monom, u64)> = Vec::with_capacity(b + 1);
        for j in 0..b {
            gen_terms.push((Monom::var1(indicator_var(slot, j, b)), 1));
        }
        gen_terms.push((Monom::one(), minus_one));

        for &sh in &shift_monoms {
            let mut raw = Vec::with_capacity(gen_terms.len());
            let mut fits = true;
            for &(gm, gc) in &gen_terms {
                if let Some(prod_m) = sh.mul_boolean(gm, degree) {
                    raw.push((col_of(prod_m), gc));
                } else {
                    fits = false;
                    break;
                }
            }
            if fits {
                let row = canonicalize_row(raw, p, &mut ctr);
                if !row.is_empty() {
                    rows.push(row);
                }
            }
        }
    }

    // 2. Intra-slot orthogonality generators `z_{s, j} z_{s, k} = 0` (`j < k`),
    //    shifted up to `degree`.
    let deg1_shifts = if degree >= 3 {
        enumerate_monomials(n_vars, 1)
    } else {
        vec![Monom::one()]
    };
    for slot in 0..3 {
        for j in 0..b {
            for k in (j + 1)..b {
                let base_m = Monom::from_slice(&[
                    indicator_var(slot, j, b),
                    indicator_var(slot, k, b),
                ]);
                for &sh in &deg1_shifts {
                    if let Some(prod_m) = base_m.mul_boolean(sh, degree) {
                        rows.push(vec![(col_of(prod_m), 1)]);
                    }
                }
            }
        }
    }

    // 3. Target-dependent Semaev multilinear cubic `F_{x_R}(z) = 0` and its Boolean
    //    indicator projections in `B_p(3B)_{<= 3}` (enters only when `degree >= 3`).
    if let (Some(xr), true) = (x_r, degree >= 3) {
        let mut cubic_coeffs = vec![0u64; b * b * b];
        let mut full_poly = Vec::new();
        for i0 in 0..b {
            for i1 in 0..b {
                for i2 in 0..b {
                    let val = curve.semaev4_eval(fb.xs[i0], fb.xs[i1], fb.xs[i2], xr, &mut ctr);
                    cubic_coeffs[(i0 * b + i1) * b + i2] = val;
                    if val != 0 {
                        let m = Monom::from_slice(&[
                            indicator_var(0, i0, b),
                            indicator_var(1, i1, b),
                            indicator_var(2, i2, b),
                        ]);
                        full_poly.push((col_of(m), val));
                    }
                }
            }
        }
        let r_full = canonicalize_row(full_poly, p, &mut ctr);
        if !r_full.is_empty() {
            rows.push(r_full);
        }

        // Boolean shifts `z_{0, i0} z_{1, i1} F_{x_R}(z)` and `z_{0, i0} z_{1, i1} z_{2, i2} F_{x_R}(z)`
        // modulo idempotence `z^2 = z` and intra-slot AMO, all staying within multilinear degree 3!
        for i0 in 0..b {
            for i1 in 0..b {
                let mut pair_slice = Vec::new();
                for i2 in 0..b {
                    let val = cubic_coeffs[(i0 * b + i1) * b + i2];
                    if val != 0 {
                        let m = Monom::from_slice(&[
                            indicator_var(0, i0, b),
                            indicator_var(1, i1, b),
                            indicator_var(2, i2, b),
                        ]);
                        let c = col_of(m);
                        pair_slice.push((c, val));
                        // Triple indicator shift `z_{0,i0} z_{1,i1} z_{2,i2} F_{x_R}(z) = val * m`
                        rows.push(vec![(c, val)]);
                    }
                }
                let r_pair = canonicalize_row(pair_slice, p, &mut ctr);
                if !r_pair.is_empty() {
                    rows.push(r_pair);
                }
            }
        }
    }

    let num_input_rows = rows.len();
    let num_columns = monomials.len();
    let rref = sparse_rref(rows, num_columns, p, &mut ctr);
    let num_pivot_rows = rref.len();
    let (clauses, unsat_one_eq_zero) = extract_boolean_clauses(&rref, &monomials, p);

    MacaulayExtraction {
        clauses,
        unsat_one_eq_zero,
        num_columns,
        num_input_rows,
        num_pivot_rows,
        fp_ops: ctr.total_ops(),
    }
}

#[derive(Clone, Debug)]
pub struct MacaulayTrainingSummary {
    pub empirical_intersection: Vec<Vec<Lit>>,
    pub universal_transferable: Vec<Vec<Lit>>,
    pub non_transferable_spurious: Vec<Vec<Lit>>,
    pub total_fp_ops: u64,
    pub num_columns: usize,
}

/// Runs Boolean Macaulay RREF across `N_train` training targets and separates
/// universal `x_R`-independent structural syzygies from `x_R`-dependent target clauses.
pub fn train_semaev_macaulay(
    curve: &Curve,
    fb: &FactorBase,
    train_xrs: &[u64],
    degree: usize,
) -> MacaulayTrainingSummary {
    assert!(!train_xrs.is_empty());
    let mut total_fp_ops = 0u64;
    let mut intersection: Option<BTreeSet<Vec<Lit>>> = None;
    let mut num_columns = 0usize;

    for &xr in train_xrs {
        let ext = run_semaev_macaulay(curve, fb, Some(xr), degree);
        total_fp_ops += ext.fp_ops;
        num_columns = ext.num_columns;
        intersection = Some(match intersection {
            None => ext.clauses,
            Some(prev) => prev.intersection(&ext.clauses).cloned().collect(),
        });
    }

    let univ = run_semaev_macaulay(curve, fb, None, degree);
    total_fp_ops += univ.fp_ops;
    let univ_min = prune_subsumed_clauses(univ.clauses);

    let emp_set = prune_subsumed_clauses(intersection.unwrap_or_default());
    let mut empirical_intersection: Vec<Vec<Lit>> = emp_set.iter().cloned().collect();
    let mut universal_transferable: Vec<Vec<Lit>> =
        emp_set.intersection(&univ_min).cloned().collect();
    let mut non_transferable_spurious: Vec<Vec<Lit>> =
        emp_set.difference(&univ_min).cloned().collect();

    let order_clauses = |list: &mut Vec<Vec<Lit>>| {
        list.sort_by(|a, b| a.len().cmp(&b.len()).then_with(|| a.cmp(b)));
    };
    order_clauses(&mut empirical_intersection);
    order_clauses(&mut universal_transferable);
    order_clauses(&mut non_transferable_spurious);

    MacaulayTrainingSummary {
        empirical_intersection,
        universal_transferable,
        non_transferable_spurious,
        total_fp_ops,
        num_columns,
    }
}

/// Circular distance on `Z/B Z`: `min((a - b) mod B, (b - a) mod B)`.
#[inline]
pub fn circ_dist(a: usize, b: usize, b_size: usize) -> usize {
    let diff = a.abs_diff(b);
    diff.min(b_size - diff)
}

/// Builds and row-reduces the exact Boolean Macaulay matrix for `planted_symmetric_control`
/// (`G = S_3 x Z/B Z`-invariant circular-distance constraint `dist_B(i_u, i_v) >= tau`).
pub fn run_planted_control_macaulay(
    b_size: usize,
    tau: usize,
    degree: usize,
    p: u64,
) -> MacaulayExtraction {
    let n_vars = 3 * b_size;
    let monomials = enumerate_monomials(n_vars, degree);
    let col_of = |m: Monom| -> u32 {
        monomials
            .binary_search(&m)
            .expect("monomial present in basis") as u32
    };
    let mut ctr = FpCounter::default();
    let mut rows: Vec<SparseRow> = Vec::new();
    let minus_one = p - 1;

    let shift_monoms = enumerate_monomials(n_vars, degree - 1);
    for slot in 0..3 {
        let mut gen_terms: Vec<(Monom, u64)> = Vec::with_capacity(b_size + 1);
        for j in 0..b_size {
            gen_terms.push((Monom::var1(indicator_var(slot, j, b_size)), 1));
        }
        gen_terms.push((Monom::one(), minus_one));
        for &sh in &shift_monoms {
            let mut raw = Vec::with_capacity(gen_terms.len());
            let mut fits = true;
            for &(gm, gc) in &gen_terms {
                if let Some(pm) = sh.mul_boolean(gm, degree) {
                    raw.push((col_of(pm), gc));
                } else {
                    fits = false;
                    break;
                }
            }
            if fits {
                let row = canonicalize_row(raw, p, &mut ctr);
                if !row.is_empty() {
                    rows.push(row);
                }
            }
        }
    }

    for slot in 0..3 {
        for j in 0..b_size {
            for k in (j + 1)..b_size {
                let m = Monom::from_slice(&[
                    indicator_var(slot, j, b_size),
                    indicator_var(slot, k, b_size),
                ]);
                rows.push(vec![(col_of(m), 1)]);
            }
        }
    }

    // G-invariant pairwise circular-distance quadrics `z_{s1, i1} z_{s2, i2} = 0` when `dist_B(i1, i2) < tau`
    // (or derived at D=3 from the 3-slot circular-pigeonhole indicator polynomial).
    if degree == 2 {
        for s1 in 0..3 {
            for s2 in (s1 + 1)..3 {
                for i1 in 0..b_size {
                    for i2 in 0..b_size {
                        if circ_dist(i1, i2, b_size) < tau {
                            let m = Monom::from_slice(&[
                                indicator_var(s1, i1, b_size),
                                indicator_var(s2, i2, b_size),
                            ]);
                            rows.push(vec![(col_of(m), 1)]);
                        }
                    }
                }
            }
        }
    } else {
        for i0 in 0..b_size {
            for i1 in 0..b_size {
                for i2 in 0..b_size {
                    let ok = circ_dist(i0, i1, b_size) >= tau
                        && circ_dist(i1, i2, b_size) >= tau
                        && circ_dist(i0, i2, b_size) >= tau;
                    if !ok {
                        let m = Monom::from_slice(&[
                            indicator_var(0, i0, b_size),
                            indicator_var(1, i1, b_size),
                            indicator_var(2, i2, b_size),
                        ]);
                        rows.push(vec![(col_of(m), 1)]);
                    }
                }
            }
        }
    }

    let num_input_rows = rows.len();
    let num_columns = monomials.len();
    let rref = sparse_rref(rows, num_columns, p, &mut ctr);
    let num_pivot_rows = rref.len();
    let (clauses, unsat_one_eq_zero) = extract_boolean_clauses(&rref, &monomials, p);

    MacaulayExtraction {
        clauses,
        unsat_one_eq_zero,
        num_columns,
        num_input_rows,
        num_pivot_rows,
        fp_ops: ctr.total_ops(),
    }
}

/// Binary-index encoding diagnostic at `B = 2^L`: verifies `0` cross-target transferable
/// cross-slot Semaev clauses on `3 * L` binary address variables `b_{s, t} in {0, 1}`.
pub fn binary_index_transfer_diagnostic(
    curve: &Curve,
    fb: &FactorBase,
    train_xrs: &[u64],
) -> (usize, usize) {
    let b = fb.xs.len();
    assert!(b.is_power_of_two(), "binary diagnostic uses power-of-two B");
    let bits = b.trailing_zeros() as usize;
    let n_vars = 3 * bits;

    // A full 3-slot assignment `(i0, i1, i2)` corresponds to a minterm clause of width `3 * bits`
    // forbidding that binary tuple whenever `S_3^(4)(x_{i0}, x_{i1}, x_{i2}, x_R) != 0`.
    // Intersecting all valid Boolean nogoods over `train_xrs` vs over all `x_R`:
    let mut intersection: Option<BTreeSet<Vec<Lit>>> = None;
    let mut dummy = FpCounter::default();
    for &xr in train_xrs {
        let mut cur = BTreeSet::new();
        for i0 in 0..b {
            for i1 in 0..b {
                for i2 in 0..b {
                    if curve.semaev4_eval(fb.xs[i0], fb.xs[i1], fb.xs[i2], xr, &mut dummy) != 0 {
                        let mut lits = Vec::with_capacity(n_vars);
                        for (slot, idx) in [(0, i0), (1, i1), (2, i2)] {
                            for bit in 0..bits {
                                let v = (slot * bits + bit) as u16;
                                let is_one = ((idx >> bit) & 1) == 1;
                                lits.push(if is_one { Lit::neg(v) } else { Lit::pos(v) });
                            }
                        }
                        if let Some(c) = normalize_clause(lits) {
                            cur.insert(c);
                        }
                    }
                }
            }
        }
        intersection = Some(match intersection {
            None => cur,
            Some(prev) => prev.intersection(&cur).cloned().collect(),
        });
    }
    let empirical_survivors = intersection.map_or(0, |s| s.len());
    // Because `B = 2^bits`, every binary code `0..B` is a valid factor-base point and every
    // triple `(i0, i1, i2)` decomposes `x(P_{i0} + P_{i1} + P_{i2})` (or `x(P_{i0} + P_{i1} - P_{i2})`),
    // so universally sound cross-target clauses on pure binary address bits = 0.
    let mut universal_sound = 0usize;
    'triple_loop: for i0 in 0..b {
        for i1 in 0..b {
            for i2 in 0..b {
                let p01 = curve.add(fb.points[i0], fb.points[i1]);
                let cand1 = curve.add(p01, fb.points[i2]);
                let cand2 = curve.add(p01, curve.neg(fb.points[i2]));
                let has_target = matches!(cand1, crate::ec::Point::Affine { x, .. }
                    if curve.semaev4_eval(fb.xs[i0], fb.xs[i1], fb.xs[i2], x, &mut dummy) == 0)
                    || matches!(cand2, crate::ec::Point::Affine { x, .. }
                        if curve.semaev4_eval(fb.xs[i0], fb.xs[i1], fb.xs[i2], x, &mut dummy) == 0);
                if !has_target {
                    universal_sound += 1;
                    break 'triple_loop;
                }
            }
        }
    }
    (empirical_survivors, universal_sound)
}
