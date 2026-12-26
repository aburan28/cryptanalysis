#![forbid(unsafe_code)]

use std::collections::BTreeMap;

/// Degree of a Boolean monomial bitmask.
#[inline]
pub fn mask_deg(mask: u16) -> usize {
    mask.count_ones() as usize
}

/// Degree of a Boolean polynomial represented as sorted distinct monomial masks.
pub fn poly_deg(terms: &[u16]) -> isize {
    terms
        .iter()
        .map(|&m| mask_deg(m) as isize)
        .max()
        .unwrap_or(-1)
}

/// Exact Boolean-quotient multiplication `poly * mult` over GF(2)[x]/(x_i^2 - x_i) (XOR parity!).
pub fn mul_bool_xor(terms: &[u16], mult: u16) -> Vec<u16> {
    let mut counts: BTreeMap<u16, u8> = BTreeMap::new();
    for &m in terms {
        let p = m | mult;
        let entry = counts.entry(p).or_insert(0);
        *entry ^= 1;
    }
    counts
        .into_iter()
        .filter_map(|(m, c)| if c != 0 { Some(m) } else { None })
        .collect()
}

/// Archived buggy set-OR multiplication (`{mm | mult for mm in poly}` WITHOUT XOR cancellation!).
pub fn mul_bool_buggy_set(terms: &[u16], mult: u16) -> Vec<u16> {
    let mut out: Vec<u16> = terms.iter().map(|&m| m | mult).collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// Evaluate a Boolean polynomial at bitmask assignment `x`.
pub fn eval_bool_poly(terms: &[u16], x: u16) -> u8 {
    let mut acc = 0u8;
    for &m in terms {
        if (x & m) == m {
            acc ^= 1;
        }
    }
    acc
}

/// Dense bitvector over GF(2) for fast echelon elimination on column spaces up to ~4096 columns.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BitRow {
    pub words: Vec<u64>,
}

impl BitRow {
    pub fn zero(nwords: usize) -> Self {
        Self {
            words: vec![0u64; nwords],
        }
    }

    #[inline]
    pub fn set(&mut self, col: usize) {
        self.words[col >> 6] |= 1u64 << (col & 63);
    }

    #[inline]
    pub fn xor_bit(&mut self, col: usize) {
        self.words[col >> 6] ^= 1u64 << (col & 63);
    }

    #[inline]
    pub fn xor_assign(&mut self, other: &BitRow) {
        for (a, &b) in self.words.iter_mut().zip(other.words.iter()) {
            *a ^= b;
        }
    }

    /// Index of the lowest set bit (first nonzero column in column-order 0..ncols), or None.
    pub fn first_set_bit(&self) -> Option<usize> {
        for (wi, &w) in self.words.iter().enumerate() {
            if w != 0 {
                return Some((wi << 6) + (w.trailing_zeros() as usize));
            }
        }
        None
    }

    pub fn is_zero(&self) -> bool {
        self.words.iter().all(|&w| w == 0)
    }
}

/// Column basis for B_{<= D} ordered HIGH-DEGREE FIRST: `(-deg(m), -m)`.
/// Thus `first_set_bit()` of any reduced row directly gives its actual total degree!
#[derive(Clone, Debug)]
pub struct MonomialSpace {
    pub col_to_mask: Vec<u16>,
    pub mask_to_col: Vec<Option<usize>>,
    pub top_end: usize,
    pub nwords: usize,
}

impl MonomialSpace {
    pub fn new(nvars: usize, max_deg: usize) -> Self {
        assert!(nvars <= 14);
        let mut masks: Vec<u16> = Vec::new();
        for m in 0..(1u32 << nvars) {
            let m16 = m as u16;
            if mask_deg(m16) <= max_deg {
                masks.push(m16);
            }
        }
        // Sort high-degree first, then descending mask (matches FilteredBasis order).
        masks.sort_unstable_by(|&a, &b| {
            mask_deg(b).cmp(&mask_deg(a)).then_with(|| b.cmp(&a))
        });
        let mut mask_to_col = vec![None; 1usize << nvars];
        for (col, &m) in masks.iter().enumerate() {
            mask_to_col[m as usize] = Some(col);
        }
        let top_end = masks.iter().take_while(|&&m| mask_deg(m) == max_deg).count();
        let nwords = masks.len().div_ceil(64).max(1);
        Self {
            col_to_mask: masks,
            mask_to_col,
            top_end,
            nwords,
        }
    }

    pub fn encode(&self, terms: &[u16]) -> Option<BitRow> {
        let mut r = BitRow::zero(self.nwords);
        for &m in terms {
            let col = self.mask_to_col[m as usize]?;
            r.xor_bit(col);
        }
        Some(r)
    }

    pub fn row_degree(&self, row: &BitRow) -> isize {
        match row.first_set_bit() {
            Some(col) => mask_deg(self.col_to_mask[col]) as isize,
            None => -1,
        }
    }

    /// Multiply encoded row by variable `var_mask = 1 << j` in B_{<= max_deg}.
    /// Assumes row has degree < max_deg (or caller checks result fits).
    pub fn mul_row_by_var(&self, row: &BitRow, var_mask: u16) -> Option<BitRow> {
        let mut out = BitRow::zero(self.nwords);
        for (wi, &w) in row.words.iter().enumerate() {
            let mut v = w;
            while v != 0 {
                let b = v.trailing_zeros() as usize;
                let col = (wi << 6) + b;
                if col < self.col_to_mask.len() {
                    let m = self.col_to_mask[col] | var_mask;
                    let dst = self.mask_to_col[m as usize]?;
                    out.xor_bit(dst);
                }
                v &= v - 1;
            }
        }
        Some(out)
    }

    /// Project a row onto top-degree monomials (`col < top_end`).
    pub fn project_top(&self, row: &BitRow) -> BitRow {
        let mut out = BitRow::zero(self.nwords);
        let full_words = self.top_end >> 6;
        let rem_bits = self.top_end & 63;
        out.words[..full_words].copy_from_slice(&row.words[..full_words]);
        if rem_bits > 0 {
            let mask = (1u64 << rem_bits) - 1;
            out.words[full_words] = row.words[full_words] & mask;
        }
        out
    }
}

/// Echelon basis in `first_set_bit` (high-degree-first) pivot order.
#[derive(Clone, Debug)]
pub struct EchelonBasis {
    pub pivots: BTreeMap<usize, BitRow>,
}

impl EchelonBasis {
    pub fn new() -> Self {
        Self {
            pivots: BTreeMap::new(),
        }
    }

    pub fn add(&mut self, mut row: BitRow) -> bool {
        while let Some(p) = row.first_set_bit() {
            if let Some(prow) = self.pivots.get(&p) {
                row.xor_assign(prow);
            } else {
                self.pivots.insert(p, row);
                return true;
            }
        }
        false
    }

    pub fn contains(&self, mut row: BitRow) -> bool {
        while let Some(p) = row.first_set_bit() {
            if let Some(prow) = self.pivots.get(&p) {
                row.xor_assign(prow);
            } else {
                return false;
            }
        }
        true
    }

    pub fn rank(&self) -> usize {
        self.pivots.len()
    }
}

impl Default for EchelonBasis {
    fn default() -> Self {
        Self::new()
    }
}

pub fn bitrow_rank(rows: &[BitRow]) -> usize {
    let mut b = EchelonBasis::new();
    for r in rows {
        b.add(r.clone());
    }
    b.rank()
}

/// Summary of a degree-D filtration space (either direct-row or closed Boolean quotient).
#[derive(Clone, Debug)]
pub struct DegreeSpaceStats {
    pub rank: usize,
    pub top_projected_rank: usize,
    pub low_dim: usize,
}

/// Method 1: High-degree-first filtered echelon closure for V_{F, D} in B_{<= D}.
pub fn closure_filtered(
    nvars: usize,
    eqs: &[Vec<u16>],
    bound: usize,
    max_passes: usize,
) -> (MonomialSpace, EchelonBasis, DegreeSpaceStats) {
    let space = MonomialSpace::new(nvars, bound);
    let mut basis = EchelonBasis::new();
    for eq in eqs {
        if !eq.is_empty() && (poly_deg(eq) as usize) <= bound {
            if let Some(r) = space.encode(eq) {
                basis.add(r);
            }
        }
    }
    let mut passes = 0usize;
    while passes < max_passes {
        let snapshot: Vec<(usize, BitRow)> =
            basis.pivots.iter().map(|(&k, v)| (k, v.clone())).collect();
        let mut added = 0usize;
        for (piv, row) in snapshot {
            let deg = mask_deg(space.col_to_mask[piv]);
            if deg < bound {
                for j in 0..nvars {
                    let var_mask = 1u16 << j;
                    if let Some(prod) = space.mul_row_by_var(&row, var_mask) {
                        if basis.add(prod) {
                            added += 1;
                        }
                    }
                }
            }
        }
        if added == 0 {
            break;
        }
        passes += 1;
    }
    let top_rows: Vec<BitRow> = basis
        .pivots
        .values()
        .map(|r| space.project_top(r))
        .collect();
    let top_rank = bitrow_rank(&top_rows);
    let rank = basis.rank();
    let stats = DegreeSpaceStats {
        rank,
        top_projected_rank: top_rank,
        low_dim: rank - top_rank,
    };
    (space, basis, stats)
}

/// Method 2 (independent): Projection-kernel closure in reversed pivot order.
/// Finds low-degree vectors via the kernel of top-degree projection and multiplies
/// those kernel vectors by variables until fixed point.
pub fn closure_projection_kernel(
    nvars: usize,
    eqs: &[Vec<u16>],
    bound: usize,
    max_passes: usize,
) -> (EchelonBasis, DegreeSpaceStats) {
    let space = MonomialSpace::new(nvars, bound);
    // Keep rows in a vector basis indexed by HIGHEST set bit (completely independent pivot order!).
    let mut num_pivots: BTreeMap<usize, BitRow> = BTreeMap::new();
    let add_num = |pivs: &mut BTreeMap<usize, BitRow>, mut row: BitRow| -> bool {
        loop {
            let mut highest: Option<usize> = None;
            for wi in (0..row.words.len()).rev() {
                if row.words[wi] != 0 {
                    highest = Some((wi << 6) + (63 - row.words[wi].leading_zeros() as usize));
                    break;
                }
            }
            match highest {
                None => return false,
                Some(p) => {
                    if let Some(prow) = pivs.get(&p) {
                        row.xor_assign(prow);
                    } else {
                        pivs.insert(p, row);
                        return true;
                    }
                }
            }
        }
    };

    for eq in eqs {
        if !eq.is_empty() && (poly_deg(eq) as usize) <= bound {
            if let Some(r) = space.encode(eq) {
                add_num(&mut num_pivots, r);
            }
        }
    }

    let mut passes = 0usize;
    while passes < max_passes {
        // Compute kernel of top-degree projection via elimination on (proj, full).
        let mut proj_pivs: BTreeMap<usize, (BitRow, BitRow)> = BTreeMap::new();
        let mut low_vecs: Vec<BitRow> = Vec::new();
        for full_row in num_pivots.values() {
            let mut proj = space.project_top(full_row);
            let mut res = full_row.clone();
            while let Some(p) = proj.first_set_bit() {
                if let Some((old_p, old_f)) = proj_pivs.get(&p) {
                    proj.xor_assign(old_p);
                    res.xor_assign(old_f);
                } else {
                    proj_pivs.insert(p, (proj.clone(), res.clone()));
                    proj = BitRow::zero(space.nwords);
                    res = BitRow::zero(space.nwords);
                    break;
                }
            }
            if !res.is_zero() {
                low_vecs.push(res);
            }
        }
        let mut added = 0usize;
        for lv in low_vecs {
            debug_assert!(space.row_degree(&lv) < bound as isize);
            for j in 0..nvars {
                if let Some(prod) = space.mul_row_by_var(&lv, 1u16 << j) {
                    if add_num(&mut num_pivots, prod) {
                        added += 1;
                    }
                }
            }
        }
        if added == 0 {
            break;
        }
        passes += 1;
    }

    // Convert to EchelonBasis for exact joint-rank subspace equality comparison.
    let mut echelon = EchelonBasis::new();
    for r in num_pivots.values() {
        echelon.add(r.clone());
    }
    let top_rows: Vec<BitRow> = echelon
        .pivots
        .values()
        .map(|r| space.project_top(r))
        .collect();
    let top_rank = bitrow_rank(&top_rows);
    let rank = echelon.rank();
    let stats = DegreeSpaceStats {
        rank,
        top_projected_rank: top_rank,
        low_dim: rank - top_rank,
    };
    (echelon, stats)
}

/// Exact subspace equality check: rank(A) == rank(B) == rank(A U B).
pub fn subspaces_equal(a: &EchelonBasis, b: &EchelonBasis) -> bool {
    if a.rank() != b.rank() {
        return false;
    }
    for r in b.pivots.values() {
        if !a.contains(r.clone()) {
            return false;
        }
    }
    true
}

/// Direct-row Macaulay policy (strict multiplier budget or product-degree budget, XOR or buggy set-OR).
pub fn direct_row_stats(
    nvars: usize,
    eqs: &[Vec<u16>],
    bound: usize,
    strict_multiplier: bool,
    buggy_set_or: bool,
) -> (usize, DegreeSpaceStats) {
    let space = MonomialSpace::new(nvars, bound);
    let mut basis = EchelonBasis::new();
    let mut row_count = 0usize;
    let total_masks = 1u32 << nvars;
    for eq in eqs {
        if eq.is_empty() {
            continue;
        }
        let sdeg = poly_deg(eq) as usize;
        for m in 0..total_masks {
            let mult = m as u16;
            if strict_multiplier && (sdeg > bound || mask_deg(mult) > bound - sdeg) {
                continue;
            }
            let prod = if buggy_set_or {
                mul_bool_buggy_set(eq, mult)
            } else {
                mul_bool_xor(eq, mult)
            };
            if prod.is_empty() {
                if strict_multiplier {
                    row_count += 1;
                }
                continue;
            }
            if (poly_deg(&prod) as usize) <= bound {
                row_count += 1;
                if let Some(r) = space.encode(&prod) {
                    basis.add(r);
                }
            }
        }
    }
    let top_rows: Vec<BitRow> = basis
        .pivots
        .values()
        .map(|r| space.project_top(r))
        .collect();
    let top_rank = bitrow_rank(&top_rows);
    let rank = basis.rank();
    (
        row_count,
        DegreeSpaceStats {
            rank,
            top_projected_rank: top_rank,
            low_dim: rank - top_rank,
        },
    )
}

/// Homogeneous top-degree part of a Boolean polynomial (terms of maximal degree).
pub fn top_homogeneous_part(terms: &[u16]) -> (usize, Vec<u16>) {
    let d = poly_deg(terms);
    if d < 0 {
        return (0, Vec::new());
    }
    let du = d as usize;
    let top: Vec<u16> = terms
        .iter()
        .copied()
        .filter(|&m| mask_deg(m) == du)
        .collect();
    (du, top)
}

/// Multiply homogeneous top-degree part by monomial `mult` in the square-zero algebra
/// B_hom = F_2[x_1..x_N]/(x_i^2): any term sharing a variable with `mult` vanishes!
pub fn mul_hom_sqzero(top_terms: &[u16], mult: u16) -> Vec<u16> {
    let mut counts: BTreeMap<u16, u8> = BTreeMap::new();
    for &m in top_terms {
        if (m & mult) == 0 {
            let p = m | mult;
            let e = counts.entry(p).or_insert(0);
            *e ^= 1;
        }
    }
    counts
        .into_iter()
        .filter_map(|(m, c)| if c != 0 { Some(m) } else { None })
        .collect()
}

/// Compute `d_fake_ff` (first degree D >= 2 where top-degree homogeneous parts have ANY
/// syzygy `dim(Syz_D) > 0`, ignoring Koszul/field-equation cancellation) alongside exact
/// `(deg, dim(Syz_D), dim(Triv_D))` trace comparing total syzygies vs Koszul + square-zero
/// trivial syzygies `Triv_D`.
pub fn compute_d_fake_ff(
    nvars: usize,
    eqs: &[Vec<u16>],
    max_deg: usize,
) -> (usize, Vec<(usize, usize, usize)>) {
    let tops: Vec<(usize, Vec<u16>)> = eqs
        .iter()
        .filter(|e| !e.is_empty())
        .map(|e| top_homogeneous_part(e))
        .filter(|(d, t)| *d >= 1 && !t.is_empty())
        .collect();
    let m_cnt = tops.len();
    let mut trace = Vec::new();
    let mut found_any = max_deg + 1;

    for deg in 2..=max_deg {
        // List all degree-deg monomials in B_hom.
        let mut deg_monos: Vec<u16> = Vec::new();
        for mask in 0..(1u32 << nvars) {
            let m16 = mask as u16;
            if mask_deg(m16) == deg {
                deg_monos.push(m16);
            }
        }
        let mut mono_to_col = vec![None; 1usize << nvars];
        for (c, &m) in deg_monos.iter().enumerate() {
            mono_to_col[m as usize] = Some(c);
        }
        let img_nwords = deg_monos.len().div_ceil(64).max(1);

        // Assign each (gen_idx, mult_mask) pair with deg(mult) == deg - d_i a slot index.
        let mut slots: Vec<(usize, u16)> = Vec::new();
        let mut slot_map: BTreeMap<(usize, u16), usize> = BTreeMap::new();
        let mut img_basis = EchelonBasis::new();
        for (i, (di, hi)) in tops.iter().enumerate() {
            if *di > deg {
                continue;
            }
            let mdeg = deg - *di;
            for mask in 0..(1u32 << nvars) {
                let m16 = mask as u16;
                if mask_deg(m16) == mdeg {
                    let sidx = slots.len();
                    slots.push((i, m16));
                    slot_map.insert((i, m16), sidx);
                    let prod = mul_hom_sqzero(hi, m16);
                    let mut row = BitRow::zero(img_nwords);
                    for pm in prod {
                        if let Some(c) = mono_to_col[pm as usize] {
                            row.xor_bit(c);
                        }
                    }
                    img_basis.add(row);
                }
            }
        }
        let total_slots = slots.len();
        let syz_dim = total_slots.saturating_sub(img_basis.rank());

        // Compute exact dim(Triv_D) in slot coordinate space (total_slots columns).
        let slot_nwords = total_slots.div_ceil(64).max(1);
        let mut triv_basis = EchelonBasis::new();

        // 1) Koszul syzygies: m * (h_j e_i + h_i e_j) for i < j, d_i + d_j <= deg.
        for i in 0..m_cnt {
            let (di, ref hi) = tops[i];
            for (j, (dj, hj)) in tops.iter().enumerate().skip(i + 1) {
                if di + *dj <= deg {
                    let rem = deg - di - *dj;
                    for mask in 0..(1u32 << nvars) {
                        let m16 = mask as u16;
                        if mask_deg(m16) != rem {
                            continue;
                        }
                        let mut row = BitRow::zero(slot_nwords);
                        for t in mul_hom_sqzero(hj, m16) {
                            if let Some(&s) = slot_map.get(&(i, t)) {
                                row.xor_bit(s);
                            }
                        }
                        for t in mul_hom_sqzero(hi, m16) {
                            if let Some(&s) = slot_map.get(&(j, t)) {
                                row.xor_bit(s);
                            }
                        }
                        triv_basis.add(row);
                    }
                }
            }
        }

        // 2) Square-zero self-syzygies: m * h_i e_i (since h_i^2 = 0 in B_hom), 2*d_i <= deg.
        for (i, (di, hi)) in tops.iter().enumerate() {
            if 2 * *di <= deg {
                let rem = deg - 2 * *di;
                for mask in 0..(1u32 << nvars) {
                    let m16 = mask as u16;
                    if mask_deg(m16) != rem {
                        continue;
                    }
                    let mut row = BitRow::zero(slot_nwords);
                    for t in mul_hom_sqzero(hi, m16) {
                        if let Some(&s) = slot_map.get(&(i, t)) {
                            row.xor_bit(s);
                        }
                    }
                    triv_basis.add(row);
                }
            }
            // 3) Single-generator square-zero annihilators.
            let common_vars = hi.iter().fold(u16::MAX, |acc, &t| acc & t);
            if common_vars != 0 && *di < deg {
                let rem = deg - *di;
                for mask in 0..(1u32 << nvars) {
                    let m16 = mask as u16;
                    if mask_deg(m16) == rem && (m16 & common_vars) != 0 {
                        if let Some(&s) = slot_map.get(&(i, m16)) {
                            let mut row = BitRow::zero(slot_nwords);
                            row.set(s);
                            triv_basis.add(row);
                        }
                    }
                }
            }
        }

        let triv_dim = triv_basis.rank();
        trace.push((deg, syz_dim, triv_dim));
        if syz_dim > 0 && found_any > max_deg {
            found_any = deg;
            break;
        }
    }
    (found_any, trace)
}

/// Compute `d_reg` in B_hom = F_2[x_1..x_N]/(x_i^2):
/// least D >= 1 where homogeneous Macaulay matrix M_D^hom spans all C(N, D) degree-D monomials.
pub fn compute_d_reg(nvars: usize, eqs: &[Vec<u16>], max_deg: usize) -> usize {
    let tops: Vec<(usize, Vec<u16>)> = eqs
        .iter()
        .filter(|e| !e.is_empty())
        .map(|e| top_homogeneous_part(e))
        .filter(|(d, t)| *d >= 1 && !t.is_empty())
        .collect();
    let cap = max_deg.min(nvars);
    for deg in 1..=cap {
        let mut deg_monos: Vec<u16> = Vec::new();
        for mask in 0..(1u32 << nvars) {
            let m16 = mask as u16;
            if mask_deg(m16) == deg {
                deg_monos.push(m16);
            }
        }
        let target_rank = deg_monos.len();
        let mut mono_to_col = vec![None; 1usize << nvars];
        for (c, &m) in deg_monos.iter().enumerate() {
            mono_to_col[m as usize] = Some(c);
        }
        let nwords = target_rank.div_ceil(64).max(1);
        let mut basis = EchelonBasis::new();
        for (di, hi) in &tops {
            if *di > deg {
                continue;
            }
            let mdeg = deg - *di;
            for mask in 0..(1u32 << nvars) {
                let m16 = mask as u16;
                if mask_deg(m16) == mdeg {
                    let prod = mul_hom_sqzero(hi, m16);
                    let mut row = BitRow::zero(nwords);
                    for pm in prod {
                        if let Some(c) = mono_to_col[pm as usize] {
                            row.xor_bit(c);
                        }
                    }
                    basis.add(row);
                    if basis.rank() == target_rank {
                        return deg;
                    }
                }
            }
        }
    }
    cap + 1
}

/// Full closed Boolean-quotient first-fall degree `d_true_ff` with dual-method verification.
/// Returns `(d_true_ff, dual_methods_agree, per_degree_stats, new_falls_by_degree)`.
pub fn compute_d_true_ff_verified(
    nvars: usize,
    eqs: &[Vec<u16>],
    max_deg: usize,
) -> (usize, bool, Vec<DegreeSpaceStats>, Vec<usize>) {
    let mut stats_vec = Vec::new();
    let mut new_falls = Vec::new();
    let mut all_agree = true;
    let mut prev_rank = 0usize;
    let mut d_true_ff = max_deg + 1;

    for deg in 1..=max_deg {
        let (_space, b1, s1) = closure_filtered(nvars, eqs, deg, 64);
        let (b2, s2) = closure_projection_kernel(nvars, eqs, deg, 64);
        let agree = s1.rank == s2.rank
            && s1.top_projected_rank == s2.top_projected_rank
            && subspaces_equal(&b1, &b2);
        if !agree {
            all_agree = false;
        }
        let nf = if deg == 1 {
            // Degree-1 falls only occur if constant 1 is produced at D=1 from linear combos;
            // standard first fall degree starts at D >= 2 unless linear system yields 1 directly.
            s1.low_dim
        } else {
            s1.low_dim.saturating_sub(prev_rank)
        };
        if deg >= 2 && nf > 0 && d_true_ff > max_deg {
            d_true_ff = deg;
        }
        prev_rank = s1.rank;
        stats_vec.push(s1);
        new_falls.push(nf);
    }
    (d_true_ff, all_agree, stats_vec, new_falls)
}
