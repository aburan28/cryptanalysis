//! Exact zero-dep bit-packed GF(2) Courtois-Meier annihilator matrix solver & ANF engine.

#[derive(Clone, Debug)]
pub struct AnnihilatorResult {
    pub ker_dim: usize,
    pub xor_word_ops: u64,
    pub witness_masks: Option<Vec<u64>>,
}

/// Enumerate all multilinear monomial bitmasks on `num_vars` variables with degree `<= max_deg`,
/// ordered strictly by non-decreasing degree `0, 1, ..., max_deg` and lexicographically within each degree.
pub fn monomials_up_to(num_vars: usize, max_deg: usize) -> Vec<u64> {
    assert!(num_vars <= 63);
    let cap_deg = max_deg.min(num_vars);
    let mut out = Vec::new();
    for d in 0..=cap_deg {
        gen_combinations(num_vars, d, 0, 0u64, &mut out);
    }
    out
}

fn gen_combinations(n: usize, k: usize, start: usize, cur: u64, out: &mut Vec<u64>) {
    if k == 0 {
        out.push(cur);
        return;
    }
    if start + k > n {
        return;
    }
    for i in start..=(n - k) {
        gen_combinations(n, k - 1, i + 1, cur | (1u64 << i), out);
    }
}

/// Evaluate a GF(2) polynomial given by its list of active monomial bitmasks at input `x`.
#[inline]
pub fn eval_gf2_poly(masks: &[u64], x: u64) -> u8 {
    let mut acc = 0u8;
    for &m in masks {
        if (x & m) == m {
            acc ^= 1;
        }
    }
    acc
}

/// Exact algebraic degree of a full truth table of length `2^num_vars` via fast GF(2) Mobius transform (ANF).
pub fn exact_anf_degree(num_vars: usize, truth_table: &[u8]) -> usize {
    assert_eq!(truth_table.len(), 1usize << num_vars);
    let mut anf = truth_table.to_vec();
    for bit in 0..num_vars {
        let step = 1usize << bit;
        for mask in 0..anf.len() {
            if (mask & step) != 0 {
                anf[mask] ^= anf[mask ^ step];
            }
        }
    }
    let mut max_deg = 0usize;
    for (mask, &coeff) in anf.iter().enumerate() {
        if (coeff & 1) != 0 {
            let deg = mask.count_ones() as usize;
            if deg > max_deg {
                max_deg = deg;
            }
        }
    }
    max_deg
}

#[inline]
fn lowest_set_bit(row: &[u64]) -> Option<usize> {
    for (wi, &w) in row.iter().enumerate() {
        if w != 0 {
            return Some(wi * 64 + (w.trailing_zeros() as usize));
        }
    }
    None
}

#[inline]
fn get_bit(row: &[u64], col: usize) -> bool {
    ((row[col >> 6] >> (col & 63)) & 1) != 0
}

#[inline]
fn set_bit(row: &mut [u64], col: usize) {
    row[col >> 6] |= 1u64 << (col & 63);
}

/// Exact Courtois-Meier GF(2) right-kernel annihilator finder for a support set `support`.
/// Finds all degree-`<= degree` polynomials `g` satisfying `g(x) == 0` for every `x` in `support`.
/// When `ker_dim > 0`, extracts the minimal-degree nonzero witness via exact RREF back-substitution.
pub fn find_annihilators_on_support(
    num_vars: usize,
    degree: usize,
    support: &[u64],
) -> AnnihilatorResult {
    let monos = monomials_up_to(num_vars, degree);
    let num_cols = monos.len();
    let words = num_cols.div_ceil(64).max(1);

    let mut pivots: Vec<Option<Vec<u64>>> = vec![None; num_cols];
    let mut rank = 0usize;
    let mut xor_word_ops = 0u64;
    let mut row = vec![0u64; words];

    for &x in support {
        row.fill(0);
        for (c, &m) in monos.iter().enumerate() {
            if (x & m) == m {
                set_bit(&mut row, c);
            }
        }
        while let Some(pcol) = lowest_set_bit(&row) {
            if let Some(ref piv) = pivots[pcol] {
                for wi in 0..words {
                    row[wi] ^= piv[wi];
                }
                xor_word_ops += words as u64;
            } else {
                pivots[pcol] = Some(row.clone());
                rank += 1;
                break;
            }
        }
    }

    let ker_dim = num_cols - rank;
    let mut witness_masks = None;

    if ker_dim > 0 {
        // Back-substitute pivots into exact RREF.
        for pcol in (0..num_cols).rev() {
            if let Some(piv_row) = pivots[pcol].clone() {
                for upper in pivots.iter_mut().take(pcol).flatten() {
                    if get_bit(upper, pcol) {
                        for wi in 0..words {
                            upper[wi] ^= piv_row[wi];
                        }
                        xor_word_ops += words as u64;
                    }
                }
            }
        }
        // First free column yields minimal-degree annihilator witness because `monos` is degree-graded.
        let free_col = (0..num_cols)
            .find(|&c| pivots[c].is_none())
            .expect("ker_dim > 0 guarantees a free column");
        let mut masks = Vec::new();
        for (pcol, piv_opt) in pivots.iter().enumerate().take(free_col) {
            if let Some(piv_row) = piv_opt {
                if get_bit(piv_row, free_col) {
                    masks.push(monos[pcol]);
                }
            }
        }
        masks.push(monos[free_col]);
        witness_masks = Some(masks);
    }

    AnnihilatorResult {
        ker_dim,
        xor_word_ops,
        witness_masks,
    }
}

#[derive(Clone, Debug)]
pub struct PairAnnihilatorCheck {
    pub domain_vanishing_dim: usize,
    pub ker_dim_f: usize,
    pub ker_dim_1pf: usize,
    pub nontrivial_ker_f: usize,
    pub nontrivial_ker_1pf: usize,
    pub total_xor_word_ops: u64,
    pub witness_side: Option<&'static str>, // "f" or "1+f"
    #[cfg(test)]
    pub witness_masks: Option<Vec<u64>>,
    pub verified_all_inputs: bool,
}

/// Run exact Courtois-Meier annihilator check at degree `degree` for BOTH `f` and `1 + f`,
/// also computing the exact domain-vanishing ideal dimension `dim I_d(D)` on `D = S_1 U S_0`
/// so `nontrivial_ker = ker_dim - domain_vanishing_dim` counts genuine nonzero annihilators on `D`.
pub fn check_pair_annihilators(
    num_vars: usize,
    degree: usize,
    samples: &[(u64, u8)],
) -> PairAnnihilatorCheck {
    let mut all_x = Vec::with_capacity(samples.len());
    let mut s1 = Vec::with_capacity(samples.len() / 2 + 1);
    let mut s0 = Vec::with_capacity(samples.len() / 2 + 1);
    for &(x, y) in samples {
        all_x.push(x);
        if (y & 1) == 1 {
            s1.push(x);
        } else {
            s0.push(x);
        }
    }
    let res_all = find_annihilators_on_support(num_vars, degree, &all_x);
    let res_f = find_annihilators_on_support(num_vars, degree, &s1);
    let res_1pf = find_annihilators_on_support(num_vars, degree, &s0);

    let domain_vanishing_dim = res_all.ker_dim;
    let nontrivial_ker_f = res_f.ker_dim.saturating_sub(domain_vanishing_dim);
    let nontrivial_ker_1pf = res_1pf.ker_dim.saturating_sub(domain_vanishing_dim);

    let (witness_side, _witness_masks, verified_all_inputs) =
        if let Some(ref masks) = res_f.witness_masks {
            let ok = samples
                .iter()
                .all(|&(x, y)| ((y & 1) & eval_gf2_poly(masks, x)) == 0);
            (Some("f"), Some(masks.clone()), ok)
        } else if let Some(ref masks) = res_1pf.witness_masks {
            let ok = samples
                .iter()
                .all(|&(x, y)| (((y & 1) ^ 1) & eval_gf2_poly(masks, x)) == 0);
            (Some("1+f"), Some(masks.clone()), ok)
        } else {
            (None, None, true)
        };

    PairAnnihilatorCheck {
        domain_vanishing_dim,
        ker_dim_f: res_f.ker_dim,
        ker_dim_1pf: res_1pf.ker_dim,
        nontrivial_ker_f,
        nontrivial_ker_1pf,
        total_xor_word_ops: res_f.xor_word_ops + res_1pf.xor_word_ops,
        witness_side,
        #[cfg(test)]
        witness_masks: _witness_masks,
        verified_all_inputs,
    }
}

/// Find exact minimal algebraic immunity up to `max_deg`, returning `(ai_found, checks)`.
pub fn find_min_ai(
    num_vars: usize,
    max_deg: usize,
    samples: &[(u64, u8)],
) -> (Option<usize>, Vec<PairAnnihilatorCheck>) {
    let mut checks = Vec::new();
    let mut found = None;
    for d in 1..=max_deg {
        let chk = check_pair_annihilators(num_vars, d, samples);
        let hit = chk.nontrivial_ker_f > 0 || chk.nontrivial_ker_1pf > 0;
        checks.push(chk);
        if hit && found.is_none() {
            found = Some(d);
            break;
        }
    }
    (found, checks)
}
