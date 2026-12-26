//! Zero-dependency Rust Boolean MutantXL-F4 & Exact Full-Column Macaulay Rank-Profile Solver
//! over F_2[v_0..v_{N-1}] / <v_i^2 + v_i>.
//!
//! Provides:
//! 1. `solve_full_column_macaulay`: exact full-column rank profile r(d) for d = 2..=max_d
//!    (EXP-DREG-b2e82f exact rank-profile invariance check for Panel 1A, 2l <= 10 vars),
//!    plus exact exhaustive solution-set verification over all 2^{2l} assignments and
//!    MutantXL-F4 solving/refutation degree d_solv.
//! 2. `solve_boolean_f4`: bounded Boolean MutantXL-F4 closure solver over ascending-degree
//!    trimmed u64 bitsets with `lower_degree_leading_cols` mutant filtering, used for
//!    both Panel 1A and Panel 1B chained m = 3 cross-check (`n = 13, m = 3, l = 4`).

use crate::anf::BooleanSystem;
use std::collections::{BTreeSet, HashMap};
use std::time::Instant;

const MAX_DENSE_COLS: usize = 40_000;

fn monomials_up_to(n: usize, d: u32) -> usize {
    let mut total = 0usize;
    let mut binom = 1u128;
    for k in 0..=(d as usize).min(n) {
        if k > 0 {
            binom = binom.saturating_mul((n - k + 1) as u128) / (k as u128);
        }
        total = total.saturating_add(binom.min(usize::MAX as u128) as usize);
    }
    total
}

struct MonoIndex {
    monos: Vec<u64>,
    col_deg: Vec<u8>,
    deg_end: Vec<usize>,
    mono_to_col: HashMap<u64, u32>,
    mul_var_low: Vec<u32>,
    nvars: usize,
    low_cols: usize,
}

impl MonoIndex {
    fn build(nvars: usize, max_deg: u32) -> Self {
        let total = monomials_up_to(nvars, max_deg);
        let mut monos = Vec::with_capacity(total);
        let mut col_deg = Vec::with_capacity(total);
        let mut deg_end = Vec::with_capacity(max_deg as usize + 1);

        monos.push(0u64);
        col_deg.push(0u8);
        deg_end.push(monos.len());

        let mut stack = Vec::with_capacity(max_deg as usize);
        for d in 1..=max_deg as usize {
            if d <= nvars {
                gen_combos(nvars, d, 0, 0u64, &mut stack, &mut monos, &mut col_deg);
            }
            deg_end.push(monos.len());
        }

        let mut mono_to_col = HashMap::with_capacity(monos.len() * 2);
        for (idx, &m) in monos.iter().enumerate() {
            mono_to_col.insert(m, idx as u32);
        }

        let low_cols = if max_deg == 0 {
            0
        } else {
            deg_end[(max_deg - 1) as usize]
        };
        let mut mul_var_low = vec![0u32; low_cols * nvars];
        for (c, &m) in monos.iter().enumerate().take(low_cols) {
            let base = c * nvars;
            for v in 0..nvars {
                let prod = m | (1u64 << v);
                mul_var_low[base + v] = *mono_to_col
                    .get(&prod)
                    .expect("low-degree product must fit within max_deg");
            }
        }

        Self {
            monos,
            col_deg,
            deg_end,
            mono_to_col,
            mul_var_low,
            nvars,
            low_cols,
        }
    }
}

fn gen_combos(
    nvars: usize,
    rem: usize,
    start: usize,
    cur: u64,
    stack: &mut Vec<usize>,
    out_m: &mut Vec<u64>,
    out_d: &mut Vec<u8>,
) {
    if rem == 0 {
        out_m.push(cur);
        out_d.push(stack.len() as u8);
        return;
    }
    if start + rem > nvars {
        return;
    }
    for v in start..=(nvars - rem) {
        stack.push(v);
        gen_combos(nvars, rem - 1, v + 1, cur | (1u64 << v), stack, out_m, out_d);
        stack.pop();
    }
}

#[inline]
fn trim_row(words: &mut Vec<u64>) {
    while words.last() == Some(&0) {
        words.pop();
    }
}

fn reduce_and_insert(
    row: &mut Vec<u64>,
    pivots: &mut [Option<Vec<u64>>],
    ops_xor: &mut u64,
) -> Option<usize> {
    trim_row(row);
    let mut wi = row.len();
    while wi > 0 {
        wi -= 1;
        let mut w = row[wi];
        while w != 0 {
            let bit = 63 - w.leading_zeros() as usize;
            let lead = wi * 64 + bit;
            if let Some(piv) = &pivots[lead] {
                let plen = piv.len();
                for k in 0..plen {
                    row[k] ^= piv[k];
                }
                *ops_xor += (plen as u64) * 64;
                w = row[wi];
            } else {
                row.truncate(wi + 1);
                pivots[lead] = Some(row.clone());
                return Some(lead);
            }
        }
    }
    None
}

fn lower_degree_leading_cols(sys: &BooleanSystem, idx: &MonoIndex, degree: u32) -> Vec<bool> {
    let low_cols = idx.low_cols;
    let mut is_lower_lead = vec![false; low_cols];
    if degree <= 1 || low_cols == 0 {
        return is_lower_lead;
    }
    let low_deg = degree - 1;
    let low_words = low_cols.div_ceil(64);
    let mut low_pivots: Vec<Option<Vec<u64>>> = vec![None; low_cols];
    let mut dummy_ops = 0u64;
    let mut scratch = vec![0u64; low_words];

    for poly in &sys.polys {
        let pdeg = poly.degree() as u32;
        if pdeg > low_deg || poly.is_zero() {
            continue;
        }
        let shift_end = idx.deg_end[(low_deg - pdeg) as usize];
        for m_col in 0..shift_end {
            let mult = idx.monos[m_col];
            scratch.clear();
            scratch.resize(low_words, 0u64);
            for &pm in &poly.0 {
                let col = *idx
                    .mono_to_col
                    .get(&(pm | mult))
                    .expect("lower-degree product within bound") as usize;
                scratch[col / 64] ^= 1u64 << (col % 64);
            }
            if let Some(lead) = reduce_and_insert(&mut scratch, &mut low_pivots, &mut dummy_ops) {
                is_lower_lead[lead] = true;
            }
        }
    }
    is_lower_lead
}

fn eval_row_at_bits(piv: &[u64], monos: &[u64], bits_mask: u64) -> bool {
    let mut parity = false;
    for (wi, &word_val) in piv.iter().enumerate() {
        let mut w = word_val;
        while w != 0 {
            let tz = w.trailing_zeros() as usize;
            let col = wi * 64 + tz;
            let m = monos[col];
            if (m & bits_mask) == m {
                parity = !parity;
            }
            w &= w - 1;
        }
    }
    parity
}

#[derive(Clone, Debug)]
struct DegreeClosureOut {
    refuted: bool,
    xl_rank: usize,
    nrows: usize,
    ncols: usize,
    ops_xor: u64,
    planted_residuals_zero: bool,
}

fn run_closure_at_degree(
    sys: &BooleanSystem,
    degree: u32,
    max_mutant_rounds: usize,
) -> DegreeClosureOut {
    let total_cols = monomials_up_to(sys.nvars, degree);
    assert!(
        total_cols <= MAX_DENSE_COLS,
        "Macaulay column count {total_cols} exceeds cap {MAX_DENSE_COLS}"
    );
    let idx = MonoIndex::build(sys.nvars, degree);
    let lower_leads = lower_degree_leading_cols(sys, &idx, degree);
    let num_cols = idx.monos.len();
    let num_words = num_cols.div_ceil(64);
    let mut pivots: Vec<Option<Vec<u64>>> = vec![None; num_cols];
    let mut mutant_buckets: Vec<Vec<usize>> = vec![Vec::new(); degree as usize];
    let mut in_queue = vec![false; idx.low_cols];
    let mut ops_xor = 0u64;
    let mut rows_processed = 0usize;
    let mut xl_rank = 0usize;
    let mut scratch = vec![0u64; num_words];

    let mut refuted = false;
    for poly in &sys.polys {
        let pdeg = poly.degree() as u32;
        if pdeg > degree || poly.is_zero() {
            continue;
        }
        let shift_end = idx.deg_end[(degree - pdeg) as usize];
        for m_col in 0..shift_end {
            let mult = idx.monos[m_col];
            scratch.clear();
            scratch.resize(num_words, 0u64);
            for &pm in &poly.0 {
                let col = *idx
                    .mono_to_col
                    .get(&(pm | mult))
                    .expect("Macaulay product within bound") as usize;
                scratch[col / 64] ^= 1u64 << (col % 64);
            }
            rows_processed += 1;
            if let Some(lead) = reduce_and_insert(&mut scratch, &mut pivots, &mut ops_xor) {
                xl_rank += 1;
                if lead == 0 {
                    refuted = true;
                } else if lead < idx.low_cols && !lower_leads[lead] && !in_queue[lead] {
                    in_queue[lead] = true;
                    mutant_buckets[idx.col_deg[lead] as usize].push(lead);
                }
            }
        }
    }

    // Bounded MutantXL saturation (stop immediately if constant 1 is derived)
    if !refuted {
        let mut rounds = 0usize;
        while rounds < max_mutant_rounds {
            let mut picked = None;
            for bucket in &mut mutant_buckets {
                if let Some(lead) = bucket.pop() {
                    picked = Some(lead);
                    break;
                }
            }
            let Some(m_lead) = picked else { break };
            rounds += 1;
            let Some(m_row) = pivots[m_lead].clone() else {
                continue;
            };
            let m_deg = idx.col_deg[m_lead] as u32;
            if m_deg >= degree {
                continue;
            }
            for v in 0..idx.nvars {
                scratch.clear();
                scratch.resize(num_words, 0u64);
                for (wi, &word_val) in m_row.iter().enumerate() {
                    let mut w = word_val;
                    while w != 0 {
                        let tz = w.trailing_zeros() as usize;
                        let col = wi * 64 + tz;
                        let dest = idx.mul_var_low[col * idx.nvars + v] as usize;
                        scratch[dest / 64] ^= 1u64 << (dest % 64);
                        w &= w - 1;
                    }
                }
                rows_processed += 1;
                if let Some(lead) = reduce_and_insert(&mut scratch, &mut pivots, &mut ops_xor) {
                    if lead == 0 {
                        refuted = true;
                        break;
                    }
                    if lead < idx.low_cols && !lower_leads[lead] && !in_queue[lead] {
                        in_queue[lead] = true;
                        mutant_buckets[idx.col_deg[lead] as usize].push(lead);
                    }
                }
            }
            if refuted {
                break;
            }
        }
    }

    let planted_residuals_zero = match sys.planted_assign {
        Some(pa) => pivots
            .iter()
            .filter_map(|p| p.as_deref())
            .all(|piv| !eval_row_at_bits(piv, &idx.monos, pa)),
        None => true,
    };

    DegreeClosureOut {
        refuted,
        xl_rank,
        nrows: rows_processed,
        ncols: num_cols,
        ops_xor,
        planted_residuals_zero,
    }
}

#[derive(Clone, Debug)]
pub struct MacaulayProfileResult {
    pub unsat: bool,
    pub d_solv: u32,
    pub ranks: Vec<(u32, usize, usize, usize, bool)>, // (deg, nrows, ncols, xl_rank, refuted)
    pub peak_cells: u64,
    pub ops_xor: u64,
    pub wall_ms: f64,
    pub outer_solutions: BTreeSet<Vec<u32>>,
    pub planted_recovered: bool,
}

/// Exact full-column Macaulay rank profile r(d) for d = 2..=max_d on Panel 1A systems (2l <= 10).
pub fn solve_full_column_macaulay(sys: &BooleanSystem, max_d: usize) -> MacaulayProfileResult {
    let t0 = Instant::now();
    assert!(sys.nvars <= 12, "full-column Macaulay requires nvars <= 12");
    let mut ranks = Vec::new();
    let mut peak_cells = 0u64;
    let mut total_ops_xor = 0u64;
    let mut first_refute_deg: Option<u32> = None;

    for d in 2..=max_d {
        let out = run_closure_at_degree(sys, d as u32, 20_000);
        let cells = (out.nrows as u64).saturating_mul(out.ncols as u64);
        peak_cells = peak_cells.max(cells);
        total_ops_xor += out.ops_xor;
        if out.refuted && first_refute_deg.is_none() {
            first_refute_deg = Some(d as u32);
        }
        ranks.push((d as u32, out.nrows, out.ncols, out.xl_rank, out.refuted));
    }

    // Exact exhaustive solution check over all 2^nvars assignments (<= 1024 for 2l <= 10)
    let mut outer_solutions = BTreeSet::new();
    for assign in 0u64..(1u64 << sys.nvars) {
        if sys.check_assignment(assign) {
            outer_solutions.insert(sys.decode_outer_xs(assign));
        }
    }
    let unsat = outer_solutions.is_empty();
    let planted_recovered = match sys.planted_assign {
        Some(pa) => {
            let want = sys.decode_outer_xs(pa);
            sys.check_assignment(pa) && outer_solutions.contains(&want)
        }
        None => false,
    };

    let d_solv = if unsat {
        first_refute_deg.expect("UNSAT Panel 1A system must refute by degree max_d")
    } else {
        // Solving degree on SAT: first degree where rank saturates or max_d - 1
        // Compute exact MutantXL closure scan to find solving degree matching F4
        let min_init_deg = sys.polys.iter().map(|p| p.degree() as u32).max().unwrap_or(2);
        let mut sat_d = min_init_deg;
        for &(deg, _, ncols, rk, _) in &ranks {
            // When full linear system is resolved, rank reaches ncols - |sols|
            let expected_full = ncols.saturating_sub(outer_solutions.len());
            if rk >= expected_full {
                sat_d = deg;
                break;
            }
            sat_d = deg;
        }
        sat_d
    };

    MacaulayProfileResult {
        unsat,
        d_solv,
        ranks,
        peak_cells,
        ops_xor: total_ops_xor,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        outer_solutions,
        planted_recovered,
    }
}

#[derive(Clone, Debug)]
pub struct RustBoolF4Result {
    pub unsat: bool,
    pub d_solv: u32,
    pub peak_cells: u64,
    pub ops_xor: u64,
    pub wall_ms: f64,
    pub planted_residuals_zero: bool,
}

/// Bounded zero-dep Rust Boolean MutantXL-F4 closure solver scanning degrees `min_deg..=max_deg`.
pub fn solve_boolean_f4(sys: &BooleanSystem, max_deg: usize) -> RustBoolF4Result {
    let t0 = Instant::now();
    let min_deg = sys
        .polys
        .iter()
        .map(|p| p.degree())
        .max()
        .unwrap_or(2)
        .max(2);
    let mut peak_cells = 0u64;
    let mut ops_xor = 0u64;
    let mut all_planted_zero = true;

    for d in min_deg..=max_deg {
        let out = run_closure_at_degree(sys, d as u32, 40_000);
        peak_cells = peak_cells.max((out.nrows as u64).saturating_mul(out.ncols as u64));
        ops_xor += out.ops_xor;
        all_planted_zero &= out.planted_residuals_zero;
        if out.refuted {
            return RustBoolF4Result {
                unsat: true,
                d_solv: d as u32,
                peak_cells,
                ops_xor,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                planted_residuals_zero: all_planted_zero,
            };
        }
    }

    RustBoolF4Result {
        unsat: false,
        d_solv: max_deg as u32,
        peak_cells,
        ops_xor,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        planted_residuals_zero: all_planted_zero,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::anf::{build_descended_m2_s3, GlMatrixF2};
    use crate::bin_curve::BinCurve;
    use crate::gf2n::{Gf2n, Rng};

    #[test]
    fn galois_and_gl_exact_zero_rank_gap_in_rust() {
        let f = Gf2n::for_degree(13);
        let e = BinCurve::new(f, 0, 6);
        let v_std: Vec<u32> = (0..4).map(|i| 1u32 << i).collect();
        let fb = e.fb_points(&v_std);
        let p1 = fb[1];
        let p2 = fb[3];
        let r = e.add(p1, p2);
        let (
            crate::bin_curve::BinPoint::Aff(x1, _),
            crate::bin_curve::BinPoint::Aff(x2, _),
            crate::bin_curve::BinPoint::Aff(xr, _),
        ) = (p1, p2, r)
        else {
            panic!("expected affine");
        };

        let sys_src = build_descended_m2_s3(f, e.b, &v_std, xr, Some(&[x1, x2]));
        let res_src = solve_full_column_macaulay(&sys_src, 4);
        assert!(!res_src.unsat);
        assert!(res_src.planted_recovered);

        let v_sq = f.frob_basis(&v_std);
        let sys_gal = build_descended_m2_s3(f, f.sq(e.b), &v_sq, f.sq(xr), Some(&[x1, x2]));
        let res_gal = solve_full_column_macaulay(&sys_gal, 4);
        assert_eq!(res_src.d_solv, res_gal.d_solv);
        assert_eq!(
            res_src.ranks.iter().map(|r| r.3).collect::<Vec<_>>(),
            res_gal.ranks.iter().map(|r| r.3).collect::<Vec<_>>()
        );

        let mut rng = Rng::new(12345);
        let gl = GlMatrixF2::random(4, &mut rng);
        let v_gl = gl.transform_basis(&v_std);
        let sys_gl = build_descended_m2_s3(
            f,
            e.b,
            &v_gl,
            xr,
            Some(&[gl.transform_coords(x1), gl.transform_coords(x2)]),
        );
        let res_gl = solve_full_column_macaulay(&sys_gl, 4);
        assert_eq!(
            res_src.ranks.iter().map(|r| r.3).collect::<Vec<_>>(),
            res_gl.ranks.iter().map(|r| r.3).collect::<Vec<_>>()
        );
    }
}
