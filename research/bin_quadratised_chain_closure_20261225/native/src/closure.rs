//! Zero-dependency Rust Boolean Macaulay / MutantXL-F4 closure solver over
//! F_2[x_0, ..., x_{N-1}] / <x_i^2 + x_i> with exact bitset Gaussian elimination
//! and counted bit-XOR operations (`ops_xor`).

use crate::anf::{Anf, BuiltSystem, Mono};
use std::collections::HashMap;
use std::time::Instant;

const MAX_DENSE_COLS: usize = 70_000;

#[derive(Clone, Debug)]
pub struct ClosureDegreeReport {
    pub degree: u32,
    pub measured: bool,
    pub xl_refuted: bool,
    pub closure_refuted: bool,
    pub saturated: bool,
    pub macaulay_cols: usize,
    pub active_cols: usize,
    pub rows_processed: usize,
    pub xl_rank: usize,
    pub closure_rank: usize,
    pub mutant_rounds: usize,
    pub ops_xor: u64,
    pub wall_ms: f64,
    pub planted_residuals_zero: bool,
    pub linear_pivots_match_planted: bool,
}

#[derive(Clone, Debug)]
pub struct ClosureScanResult {
    pub d_close: Option<u32>,
    pub xl_d_close: Option<u32>,
    pub censored: bool,
    pub false_refutation: bool,
    pub planted_ok: bool,
    pub peak_rows: usize,
    pub peak_cols: usize,
    pub peak_active_cols: usize,
    pub total_ops_xor: u64,
    pub total_wall_ms: f64,
    pub degrees: Vec<ClosureDegreeReport>,
}

/// Binomial sum C(n, <= d), saturating on overflow.
pub fn monomials_up_to(n: usize, d: u32) -> usize {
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
    monos: Vec<Mono>,
    col_deg: Vec<u8>,
    deg_end: Vec<usize>,
    mono_to_col: HashMap<Mono, u32>,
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

        monos.push(0u128);
        col_deg.push(0u8);
        deg_end.push(monos.len());

        let mut stack: Vec<usize> = Vec::with_capacity(max_deg as usize);
        for d in 1..=max_deg as usize {
            if d <= nvars {
                gen_combos(nvars, d, 0, 0u128, &mut stack, &mut monos, &mut col_deg);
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
                let prod = m | (1u128 << v);
                mul_var_low[base + v] = *mono_to_col
                    .get(&prod)
                    .expect("low-degree monomial * var must fit in degree <= max_deg");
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
    cur: Mono,
    stack: &mut Vec<usize>,
    out_m: &mut Vec<Mono>,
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
        gen_combos(nvars, rem - 1, v + 1, cur | (1u128 << v), stack, out_m, out_d);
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
    active_col_seen: &mut [u64],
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
                for (k, &rw) in row.iter().enumerate() {
                    if rw != 0 {
                        active_col_seen[k] |= rw;
                    }
                }
                pivots[lead] = Some(row.clone());
                return Some(lead);
            }
        }
    }
    None
}

/// Compute leading columns of the plain degree-(degree - 1) Macaulay matrix so MutantXL
/// seeds ONLY true degree falls (avoiding redundant re-expansion of already-multiplied rows).
fn lower_degree_leading_cols(sys: &BuiltSystem, idx: &MonoIndex, degree: u32) -> Vec<bool> {
    let low_cols = idx.low_cols;
    let mut is_lower_lead = vec![false; low_cols];
    if degree <= 1 || low_cols == 0 {
        return is_lower_lead;
    }
    let low_deg = degree - 1;
    let low_words = low_cols.div_ceil(64);
    let mut low_pivots: Vec<Option<Vec<u64>>> = vec![None; low_cols];
    let mut dummy_seen = vec![0u64; low_words];
    let mut dummy_ops = 0u64;
    let mut scratch = vec![0u64; low_words];

    for poly in &sys.polys {
        let pdeg = poly.degree();
        if pdeg > low_deg {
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
            if let Some(lead) =
                reduce_and_insert(&mut scratch, &mut low_pivots, &mut dummy_ops, &mut dummy_seen)
            {
                is_lower_lead[lead] = true;
            }
        }
    }
    is_lower_lead
}

fn eval_row_at_bits(piv: &[u64], monos: &[Mono], bits_mask: u128) -> bool {
    let mut parity = false;
    for (wi, &mut_w) in piv.iter().enumerate() {
        let mut w = mut_w;
        while w != 0 {
            let tz = w.trailing_zeros() as usize;
            let col = wi * 64 + tz;
            let m = monos[col];
            if (m & !bits_mask) == 0 {
                parity = !parity;
            }
            w &= w - 1;
        }
    }
    parity
}

/// Run exact Boolean Macaulay + MutantXL closure at a single degree `degree`.
pub fn run_closure_at_degree(
    sys: &BuiltSystem,
    degree: u32,
    max_mutant_rounds: usize,
) -> ClosureDegreeReport {
    let t0 = Instant::now();
    let total_cols = monomials_up_to(sys.nvars, degree);
    if total_cols > MAX_DENSE_COLS {
        return ClosureDegreeReport {
            degree,
            measured: false,
            xl_refuted: false,
            closure_refuted: false,
            saturated: false,
            macaulay_cols: total_cols,
            active_cols: 0,
            rows_processed: 0,
            xl_rank: 0,
            closure_rank: 0,
            mutant_rounds: 0,
            ops_xor: 0,
            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
            planted_residuals_zero: true,
            linear_pivots_match_planted: true,
        };
    }

    let idx = MonoIndex::build(sys.nvars, degree);
    let lower_leads = lower_degree_leading_cols(sys, &idx, degree);
    let num_cols = idx.monos.len();
    let num_words = num_cols.div_ceil(64);
    let mut pivots: Vec<Option<Vec<u64>>> = vec![None; num_cols];
    let mut active_col_seen = vec![0u64; num_words];
    let mut mutant_buckets: Vec<Vec<usize>> = vec![Vec::new(); degree as usize];
    let mut in_queue = vec![false; idx.low_cols];
    let mut ops_xor = 0u64;
    let mut rows_processed = 0usize;
    let mut rank = 0usize;
    let mut scratch = vec![0u64; num_words];

    // Step 1: Plain Macaulay (XL) rows at degree `degree`.
    let mut xl_refuted = false;
    for poly in &sys.polys {
        let pdeg = poly.degree();
        if pdeg > degree {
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
                    .expect("Macaulay product within degree bound") as usize;
                scratch[col / 64] ^= 1u64 << (col % 64);
            }
            rows_processed += 1;
            if let Some(lead) =
                reduce_and_insert(&mut scratch, &mut pivots, &mut ops_xor, &mut active_col_seen)
            {
                rank += 1;
                if lead == 0 {
                    xl_refuted = true;
                }
                let ld = idx.col_deg[lead] as usize;
                if ld < degree as usize && !lower_leads[lead] && !in_queue[lead] {
                    in_queue[lead] = true;
                    mutant_buckets[ld].push(lead);
                }
            }
            if xl_refuted {
                break;
            }
        }
        if xl_refuted {
            break;
        }
    }
    let xl_rank = rank;

    // Step 2: MutantXL closure loop (strictly bounded).
    let mut closure_refuted = xl_refuted;
    let mut mutant_rounds = 0usize;
    let mut saturated = xl_refuted;
    let mut active_cols_buf: Vec<usize> = Vec::with_capacity(256);
    // Track variables v whose degree-1 linear pivot (col 1 + v) has been fully expanded.
    let mut var_lin_expanded = vec![false; sys.nvars];

    if !closure_refuted {
        for _ in 0..max_mutant_rounds {
            let next_mutant = (0..degree as usize)
                .find_map(|d| mutant_buckets[d].pop());
            let Some(lead) = next_mutant else {
                saturated = true;
                break;
            };
            if lead == 0 {
                closure_refuted = true;
                saturated = true;
                break;
            }
            let lead_deg = idx.col_deg[lead] as usize;
            mutant_rounds += 1;
            // Back-reduce this low-degree mutant against lower pivots (col < lead) so its
            // support is minimal (RREF-sparse) before multiplying by all variables x_v.
            let mut reduced = pivots[lead].clone().expect("mutant pivot exists");
            let mut bwi = reduced.len();
            while bwi > 0 {
                bwi -= 1;
                let mut bw = reduced[bwi];
                if bwi == lead / 64 {
                    bw &= !(1u64 << (lead % 64));
                }
                while bw != 0 {
                    let bit = 63 - bw.leading_zeros() as usize;
                    let col = bwi * 64 + bit;
                    if let Some(lpiv) = &pivots[col] {
                        let plen = lpiv.len();
                        for k in 0..plen {
                            reduced[k] ^= lpiv[k];
                        }
                        ops_xor += (plen as u64) * 64;
                        bw = reduced[bwi];
                        if bwi == lead / 64 {
                            bw &= !(1u64 << (lead % 64));
                        }
                    } else {
                        bw &= !(1u64 << bit);
                    }
                }
            }
            active_cols_buf.clear();
            for (wi, &mut_w) in reduced.iter().enumerate() {
                let mut w = mut_w;
                while w != 0 {
                    let tz = w.trailing_zeros() as usize;
                    active_cols_buf.push(wi * 64 + tz);
                    w &= w - 1;
                }
            }
            pivots[lead] = Some(reduced);
            for (v, &lin_done) in var_lin_expanded.iter().enumerate() {
                if lead_deg >= 2 && lin_done {
                    continue;
                }
                scratch.clear();
                scratch.resize(num_words, 0u64);
                for &c in &active_cols_buf {
                    let prod_col = idx.mul_var_low[c * idx.nvars + v] as usize;
                    scratch[prod_col / 64] ^= 1u64 << (prod_col % 64);
                }
                rows_processed += 1;
                if let Some(new_lead) = reduce_and_insert(
                    &mut scratch,
                    &mut pivots,
                    &mut ops_xor,
                    &mut active_col_seen,
                ) {
                    rank += 1;
                    if new_lead == 0 {
                        closure_refuted = true;
                        saturated = true;
                        break;
                    }
                    let ld = idx.col_deg[new_lead] as usize;
                    if ld < degree as usize && !in_queue[new_lead] {
                        in_queue[new_lead] = true;
                        mutant_buckets[ld].push(new_lead);
                    }
                }
            }
            if lead_deg == 1 && lead >= 1 && lead <= sys.nvars {
                var_lin_expanded[lead - 1] = true;
            }
            if closure_refuted {
                break;
            }
        }
    }

    let active_cols: usize = active_col_seen.iter().map(|w| w.count_ones() as usize).sum();

    let (planted_residuals_zero, linear_pivots_match_planted) = if let Some(bits) = &sys.planted {
        let mut mask = 0u128;
        for (i, &b) in bits.iter().enumerate() {
            if b {
                mask |= 1u128 << i;
            }
        }
        let mut all_zero = true;
        let mut lin_ok = true;
        for (lead, slot) in pivots.iter().enumerate() {
            if let Some(piv) = slot {
                if eval_row_at_bits(piv, &idx.monos, mask) {
                    all_zero = false;
                }
                if idx.col_deg[lead] == 1 {
                    // Pure linear pivot: lead variable + optional lower-index variables + constant.
                    if eval_row_at_bits(piv, &idx.monos, mask) {
                        lin_ok = false;
                    }
                }
            }
        }
        (all_zero, lin_ok)
    } else {
        (true, true)
    };

    ClosureDegreeReport {
        degree,
        measured: true,
        xl_refuted,
        closure_refuted,
        saturated,
        macaulay_cols: num_cols,
        active_cols,
        rows_processed,
        xl_rank,
        closure_rank: rank,
        mutant_rounds,
        ops_xor,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        planted_residuals_zero,
        linear_pivots_match_planted,
    }
}

/// Scan degrees 2..=max_deg for exact MutantXL closure refutation degree `D_close` (UNSAT)
/// or planted soundness & residual verification (SAT).
pub fn scan_closure(
    sys: &BuiltSystem,
    max_deg: u32,
    max_mutant_rounds: usize,
) -> ClosureScanResult {
    let is_sat = sys.planted.is_some();
    // On planted SAT draws, scan up to the highest dense degree <= 3 (quad) or <= 4 (cubic)
    // that fits MAX_DENSE_COLS so soundness is verified through the UNSAT refutation degree.
    let cap_deg = if is_sat {
        let max_gen = sys.polys.iter().map(Anf::degree).max().unwrap_or(2);
        let target = if max_gen >= 3 { 4 } else { 3 };
        target.min(max_deg)
    } else {
        max_deg
    };

    let mut degrees = Vec::new();
    let mut d_close = None;
    let mut xl_d_close = None;
    let mut censored = false;
    let mut false_refutation = false;
    let mut planted_ok = true;
    let mut peak_rows = 0usize;
    let mut peak_cols = 0usize;
    let mut peak_active_cols = 0usize;
    let mut total_ops_xor = 0u64;
    let mut total_wall_ms = 0.0;

    for d in 2..=cap_deg {
        let rep = run_closure_at_degree(sys, d, max_mutant_rounds);
        if !rep.measured {
            if !is_sat && d_close.is_none() {
                censored = true;
            }
            degrees.push(rep);
            break;
        }
        peak_rows = peak_rows.max(rep.rows_processed);
        peak_cols = peak_cols.max(rep.macaulay_cols);
        peak_active_cols = peak_active_cols.max(rep.active_cols);
        total_ops_xor += rep.ops_xor;
        total_wall_ms += rep.wall_ms;
        if rep.xl_refuted && xl_d_close.is_none() {
            xl_d_close = Some(d);
        }
        if rep.closure_refuted && d_close.is_none() {
            d_close = Some(d);
        }
        if is_sat {
            if rep.closure_refuted || rep.xl_refuted {
                false_refutation = true;
            }
            if !rep.planted_residuals_zero || !rep.linear_pivots_match_planted {
                planted_ok = false;
            }
        }
        let stop = !is_sat && rep.closure_refuted;
        degrees.push(rep);
        if stop {
            break;
        }
    }

    if !is_sat && d_close.is_none() {
        censored = true;
    }

    ClosureScanResult {
        d_close,
        xl_d_close,
        censored,
        false_refutation,
        planted_ok,
        peak_rows,
        peak_cols,
        peak_active_cols,
        total_ops_xor,
        total_wall_ms,
        degrees,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::anf::{Arm, build_planted, build_target, decomposable, plant, random_basis};
    use crate::curve::{Curve, Pt};
    use crate::gf2n::{Rng, field};

    #[test]
    fn mutantxl_refutes_contradiction_and_preserves_sat_system() {
        // Contradictory: x0*x1 + 1 = 0 and x0 + x1 = 0 -> x0 = x1 = 1 -> x0 + x1 = 0 holds!
        // Make truly contradictory: x0*x1 + 1 = 0, x0 + x1 + 1 = 0 -> no Boolean solution.
        let unsat_sys = BuiltSystem {
            arm: Arm::Arm1ChainedS3Cubic,
            n: 2,
            m: 1,
            l: 2,
            basis: vec![1, 2],
            xr: 1,
            nvars: 2,
            polys: vec![Anf(vec![0, 3]), Anf(vec![0, 1, 2])],
            planted: None,
        };
        let r = scan_closure(&unsat_sys, 3, 1000);
        assert_eq!(r.d_close, Some(2));
        assert!(!r.censored);

        // Satisfiable: x0*x1 + 1 = 0, x0 + x1 = 0 -> unique solution (1, 1)
        let sat_sys = BuiltSystem {
            arm: Arm::Arm1ChainedS3Cubic,
            n: 2,
            m: 1,
            l: 2,
            basis: vec![1, 2],
            xr: 1,
            nvars: 2,
            polys: vec![Anf(vec![0, 3]), Anf(vec![1, 2])],
            planted: Some(vec![true, true]),
        };
        let rs = scan_closure(&sat_sys, 3, 1000);
        assert!(!rs.false_refutation);
        assert!(rs.planted_ok);
    }

    #[test]
    fn closure_refutes_small_unsat_and_passes_planted_sat() {
        let f = field(9);
        let c = Curve { f, a: 0, b: 1 };
        let mut rng = Rng(999);
        let p = plant(&c, 2, 3, &mut rng);
        for arm in Arm::ALL {
            let b = build_planted(&c, arm, &p);
            let rs = scan_closure(&b, 4, 20_000);
            assert!(!rs.false_refutation, "false refutation on {}", arm.name());
            assert!(rs.planted_ok, "planted residual fail on {}", arm.name());
        }
        let basis = random_basis(&f, 2, &mut rng);
        let mut target_xr = None;
        for _ in 0..256 {
            let r = c.random_point(&mut rng);
            if !decomposable(&c, &basis, 3, r) {
                if let Pt::A(x, _) = r {
                    target_xr = Some(x);
                    break;
                }
            }
        }
        let xr = target_xr.expect("found unsat target");
        for arm in Arm::ALL {
            let b = build_target(&c, arm, &basis, 3, xr);
            let ru = scan_closure(&b, 4, 20_000);
            assert!(ru.d_close.is_some(), "expected refutation on {}", arm.name());
        }
    }
}
