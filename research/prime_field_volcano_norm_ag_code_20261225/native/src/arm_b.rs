#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

use crate::arm_a::pollard_rho_solve;
use crate::ec::{construct_generic_prime_curve, Curve, Point};
use crate::fp::{matrix_rank_fp, mod_add, mod_mul, right_nullspace_fp, solve_linear_fp};
use crate::stats::{
    domain_seed, mean_bootstrap_ci, mean_f64, median_f64, ols_log2_with_bootstrap, OlsFit,
    SplitMix64,
};

/// Riemann-Roch basis L(m O) = {f_0, ..., f_{m-1}} on E: y^2 = x^3 + a*x + b.
/// Pole orders: f_0 = 1 (0), f_1 = x (2), f_2 = y (3), f_3 = x^2 (4), f_4 = x*y (5), ...
/// In general for index idx >= 1: pole order = idx + 1;
/// if (idx + 1) is even: x^{(idx+1)/2}; else: x^{(idx-2)/2} * y.
#[derive(Clone, Debug)]
pub struct RiemannRochSpace {
    pub curve: Curve,
    pub m: usize,
    /// Exact multiplication table: mul_table[a][b] = Vec<(k, coeff)> for f_a * f_b = sum coeff * f_k in L(m O),
    /// populated for all (a, b) with pole(a) + pole(b) <= m.
    pub mul_table: Vec<Vec<Vec<(usize, u64)>>>,
}

impl RiemannRochSpace {
    pub fn pole_order(idx: usize) -> usize {
        if idx == 0 { 0 } else { idx + 1 }
    }

    pub fn idx_of_x_pow(e: usize) -> usize {
        if e == 0 { 0 } else { 2 * e - 1 }
    }

    pub fn idx_of_xy(e: usize) -> usize {
        2 * e + 2
    }

    pub fn new(curve: Curve, m: usize) -> Self {
        assert!(m >= 2);
        let mut mul_table = vec![vec![Vec::new(); m]; m];
        for (a, row) in mul_table.iter_mut().enumerate().take(m) {
            let pa = Self::pole_order(a);
            for (b, cell) in row.iter_mut().enumerate().take(m) {
                let pb = Self::pole_order(b);
                if pa + pb > m {
                    continue;
                }
                let terms = Self::expand_product(curve, a, b);
                for &(k, _) in &terms {
                    assert!(k < m, "product pole order exceeded m");
                }
                *cell = terms;
            }
        }
        Self {
            curve,
            m,
            mul_table,
        }
    }

    fn expand_product(curve: Curve, i: usize, j: usize) -> Vec<(usize, u64)> {
        let p = curve.p;
        let to_mon = |idx: usize| -> (usize, bool) {
            if idx == 0 {
                (0, false)
            } else if (idx + 1).is_multiple_of(2) {
                (idx.div_ceil(2), false)
            } else {
                ((idx - 2) / 2, true)
            }
        };
        let (ea, ya) = to_mon(i);
        let (eb, yb) = to_mon(j);
        let e = ea + eb;
        match (ya, yb) {
            (false, false) => vec![(Self::idx_of_x_pow(e), 1)],
            (true, false) | (false, true) => vec![(Self::idx_of_xy(e), 1)],
            (true, true) => {
                // x^e * y^2 = x^{e+3} + a * x^{e+1} + b * x^e
                let mut out = vec![(Self::idx_of_x_pow(e + 3), 1)];
                if !curve.a.is_multiple_of(p) {
                    out.push((Self::idx_of_x_pow(e + 1), curve.a % p));
                }
                if !curve.b.is_multiple_of(p) {
                    out.push((Self::idx_of_x_pow(e), curve.b % p));
                }
                out
            }
        }
    }

    pub fn eval_basis(&self, pt: Point) -> Vec<u64> {
        let Point::Aff(x, y) = pt else {
            panic!("cannot evaluate affine basis at point at infinity");
        };
        let p = self.curve.p;
        let mut out = vec![0u64; self.m];
        out[0] = 1;
        let max_e = self.m / 2 + 1;
        let mut xpow = vec![1u64; max_e + 1];
        for e in 1..=max_e {
            xpow[e] = mod_mul(xpow[e - 1], x, p);
        }
        for (idx, slot) in out.iter_mut().enumerate().skip(1) {
            if (idx + 1).is_multiple_of(2) {
                *slot = xpow[idx.div_ceil(2)];
            } else {
                *slot = mod_mul(xpow[(idx - 2) / 2], y, p);
            }
        }
        out
    }

    pub fn eval_func(&self, coeffs: &[u64], pt: Point) -> u64 {
        let p = self.curve.p;
        let vals = self.eval_basis(pt);
        let mut acc = 0u64;
        for (c, v) in coeffs.iter().zip(vals.iter()) {
            acc = mod_add(acc, mod_mul(*c, *v, p), p);
        }
        acc
    }

    /// Build m x n evaluation matrix H_{j, i} = f_j(P_i) for C_L(D, m O) / C_Omega(D, m O).
    pub fn eval_matrix(&self, points: &[Point]) -> Vec<Vec<u64>> {
        let n = points.len();
        let mut h = vec![vec![0u64; n]; self.m];
        for (i, &pt) in points.iter().enumerate() {
            let vals = self.eval_basis(pt);
            for j in 0..self.m {
                h[j][i] = vals[j];
            }
        }
        h
    }
}

pub type AgDecoded = Option<(Vec<usize>, Vec<u64>)>;

/// Exact Elliptic AG Syndrome / Error-Locator Decoder for C_Omega(D, m O) up to radius t = floor((m-2)/2).
/// Returns (recovered_indices, recovered_errors, field_ops) if decoded uniquely on D.
pub fn ag_syndrome_decode(
    rr: &RiemannRochSpace,
    support: &[Point],
    syndrome: &[u64],
    t_max: usize,
) -> (AgDecoded, u64) {
    let p = rr.curve.p;
    let m = rr.m;
    let r = t_max + 1; // dim L((t+1) O) = t + 1 (genus 1)
    if r >= m {
        return (None, 0);
    }
    // Allowable multiplier basis f_b with pole(f_a) + pole(f_b) <= m for ALL a < r.
    // Max pole among a < r is pole(r - 1) = r (for r >= 2), so we need pole(b) <= m - r.
    let max_a_pole = RiemannRochSpace::pole_order(r - 1);
    let b_indices: Vec<usize> = (0..m)
        .filter(|&b| RiemannRochSpace::pole_order(b) + max_a_pole <= m)
        .collect();
    if b_indices.is_empty() {
        return (None, 0);
    }

    // Build syndrome matrix S_{row, a} = sum_k M_{a, b, k} * s_k
    let mut s_mat = vec![vec![0u64; r]; b_indices.len()];
    let mut ops = 0u64;
    for (row_idx, &b) in b_indices.iter().enumerate() {
        for (a, slot) in s_mat[row_idx].iter_mut().enumerate().take(r) {
            let mut acc = 0u64;
            for &(k, coeff) in &rr.mul_table[a][b] {
                acc = mod_add(acc, mod_mul(coeff, syndrome[k], p), p);
                ops += 2;
            }
            *slot = acc;
        }
    }

    let (nullspace, ns_ops) = right_nullspace_fp(s_mat, p);
    ops += ns_ops;
    if nullspace.is_empty() {
        return (None, ops);
    }

    // Evaluate all locator basis functions on support D: error positions are common zeros of every
    // locator in the minimal-degree nullspace (for unique decoding, intersect zeros of nullspace basis).
    let mut candidate_indices = Vec::new();
    for (i, &pt) in support.iter().enumerate() {
        let mut vanishes = true;
        for loc in &nullspace {
            ops += r as u64;
            if rr.eval_func(loc, pt) != 0 {
                vanishes = false;
                break;
            }
        }
        if vanishes {
            candidate_indices.push(i);
        }
    }

    if candidate_indices.is_empty() || candidate_indices.len() > t_max {
        return (None, ops);
    }

    // Solve H_{S} * e_S = syndrome over F_p
    let k_len = candidate_indices.len();
    let mut h_sub = vec![vec![0u64; k_len]; m];
    for (col, &idx) in candidate_indices.iter().enumerate() {
        let vals = rr.eval_basis(support[idx]);
        for j in 0..m {
            h_sub[j][col] = vals[j];
        }
    }
    let (sol_opt, solve_ops) = solve_linear_fp(&h_sub, syndrome, p);
    ops += solve_ops;
    let Some(e_vals) = sol_opt else {
        return (None, ops);
    };

    // Strip any zero entries and verify exact syndrome match
    let mut final_idx = Vec::new();
    let mut final_err = Vec::new();
    for (&idx, &ev) in candidate_indices.iter().zip(e_vals.iter()) {
        if ev != 0 {
            final_idx.push(idx);
            final_err.push(ev);
        }
    }
    if final_idx.is_empty() || final_idx.len() > t_max {
        return (None, ops);
    }
    // Verify H * e == syndrome
    for (j, &sy) in syndrome.iter().enumerate() {
        let mut acc = 0u64;
        for (&idx, &ev) in final_idx.iter().zip(final_err.iter()) {
            let vals = rr.eval_basis(support[idx]);
            acc = mod_add(acc, mod_mul(ev, vals[j], p), p);
        }
        if acc != sy {
            return (None, ops);
        }
    }
    (Some((final_idx, final_err)), ops)
}

#[derive(Clone, Debug)]
pub struct ArmBSyndromeCell {
    pub bits: u32,
    pub m: usize,
    pub t_decode: usize,
    pub n_support: usize,
    pub p: u64,
    pub order_n: u64,
    // B2 Positive control: planted weight-t syndromes
    pub planted_recovered: usize,
    pub planted_total: usize,
    pub planted_mean_field_ops: f64,
    // B2 Real ECDLP target syndromes s(Q) & s(-Q)
    pub target_decoded_q: usize,
    pub target_decoded_neg_q: usize,
    pub target_total: usize,
    // Sub-distance t = m - 2 survival rate
    pub sub_dist_t: usize,
    pub sub_dist_survivors: usize,
    pub sub_dist_trials: usize,
    // Threshold t = m - 1 Abel-Jacobi equivalence & locator equation count
    pub thresh_t: usize,
    pub thresh_locator_eqs: usize,
    pub thresh_relation_rank_drop: usize,
    pub thresh_relation_total: usize,
    pub thresh_nonrel_rank_drop: usize,
    pub thresh_nonrel_total: usize,
    // Over-threshold t = m non-homomorphism collapse
    pub over_t: usize,
    pub over_linear_solvable: usize,
    pub over_group_law_hits: usize,
    pub over_trials: usize,
}

#[derive(Clone, Debug)]
pub struct ArmBE2eCell {
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub factor_base_n: usize,
    // Matched cycle-free Pollard rho
    pub rho_ops30: f64,
    pub rho_median: f64,
    pub rho_ci: (f64, f64),
    pub rho_wall_ms: f64,
    pub rho_verified: usize,
    // AG m=3 (t=2) collinearity / birthday pair search + exact 3x3 RR rank verification
    pub ag_m3_ops30: f64,
    pub ag_m3_field_ops30: f64,
    pub ag_m3_wall_ms: f64,
    pub ag_m3_verified: usize,
    pub ag_m3_over_rho_ops: f64,
    pub ag_m3_over_rho_wall: f64,
    // AG m=4 (t=3) rank-check subset search (bounded cap)
    pub ag_m4_ops30: f64,
    pub ag_m4_wall_ms: f64,
    pub ag_m4_found: usize,
    pub ag_m4_censored: usize,
    pub ag_m4_over_rho_ops: f64,
    pub targets_total: usize,
}

#[derive(Clone, Debug)]
pub struct ArmBSummary {
    pub syndrome_cells: Vec<ArmBSyndromeCell>,
    pub e2e_cells: Vec<ArmBE2eCell>,
    pub planted_recovery_rate: f64,
    pub real_target_recovery_rate: f64,
    pub sub_dist_survival_rate: f64,
    pub thresh_relation_match_rate: f64,
    pub thresh_nonrel_false_positive_rate: f64,
    pub over_linear_solve_rate: f64,
    pub over_group_hit_rate: f64,
    pub slope_rho_ops: OlsFit,
    pub slope_ag_m3_ops: OlsFit,
    pub slope_ag_m4_ops: OlsFit,
}

pub fn run_arm_b(
    master_seed: u64,
    targets_per_cell: usize,
    subset_probe_samples: usize,
    boot_resamples: usize,
    boot_seed: u64,
) -> ArmBSummary {
    let bit_sizes = [12u32, 14, 16, 18, 20];
    let pole_orders = [4usize, 6, 8, 12];

    let mut syndrome_cells = Vec::new();
    let mut e2e_cells = Vec::new();

    for &bits in &bit_sizes {
        let cseed = domain_seed(master_seed, 30, bits as u64, 0, 4000037);
        let spec = construct_generic_prime_curve(bits, 0, cseed);
        let curve = spec.curve;
        let gen = spec.gen;
        let n_ord = curve.order;

        for &m in &pole_orders {
            let rr = RiemannRochSpace::new(curve, m);
            let t_decode = (m - 2) / 2;
            let n_support = (4 * m).max(24);

            // Distinct affine factor-base points D = P_1 + ... + P_n with known discrete logs
            let mut fb_rng = SplitMix64::new(domain_seed(master_seed, 31, bits as u64, m as u64, 5000011));
            let mut support = Vec::with_capacity(n_support);
            let mut support_logs = Vec::with_capacity(n_support);
            let mut seen_pts: HashSet<Point> = HashSet::new();
            while support.len() < n_support {
                let sc = 1 + fb_rng.gen_range(n_ord - 1);
                let pt = curve.mul(gen, sc);
                if pt != Point::Inf && seen_pts.insert(pt) {
                    support.push(pt);
                    support_logs.push(sc);
                }
            }
            let h_mat = rr.eval_matrix(&support);

            // 1. Positive control: 30 planted weight-t AG syndromes s = H * e
            let mut pl_rng = SplitMix64::new(domain_seed(master_seed, 32, bits as u64, m as u64, 6000011));
            let mut planted_recovered = 0usize;
            let mut planted_ops = Vec::with_capacity(targets_per_cell);
            for _ in 0..targets_per_cell {
                let mut idxs = Vec::with_capacity(t_decode);
                let mut used = HashSet::new();
                while idxs.len() < t_decode {
                    let i = pl_rng.gen_range(n_support as u64) as usize;
                    if used.insert(i) {
                        idxs.push(i);
                    }
                }
                idxs.sort_unstable();
                let mut errs = Vec::with_capacity(t_decode);
                for _ in 0..t_decode {
                    errs.push(1 + pl_rng.gen_range(curve.p - 1));
                }
                let mut syn = vec![0u64; m];
                for j in 0..m {
                    let mut acc = 0u64;
                    for (&i, &e) in idxs.iter().zip(errs.iter()) {
                        acc = mod_add(acc, mod_mul(h_mat[j][i], e, curve.p), curve.p);
                    }
                    syn[j] = acc;
                }
                let (res, fops) = ag_syndrome_decode(&rr, &support, &syn, t_decode);
                planted_ops.push(fops as f64);
                if let Some((rec_idx, rec_err)) = res {
                    if rec_idx == idxs && rec_err == errs {
                        planted_recovered += 1;
                    }
                }
            }

            // 2. Cryptographic targets Q = [k] G not in D
            let mut tg_rng = SplitMix64::new(domain_seed(master_seed, 33, bits as u64, m as u64, 7000003));
            let mut target_decoded_q = 0usize;
            let mut target_decoded_neg_q = 0usize;
            let mut targets_q = Vec::with_capacity(targets_per_cell);
            while targets_q.len() < targets_per_cell {
                let k = 1 + tg_rng.gen_range(n_ord - 1);
                let q_pt = curve.mul(gen, k);
                if q_pt != Point::Inf && !seen_pts.contains(&q_pt) && !seen_pts.contains(&curve.neg(q_pt)) {
                    targets_q.push((k, q_pt));
                }
            }
            for &(_, q_pt) in &targets_q {
                let sq = rr.eval_basis(q_pt);
                let sneg = rr.eval_basis(curve.neg(q_pt));
                if ag_syndrome_decode(&rr, &support, &sq, t_decode).0.is_some() {
                    target_decoded_q += 1;
                }
                if ag_syndrome_decode(&rr, &support, &sneg, t_decode).0.is_some() {
                    target_decoded_neg_q += 1;
                }
            }

            // 3. Sub-distance t = m - 2 survival probe: test if s(-Q) in colspace(H_S)
            let sub_dist_t = m - 2;
            let mut sub_dist_survivors = 0usize;
            for trial in 0..subset_probe_samples {
                let (_, q_pt) = targets_q[trial % targets_q.len()];
                let sneg = rr.eval_basis(curve.neg(q_pt));
                let mut idxs = Vec::with_capacity(sub_dist_t);
                let mut used = HashSet::new();
                while idxs.len() < sub_dist_t {
                    let i = tg_rng.gen_range(n_support as u64) as usize;
                    if used.insert(i) {
                        idxs.push(i);
                    }
                }
                let mut h_sub = vec![vec![0u64; sub_dist_t]; m];
                for (col, &i) in idxs.iter().enumerate() {
                    for j in 0..m {
                        h_sub[j][col] = h_mat[j][i];
                    }
                }
                if solve_linear_fp(&h_sub, &sneg, curve.p).0.is_some() {
                    sub_dist_survivors += 1;
                }
            }

            // 4. Threshold t = m - 1: Abel-Jacobi equivalence (planted relations vs non-relations)
            let thresh_t = m - 1;
            let thresh_locator_eqs = (0..m)
                .filter(|&b| {
                    RiemannRochSpace::pole_order(b) + RiemannRochSpace::pole_order(thresh_t) <= m
                })
                .count();
            let mut thresh_relation_rank_drop = 0usize;
            let mut thresh_relation_total = 0usize;
            for _ in 0..targets_per_cell {
                let mut idxs = Vec::with_capacity(thresh_t);
                let mut used = HashSet::new();
                while idxs.len() < thresh_t {
                    let i = tg_rng.gen_range(n_support as u64) as usize;
                    if used.insert(i) {
                        idxs.push(i);
                    }
                }
                let mut sum_pt = Point::Inf;
                for &i in &idxs {
                    sum_pt = curve.add(sum_pt, support[i]);
                }
                let neg_q = curve.neg(sum_pt);
                if sum_pt == Point::Inf || idxs.iter().any(|&i| support[i] == neg_q) {
                    continue;
                }
                thresh_relation_total += 1;
                let mut cols = vec![vec![0u64; m]; m];
                for (c, &i) in idxs.iter().enumerate() {
                    for j in 0..m {
                        cols[j][c] = h_mat[j][i];
                    }
                }
                let neg_q_vals = rr.eval_basis(neg_q);
                for j in 0..m {
                    cols[j][thresh_t] = neg_q_vals[j];
                }
                let (rk, _) = matrix_rank_fp(cols, curve.p);
                if rk < m {
                    thresh_relation_rank_drop += 1;
                }
            }

            let mut thresh_nonrel_rank_drop = 0usize;
            let mut thresh_nonrel_total = 0usize;
            for trial in 0..targets_per_cell {
                let (_, q_pt) = targets_q[trial % targets_q.len()];
                let mut idxs = Vec::with_capacity(thresh_t);
                let mut used = HashSet::new();
                while idxs.len() < thresh_t {
                    let i = tg_rng.gen_range(n_support as u64) as usize;
                    if used.insert(i) {
                        idxs.push(i);
                    }
                }
                let mut sum_pt = Point::Inf;
                for &i in &idxs {
                    sum_pt = curve.add(sum_pt, support[i]);
                }
                if sum_pt == q_pt {
                    continue;
                }
                thresh_nonrel_total += 1;
                let neg_q = curve.neg(q_pt);
                let mut cols = vec![vec![0u64; m]; m];
                for (c, &i) in idxs.iter().enumerate() {
                    for j in 0..m {
                        cols[j][c] = h_mat[j][i];
                    }
                }
                let neg_q_vals = rr.eval_basis(neg_q);
                for j in 0..m {
                    cols[j][thresh_t] = neg_q_vals[j];
                }
                let (rk, _) = matrix_rank_fp(cols, curve.p);
                if rk < m {
                    thresh_nonrel_rank_drop += 1;
                }
            }

            // 5. Over-threshold t = m: H_S * e_S = s(-Q) solvability vs group-law hit rate
            let over_t = m;
            let mut over_linear_solvable = 0usize;
            let mut over_group_law_hits = 0usize;
            for trial in 0..subset_probe_samples {
                let (_, q_pt) = targets_q[trial % targets_q.len()];
                let neg_q = curve.neg(q_pt);
                let sneg = rr.eval_basis(neg_q);
                let mut idxs = Vec::with_capacity(over_t);
                let mut used = HashSet::new();
                while idxs.len() < over_t {
                    let i = tg_rng.gen_range(n_support as u64) as usize;
                    if used.insert(i) {
                        idxs.push(i);
                    }
                }
                let mut h_sub = vec![vec![0u64; over_t]; m];
                for (col, &i) in idxs.iter().enumerate() {
                    for j in 0..m {
                        h_sub[j][col] = h_mat[j][i];
                    }
                }
                if let (Some(e_sol), _) = solve_linear_fp(&h_sub, &sneg, curve.p) {
                    over_linear_solvable += 1;
                    let mut grp_sum = Point::Inf;
                    for (&i, &ev) in idxs.iter().zip(e_sol.iter()) {
                        grp_sum = curve.add(grp_sum, curve.mul(support[i], ev % n_ord));
                    }
                    if grp_sum == q_pt || grp_sum == neg_q {
                        over_group_law_hits += 1;
                    }
                }
            }

            syndrome_cells.push(ArmBSyndromeCell {
                bits,
                m,
                t_decode,
                n_support,
                p: curve.p,
                order_n: n_ord,
                planted_recovered,
                planted_total: targets_per_cell,
                planted_mean_field_ops: mean_f64(&planted_ops),
                target_decoded_q,
                target_decoded_neg_q,
                target_total: targets_per_cell,
                sub_dist_t,
                sub_dist_survivors,
                sub_dist_trials: subset_probe_samples,
                thresh_t,
                thresh_locator_eqs,
                thresh_relation_rank_drop,
                thresh_relation_total,
                thresh_nonrel_rank_drop,
                thresh_nonrel_total,
                over_t,
                over_linear_solvable,
                over_group_law_hits,
                over_trials: subset_probe_samples,
            });
        }

        // End-to-end AG relation discovery vs matched cycle-free Pollard rho for b in {14, 16, 18, 20}
        if bits >= 14 {
            let e2e = run_arm_b_e2e_cell(
                bits,
                curve,
                gen,
                master_seed,
                targets_per_cell,
                boot_resamples,
                boot_seed,
            );
            e2e_cells.push(e2e);
        }
    }

    let planted_rec_sum: usize = syndrome_cells.iter().map(|c| c.planted_recovered).sum();
    let planted_tot_sum: usize = syndrome_cells.iter().map(|c| c.planted_total).sum();
    let real_dec_sum: usize = syndrome_cells
        .iter()
        .map(|c| c.target_decoded_q + c.target_decoded_neg_q)
        .sum();
    let real_tot_sum: usize = syndrome_cells.iter().map(|c| 2 * c.target_total).sum();
    let sub_surv_sum: usize = syndrome_cells.iter().map(|c| c.sub_dist_survivors).sum();
    let sub_tot_sum: usize = syndrome_cells.iter().map(|c| c.sub_dist_trials).sum();
    let thr_rel_hits: usize = syndrome_cells.iter().map(|c| c.thresh_relation_rank_drop).sum();
    let thr_rel_tot: usize = syndrome_cells.iter().map(|c| c.thresh_relation_total).sum();
    let thr_non_hits: usize = syndrome_cells.iter().map(|c| c.thresh_nonrel_rank_drop).sum();
    let thr_non_tot: usize = syndrome_cells.iter().map(|c| c.thresh_nonrel_total).sum();
    let over_sol_sum: usize = syndrome_cells.iter().map(|c| c.over_linear_solvable).sum();
    let over_grp_sum: usize = syndrome_cells.iter().map(|c| c.over_group_law_hits).sum();
    let over_tot_sum: usize = syndrome_cells.iter().map(|c| c.over_trials).sum();

    let e2e_ns: Vec<f64> = e2e_cells.iter().map(|c| c.order_n as f64).collect();
    let e2e_rho: Vec<f64> = e2e_cells.iter().map(|c| c.rho_ops30).collect();
    let e2e_m3: Vec<f64> = e2e_cells.iter().map(|c| c.ag_m3_ops30).collect();
    let e2e_m4: Vec<f64> = e2e_cells.iter().map(|c| c.ag_m4_ops30).collect();

    ArmBSummary {
        syndrome_cells,
        e2e_cells,
        planted_recovery_rate: (planted_rec_sum as f64) / (planted_tot_sum.max(1) as f64),
        real_target_recovery_rate: (real_dec_sum as f64) / (real_tot_sum.max(1) as f64),
        sub_dist_survival_rate: (sub_surv_sum as f64) / (sub_tot_sum.max(1) as f64),
        thresh_relation_match_rate: (thr_rel_hits as f64) / (thr_rel_tot.max(1) as f64),
        thresh_nonrel_false_positive_rate: (thr_non_hits as f64) / (thr_non_tot.max(1) as f64),
        over_linear_solve_rate: (over_sol_sum as f64) / (over_tot_sum.max(1) as f64),
        over_group_hit_rate: (over_grp_sum as f64) / (over_tot_sum.max(1) as f64),
        slope_rho_ops: ols_log2_with_bootstrap(&e2e_ns, &e2e_rho, boot_resamples, boot_seed ^ 101),
        slope_ag_m3_ops: ols_log2_with_bootstrap(&e2e_ns, &e2e_m3, boot_resamples, boot_seed ^ 102),
        slope_ag_m4_ops: ols_log2_with_bootstrap(&e2e_ns, &e2e_m4, boot_resamples, boot_seed ^ 103),
    }
}

fn run_arm_b_e2e_cell(
    bits: u32,
    curve: Curve,
    gen: Point,
    master_seed: u64,
    targets_per_cell: usize,
    boot_resamples: usize,
    boot_seed: u64,
) -> ArmBE2eCell {
    let n_ord = curve.order;
    let mut trng = SplitMix64::new(domain_seed(master_seed, 40, bits as u64, 0, 7000003));
    let mut targets = Vec::with_capacity(targets_per_cell);
    for _ in 0..targets_per_cell {
        let k = 1 + trng.gen_range(n_ord - 1);
        targets.push((k, curve.mul(gen, k)));
    }

    // 1. Matched cycle-free Pollard rho (standard negation-free baseline)
    let t_rho = Instant::now();
    let mut rho_ops = Vec::with_capacity(targets_per_cell);
    let mut rho_verified = 0usize;
    for (ti, &(k, q_pt)) in targets.iter().enumerate() {
        let rseed = domain_seed(master_seed, 41, bits as u64, ti as u64, 8000009);
        if let Some((k_hat, ops)) =
            pollard_rho_solve(&curve, gen, q_pt, crate::arm_a::OrbitModePublic::None.into_mode(), rseed)
        {
            if k_hat == k {
                rho_verified += 1;
            }
            rho_ops.push(ops as f64);
        }
    }
    let rho_wall_ms = t_rho.elapsed().as_secs_f64() * 1000.0;
    let rho_ops30 = mean_f64(&rho_ops);
    let rho_ci = mean_bootstrap_ci(&rho_ops, boot_resamples, boot_seed ^ 0x4200 ^ (bits as u64));

    // 2. AG m=3 (t=2) collinearity / birthday pair search with exact 3x3 RR rank verification
    // Factor base D of size n_fb = ceil(sqrt(N)) with known logs, plus birthday scan Q - P_i in D.
    let n_fb = ((n_ord as f64).sqrt().ceil() as usize).max(32);
    let rr3 = RiemannRochSpace::new(curve, 3);
    let t_m3 = Instant::now();
    let mut fb_map: HashMap<Point, u64> = HashMap::with_capacity(n_fb * 2);
    let mut fb_pts: Vec<(Point, u64)> = Vec::with_capacity(n_fb);
    let mut cur = gen;
    for i in 1..=(n_fb as u64) {
        fb_map.insert(cur, i);
        fb_pts.push((cur, i));
        cur = curve.add(cur, gen);
    }
    let step_pt = curve.mul(gen, n_fb as u64);
    let mut m3_ops_list = Vec::with_capacity(targets_per_cell);
    let mut m3_fops_list = Vec::with_capacity(targets_per_cell);
    let mut ag_m3_verified = 0usize;
    let max_shifts = ((n_ord / (n_fb as u64)) + 4).min(16_384);

    for &(k, q_pt) in &targets {
        // Scan Q + s * [n_fb]G = P_i + P_j (using shift + table lookup, verifying collinearity via 3x3 RR rank!)
        let mut ops = 0u64;
        let mut fops = 0u64;
        let mut cur_q = q_pt;
        let mut found = None;
        for s in 0..max_shifts {
            // Check P_1 + P_j = cur_q (so P_j = cur_q - P_1)
            let p1 = fb_pts[0].0;
            let p1_log = fb_pts[0].1;
            let rem = curve.add(cur_q, curve.neg(p1));
            ops += 1;
            if let Some(&p2_log) = fb_map.get(&rem) {
                let p2 = rem;
                // Verify exact 3x3 Riemann-Roch rank < 3 on {p1, p2, -cur_q}
                let v1 = rr3.eval_basis(p1);
                let v2 = rr3.eval_basis(p2);
                let v3 = rr3.eval_basis(curve.neg(cur_q));
                let mat = vec![
                    vec![v1[0], v2[0], v3[0]],
                    vec![v1[1], v2[1], v3[1]],
                    vec![v1[2], v2[2], v3[2]],
                ];
                let (rk, rk_ops) = matrix_rank_fp(mat, curve.p);
                fops += rk_ops;
                if rk < 3 {
                    let shift = mod_mul(s, n_fb as u64, n_ord);
                    let k_hat = (p1_log + p2_log + n_ord - shift) % n_ord;
                    if curve.mul(gen, k_hat) == q_pt {
                        found = Some(k_hat);
                        break;
                    }
                }
            }
            cur_q = curve.add(cur_q, step_pt);
            ops += 1;
        }
        if found == Some(k) {
            ag_m3_verified += 1;
        }
        // Charge amortized table build + online search ops
        m3_ops_list.push((ops as f64) + (n_fb as f64) / (targets_per_cell as f64));
        m3_fops_list.push(fops as f64);
    }
    let ag_m3_wall_ms = t_m3.elapsed().as_secs_f64() * 1000.0;
    let ag_m3_ops30 = mean_f64(&m3_ops_list);

    // 3. AG m=4 (t=3) rank-check subset search (direct 4x4 RR rank test on triples P_i + P_j + P_l = Q)
    // Strict bounded cap per target so total runtime stays fast and censoring is recorded honestly.
    let rr4 = RiemannRochSpace::new(curve, 4);
    let m4_cap = 2000usize;
    let t_m4 = Instant::now();
    let mut m4_ops_list = Vec::with_capacity(targets_per_cell);
    let mut ag_m4_found = 0usize;
    let mut ag_m4_censored = 0usize;
    let mut m4_rng = SplitMix64::new(domain_seed(master_seed, 42, bits as u64, 4, 8000009));

    // Precompute basis evaluations for first 64 factor-base points
    let fb_small_len = fb_pts.len().min(64);
    let fb_rr4: Vec<Vec<u64>> = fb_pts[..fb_small_len]
        .iter()
        .map(|&(pt, _)| rr4.eval_basis(pt))
        .collect();

    for &(_, q_pt) in &targets {
        let vq = rr4.eval_basis(curve.neg(q_pt));
        let mut total_checks = 0u64;
        let mut hit = false;
        for _ in 0..m4_cap {
            let i1 = m4_rng.gen_range(fb_small_len as u64) as usize;
            let mut i2 = m4_rng.gen_range(fb_small_len as u64) as usize;
            if i2 == i1 {
                i2 = (i2 + 1) % fb_small_len;
            }
            let mut i3 = m4_rng.gen_range(fb_small_len as u64) as usize;
            while i3 == i1 || i3 == i2 {
                i3 = (i3 + 1) % fb_small_len;
            }
            let mut mat = vec![vec![0u64; 4]; 4];
            for j in 0..4 {
                mat[j][0] = fb_rr4[i1][j];
                mat[j][1] = fb_rr4[i2][j];
                mat[j][2] = fb_rr4[i3][j];
                mat[j][3] = vq[j];
            }
            let (rk, rk_ops) = matrix_rank_fp(mat, curve.p);
            total_checks += rk_ops;
            if rk < 4 {
                hit = true;
                break;
            }
        }
        if hit {
            ag_m4_found += 1;
            m4_ops_list.push(total_checks as f64);
        } else {
            ag_m4_censored += 1;
            // Lower bound on expected ops for unguided 4x4 rank search: ~ N * mean_ops_per_check
            let mean_per_check = (total_checks as f64) / (m4_cap as f64);
            m4_ops_list.push((n_ord as f64) * mean_per_check);
        }
    }
    let ag_m4_wall_ms = t_m4.elapsed().as_secs_f64() * 1000.0;
    let ag_m4_ops30 = mean_f64(&m4_ops_list);

    ArmBE2eCell {
        bits,
        p: curve.p,
        order_n: n_ord,
        factor_base_n: n_fb,
        rho_ops30,
        rho_median: median_f64(&rho_ops),
        rho_ci,
        rho_wall_ms,
        rho_verified,
        ag_m3_ops30,
        ag_m3_field_ops30: mean_f64(&m3_fops_list),
        ag_m3_wall_ms,
        ag_m3_verified,
        ag_m3_over_rho_ops: ag_m3_ops30 / rho_ops30.max(1e-9),
        ag_m3_over_rho_wall: ag_m3_wall_ms / rho_wall_ms.max(1e-9),
        ag_m4_ops30,
        ag_m4_wall_ms,
        ag_m4_found,
        ag_m4_censored,
        ag_m4_over_rho_ops: ag_m4_ops30 / rho_ops30.max(1e-9),
        targets_total: targets_per_cell,
    }
}
