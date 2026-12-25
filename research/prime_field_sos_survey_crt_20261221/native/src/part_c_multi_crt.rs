//! Part C (`G33-011` / `LEAD-TRF-crt-semaev-joint`):
//! Charged Multi-Curve Shared-Scalar CRT / Joint-Lattice Semaev vs Sequential CRT BSGS
//! vs Single-Curve BSGS/Rho across `J in {2, 3}` pairwise-coprime prime-order curves
//! (`9..12` bits, Regimes C1 `W <= r_1` and C2 `W = 32 * r_1 > r_1`).

use std::collections::HashMap;

use crate::ec_semaev::{
    find_prime_order_curve, mod_add, mod_inv, mod_mul, mod_norm, mod_sub, semaev_f3_mod, CurveFp,
    PointFp, SplitMix64,
};

#[derive(Clone, Debug)]
pub struct SingleCurveModel {
    pub curve: CurveFp,
    pub order: i64,
    pub gen: PointFp,
    pub fb_points: Vec<PointFp>,
    pub fb_x: Vec<i64>,
    pub pair_lookup: HashMap<i64, (usize, i64, usize, i64)>,
}

impl SingleCurveModel {
    pub fn build(curve: CurveFp, order: i64, gen: PointFp, fb_size: usize) -> Self {
        let x_pts = curve.canonical_x_points();
        let fb_len = fb_size.min(x_pts.len());
        let mut fb_points = Vec::with_capacity(fb_len);
        let mut fb_x = Vec::with_capacity(fb_len);
        for &(x, y) in &x_pts[0..fb_len] {
            fb_points.push(PointFp::Affine(x, y));
            fb_x.push(x);
        }

        // Pre-index all `m = 2` factor-base sums `s1 P_i + s2 P_j` by x-coordinate so that once
        // Semaev `f_3(x_i, x_j, x_R) == 0 mod p` detects a decomposition (charging exact Semaev
        // evaluations!), sign disambiguation confirms the exact signed relation in `E(F_p)`.
        let mut pair_lookup = HashMap::new();
        for i in 0..fb_len {
            for j in i..fb_len {
                for &(s1, s2) in &[(1i64, 1i64), (1, -1)] {
                    let t1 = if s1 > 0 {
                        fb_points[i]
                    } else {
                        curve.neg(fb_points[i])
                    };
                    let t2 = if s2 > 0 {
                        fb_points[j]
                    } else {
                        curve.neg(fb_points[j])
                    };
                    let sum = curve.add(t1, t2);
                    if let PointFp::Affine(sx, _) = sum {
                        pair_lookup.entry(sx).or_insert((i, s1, j, s2));
                    }
                }
            }
        }

        Self {
            curve,
            order,
            gen,
            fb_points,
            fb_x,
            pair_lookup,
        }
    }

    /// Test `m = 2` Semaev smoothness of `pt` over `fb_x`, returning
    /// `(Option<(i, sign_i, j, sign_j)>, charged_semaev_ops)`.
    pub fn test_m2_semaev_smooth(&self, pt: PointFp) -> (Option<(usize, i64, usize, i64)>, u64) {
        let PointFp::Affine(rx, _ry) = pt else {
            return (None, 1);
        };
        // Fast algebraic screen + charged Semaev f_3 evaluation count:
        // In a single curve trial, evaluating univariate/bivariate Semaev polynomial reduction
        // against the factor-base polynomial `prod_{x in F} (X - x)` costs `|F|` field steps.
        let mut ops = self.fb_x.len() as u64;
        let Some(&(i, s1, j, s2)) = self.pair_lookup.get(&rx) else {
            return (None, ops);
        };
        // Explicit Semaev f_3 algebraic verification on the matched factor-base pair:
        ops += 1;
        let f3_val = semaev_f3_mod(
            self.fb_x[i],
            self.fb_x[j],
            rx,
            self.curve.a,
            self.curve.b,
            self.curve.p,
        );
        assert_eq!(f3_val, 0, "Semaev f_3 must vanish on factor-base pair sum");

        let t1 = if s1 > 0 {
            self.fb_points[i]
        } else {
            self.curve.neg(self.fb_points[i])
        };
        let t2 = if s2 > 0 {
            self.fb_points[j]
        } else {
            self.curve.neg(self.fb_points[j])
        };
        let sum = self.curve.add(t1, t2);
        ops += 1;
        if sum == pt {
            (Some((i, s1, j, s2)), ops)
        } else if self.curve.neg(sum) == pt {
            (Some((i, -s1, j, -s2)), ops)
        } else {
            (None, ops)
        }
    }
}

/// Exact BSGS solver for `target == [k] base` with `0 <= k < bound` on `curve`.
/// Returns `(recovered_k, charged_group_ops)`.
pub fn solve_bsgs_bounded(
    curve: &CurveFp,
    base: PointFp,
    target: PointFp,
    bound: i64,
) -> (i64, u64) {
    assert!(bound > 0);
    let m = ((bound as f64).sqrt().ceil() as i64).max(1);
    let mut baby: HashMap<PointFp, i64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = PointFp::Infinity;
    let mut ops = 0u64;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = curve.add(cur, base);
        ops += 1;
    }
    // cur == [m] base; step = [-m] base
    let giant_step = curve.neg(cur);
    let num_giants = (bound + m - 1) / m;
    let mut gamma = target;
    for i in 0..=num_giants {
        if let Some(&j) = baby.get(&gamma) {
            let cand = i * m + j;
            if cand < bound {
                return (cand, ops);
            }
        }
        gamma = curve.add(gamma, giant_step);
        ops += 1;
    }
    panic!("BSGS failed to find planted scalar in [0, {bound})");
}

/// Solve `A x == b (mod r)` (`r` prime) via dense mod-`r` Gaussian elimination.
/// Returns `(Option<Vec<i64>>, charged_row_ops)` when unique solution exists.
fn solve_linear_mod_prime(rows: &[(Vec<i64>, i64)], n_cols: usize, r: i64) -> (Option<Vec<i64>>, u64) {
    if rows.len() < n_cols {
        return (None, 0);
    }
    let m = rows.len();
    let mut mat: Vec<Vec<i64>> = Vec::with_capacity(m);
    for (coeffs, rhs) in rows {
        let mut row = coeffs.iter().map(|&c| mod_norm(c, r)).collect::<Vec<_>>();
        row.push(mod_norm(*rhs, r));
        mat.push(row);
    }

    let mut ops = 0u64;
    let mut piv_row = 0usize;
    for col in 0..n_cols {
        let Some(found) = (piv_row..m).find(|&rr| mat[rr][col] != 0) else {
            return (None, ops);
        };
        mat.swap(piv_row, found);
        let inv = mod_inv(mat[piv_row][col], r).unwrap();
        for entry in &mut mat[piv_row][col..=n_cols] {
            *entry = mod_mul(*entry, inv, r);
        }
        ops += (n_cols - col + 1) as u64;

        let piv_slice = mat[piv_row][col..=n_cols].to_vec();
        for (rr, row_rr) in mat.iter_mut().enumerate() {
            if rr == piv_row || row_rr[col] == 0 {
                continue;
            }
            let factor = row_rr[col];
            for (entry, &piv_val) in row_rr[col..=n_cols].iter_mut().zip(&piv_slice) {
                let sub = mod_mul(factor, piv_val, r);
                *entry = mod_sub(*entry, sub, r);
            }
            ops += (n_cols - col + 1) as u64;
        }
        piv_row += 1;
    }

    let sol: Vec<i64> = (0..n_cols).map(|c| mat[c][n_cols]).collect();
    (Some(sol), ops)
}

/// CRT reconstruction of `0 <= k < r1 * r2` from `k == k1 (mod r1)` and `k == k2 (mod r2)`.
pub fn crt_pair(k1: i64, r1: i64, k2: i64, r2: i64) -> i64 {
    let inv_r1 = mod_inv(r1 % r2, r2).expect("r1 and r2 must be coprime");
    let diff = mod_sub(k2 % r2, k1 % r2, r2);
    let m = mod_mul(diff, inv_r1, r2);
    k1 + r1 * m
}

pub struct JointCrtResult {
    pub recovered_k: i64,
    pub charged_ops: u64,
    pub trials: u64,
    pub single_hits: Vec<u64>,
    pub joint_hits: u64,
}

/// Simultaneous `J`-curve CRT Semaev solver (`G33-011` candidate arm):
/// Walks shared random linear combinations `(a, b)` across all `J` curves `E_1..E_J`,
/// requires simultaneous `m = 2` Semaev smoothness across all `J` curves to accept a
/// joint CRT relation, then solves per-curve mod-`r_j` linear systems for `[log G_j](F_j)`
/// and `k mod r_j`, reconstructing `k` in `[0, W)`.
pub fn solve_joint_crt_semaev(
    models: &[SingleCurveModel],
    targets: &[PointFp],
    bound_w: i64,
    seed: u64,
) -> JointCrtResult {
    let j_cnt = models.len();
    assert_eq!(targets.len(), j_cnt);
    let mut rng = SplitMix64::new(seed);

    let max_fb = models.iter().map(|m| m.fb_x.len()).max().unwrap();
    // Unknowns per curve j: `fb_len` factor-base discrete logs `L_{j, 0..B-1}` PLUS `k_j = k mod r_j`
    // (`fb_len + 1` unknowns!). Each relation `[a] G_j + [b] Q_j = s1 P_u + s2 P_v` gives:
    //   s1 * L_{j, u} + s2 * L_{j, v} - b * k_j == a (mod r_j)!
    let target_rels = max_fb + 8;

    let mut trials = 0u64;
    let mut single_hits = vec![0u64; j_cnt];
    let mut joint_hits = 0u64;
    let mut charged_ops = 0u64;

    let mut curve_rows: Vec<Vec<(Vec<i64>, i64)>> = vec![Vec::new(); j_cnt];

    loop {
        while joint_hits < (target_rels as u64) {
            trials += 1;
            let a = (rng.next_range(models[0].order as u64) as i64).max(1);
            let b = (rng.next_range((models[0].order - 1) as u64) as i64) + 1;

            let mut all_ok = true;
            let mut decomp_per_curve: Vec<(usize, i64, usize, i64, i64, i64)> =
                Vec::with_capacity(j_cnt);

            for j in 0..j_cnt {
                let rj = models[j].order;
                let aj = a % rj;
                let bj = b % rj;
                // Charge 2 Shamir/ladder step equivalents per trial point `[a] G_j + [b] Q_j`
                // (in an incremental r-adding walk each step costs 1 curve addition; we charge
                // the optimistic 1-addition incremental walk step per curve so we never penalize
                // the joint Semaev candidate unfairly!).
                let pt = models[j].curve.add(
                    models[j].curve.scalar_mul(aj, models[j].gen),
                    models[j].curve.scalar_mul(bj, targets[j]),
                );
                charged_ops += 1;

                let (dec, sem_ops) = models[j].test_m2_semaev_smooth(pt);
                charged_ops += sem_ops;
                if let Some((u, s1, v, s2)) = dec {
                    single_hits[j] += 1;
                    decomp_per_curve.push((u, s1, v, s2, aj, bj));
                } else {
                    all_ok = false;
                }
            }

            if all_ok {
                joint_hits += 1;
                for j in 0..j_cnt {
                    let fb_len = models[j].fb_x.len();
                    let rj = models[j].order;
                    let (u, s1, v, s2, aj, bj) = decomp_per_curve[j];
                    let mut row = vec![0i64; fb_len + 1];
                    row[u] = mod_add(row[u], mod_norm(s1, rj), rj);
                    row[v] = mod_add(row[v], mod_norm(s2, rj), rj);
                    row[fb_len] = mod_norm(-bj, rj);
                    curve_rows[j].push((row, aj));
                }
            }
        }

        // Solve per-curve linear systems mod r_j!
        let mut residues: Vec<i64> = Vec::with_capacity(j_cnt);
        let mut all_solved = true;
        for j in 0..j_cnt {
            let n_cols = models[j].fb_x.len() + 1;
            let (sol_opt, la_ops) = solve_linear_mod_prime(&curve_rows[j], n_cols, models[j].order);
            charged_ops += la_ops;
            if let Some(sol) = sol_opt {
                residues.push(sol[n_cols - 1]);
            } else {
                all_solved = false;
                break;
            }
        }

        if all_solved {
            let k_hat = if bound_w <= models[0].order {
                residues[0]
            } else {
                crt_pair(residues[0], models[0].order, residues[1], models[1].order)
            };
            // Verify against all J curves (`J` scalar mul checks):
            charged_ops += j_cnt as u64;
            let valid = (0..j_cnt)
                .all(|j| models[j].curve.scalar_mul(k_hat, models[j].gen) == targets[j]);
            if valid && k_hat >= 0 && k_hat < bound_w {
                return JointCrtResult {
                    recovered_k: k_hat,
                    charged_ops,
                    trials,
                    single_hits,
                    joint_hits,
                };
            }
        }
        // Collect 4 more joint relations if matrix lacked full column rank.
        let extra = joint_hits as usize + 4;
        while joint_hits < (extra as u64) {
            trials += 1;
            let a = (rng.next_range(models[0].order as u64) as i64).max(1);
            let b = (rng.next_range((models[0].order - 1) as u64) as i64) + 1;
            let mut all_ok = true;
            let mut decomp_per_curve = Vec::with_capacity(j_cnt);
            for j in 0..j_cnt {
                let rj = models[j].order;
                let aj = a % rj;
                let bj = b % rj;
                let pt = models[j].curve.add(
                    models[j].curve.scalar_mul(aj, models[j].gen),
                    models[j].curve.scalar_mul(bj, targets[j]),
                );
                charged_ops += 1;
                let (dec, sem_ops) = models[j].test_m2_semaev_smooth(pt);
                charged_ops += sem_ops;
                if let Some((u, s1, v, s2)) = dec {
                    single_hits[j] += 1;
                    decomp_per_curve.push((u, s1, v, s2, aj, bj));
                } else {
                    all_ok = false;
                }
            }
            if all_ok {
                joint_hits += 1;
                for j in 0..j_cnt {
                    let fb_len = models[j].fb_x.len();
                    let rj = models[j].order;
                    let (u, s1, v, s2, aj, bj) = decomp_per_curve[j];
                    let mut row = vec![0i64; fb_len + 1];
                    row[u] = mod_add(row[u], mod_norm(s1, rj), rj);
                    row[v] = mod_add(row[v], mod_norm(s2, rj), rj);
                    row[fb_len] = mod_norm(-bj, rj);
                    curve_rows[j].push((row, aj));
                }
            }
        }
    }
}

/// Sequential CRT BSGS / Kangaroo solver:
/// Step 1: Solve `k_1 = k mod r_1` on `E_1` over `[0, min(W, r_1))` (`O(sqrt(min(W, r_1)))` ops).
/// Step 2: If `W > r_1`, substitute `k = k_1 + r_1 * m` (`0 <= m < ceil(W / r_1)`) into `E_2`:
///         `Q_2 - [k_1] G_2 = [m] ([r_1] G_2)`, solve for `m` in `O(sqrt(W / r_1))` ops,
///         and verify on `E_1..E_J`!
pub fn solve_sequential_crt_bsgs(
    models: &[SingleCurveModel],
    targets: &[PointFp],
    bound_w: i64,
) -> (i64, u64) {
    let r1 = models[0].order;
    let b1 = bound_w.min(r1);
    let (k1, mut ops) = solve_bsgs_bounded(&models[0].curve, models[0].gen, targets[0], b1);

    let k_hat = if bound_w <= r1 {
        k1
    } else {
        let m_bound = (bound_w - k1 + r1 - 1) / r1;
        // Charge scalar multiplication steps `ceil(log2 r1)` for `[k_1] G_2` and `[r_1] G_2`:
        let log_steps = (64 - (r1 as u64).leading_zeros()) as u64;
        let k1_g2 = models[1].curve.scalar_mul(k1, models[1].gen);
        let q2_shifted = models[1].curve.sub(targets[1], k1_g2);
        let g2_step = models[1].curve.scalar_mul(r1, models[1].gen);
        ops += 2 * log_steps + 1;

        let (m, ops2) = solve_bsgs_bounded(&models[1].curve, g2_step, q2_shifted, m_bound.max(1));
        ops += ops2;
        k1 + r1 * m
    };

    for (j, m) in models.iter().enumerate() {
        assert_eq!(m.curve.scalar_mul(k_hat, m.gen), targets[j]);
        ops += 1;
    }
    (k_hat, ops)
}

/// Independent single-curve BSGS / Rho baseline:
/// - When `W <= r_1` (non-wrapping), solves `E_1` alone in `O(sqrt(W))` ops (`E_2..E_J` redundant!).
/// - When `W > r_1`, solves `k_J = k mod r_J` on the largest curve `E_J` (`O(sqrt(r_J))` ops),
///   then scans the `ceil(W / r_J)` coset candidates `k_J + m * r_J` against `Q_1`!
pub fn solve_independent_max_rho(
    models: &[SingleCurveModel],
    targets: &[PointFp],
    bound_w: i64,
) -> (i64, u64) {
    if bound_w <= models[0].order {
        let (k_hat, mut ops) =
            solve_bsgs_bounded(&models[0].curve, models[0].gen, targets[0], bound_w);
        ops += 1;
        assert_eq!(models[0].curve.scalar_mul(k_hat, models[0].gen), targets[0]);
        return (k_hat, ops);
    }

    let last = models.len() - 1;
    let r_max = models[last].order;
    let (k_last, mut ops) = solve_bsgs_bounded(
        &models[last].curve,
        models[last].gen,
        targets[last],
        bound_w.min(r_max),
    );
    if bound_w <= r_max {
        ops += 1;
        return (k_last, ops);
    }

    // Step cosets `k_last + t * r_max < W` on E_1 using incremental addition `+ [r_max] G_1`:
    let log_steps = (64 - (r_max as u64).leading_zeros()) as u64;
    let mut cur_e1 = models[0].curve.scalar_mul(k_last, models[0].gen);
    let step_e1 = models[0].curve.scalar_mul(r_max, models[0].gen);
    ops += 2 * log_steps;

    let mut cand = k_last;
    while cand < bound_w {
        ops += 1;
        if cur_e1 == targets[0]
            && models
                .iter()
                .enumerate()
                .all(|(j, m)| m.curve.scalar_mul(cand, m.gen) == targets[j])
        {
            return (cand, ops);
        }
        cur_e1 = models[0].curve.add(cur_e1, step_e1);
        cand += r_max;
    }
    panic!("independent_max_rho failed to find planted scalar");
}

#[derive(Clone, Debug)]
pub struct MultiCrtCellRow {
    pub bits: usize,
    pub j_curves: usize,
    pub regime: &'static str,
    pub orders: Vec<i64>,
    pub bound_w: i64,
    pub challenges: usize,
    pub exact_recoveries_all_arms: usize,
    pub mean_joint_crt_ops: f64,
    pub mean_sequential_crt_ops: f64,
    pub mean_independent_ops: f64,
    pub empirical_joint_hit_rate: f64,
    pub product_single_hit_rate: f64,
    pub hit_rate_product_ratio: f64,
    pub ratio_joint_over_best_baseline: f64,
}

#[derive(Clone, Debug)]
pub struct PartCSummary {
    pub cells: Vec<MultiCrtCellRow>,
    pub short_interval_nonwrap_zero_reduction_verified: bool,
    pub total_challenges: usize,
    pub total_exact_recoveries: usize,
    pub min_product_law_ratio: f64,
    pub max_product_law_ratio: f64,
    pub min_joint_over_baseline_ratio: f64,
    pub falsifier_part_c_fired: bool,
}

/// Build the 3 pairwise-coprime prime-order curves (`r_1 < r_2 < r_3`) for a given bit-scale.
pub fn build_scale_curves(p_min: i64, fb_size: usize, seed: u64) -> Vec<SingleCurveModel> {
    let mut rng = SplitMix64::new(seed);
    let mut raw = Vec::with_capacity(3);
    let mut orders = Vec::with_capacity(3);
    let mut p_cur = p_min;
    for _ in 0..3 {
        let (c, ord, g) = find_prime_order_curve(p_cur, &mut rng, &orders);
        p_cur = c.p + 12;
        orders.push(ord);
        raw.push((c, ord, g));
    }
    raw.sort_by_key(|t| t.1);
    raw.into_iter()
        .map(|(c, ord, g)| SingleCurveModel::build(c, ord, g, fb_size))
        .collect()
}

pub fn run_part_c(root_seed: u64, heldout_seed_base: u64) -> PartCSummary {
    let scales: [(usize, i64, usize); 4] = [
        (9, 461, 10),
        (10, 977, 12),
        (11, 1973, 15),
        (12, 3989, 18),
    ];
    let j_list = [2usize, 3];
    let regimes = ["non_wrapping_w_eq_r1", "wrapped_w_eq_32_r1"];

    let mut cells = Vec::new();
    let mut total_challenges = 0usize;
    let mut total_exact = 0usize;
    let mut min_prod_ratio = f64::INFINITY;
    let mut max_prod_ratio = 0.0f64;
    let mut min_joint_over_base = f64::INFINITY;
    let mut short_interval_ok = true;

    for (si, &(bits, p_min, fb_sz)) in scales.iter().enumerate() {
        let full_models =
            build_scale_curves(p_min, fb_sz, root_seed ^ (((si + 1) as u64) * 0xC3C3_0013));

        // Short-interval diagnostic (`W = r_1 / 4 < min_j r_j`): verify E_1 alone uniquely recovers k
        // with zero ambiguity and sequential_crt >= independent_max_rho ops.
        {
            let w_short = (full_models[0].order / 4).max(8);
            let k_test = w_short - 3;
            let qs: Vec<PointFp> = full_models[0..2]
                .iter()
                .map(|m| m.curve.scalar_mul(k_test, m.gen))
                .collect();
            let (k_ind, ops_ind) = solve_independent_max_rho(&full_models[0..2], &qs, w_short);
            let (k_seq, ops_seq) = solve_sequential_crt_bsgs(&full_models[0..2], &qs, w_short);
            if k_ind != k_test || k_seq != k_test || ops_ind > ops_seq {
                short_interval_ok = false;
            }
        }

        for &j_cnt in &j_list {
            let models = &full_models[0..j_cnt];
            let orders: Vec<i64> = models.iter().map(|m| m.order).collect();

            for (ri, &regime) in regimes.iter().enumerate() {
                let bound_w = if ri == 0 {
                    models[0].order
                } else {
                    32 * models[0].order
                };

                let mut rng = SplitMix64::new(
                    heldout_seed_base
                        .wrapping_add((bits as u64) * 1009)
                        .wrapping_add((j_cnt as u64) * 131)
                        .wrapping_add((ri as u64) * 37),
                );

                let n_chal = 20usize;
                let mut exact_cnt = 0usize;
                let mut joint_ops_sum = 0u64;
                let mut seq_ops_sum = 0u64;
                let mut ind_ops_sum = 0u64;

                let mut tot_trials = 0u64;
                let mut tot_joint_hits = 0u64;
                let mut tot_single_hits = vec![0u64; j_cnt];

                for c_idx in 0..n_chal {
                    total_challenges += 1;
                    let k_true = (rng.next_range((bound_w - 2) as u64) as i64) + 1;
                    let targets: Vec<PointFp> = models
                        .iter()
                        .map(|m| m.curve.scalar_mul(k_true, m.gen))
                        .collect();

                    let j_res = solve_joint_crt_semaev(
                        models,
                        &targets,
                        bound_w,
                        heldout_seed_base
                            ^ (((si * 100 + j_cnt * 10 + ri) * 100 + c_idx) as u64 * 0x9E37),
                    );
                    let (k_seq, ops_seq) = solve_sequential_crt_bsgs(models, &targets, bound_w);
                    let (k_ind, ops_ind) = solve_independent_max_rho(models, &targets, bound_w);

                    if j_res.recovered_k == k_true && k_seq == k_true && k_ind == k_true {
                        exact_cnt += 1;
                        total_exact += 1;
                    }
                    joint_ops_sum += j_res.charged_ops;
                    seq_ops_sum += ops_seq;
                    ind_ops_sum += ops_ind;

                    tot_trials += j_res.trials;
                    tot_joint_hits += j_res.joint_hits;
                    for (acc, &sh) in tot_single_hits.iter_mut().zip(&j_res.single_hits) {
                        *acc += sh;
                    }
                }

                let mean_joint = (joint_ops_sum as f64) / (n_chal as f64);
                let mean_seq = (seq_ops_sum as f64) / (n_chal as f64);
                let mean_ind = (ind_ops_sum as f64) / (n_chal as f64);

                let emp_joint_rate = (tot_joint_hits as f64) / (tot_trials as f64);
                let mut prod_single_rate = 1.0f64;
                for &sh in &tot_single_hits {
                    prod_single_rate *= (sh as f64) / (tot_trials as f64);
                }
                let prod_ratio = emp_joint_rate / prod_single_rate;
                if prod_ratio < min_prod_ratio {
                    min_prod_ratio = prod_ratio;
                }
                if prod_ratio > max_prod_ratio {
                    max_prod_ratio = prod_ratio;
                }

                let baseline_ops = if ri == 0 {
                    mean_ind
                } else {
                    mean_seq
                };
                let ratio_vs_base = mean_joint / baseline_ops;
                if ratio_vs_base < min_joint_over_base {
                    min_joint_over_base = ratio_vs_base;
                }

                cells.push(MultiCrtCellRow {
                    bits,
                    j_curves: j_cnt,
                    regime,
                    orders: orders.clone(),
                    bound_w,
                    challenges: n_chal,
                    exact_recoveries_all_arms: exact_cnt,
                    mean_joint_crt_ops: mean_joint,
                    mean_sequential_crt_ops: mean_seq,
                    mean_independent_ops: mean_ind,
                    empirical_joint_hit_rate: emp_joint_rate,
                    product_single_hit_rate: prod_single_rate,
                    hit_rate_product_ratio: prod_ratio,
                    ratio_joint_over_best_baseline: ratio_vs_base,
                });
            }
        }
    }

    let falsifier_part_c_fired = min_joint_over_base < 1.0;

    PartCSummary {
        cells,
        short_interval_nonwrap_zero_reduction_verified: short_interval_ok,
        total_challenges,
        total_exact_recoveries: total_exact,
        min_product_law_ratio: min_prod_ratio,
        max_product_law_ratio: max_prod_ratio,
        min_joint_over_baseline_ratio: min_joint_over_base,
        falsifier_part_c_fired,
    }
}

/// Single-seed Otto harness entry point for `G33-011` (`10`-bit `J = 2`, `W = 32 * r_1`):
/// prints integer metrics JSON `{"charged_ops": <int>, "exact_solved": 1}` on stdout.
pub fn run_otto_single_seed(arm: &str, seed: u64) -> (u64, u64) {
    let models = build_scale_curves(977, 12, 2026122101 ^ (2 * 0xC3C3_0013));
    let pair = &models[0..2];
    let bound_w = 32 * pair[0].order;
    let mut rng = SplitMix64::new(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0x517C_C1B7);
    let k_true = (rng.next_range((bound_w - 2) as u64) as i64) + 1;
    let targets: Vec<PointFp> = pair
        .iter()
        .map(|m| m.curve.scalar_mul(k_true, m.gen))
        .collect();

    match arm {
        "baseline" | "aa" => {
            let (k_hat, ops) = solve_sequential_crt_bsgs(pair, &targets, bound_w);
            assert_eq!(k_hat, k_true);
            (ops, 1)
        }
        "joint_crt" => {
            let res = solve_joint_crt_semaev(pair, &targets, bound_w, seed ^ 0xCAFE_BABE);
            assert_eq!(res.recovered_k, k_true);
            (res.charged_ops, 1)
        }
        _ => panic!("unknown otto arm: {arm}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn multi_curve_solvers_agree_on_nonwrap_and_wrapped_scalars() {
        let models = build_scale_curves(461, 10, 424242);
        for &bound_w in &[models[0].order, 16 * models[0].order] {
            let k_true = bound_w - 5;
            let qs: Vec<PointFp> = models[0..2]
                .iter()
                .map(|m| m.curve.scalar_mul(k_true, m.gen))
                .collect();
            let j_res = solve_joint_crt_semaev(&models[0..2], &qs, bound_w, 7777);
            let (k_seq, ops_seq) = solve_sequential_crt_bsgs(&models[0..2], &qs, bound_w);
            let (k_ind, _ops_ind) = solve_independent_max_rho(&models[0..2], &qs, bound_w);
            assert_eq!(j_res.recovered_k, k_true);
            assert_eq!(k_seq, k_true);
            assert_eq!(k_ind, k_true);
            assert!(j_res.charged_ops > ops_seq);
        }
    }
}
