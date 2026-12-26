use crate::ec::{
    generate_prime_order_curve, mod_add, mod_inv, mod_mul, mod_sub, pollard_rho_w16, Curve, Point,
};
use crate::prng::SplitMix64;
use crate::stats::{choose_bigdec, choose_u128, mi_bc_bits, ols_log2, roc_auc, OlsFit};
use std::collections::{BTreeMap, HashMap};
use std::time::Instant;

/// Solve a d x d linear system A x = b over F_p via exact Gaussian elimination.
fn solve_fp_linear(mut mat: Vec<Vec<u64>>, mut rhs: Vec<u64>, p: u64) -> Option<Vec<u64>> {
    let d = rhs.len();
    for col in 0..d {
        let piv = (col..d).find(|&r| !mat[r][col].is_multiple_of(p))?;
        mat.swap(col, piv);
        rhs.swap(col, piv);
        let inv = mod_inv(mat[col][col], p)?;
        for cell in mat[col].iter_mut().skip(col) {
            *cell = mod_mul(*cell, inv, p);
        }
        rhs[col] = mod_mul(rhs[col], inv, p);
        let piv_row = mat[col].clone();
        for r in 0..d {
            if r != col && mat[r][col] != 0 {
                let factor = mat[r][col];
                for (cell, &pv) in mat[r].iter_mut().zip(piv_row.iter()).skip(col) {
                    let sub = mod_mul(factor, pv, p);
                    *cell = mod_sub(*cell, sub, p);
                }
                let sub_rhs = mod_mul(factor, rhs[col], p);
                rhs[r] = mod_sub(rhs[r], sub_rhs, p);
            }
        }
    }
    Some(rhs)
}

fn coord_vec(pt: Point, p: u64, d: usize) -> Vec<u64> {
    match pt {
        Point::Inf => vec![0; d],
        Point::Affine(x, y) => {
            if d == 2 {
                vec![x, y]
            } else {
                let x2 = mod_mul(x, x, p);
                let xy = mod_mul(x, y, p);
                vec![x, y, x2, xy]
            }
        }
    }
}

/// Enumerate all subsets of `cols` of exact weight `w`, accumulating point sums.
#[allow(clippy::too_many_arguments)]
fn enum_weight_subsets(
    curve: &Curve,
    g_pow: &[Point],
    cols: &[usize],
    w: usize,
    start: usize,
    cur_pt: Point,
    cur_mask: u64,
    ops: &mut u64,
    out: &mut Vec<(Point, u64)>,
) {
    if w == 0 {
        out.push((cur_pt, cur_mask));
        return;
    }
    if cols.len() - start < w {
        return;
    }
    for idx in start..=(cols.len() - w) {
        let col = cols[idx];
        let next_pt = if cur_mask == 0 {
            g_pow[col]
        } else {
            curve.add_counted(cur_pt, g_pow[col], ops)
        };
        enum_weight_subsets(
            curve,
            g_pow,
            cols,
            w - 1,
            idx + 1,
            next_pt,
            cur_mask | (1u64 << col),
            ops,
            out,
        );
    }
}

#[derive(Clone, Debug)]
pub struct ColdSternOracleResult {
    #[allow(dead_code)]
    pub recovered: u64,
    pub verified: bool,
    pub partitions_tried: usize,
    pub group_ops: u64,
    pub peak_ram_entries: usize,
    pub wall_us: f64,
}

/// Live cold E(F_p) Stern split-MITM granted an exact Hamming-weight oracle w = wt(k).
pub fn cold_ec_weight_oracle_stern_solve(
    curve: &Curve,
    target: Point,
    oracle_weight: usize,
    max_partitions: usize,
    rng: &mut SplitMix64,
) -> ColdSternOracleResult {
    let t0 = Instant::now();
    let m = curve.bits as usize;
    let mut ops = 0u64;

    let mut g_pow = Vec::with_capacity(m);
    let mut cur = curve.gen;
    g_pow.push(cur);
    for _ in 1..m {
        cur = curve.add_counted(cur, cur, &mut ops);
        g_pow.push(cur);
    }

    let half = m / 2;
    let wl = oracle_weight / 2;
    let wr = oracle_weight - wl;
    let mut perm: Vec<usize> = (0..m).collect();
    let mut peak_ram = 0usize;

    let mut left_list: Vec<(Point, u64)> = Vec::new();
    let mut right_list: Vec<(Point, u64)> = Vec::new();
    let mut table: HashMap<Point, u64> = HashMap::new();

    for part in 1..=max_partitions {
        rng.shuffle(&mut perm);
        let left = &perm[..half];
        let right = &perm[half..];

        left_list.clear();
        enum_weight_subsets(curve, &g_pow, left, wl, 0, Point::Inf, 0, &mut ops, &mut left_list);
        table.clear();
        table.reserve(left_list.len());
        for &(pt, mask) in &left_list {
            table.insert(pt, mask);
        }
        peak_ram = peak_ram.max(table.len());

        right_list.clear();
        enum_weight_subsets(curve, &g_pow, right, wr, 0, Point::Inf, 0, &mut ops, &mut right_list);
        for &(pt_r, mask_r) in &right_list {
            let need = curve.add_counted(target, curve.neg(pt_r), &mut ops);
            if let Some(&mask_l) = table.get(&need) {
                let k_rec = mask_l | mask_r;
                if k_rec < curve.order
                    && k_rec.count_ones() as usize == oracle_weight
                    && curve.scalar_mul(k_rec, curve.gen) == target
                {
                    return ColdSternOracleResult {
                        recovered: k_rec,
                        verified: true,
                        partitions_tried: part,
                        group_ops: ops,
                        peak_ram_entries: peak_ram,
                        wall_us: t0.elapsed().as_secs_f64() * 1e6,
                    };
                }
            }
        }
    }

    ColdSternOracleResult {
        recovered: 0,
        verified: false,
        partitions_tried: max_partitions,
        group_ops: ops,
        peak_ram_entries: peak_ram,
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
    }
}

#[derive(Clone, Debug)]
pub struct Panel3BitRow {
    pub bits: u32,
    pub curves: usize,
    pub mean_log2_n: f64,
    pub cold_keys: usize,
    pub mean_wt_ratio: f64,
    pub std_wt_ratio: f64,
    pub low_wt_le4_observed: usize,
    pub low_wt_le4_expected: f64,
    pub low_wt_le4_z: f64,
    pub mean_oracle_table_size: f64,
    pub mean_oracle_full_ops_est: f64,
    pub nonlin_x_fail_rate: f64,
    pub coord_prange_solves_2x2: usize,
    pub coord_prange_solves_4x4: usize,
}

#[derive(Clone, Debug)]
pub struct Secp256k1Bound {
    pub c_128_64_dec: String,
    pub log2_c_128_64: f64,
    pub c_256_128_dec: String,
    pub log2_c_256_128: f64,
    pub expected_partitions_w128: f64,
    pub log2_total_stern_ops_w128: f64,
    pub log2_pollard_rho_ops: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub total_curves: usize,
    pub total_nonlin_pairs: usize,
    pub nonlin_x_fail_rate: f64,
    pub nonlin_y_fail_rate: f64,
    pub total_infoset_probes: usize,
    pub coord_prange_curves_solved: usize,
    pub coord_prange_2x2_exact_hits: usize,
    pub coord_prange_2x2_parity_hits: usize,
    pub coord_prange_4x4_exact_hits: usize,
    pub coord_prange_4x4_parity_hits: usize,
    pub total_cold_keys: usize,
    pub overall_mean_wt_ratio: f64,
    pub overall_std_wt_ratio: f64,
    pub max_abs_z_low_wt_le4: f64,
    pub auc_x_vs_high_wt: f64,
    pub mi_raw_bits: f64,
    pub mi_bc_bits: f64,
    pub oracle_table_ols: OlsFit,
    pub oracle_full_ops_est_ols: OlsFit,
    pub secp256k1: Secp256k1Bound,
    pub by_bit: Vec<Panel3BitRow>,
}

#[derive(Clone, Debug)]
pub struct Panel4BitRow {
    pub bits: u32,
    pub curves: usize,
    pub mean_log2_n: f64,
    pub rho_targets: usize,
    pub rho_verified: usize,
    pub rho_mean_ops: f64,
    pub rho_mean_ram: f64,
    pub rho_mean_wall_us: f64,
    pub rho_total_restarts: usize,
    pub stern_oracle_targets: usize,
    pub stern_oracle_verified: usize,
    pub stern_oracle_mean_ops: f64,
    pub stern_oracle_mean_ram: f64,
    pub stern_oracle_mean_parts: f64,
    pub stern_oracle_mean_wall_us: f64,
    pub coord_prange_solves: usize,
}

#[derive(Clone, Debug)]
pub struct Panel4Report {
    pub total_curves: usize,
    pub rho_total_targets: usize,
    pub rho_total_verified: usize,
    pub rho_total_restarts: usize,
    pub rho_ols: OlsFit,
    pub stern_oracle_total_targets: usize,
    pub stern_oracle_total_verified: usize,
    pub stern_oracle_ops_ols: OlsFit,
    pub stern_oracle_ram_ols: OlsFit,
    pub coord_prange_total_targets: usize,
    pub coord_prange_total_solved: usize,
    pub by_bit: Vec<Panel4BitRow>,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel3_and_panel4(
    curve_bits: &[u32],
    generic_per_bit: usize,
    j0_per_bit: usize,
    nonlin_pairs_per_curve: usize,
    infosets_per_curve: usize,
    cold_keys_per_curve: usize,
    mi_bins: usize,
    rho_targets_per_curve: usize,
    weight_oracle_targets_per_curve: usize,
    rho_walk_width: usize,
    rho_max_restarts: usize,
    max_weight_oracle_partitions: usize,
    rng_curves: &mut SplitMix64,
    rng_nonlin: &mut SplitMix64,
    rng_prange: &mut SplitMix64,
    rng_cold_keys: &mut SplitMix64,
    rng_rho_targets: &mut SplitMix64,
    rng_rho_walks: &mut SplitMix64,
    rng_wo_targets: &mut SplitMix64,
    rng_wo_parts: &mut SplitMix64,
) -> (Panel3Report, Panel4Report) {
    let mut curves: Vec<Curve> = Vec::new();
    for &b in curve_bits {
        for _ in 0..generic_per_bit {
            curves.push(generate_prime_order_curve(b, "generic", true, rng_curves));
        }
        for _ in 0..j0_per_bit {
            curves.push(generate_prime_order_curve(b, "j0", true, rng_curves));
        }
    }

    // Panel 3 accumulators
    let mut total_nonlin_pairs = 0usize;
    let mut total_x_fail = 0usize;
    let mut total_y_fail = 0usize;
    let mut total_infoset_probes = 0usize;
    let mut coord_prange_curves_solved = 0usize;
    let mut hits_2x2_exact = 0usize;
    let mut hits_2x2_parity = 0usize;
    let mut hits_4x4_exact = 0usize;
    let mut hits_4x4_parity = 0usize;

    let mut all_scores_x: Vec<f64> = Vec::with_capacity(curves.len() * cold_keys_per_curve);
    let mut all_labels_high_wt: Vec<bool> = Vec::with_capacity(curves.len() * cold_keys_per_curve);
    let mut all_wt_ratios: Vec<f64> = Vec::with_capacity(curves.len() * cold_keys_per_curve);

    #[derive(Default)]
    struct P3Acc {
        curves: usize,
        sum_log2_n: f64,
        cold_keys: usize,
        wt_ratios: Vec<f64>,
        low_wt_obs: usize,
        low_wt_exp: f64,
        sum_oracle_table: f64,
        sum_oracle_full: f64,
        nonlin_pairs: usize,
        nonlin_x_fail: usize,
        prange_2x2: usize,
        prange_4x4: usize,
    }
    let mut p3_map: BTreeMap<u32, P3Acc> = BTreeMap::new();

    #[derive(Default)]
    struct P4Acc {
        curves: usize,
        sum_log2_n: f64,
        rho_targets: usize,
        rho_verified: usize,
        rho_ops: f64,
        rho_ram: f64,
        rho_us: f64,
        rho_restarts: usize,
        wo_targets: usize,
        wo_verified: usize,
        wo_ops: f64,
        wo_ram: f64,
        wo_parts: f64,
        wo_us: f64,
        prange_solves: usize,
    }
    let mut p4_map: BTreeMap<u32, P4Acc> = BTreeMap::new();

    for curve in &curves {
        let m = curve.bits as usize;
        let log2n = (curve.order as f64).log2();
        let p3a = p3_map.entry(curve.bits).or_default();
        p3a.curves += 1;
        p3a.sum_log2_n += log2n;

        let p4a = p4_map.entry(curve.bits).or_default();
        p4a.curves += 1;
        p4a.sum_log2_n += log2n;

        // Precompute doubling basis G_i = [2^i]G
        let mut g_pow = Vec::with_capacity(m);
        let mut cur = curve.gen;
        g_pow.push(cur);
        for _ in 1..m {
            cur = curve.add(cur, cur);
            g_pow.push(cur);
        }

        // Panel 3A.1: Pairwise x/y non-linearity
        for _ in 0..nonlin_pairs_per_curve {
            let k1 = 1 + rng_nonlin.gen_range(curve.order - 1);
            let k2 = 1 + rng_nonlin.gen_range(curve.order - 1);
            let p1 = curve.scalar_mul(k1, curve.gen);
            let p2 = curve.scalar_mul(k2, curve.gen);
            let p3 = curve.add(p1, p2);
            total_nonlin_pairs += 1;
            p3a.nonlin_pairs += 1;
            if let (Point::Affine(x1, y1), Point::Affine(x2, y2), Point::Affine(x3, y3)) =
                (p1, p2, p3)
            {
                if x3 != mod_add(x1, x2, curve.p) {
                    total_x_fail += 1;
                    p3a.nonlin_x_fail += 1;
                }
                if y3 != mod_add(y1, y2, curve.p) {
                    total_y_fail += 1;
                }
            } else {
                total_x_fail += 1;
                p3a.nonlin_x_fail += 1;
                total_y_fail += 1;
            }
        }

        // Panel 3A.2: Coordinate-matrix F_p Prange Gaussian elimination probe (100 random info sets)
        let k_prange = 1 + rng_prange.gen_range(curve.order - 1);
        let q_prange = curve.scalar_mul(k_prange, curve.gen);
        let mut col_idxs: Vec<usize> = (0..m).collect();
        let mut curve_solved_by_gauss = false;

        for _ in 0..infosets_per_curve {
            total_infoset_probes += 1;
            rng_prange.shuffle(&mut col_idxs);

            // 2x2 (x, y) coordinate Prange probe
            let cols2 = &col_idxs[..2];
            let v_q2 = coord_vec(q_prange, curve.p, 2);
            let mut mat2 = vec![vec![0u64; 2]; 2];
            for (j, &c) in cols2.iter().enumerate() {
                let vc = coord_vec(g_pow[c], curve.p, 2);
                mat2[0][j] = vc[0];
                mat2[1][j] = vc[1];
            }
            if let Some(sol2) = solve_fp_linear(mat2, v_q2, curve.p) {
                if sol2.iter().all(|&v| v <= 1) {
                    let mut acc = Point::Inf;
                    for (&e, &c) in sol2.iter().zip(cols2.iter()) {
                        if e == 1 {
                            acc = curve.add(acc, g_pow[c]);
                        }
                    }
                    if acc == q_prange {
                        hits_2x2_exact += 1;
                        p3a.prange_2x2 += 1;
                        curve_solved_by_gauss = true;
                    }
                }
                let mut acc_p = Point::Inf;
                for (&e, &c) in sol2.iter().zip(cols2.iter()) {
                    if (e & 1) == 1 {
                        acc_p = curve.add(acc_p, g_pow[c]);
                    }
                }
                if acc_p == q_prange {
                    hits_2x2_parity += 1;
                }
            }

            // 4x4 [x, y, x^2, x*y] monomial-coordinate Prange probe
            let cols4 = &col_idxs[..4];
            let v_q4 = coord_vec(q_prange, curve.p, 4);
            let mut mat4 = vec![vec![0u64; 4]; 4];
            for (j, &c) in cols4.iter().enumerate() {
                let vc = coord_vec(g_pow[c], curve.p, 4);
                for r in 0..4 {
                    mat4[r][j] = vc[r];
                }
            }
            if let Some(sol4) = solve_fp_linear(mat4, v_q4, curve.p) {
                if sol4.iter().all(|&v| v <= 1) {
                    let mut acc = Point::Inf;
                    for (&e, &c) in sol4.iter().zip(cols4.iter()) {
                        if e == 1 {
                            acc = curve.add(acc, g_pow[c]);
                        }
                    }
                    if acc == q_prange {
                        hits_4x4_exact += 1;
                        p3a.prange_4x4 += 1;
                        curve_solved_by_gauss = true;
                    }
                }
                let mut acc_p = Point::Inf;
                for (&e, &c) in sol4.iter().zip(cols4.iter()) {
                    if (e & 1) == 1 {
                        acc_p = curve.add(acc_p, g_pow[c]);
                    }
                }
                if acc_p == q_prange {
                    hits_4x4_parity += 1;
                }
            }
        }
        if curve_solved_by_gauss {
            coord_prange_curves_solved += 1;
            p4a.prange_solves += 1;
        }

        // Panel 3B: 1,000 uniform cold keys per curve
        // Exact count of scalars in [1, N-1] with wt(k) <= 4
        let mut exact_le4_in_order = 0u64;
        // Exact enumeration of all k in [1, N-1] with wt(k) <= 4 is super fast by bit-combo loops!
        for i in 0..m {
            let k1 = 1u64 << i;
            if k1 < curve.order {
                exact_le4_in_order += 1;
            }
            for j in (i + 1)..m {
                let k2 = k1 | (1u64 << j);
                if k2 < curve.order {
                    exact_le4_in_order += 1;
                }
                for u in (j + 1)..m {
                    let k3 = k2 | (1u64 << u);
                    if k3 < curve.order {
                        exact_le4_in_order += 1;
                    }
                    for v in (u + 1)..m {
                        let k4 = k3 | (1u64 << v);
                        if k4 < curve.order {
                            exact_le4_in_order += 1;
                        }
                    }
                }
            }
        }
        let p_le4 = (exact_le4_in_order as f64) / ((curve.order - 1) as f64);
        p3a.low_wt_exp += (cold_keys_per_curve as f64) * p_le4;

        let ml = (m / 2) as u32;
        let mr = (m - m / 2) as u32;
        let high_thresh = m.div_ceil(2) as u32;

        for _ in 0..cold_keys_per_curve {
            let k = 1 + rng_cold_keys.gen_range(curve.order - 1);
            let w = k.count_ones();
            let ratio = (w as f64) / (m as f64);
            p3a.cold_keys += 1;
            p3a.wt_ratios.push(ratio);
            all_wt_ratios.push(ratio);
            if w <= 4 {
                p3a.low_wt_obs += 1;
            }
            let wl = w / 2;
            let wr = w - wl;
            let cl = choose_u128(ml, wl) as f64;
            let cr = choose_u128(mr, wr) as f64;
            let cm = choose_u128(m as u32, w) as f64;
            p3a.sum_oracle_table += cl;
            let parts_exp = if cl * cr > 0.0 { cm / (cl * cr) } else { 1.0 };
            p3a.sum_oracle_full += parts_exp * (cl + cr);

            let q = curve.scalar_mul(k, curve.gen);
            let x_norm = match q {
                Point::Affine(x, _) => (x as f64) / (curve.p as f64),
                Point::Inf => 0.0,
            };
            all_scores_x.push(x_norm);
            all_labels_high_wt.push(w >= high_thresh);
        }

        // Panel 4: Live W=16 Pollard rho (4 cold targets per curve)
        for _ in 0..rho_targets_per_curve {
            let k = 1 + rng_rho_targets.gen_range(curve.order - 1);
            let q = curve.scalar_mul(k, curve.gen);
            let t0 = Instant::now();
            let rh = pollard_rho_w16(curve, q, rho_walk_width, rho_max_restarts, rng_rho_walks);
            let us = t0.elapsed().as_secs_f64() * 1e6;
            p4a.rho_targets += 1;
            if rh.verified {
                p4a.rho_verified += 1;
            }
            p4a.rho_ops += rh.group_ops as f64;
            p4a.rho_ram += rh.peak_ram_entries as f64;
            p4a.rho_us += us;
            p4a.rho_restarts += rh.restarts;
        }

        // Panel 4: Live Cold Weight-Oracle Stern Split-MITM (1 cold target per curve)
        for _ in 0..weight_oracle_targets_per_curve {
            let k = 1 + rng_wo_targets.gen_range(curve.order - 1);
            let w = k.count_ones() as usize;
            let q = curve.scalar_mul(k, curve.gen);
            let res = cold_ec_weight_oracle_stern_solve(
                curve,
                q,
                w,
                max_weight_oracle_partitions,
                rng_wo_parts,
            );
            p4a.wo_targets += 1;
            if res.verified {
                p4a.wo_verified += 1;
            }
            p4a.wo_ops += res.group_ops as f64;
            p4a.wo_ram += res.peak_ram_entries as f64;
            p4a.wo_parts += res.partitions_tried as f64;
            p4a.wo_us += res.wall_us;
        }
    }

    // Aggregate Panel 3
    let mut p3_rows = Vec::new();
    let mut xs_p3 = Vec::new();
    let mut ys_table = Vec::new();
    let mut ys_full = Vec::new();
    let mut max_abs_z_le4 = 0.0_f64;

    for (bits, a) in p3_map {
        let nf = a.cold_keys as f64;
        let mean_wt = a.wt_ratios.iter().sum::<f64>() / nf;
        let var_wt = a
            .wt_ratios
            .iter()
            .map(|&v| (v - mean_wt) * (v - mean_wt))
            .sum::<f64>()
            / nf;
        let p_hat_exp = a.low_wt_exp / nf;
        let sd = (a.low_wt_exp * (1.0 - p_hat_exp)).sqrt().max(1e-9);
        let z = (a.low_wt_obs as f64 - a.low_wt_exp) / sd;
        max_abs_z_le4 = max_abs_z_le4.max(z.abs());

        let mean_log2_n = a.sum_log2_n / (a.curves as f64);
        let mean_tab = a.sum_oracle_table / nf;
        let mean_full = a.sum_oracle_full / nf;
        xs_p3.push(mean_log2_n);
        ys_table.push(mean_tab.log2());
        ys_full.push(mean_full.log2());

        p3_rows.push(Panel3BitRow {
            bits,
            curves: a.curves,
            mean_log2_n,
            cold_keys: a.cold_keys,
            mean_wt_ratio: mean_wt,
            std_wt_ratio: var_wt.sqrt(),
            low_wt_le4_observed: a.low_wt_obs,
            low_wt_le4_expected: a.low_wt_exp,
            low_wt_le4_z: z,
            mean_oracle_table_size: mean_tab,
            mean_oracle_full_ops_est: mean_full,
            nonlin_x_fail_rate: (a.nonlin_x_fail as f64) / (a.nonlin_pairs as f64),
            coord_prange_solves_2x2: a.prange_2x2,
            coord_prange_solves_4x4: a.prange_4x4,
        });
    }

    let total_cold_keys = all_wt_ratios.len();
    let overall_mean_wt = all_wt_ratios.iter().sum::<f64>() / (total_cold_keys as f64);
    let overall_std_wt = (all_wt_ratios
        .iter()
        .map(|&v| (v - overall_mean_wt) * (v - overall_mean_wt))
        .sum::<f64>()
        / (total_cold_keys as f64))
        .sqrt();
    let auc = roc_auc(&all_scores_x, &all_labels_high_wt);
    let (mi_raw, mi_bc) = mi_bc_bits(&all_scores_x, &all_labels_high_wt, mi_bins);

    // Panel 3C: Exact secp256k1 bound
    let c128 = choose_bigdec(128, 64);
    let c256 = choose_bigdec(256, 128);
    let c128_f = c128.to_f64();
    let c256_f = c256.to_f64();
    let exp_parts = c256_f / (c128_f * c128_f);
    let log2_total_stern_ops = (2.0 * c256_f / c128_f).log2();
    let log2_rho_256 = 128.0 + (std::f64::consts::PI / 2.0).sqrt().log2();

    let p3_report = Panel3Report {
        total_curves: curves.len(),
        total_nonlin_pairs,
        nonlin_x_fail_rate: (total_x_fail as f64) / (total_nonlin_pairs as f64),
        nonlin_y_fail_rate: (total_y_fail as f64) / (total_nonlin_pairs as f64),
        total_infoset_probes,
        coord_prange_curves_solved,
        coord_prange_2x2_exact_hits: hits_2x2_exact,
        coord_prange_2x2_parity_hits: hits_2x2_parity,
        coord_prange_4x4_exact_hits: hits_4x4_exact,
        coord_prange_4x4_parity_hits: hits_4x4_parity,
        total_cold_keys,
        overall_mean_wt_ratio: overall_mean_wt,
        overall_std_wt_ratio: overall_std_wt,
        max_abs_z_low_wt_le4: max_abs_z_le4,
        auc_x_vs_high_wt: auc,
        mi_raw_bits: mi_raw,
        mi_bc_bits: mi_bc,
        oracle_table_ols: ols_log2(&xs_p3, &ys_table),
        oracle_full_ops_est_ols: ols_log2(&xs_p3, &ys_full),
        secp256k1: Secp256k1Bound {
            c_128_64_dec: c128.to_decimal(),
            log2_c_128_64: c128.log2(),
            c_256_128_dec: c256.to_decimal(),
            log2_c_256_128: c256.log2(),
            expected_partitions_w128: exp_parts,
            log2_total_stern_ops_w128: log2_total_stern_ops,
            log2_pollard_rho_ops: log2_rho_256,
        },
        by_bit: p3_rows,
    };

    // Aggregate Panel 4
    let mut p4_rows = Vec::new();
    let mut xs_p4 = Vec::new();
    let mut ys_rho = Vec::new();
    let mut ys_wo_ops = Vec::new();
    let mut ys_wo_ram = Vec::new();
    let mut rho_tot_t = 0usize;
    let mut rho_tot_v = 0usize;
    let mut rho_tot_r = 0usize;
    let mut wo_tot_t = 0usize;
    let mut wo_tot_v = 0usize;

    for (bits, a) in p4_map {
        let mean_log2_n = a.sum_log2_n / (a.curves as f64);
        let rm_ops = a.rho_ops / (a.rho_targets as f64);
        let rm_ram = a.rho_ram / (a.rho_targets as f64);
        let rm_us = a.rho_us / (a.rho_targets as f64);
        let wm_ops = a.wo_ops / (a.wo_targets as f64);
        let wm_ram = a.wo_ram / (a.wo_targets as f64);
        let wm_parts = a.wo_parts / (a.wo_targets as f64);
        let wm_us = a.wo_us / (a.wo_targets as f64);

        xs_p4.push(mean_log2_n);
        ys_rho.push(rm_ops.log2());
        ys_wo_ops.push(wm_ops.log2());
        ys_wo_ram.push(wm_ram.log2());

        rho_tot_t += a.rho_targets;
        rho_tot_v += a.rho_verified;
        rho_tot_r += a.rho_restarts;
        wo_tot_t += a.wo_targets;
        wo_tot_v += a.wo_verified;

        p4_rows.push(Panel4BitRow {
            bits,
            curves: a.curves,
            mean_log2_n,
            rho_targets: a.rho_targets,
            rho_verified: a.rho_verified,
            rho_mean_ops: rm_ops,
            rho_mean_ram: rm_ram,
            rho_mean_wall_us: rm_us,
            rho_total_restarts: a.rho_restarts,
            stern_oracle_targets: a.wo_targets,
            stern_oracle_verified: a.wo_verified,
            stern_oracle_mean_ops: wm_ops,
            stern_oracle_mean_ram: wm_ram,
            stern_oracle_mean_parts: wm_parts,
            stern_oracle_mean_wall_us: wm_us,
            coord_prange_solves: a.prange_solves,
        });
    }

    let p4_report = Panel4Report {
        total_curves: curves.len(),
        rho_total_targets: rho_tot_t,
        rho_total_verified: rho_tot_v,
        rho_total_restarts: rho_tot_r,
        rho_ols: ols_log2(&xs_p4, &ys_rho),
        stern_oracle_total_targets: wo_tot_t,
        stern_oracle_total_verified: wo_tot_v,
        stern_oracle_ops_ols: ols_log2(&xs_p4, &ys_wo_ops),
        stern_oracle_ram_ols: ols_log2(&xs_p4, &ys_wo_ram),
        coord_prange_total_targets: curves.len(),
        coord_prange_total_solved: coord_prange_curves_solved,
        by_bit: p4_rows,
    };

    (p3_report, p4_report)
}
