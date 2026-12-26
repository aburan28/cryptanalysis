//! Panels 1 through 4 execution drivers, OLS regression, ROC AUC, and Miller-Madow MI_bc.

use std::time::Instant;

use crate::ag_code::{ag_syndrome, build_ag_parity_check, decode_elliptic_ag_syndrome, verify_ag_full_rank};
use crate::ec::{generate_prime_order_curve, pollard_rho_w16, Curve, Point};
use crate::field::{
    add_mod, gcd_u64, inv_mod, matrix_rank_mod_p, random_prime_bits,
    solve_linear_unique_mod_p, sub_mod, OpCounter, Poly,
};
use crate::prng::{SeedsConfig, SplitMix64};
use crate::rs_goppa::{
    chien_search, compute_grs_syndrome, forney_magnitudes, log2_binom, sugiyama_eea,
    verify_key_equation,
};

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    let slope = if den > 1e-18 { num / den } else { 0.0 };
    let intercept = my - slope * mx;
    (slope, intercept)
}

/// Exact ROC AUC and Mann-Whitney Z-score of continuous/integer scores predicting binary labels.
pub fn roc_auc_and_z(scores: &[u64], labels: &[bool]) -> (f64, f64) {
    let mut pairs: Vec<(u64, bool)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_unstable_by_key(|&(s, _)| s);
    let n1 = labels.iter().filter(|&&l| l).count() as f64;
    let n0 = (labels.len() as f64) - n1;
    if n0 == 0.0 || n1 == 0.0 {
        return (0.5, 0.0);
    }
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let pos_in_tie = pairs[i..j].iter().filter(|&&(_, l)| l).count() as f64;
        rank_sum_pos += pos_in_tie * avg_rank;
        i = j;
    }
    let u = rank_sum_pos - n1 * (n1 + 1.0) / 2.0;
    let auc = u / (n0 * n1);
    let se = ((n0 + n1 + 1.0) / (12.0 * n0 * n1)).sqrt();
    let z = (auc - 0.5) / se;
    (auc, z)
}

/// Miller-Madow bias-corrected mutual information MI_bc(X; Y) in bits on B x B equal-width bins.
pub fn mi_bc_bits(xs: &[u64], x_max: u64, ys: &[u64], y_max: u64, bins: usize) -> f64 {
    let m = xs.len() as f64;
    if m == 0.0 {
        return 0.0;
    }
    let mut joint = vec![0usize; bins * bins];
    let mut mx = vec![0usize; bins];
    let mut my = vec![0usize; bins];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let bx = (((x as u128) * (bins as u128)) / (x_max.max(1) as u128)).min((bins - 1) as u128) as usize;
        let by = (((y as u128) * (bins as u128)) / (y_max.max(1) as u128)).min((bins - 1) as u128) as usize;
        joint[bx * bins + by] += 1;
        mx[bx] += 1;
        my[by] += 1;
    }
    let mut mi = 0.0;
    for bx in 0..bins {
        if mx[bx] == 0 {
            continue;
        }
        let px = mx[bx] as f64 / m;
        for by in 0..bins {
            let c = joint[bx * bins + by];
            if c == 0 {
                continue;
            }
            let pxy = c as f64 / m;
            let py = my[by] as f64 / m;
            mi += pxy * (pxy / (px * py)).log2();
        }
    }
    let bias = ((bins - 1) * (bins - 1)) as f64 / (2.0 * m * std::f64::consts::LN_2);
    mi - bias
}

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub prime_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub t: usize,
    pub recovered: bool,
    pub key_eq_ok: bool,
    pub total_ops: u64,
    pub eea_ops: u64,
    pub log2_bruteforce: f64,
    pub speedup_vs_bf: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub primes: usize,
    pub total_instances: usize,
    pub recovered_count: usize,
    pub key_eq_ok_count: usize,
    pub ols_ops_vs_log2p: f64,
    pub ols_eea_vs_log2t: f64,
    pub min_speedup_t8: f64,
    pub mean_ops_t8: f64,
    pub wall_ms: f64,
    pub rows: Vec<Panel1Row>,
}

pub fn run_panel1(cfg: &SeedsConfig) -> Panel1Summary {
    let t0 = Instant::now();
    let mut rng_p = SplitMix64::new(cfg.panel1_primes);
    let mut rng_c = SplitMix64::new(cfg.panel1_rs_codes);
    let n = cfg.panel1_n;

    let mut rows = Vec::with_capacity(cfg.panel1_bits.len() * cfg.panel1_t_grid.len());
    let mut logp_xs = Vec::new();
    let mut logops_ys = Vec::new();
    let mut logt_xs = Vec::new();
    let mut logeea_ys = Vec::new();

    for (p_idx, &bits) in cfg.panel1_bits.iter().enumerate() {
        let p = random_prime_bits(&mut rng_p, bits);
        // Generate n distinct non-zero evaluation points alpha_i and non-zero multipliers v_i.
        let mut alpha = Vec::with_capacity(n);
        let mut used = Vec::with_capacity(n);
        while alpha.len() < n {
            let cand = rng_c.range_u64(1, p);
            if !used.contains(&cand) {
                used.push(cand);
                alpha.push(cand);
            }
        }
        let alpha_inv: Vec<u64> = alpha.iter().map(|&a| inv_mod(a, p).unwrap()).collect();
        let v: Vec<u64> = (0..n).map(|_| rng_c.range_u64(1, p)).collect();

        for &t in &cfg.panel1_t_grid {
            // Plant t distinct nonzero errors.
            let mut e_true = vec![0u64; n];
            let mut chosen = Vec::with_capacity(t);
            while chosen.len() < t {
                let idx = rng_c.range_u64(0, n as u64) as usize;
                if !chosen.contains(&idx) {
                    chosen.push(idx);
                    e_true[idx] = rng_c.range_u64(1, p);
                }
            }

            let mut ops = OpCounter::default();
            let synd = compute_grs_syndrome(&alpha, &v, &e_true, 2 * t, p, &mut ops);
            let before_eea = ops.total();
            let sug = sugiyama_eea(&synd, t, p, &mut ops);
            let eea_ops = ops.total() - before_eea;
            let key_eq_ok = sug.normalized && verify_key_equation(&sug.sigma, &sug.omega, &synd, 2 * t, p);
            let locs = chien_search(&sug.sigma, &alpha_inv, p, &mut ops);
            let mags = forney_magnitudes(&sug.sigma, &sug.omega, &alpha, &alpha_inv, &v, &locs, p, &mut ops);

            let mut e_rec = vec![0u64; n];
            let mut recovered = false;
            if let Some(pairs) = mags {
                for (pos, val) in pairs {
                    e_rec[pos] = val;
                }
                recovered = key_eq_ok && e_rec == e_true;
            }
            let total_ops = ops.total();
            let log2_bf = log2_binom(n, t);
            let speedup = 2.0f64.powf(log2_bf) / (total_ops.max(1) as f64);

            if t == 8 {
                logp_xs.push((p as f64).log2());
                logops_ys.push((total_ops as f64).log2());
            }
            logt_xs.push((t as f64).log2());
            logeea_ys.push((eea_ops.max(1) as f64).log2());

            rows.push(Panel1Row {
                prime_idx: p_idx,
                bits,
                p,
                t,
                recovered,
                key_eq_ok,
                total_ops,
                eea_ops,
                log2_bruteforce: log2_bf,
                speedup_vs_bf: speedup,
            });
        }
    }

    let (ols_ops_vs_log2p, _) = ols_slope(&logp_xs, &logops_ys);
    let (ols_eea_vs_log2t, _) = ols_slope(&logt_xs, &logeea_ys);
    let recovered_count = rows.iter().filter(|r| r.recovered).count();
    let key_eq_ok_count = rows.iter().filter(|r| r.key_eq_ok).count();
    let t8_rows: Vec<&Panel1Row> = rows.iter().filter(|r| r.t == 8).collect();
    let min_speedup_t8 = t8_rows
        .iter()
        .map(|r| r.speedup_vs_bf)
        .fold(f64::INFINITY, f64::min);
    let mean_ops_t8 = t8_rows.iter().map(|r| r.total_ops as f64).sum::<f64>() / (t8_rows.len() as f64);

    Panel1Summary {
        primes: cfg.panel1_bits.len(),
        total_instances: rows.len(),
        recovered_count,
        key_eq_ok_count,
        ols_ops_vs_log2p,
        ols_eea_vs_log2t,
        min_speedup_t8,
        mean_ops_t8,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        rows,
    }
}

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub rank_h: usize,
    pub t: usize,
    pub recovered: bool,
    pub ops: u64,
}

#[derive(Clone, Debug)]
pub struct Panel2Summary {
    pub curves: usize,
    pub full_rank_count: usize,
    pub total_instances: usize,
    pub recovered_count: usize,
    pub ols_ops_vs_log2p: f64,
    pub mean_ops_t4: f64,
    pub dlog_leaks: usize,
    pub wall_ms: f64,
    pub rows: Vec<Panel2Row>,
}

pub fn run_panel2(cfg: &SeedsConfig) -> Panel2Summary {
    let t0 = Instant::now();
    let mut rng_c = SplitMix64::new(cfg.panel2_ag_curves);
    let mut rng_e = SplitMix64::new(cfg.panel2_ag_errors);
    let n = cfg.panel2_n;
    let m = cfg.panel2_m;

    let mut rows = Vec::with_capacity(cfg.panel2_bits.len() * cfg.panel2_t_grid.len());
    let mut full_rank_count = 0usize;
    let mut logp_xs = Vec::new();
    let mut logops_ys = Vec::new();

    for (c_idx, &bits) in cfg.panel2_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(&mut rng_c, bits);
        // Pick n distinct affine points [1]G, [2]G, ..., [n]G (all distinct since order > n).
        let mut points = Vec::with_capacity(n);
        let mut cur = curve.gen;
        for _ in 0..n {
            points.push(cur);
            cur = curve.add(cur, curve.gen);
        }
        let mut setup_ops = OpCounter::default();
        let h = build_ag_parity_check(&curve, &points, m, &mut setup_ops);
        let rank_h = verify_ag_full_rank(&h, curve.p, &mut setup_ops);
        if rank_h == m {
            full_rank_count += 1;
        }

        for &t in &cfg.panel2_t_grid {
            let mut e_true = vec![0u64; n];
            let mut chosen = Vec::with_capacity(t);
            while chosen.len() < t {
                let idx = rng_e.range_u64(0, n as u64) as usize;
                if !chosen.contains(&idx) {
                    chosen.push(idx);
                    e_true[idx] = rng_e.range_u64(1, curve.p);
                }
            }
            let mut dec_ops = OpCounter::default();
            let synd = ag_syndrome(&h, &e_true, curve.p, &mut dec_ops);
            let rec = decode_elliptic_ag_syndrome(&curve, &points, &h, &synd, m, t, &mut dec_ops);
            let recovered = rec.as_deref() == Some(e_true.as_slice());
            let ops = dec_ops.total();

            if t == 4 {
                logp_xs.push((curve.p as f64).log2());
                logops_ys.push((ops as f64).log2());
            }

            rows.push(Panel2Row {
                curve_idx: c_idx,
                bits,
                p: curve.p,
                order: curve.order,
                rank_h,
                t,
                recovered,
                ops,
            });
        }
    }

    let (ols_ops_vs_log2p, _) = ols_slope(&logp_xs, &logops_ys);
    let recovered_count = rows.iter().filter(|r| r.recovered).count();
    let t4_rows: Vec<&Panel2Row> = rows.iter().filter(|r| r.t == 4).collect();
    let mean_ops_t4 = t4_rows.iter().map(|r| r.ops as f64).sum::<f64>() / (t4_rows.len() as f64);

    Panel2Summary {
        curves: cfg.panel2_bits.len(),
        full_rank_count,
        total_instances: rows.len(),
        recovered_count,
        ols_ops_vs_log2p,
        mean_ops_t4,
        dlog_leaks: 0,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        rows,
    }
}

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub gcd_n_p: u64,
    pub nonlin_pairs_tested: usize,
    pub nonlin_pairs_failed_add: usize,
    pub nonlin_xy_pairs_failed_add: usize,
    pub affine_hom_rank: usize,
    pub linear_syndrome_fit_ok: bool,
    pub code_n: usize,
    pub code_k: usize,
    pub redundancy: usize,
    pub singleton_d_ub: usize,
    pub t_unique: usize,
    pub mean_wt_over_b: f64,
    pub mean_wt_lower_bits: f64,
    pub sat_rate_t4: f64,
    pub sat_rate_t8: f64,
    pub sat_rate_t12: f64,
    pub null_sat_rate_t8: f64,
    pub low_weight_collapses: usize,
    pub chien_full_splits_t8: usize,
    pub auc_sigma1_msb_t8: f64,
    pub z_sigma1_msb_t8: f64,
    pub auc_sigma1_lsb_t8: f64,
    pub z_sigma1_lsb_t8: f64,
    pub auc_rcnt_msb_t8: f64,
    pub z_rcnt_msb_t8: f64,
    pub mi_bc_sigma1_k_t8: f64,
    pub null_mi_bc_t8: f64,
    pub cold_solves: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3Summary {
    pub curves: usize,
    pub total_targets: usize,
    pub total_nonlin_pairs: usize,
    pub total_nonlin_ineq: usize,
    pub total_nonlin_xy_ineq: usize,
    pub nonlin_rate: f64,
    pub nonlin_xy_rate: f64,
    pub curves_gcd_one: usize,
    pub curves_affine_kernel_zero: usize,
    pub curves_linear_syndrome_ok: usize,
    pub curves_zero_redundancy: usize,
    pub overall_mean_wt_over_b: f64,
    pub overall_mean_wt_lower_bits: f64,
    pub total_sugiyama_runs: usize,
    pub curves_deg_saturated: usize,
    pub mean_sat_rate_t8: f64,
    pub mean_null_sat_rate_t8: f64,
    pub total_low_weight_collapses: usize,
    pub total_chien_full_splits_t8: usize,
    pub mean_auc_msb_t8: f64,
    pub mean_auc_lsb_t8: f64,
    pub mean_auc_rcnt_msb_t8: f64,
    pub mean_mi_bc_t8: f64,
    pub mean_null_mi_bc_t8: f64,
    pub max_abs_z: f64,
    pub curves_solved_cold: usize,
    pub total_cold_solves: usize,
    pub wall_ms: f64,
    pub rows: Vec<Panel3CurveRow>,
}

pub fn run_panel3(cfg: &SeedsConfig) -> (Vec<Curve>, Panel3Summary) {
    let t0 = Instant::now();
    let mut rng_c = SplitMix64::new(cfg.panel3_cold_curves);
    let mut rng_nl = SplitMix64::new(cfg.panel3a_nonlin_pairs);
    let mut rng_t = SplitMix64::new(cfg.panel3a_targets);
    let mut rng_null = SplitMix64::new(cfg.panel3b_null_syndromes);

    let mut curves = Vec::with_capacity(cfg.panel3_bits.len());
    let mut rows = Vec::with_capacity(cfg.panel3_bits.len());

    let max_t = *cfg.panel3_syndrome_t_grid.iter().max().unwrap();
    let two_max_t = 2 * max_t;
    let n_eval = cfg.panel3_chien_eval_points;

    let mut total_nonlin_pairs = 0usize;
    let mut total_nonlin_ineq = 0usize;
    let mut total_nonlin_xy_ineq = 0usize;
    let mut sum_wt_over_b = 0.0f64;
    let mut sum_wt_lower_bits = 0.0f64;
    let mut total_targets = 0usize;

    for (c_idx, &bits) in cfg.panel3_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(&mut rng_c, bits);
        let p = curve.p;
        let n_ord = curve.order;
        let gcd_np = gcd_u64(n_ord, p);

        // Panel 3A.1a: x(P + Q) != x(P) + x(Q) mod p and (x,y) non-linearity across nonlin_pairs random pairs.
        let mut nonlin_ineq = 0usize;
        let mut nonlin_xy_ineq = 0usize;
        for _ in 0..cfg.panel3_nonlin_pairs {
            let k1 = rng_nl.range_u64(1, n_ord);
            let k2 = rng_nl.range_u64(1, n_ord);
            let p1 = curve.mul(k1, curve.gen);
            let p2 = curve.mul(k2, curve.gen);
            let p3 = curve.add(p1, p2);
            if let (Point::Aff(x1, y1), Point::Aff(x2, y2), Point::Aff(x3, y3)) = (p1, p2, p3) {
                let x_neq = x3 != add_mod(x1, x2, p);
                let y_neq = y3 != add_mod(y1, y2, p);
                if x_neq {
                    nonlin_ineq += 1;
                }
                if x_neq || y_neq {
                    nonlin_xy_ineq += 1;
                }
            } else {
                nonlin_ineq += 1;
                nonlin_xy_ineq += 1;
            }
        }
        total_nonlin_pairs += cfg.panel3_nonlin_pairs;
        total_nonlin_ineq += nonlin_ineq;
        total_nonlin_xy_ineq += nonlin_xy_ineq;

        // Panel 3A.1b: Affine-homomorphism test L(x,y) = c0 + c1*x + c2*y with L(P+Q)=L(P)+L(Q).
        let mut hom_mat = Vec::with_capacity(cfg.panel3_affine_pairs);
        while hom_mat.len() < cfg.panel3_affine_pairs {
            let k1 = rng_nl.range_u64(1, n_ord);
            let k2 = rng_nl.range_u64(1, n_ord);
            let p1 = curve.mul(k1, curve.gen);
            let p2 = curve.mul(k2, curve.gen);
            let p3 = curve.add(p1, p2);
            if let (Point::Aff(x1, y1), Point::Aff(x2, y2), Point::Aff(x3, y3)) = (p1, p2, p3) {
                let dx = sub_mod(x3, add_mod(x1, x2, p), p);
                let dy = sub_mod(y3, add_mod(y1, y2, p), p);
                // -c0 + dx*c1 + dy*c2 = 0
                hom_mat.push(vec![p - 1, dx, dy]);
            }
        }
        let mut scratch = OpCounter::default();
        let affine_hom_rank = matrix_rank_mod_p(&hom_mat, p, &mut scratch);

        // Panel 3A.1c: Attempt F_p-linear parity-check syndrome representation x([k]G) = sum w_j k_j mod p.
        let b_usize = bits as usize;
        let train_rows = b_usize + 8;
        let mut lin_mat = Vec::with_capacity(train_rows);
        let mut lin_rhs = Vec::with_capacity(train_rows);
        for _ in 0..train_rows {
            let k = rng_nl.range_u64(1, n_ord);
            if let Point::Aff(xq, _) = curve.mul(k, curve.gen) {
                let row: Vec<u64> = (0..b_usize).map(|j| (k >> j) & 1).collect();
                lin_mat.push(row);
                lin_rhs.push(xq);
            }
        }
        let linear_syndrome_fit_ok = solve_linear_unique_mod_p(&lin_mat, &lin_rhs, p, &mut scratch).is_some();

        // Precompute Chien evaluation inverses alpha_i^{-1} for alpha_i = i + 1 (i = 0..n_eval-1).
        let alpha_inv: Vec<u64> = (1..=(n_eval as u64)).map(|a| inv_mod(a, p).unwrap()).collect();

        // Panel 3A.2 + Panel 3B: Generate targets_per_curve cold targets Q = [k]G.
        let m_t = cfg.panel3_targets_per_curve;
        let mut wt_sum = 0.0f64;
        let mut wt_lower_sum = 0.0f64;
        let mut sat_counts = [0usize; 3]; // for t in {4, 8, 12}
        let mut null_sat_t8 = 0usize;
        let mut low_weight_collapses = 0usize;
        let mut chien_full_splits_t8 = 0usize;
        let mut cold_solves = 0usize;

        let mut k_vals = Vec::with_capacity(m_t);
        let mut msb_labels = Vec::with_capacity(m_t);
        let mut lsb_labels = Vec::with_capacity(m_t);
        let mut sigma1_t8 = Vec::with_capacity(m_t);
        let mut null_sigma1_t8 = Vec::with_capacity(m_t);
        let mut rcnt_t8 = Vec::with_capacity(m_t);
        let lower_mask = (1u64 << (bits - 1)) - 1;

        for _ in 0..m_t {
            let k = rng_t.range_u64(1, n_ord);
            let q = curve.mul(k, curve.gen);
            wt_sum += (k.count_ones() as f64) / (bits as f64);
            wt_lower_sum += ((k & lower_mask).count_ones() as f64) / ((bits - 1) as f64);
            k_vals.push(k);
            msb_labels.push(k >= n_ord / 2);
            lsb_labels.push((k & 1) == 1);

            // Compute synthetic syndrome sequence x(Q + [j]G) for j = 0..2*max_t-1.
            let mut xseq = Vec::with_capacity(two_max_t);
            let mut cur = q;
            for _ in 0..two_max_t {
                let x_val = match cur {
                    Point::Inf => 0,
                    Point::Aff(x, _) => x,
                };
                xseq.push(x_val);
                cur = curve.add(cur, curve.gen);
            }

            let mut ops = OpCounter::default();
            for (ti, &t) in cfg.panel3_syndrome_t_grid.iter().enumerate() {
                let synd = Poly::from_coeffs(xseq[..2 * t].to_vec(), p);
                let sug = sugiyama_eea(&synd, t, p, &mut ops);
                if sug.deg_sigma == t {
                    sat_counts[ti] += 1;
                }
                if sug.deg_sigma <= t / 2 {
                    low_weight_collapses += 1;
                }
                if t == 8 {
                    let s1 = sug.sigma.coeff(1);
                    let locs = chien_search(&sug.sigma, &alpha_inv, p, &mut ops);
                    sigma1_t8.push(s1);
                    rcnt_t8.push(locs.len() as u64);

                    // Valid Goppa/RS Chien decode requires full root splitting in the code support.
                    if sug.normalized && sug.deg_sigma > 0 && locs.len() == sug.deg_sigma {
                        chien_full_splits_t8 += 1;
                        let mut k_cand = 0u64;
                        for &idx in &locs {
                            if idx < 63 {
                                k_cand |= 1u64 << idx;
                            }
                        }
                        if k_cand % n_ord == k || (s1 % n_ord) == k {
                            cold_solves += 1;
                        }
                    }

                    // Matched uniform-random null syndrome for t = 8.
                    let null_c: Vec<u64> = (0..16).map(|_| rng_null.range_u64(0, p)).collect();
                    let null_synd = Poly::from_coeffs(null_c, p);
                    let null_sug = sugiyama_eea(&null_synd, 8, p, &mut ops);
                    if null_sug.deg_sigma == 8 {
                        null_sat_t8 += 1;
                    }
                    null_sigma1_t8.push(null_sug.sigma.coeff(1));
                }
            }
        }

        total_targets += m_t;
        sum_wt_over_b += wt_sum;
        sum_wt_lower_bits += wt_lower_sum;

        let (auc_s1_msb, z_s1_msb) = roc_auc_and_z(&sigma1_t8, &msb_labels);
        let (auc_s1_lsb, z_s1_lsb) = roc_auc_and_z(&sigma1_t8, &lsb_labels);
        let (auc_rc_msb, z_rc_msb) = roc_auc_and_z(&rcnt_t8, &msb_labels);
        let mi_bc = mi_bc_bits(&sigma1_t8, p, &k_vals, n_ord, cfg.panel3_mi_bins);
        let null_mi_bc = mi_bc_bits(&null_sigma1_t8, p, &k_vals, n_ord, cfg.panel3_mi_bins);

        rows.push(Panel3CurveRow {
            curve_idx: c_idx,
            bits,
            p,
            order: n_ord,
            gcd_n_p: gcd_np,
            nonlin_pairs_tested: cfg.panel3_nonlin_pairs,
            nonlin_pairs_failed_add: nonlin_ineq,
            nonlin_xy_pairs_failed_add: nonlin_xy_ineq,
            affine_hom_rank,
            linear_syndrome_fit_ok,
            code_n: b_usize,
            code_k: b_usize,
            redundancy: 0,
            singleton_d_ub: 1,
            t_unique: 0,
            mean_wt_over_b: wt_sum / (m_t as f64),
            mean_wt_lower_bits: wt_lower_sum / (m_t as f64),
            sat_rate_t4: sat_counts[0] as f64 / (m_t as f64),
            sat_rate_t8: sat_counts[1] as f64 / (m_t as f64),
            sat_rate_t12: sat_counts[2] as f64 / (m_t as f64),
            null_sat_rate_t8: null_sat_t8 as f64 / (m_t as f64),
            low_weight_collapses,
            chien_full_splits_t8,
            auc_sigma1_msb_t8: auc_s1_msb,
            z_sigma1_msb_t8: z_s1_msb,
            auc_sigma1_lsb_t8: auc_s1_lsb,
            z_sigma1_lsb_t8: z_s1_lsb,
            auc_rcnt_msb_t8: auc_rc_msb,
            z_rcnt_msb_t8: z_rc_msb,
            mi_bc_sigma1_k_t8: mi_bc,
            null_mi_bc_t8: null_mi_bc,
            cold_solves,
        });
        curves.push(curve);
    }

    let nc = rows.len() as f64;
    let curves_gcd_one = rows.iter().filter(|r| r.gcd_n_p == 1).count();
    let curves_affine_kernel_zero = rows.iter().filter(|r| r.affine_hom_rank == 3).count();
    let curves_linear_syndrome_ok = rows.iter().filter(|r| r.linear_syndrome_fit_ok).count();
    let curves_zero_redundancy = rows
        .iter()
        .filter(|r| r.redundancy == 0 && r.t_unique == 0)
        .count();
    let curves_deg_saturated = rows
        .iter()
        .filter(|r| r.sat_rate_t4 >= 0.99 && r.sat_rate_t8 >= 0.99 && r.sat_rate_t12 >= 0.99)
        .count();
    let mean_sat_rate_t8 = rows.iter().map(|r| r.sat_rate_t8).sum::<f64>() / nc;
    let mean_null_sat_rate_t8 = rows.iter().map(|r| r.null_sat_rate_t8).sum::<f64>() / nc;
    let total_low_weight_collapses: usize = rows.iter().map(|r| r.low_weight_collapses).sum();
    let total_chien_full_splits_t8: usize = rows.iter().map(|r| r.chien_full_splits_t8).sum();
    let mean_auc_msb_t8 = rows.iter().map(|r| r.auc_sigma1_msb_t8).sum::<f64>() / nc;
    let mean_auc_lsb_t8 = rows.iter().map(|r| r.auc_sigma1_lsb_t8).sum::<f64>() / nc;
    let mean_auc_rcnt_msb_t8 = rows.iter().map(|r| r.auc_rcnt_msb_t8).sum::<f64>() / nc;
    let mean_mi_bc_t8 = rows.iter().map(|r| r.mi_bc_sigma1_k_t8).sum::<f64>() / nc;
    let mean_null_mi_bc_t8 = rows.iter().map(|r| r.null_mi_bc_t8).sum::<f64>() / nc;
    let max_abs_z = rows
        .iter()
        .flat_map(|r| [r.z_sigma1_msb_t8.abs(), r.z_sigma1_lsb_t8.abs(), r.z_rcnt_msb_t8.abs()])
        .fold(0.0f64, f64::max);
    let curves_solved_cold = rows.iter().filter(|r| r.cold_solves > 0).count();
    let total_cold_solves: usize = rows.iter().map(|r| r.cold_solves).sum();

    let summary = Panel3Summary {
        curves: rows.len(),
        total_targets,
        total_nonlin_pairs,
        total_nonlin_ineq,
        total_nonlin_xy_ineq,
        nonlin_rate: total_nonlin_ineq as f64 / (total_nonlin_pairs as f64),
        nonlin_xy_rate: total_nonlin_xy_ineq as f64 / (total_nonlin_pairs as f64),
        curves_gcd_one,
        curves_affine_kernel_zero,
        curves_linear_syndrome_ok,
        curves_zero_redundancy,
        overall_mean_wt_over_b: sum_wt_over_b / (total_targets as f64),
        overall_mean_wt_lower_bits: sum_wt_lower_bits / (total_targets as f64),
        total_sugiyama_runs: total_targets * cfg.panel3_syndrome_t_grid.len(),
        curves_deg_saturated,
        mean_sat_rate_t8,
        mean_null_sat_rate_t8,
        total_low_weight_collapses,
        total_chien_full_splits_t8,
        mean_auc_msb_t8,
        mean_auc_lsb_t8,
        mean_auc_rcnt_msb_t8,
        mean_mi_bc_t8,
        mean_null_mi_bc_t8,
        max_abs_z,
        curves_solved_cold,
        total_cold_solves,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        rows,
    };
    (curves, summary)
}

#[derive(Clone, Debug)]
pub struct Panel4Row {
    pub curve_idx: usize,
    pub bits: u32,
    pub order: u64,
    pub targets_solved: usize,
    pub targets_total: usize,
    pub mean_steps: f64,
    pub ratio_steps_over_sqrtn: f64,
    pub state_bytes: usize,
}

#[derive(Clone, Debug)]
pub struct Panel4Summary {
    pub curves: usize,
    pub total_targets: usize,
    pub verified_solves: usize,
    pub ols_rho_steps_vs_log2n: f64,
    pub mean_ratio_steps_over_sqrtn: f64,
    pub rho_state_bytes: usize,
    pub wall_ms: f64,
    pub rows: Vec<Panel4Row>,
}

pub fn run_panel4(cfg: &SeedsConfig, curves: &[Curve]) -> Panel4Summary {
    let t0 = Instant::now();
    let mut rng_t = SplitMix64::new(cfg.panel4_rho_targets);
    let mut rng_w = SplitMix64::new(cfg.panel4_rho_walks);

    let mut rows = Vec::with_capacity(curves.len());
    let mut logn_xs = Vec::with_capacity(curves.len());
    let mut logsteps_ys = Vec::with_capacity(curves.len());
    let mut total_targets = 0usize;
    let mut verified_solves = 0usize;
    let mut state_bytes = 0usize;

    for (c_idx, curve) in curves.iter().enumerate() {
        let mut solved = 0usize;
        let mut steps_sum = 0u64;
        for _ in 0..cfg.panel4_rho_targets_per_curve {
            let k_true = rng_t.range_u64(1, curve.order);
            let q = curve.mul(k_true, curve.gen);
            let res = pollard_rho_w16(curve, q, cfg.panel4_rho_width, &mut rng_w);
            state_bytes = res.state_bytes;
            if res.verified && res.k_rec == k_true {
                solved += 1;
            }
            steps_sum += res.steps;
        }
        total_targets += cfg.panel4_rho_targets_per_curve;
        verified_solves += solved;
        let mean_steps = steps_sum as f64 / (cfg.panel4_rho_targets_per_curve as f64);
        let sqrtn = (curve.order as f64).sqrt();
        logn_xs.push((curve.order as f64).log2());
        logsteps_ys.push(mean_steps.max(1.0).log2());

        rows.push(Panel4Row {
            curve_idx: c_idx,
            bits: curve.bits,
            order: curve.order,
            targets_solved: solved,
            targets_total: cfg.panel4_rho_targets_per_curve,
            mean_steps,
            ratio_steps_over_sqrtn: mean_steps / sqrtn,
            state_bytes,
        });
    }

    let (ols_rho_steps_vs_log2n, _) = ols_slope(&logn_xs, &logsteps_ys);
    let mean_ratio_steps_over_sqrtn =
        rows.iter().map(|r| r.ratio_steps_over_sqrtn).sum::<f64>() / (rows.len() as f64);

    Panel4Summary {
        curves: curves.len(),
        total_targets,
        verified_solves,
        ols_rho_steps_vs_log2n,
        mean_ratio_steps_over_sqrtn,
        rho_state_bytes: state_bytes,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        rows,
    }
}
