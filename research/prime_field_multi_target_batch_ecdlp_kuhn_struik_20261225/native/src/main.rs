#![forbid(unsafe_code)]

mod ec;
mod prng;
mod solvers;
mod stats;

use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use ec::{generate_prime_order_curve, inv_mod, mul_mod, sub_mod, Curve, Point};
use prng::{SeedsConfig, SplitMix64};
use solvers::{
    solve_batch_bsgs, solve_multi_target_dp_rho, solve_self_shifted_single_target,
    solve_single_target_rho_o1,
};
use stats::{mean, mi_bc_bits, ols_fit, roc_auc_and_z, welch_z};

struct Panel1Row {
    curve_id: usize,
    bits: u32,
    p: u64,
    n: u64,
    batch_t: usize,
    total_ops: u64,
    amortized_ops: f64,
    first_solve_total_ops: u64,
    first_solve_rounds: u64,
    verified: usize,
    dp_entries: usize,
}

struct Panel2Row {
    curve_id: usize,
    bits: u32,
    p: u64,
    n: u64,
    batch_t: usize,
    baby_size: u64,
    total_ops: u64,
    amortized_ops: f64,
    ratio_to_sqrt_tn: f64,
    verified: usize,
}

struct Panel3aRow {
    bits: u32,
    n: u64,
    num_shifts: usize,
    shift_ops: u64,
    total_ops: u64,
}

struct Panel3bCurveRow {
    curve_id: usize,
    bits: u32,
    p: u64,
    n: u64,
    pair_count: usize,
    mean_auc: f64,
    max_abs_z: f64,
    mean_mi_bc: f64,
    max_mi_bc: f64,
    leaked: bool,
    pos_ctrl_auc: f64,
    pos_ctrl_z: f64,
    pos_ctrl_mi_bc: f64,
}

struct Panel4SingleRow {
    curve_id: usize,
    bits: u32,
    n: u64,
    target_idx: usize,
    ops: u64,
    verified: bool,
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.0".to_string()
    }
}

fn run_experiment(cfg: &SeedsConfig) -> String {
    let t_start = Instant::now();

    // =========================================================================
    // PANEL 1: Multi-Target Oorschot-Wiener / Kuhn-Struik Batch DP Pollard Rho
    // =========================================================================
    let mut rng_p1_curves = SplitMix64::new(cfg.stream("panel1_curves"));
    let mut rng_p1_targets = SplitMix64::new(cfg.stream("panel1_targets"));
    let mut rng_p1_walks = SplitMix64::new(cfg.stream("panel1_walks"));

    let p1_curves: Vec<Curve> = cfg
        .panel1_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p1_curves))
        .collect();

    let mut p1_rows = Vec::new();
    let mut p1_total_targets = 0usize;
    let mut p1_total_verified = 0usize;

    for (cid, curve) in p1_curves.iter().enumerate() {
        for &batch_t in &cfg.panel1_batches {
            let mut targets = Vec::with_capacity(batch_t);
            for _ in 0..batch_t {
                let k = rng_p1_targets.gen_nonzero_mod(curve.n);
                targets.push(curve.scalar_mul(k, curve.g));
            }
            let res = solve_multi_target_dp_rho(
                curve,
                &targets,
                cfg.panel1_step_table,
                &mut rng_p1_walks,
            );
            p1_total_targets += batch_t;
            p1_total_verified += res.verified_count;
            p1_rows.push(Panel1Row {
                curve_id: cid,
                bits: curve.bits,
                p: curve.p,
                n: curve.n,
                batch_t,
                total_ops: res.total_ops,
                amortized_ops: (res.total_ops as f64) / (batch_t as f64),
                first_solve_total_ops: res.first_solve_total_ops,
                first_solve_rounds: res.first_solve_rounds,
                verified: res.verified_count,
                dp_entries: res.dp_table_entries,
            });
        }
    }

    // Panel 1 scaling summaries
    let mut p1_by_t: BTreeMap<usize, Vec<&Panel1Row>> = BTreeMap::new();
    for r in &p1_rows {
        p1_by_t.entry(r.batch_t).or_default().push(r);
    }

    // Pooled OLS in log2(T) controlling for curve by normalizing W_tot / sqrt(N)
    let p1_log_t: Vec<f64> = p1_rows.iter().map(|r| (r.batch_t as f64).log2()).collect();
    let p1_log_w_norm: Vec<f64> = p1_rows
        .iter()
        .map(|r| ((r.total_ops as f64) / (r.n as f64).sqrt()).log2())
        .collect();
    let p1_log_amort_norm: Vec<f64> = p1_rows
        .iter()
        .map(|r| (r.amortized_ops / (r.n as f64).sqrt()).log2())
        .collect();
    let p1_log_rfirst_norm: Vec<f64> = p1_rows
        .iter()
        .map(|r| ((r.first_solve_rounds as f64) / (r.n as f64).sqrt()).log2())
        .collect();
    let p1_ols_tot_vs_t = ols_fit(&p1_log_t, &p1_log_w_norm);
    let p1_ols_amort_vs_t = ols_fit(&p1_log_t, &p1_log_amort_norm);
    let p1_ols_rfirst_vs_t = ols_fit(&p1_log_t, &p1_log_rfirst_norm);

    // OLS in log2(N) for T=1 and T=64 (and pooled normalized by sqrt(T))
    let p1_log_n_all: Vec<f64> = p1_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let p1_log_w_div_sqrtt: Vec<f64> = p1_rows
        .iter()
        .map(|r| ((r.total_ops as f64) / (r.batch_t as f64).sqrt()).log2())
        .collect();
    let p1_ols_tot_vs_n = ols_fit(&p1_log_n_all, &p1_log_w_div_sqrtt);

    let p1_t64_rows = &p1_by_t[&64];
    let p1_t64_log_n: Vec<f64> = p1_t64_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let p1_t64_log_w: Vec<f64> = p1_t64_rows
        .iter()
        .map(|r| (r.total_ops as f64).log2())
        .collect();
    let p1_t64_ols_vs_n = ols_fit(&p1_t64_log_n, &p1_t64_log_w);

    let base_amort_t1 = mean(
        &p1_by_t[&1]
            .iter()
            .map(|r| r.amortized_ops / (r.n as f64).sqrt())
            .collect::<Vec<_>>(),
    );
    let speedup_t4 = base_amort_t1
        / mean(
            &p1_by_t[&4]
                .iter()
                .map(|r| r.amortized_ops / (r.n as f64).sqrt())
                .collect::<Vec<_>>(),
        );
    let speedup_t16 = base_amort_t1
        / mean(
            &p1_by_t[&16]
                .iter()
                .map(|r| r.amortized_ops / (r.n as f64).sqrt())
                .collect::<Vec<_>>(),
        );
    let speedup_t64 = base_amort_t1
        / mean(
            &p1_by_t[&64]
                .iter()
                .map(|r| r.amortized_ops / (r.n as f64).sqrt())
                .collect::<Vec<_>>(),
        );

    // =========================================================================
    // PANEL 2: Exact Batch BSGS (B = ceil(sqrt(T * N)))
    // =========================================================================
    let mut rng_p2_curves = SplitMix64::new(cfg.stream("panel2_curves"));
    let mut rng_p2_targets = SplitMix64::new(cfg.stream("panel2_targets"));
    let p2_curves: Vec<Curve> = cfg
        .panel2_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p2_curves))
        .collect();

    let mut p2_rows = Vec::new();
    let mut p2_total_targets = 0usize;
    let mut p2_total_verified = 0usize;
    let mut p2_max_ratio_to_sqrt_tn = 0.0f64;

    for (cid, curve) in p2_curves.iter().enumerate() {
        for &batch_t in &cfg.panel2_batches {
            let mut targets = Vec::with_capacity(batch_t);
            for _ in 0..batch_t {
                let k = rng_p2_targets.gen_nonzero_mod(curve.n);
                targets.push(curve.scalar_mul(k, curve.g));
            }
            let res = solve_batch_bsgs(curve, &targets);
            let denom = ((batch_t as f64) * (curve.n as f64)).sqrt();
            let ratio = (res.total_ops as f64) / denom;
            if ratio > p2_max_ratio_to_sqrt_tn {
                p2_max_ratio_to_sqrt_tn = ratio;
            }
            p2_total_targets += batch_t;
            p2_total_verified += res.verified_count;
            p2_rows.push(Panel2Row {
                curve_id: cid,
                bits: curve.bits,
                p: curve.p,
                n: curve.n,
                batch_t,
                baby_size: res.baby_size,
                total_ops: res.total_ops,
                amortized_ops: (res.total_ops as f64) / (batch_t as f64),
                ratio_to_sqrt_tn: ratio,
                verified: res.verified_count,
            });
        }
    }

    let p2_log_t: Vec<f64> = p2_rows.iter().map(|r| (r.batch_t as f64).log2()).collect();
    let p2_log_w_norm: Vec<f64> = p2_rows
        .iter()
        .map(|r| ((r.total_ops as f64) / (r.n as f64).sqrt()).log2())
        .collect();
    let p2_log_n: Vec<f64> = p2_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let p2_log_w_div_sqrtt: Vec<f64> = p2_rows
        .iter()
        .map(|r| ((r.total_ops as f64) / (r.batch_t as f64).sqrt()).log2())
        .collect();
    let p2_ols_tot_vs_t = ols_fit(&p2_log_t, &p2_log_w_norm);
    let p2_ols_tot_vs_n = ols_fit(&p2_log_n, &p2_log_w_div_sqrtt);
    let p2_mean_ratio = mean(&p2_rows.iter().map(|r| r.ratio_to_sqrt_tn).collect::<Vec<_>>());

    // =========================================================================
    // PANEL 3A: Refutation of Self-Shifted Single-Target Fallacy Q_i = Q + [r_i]G
    // =========================================================================
    let mut rng_p3_curves = SplitMix64::new(cfg.stream("panel3a_curves"));
    let mut rng_p3_targets = SplitMix64::new(cfg.stream("panel3a_targets"));
    let mut rng_p3_walks = SplitMix64::new(cfg.stream("panel3a_walks"));

    let p3_curves: Vec<Curve> = cfg
        .panel3a_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p3_curves))
        .collect();

    // Pre-draw the exact 28 * 4 = 112 cold targets shared by Panel 3A and Panel 4.
    let mut p3_targets: Vec<Vec<(u64, Point)>> = Vec::with_capacity(p3_curves.len());
    for curve in &p3_curves {
        let mut ts = Vec::with_capacity(cfg.panel3a_targets_per_curve);
        for _ in 0..cfg.panel3a_targets_per_curve {
            let k = rng_p3_targets.gen_nonzero_mod(curve.n);
            ts.push((k, curve.scalar_mul(k, curve.g)));
        }
        p3_targets.push(ts);
    }

    let mut p3a_rows = Vec::new();
    let mut p3a_total_solves = 0usize;
    let mut p3a_total_verified = 0usize;

    for (cid, curve) in p3_curves.iter().enumerate() {
        for &(_, q) in &p3_targets[cid] {
            for &num_shifts in &cfg.panel3a_shifts {
                let res = solve_self_shifted_single_target(
                    curve,
                    q,
                    num_shifts,
                    cfg.panel3a_step_table,
                    &mut rng_p3_walks,
                );
                p3a_total_solves += 1;
                if res.verified {
                    p3a_total_verified += 1;
                }
                p3a_rows.push(Panel3aRow {
                    bits: curve.bits,
                    n: curve.n,
                    num_shifts,
                    shift_ops: res.shift_ops,
                    total_ops: res.total_ops,
                });
            }
        }
    }

    // Group Panel 3A normalized work W_tot / sqrt(N) by num_shifts and by (bits, num_shifts)
    let mut p3a_by_t: BTreeMap<usize, Vec<&Panel3aRow>> = BTreeMap::new();
    let mut p3a_by_bt: BTreeMap<(u32, usize), Vec<&Panel3aRow>> = BTreeMap::new();
    for r in &p3a_rows {
        p3a_by_t.entry(r.num_shifts).or_default().push(r);
        p3a_by_bt.entry((r.bits, r.num_shifts)).or_default().push(r);
    }

    let p3a_t1_norm: Vec<f64> = p3a_by_t[&1]
        .iter()
        .map(|r| (r.total_ops as f64) / (r.n as f64).sqrt())
        .collect();

    // Check max |Welch Z| across all regimes where T <= sqrt(N)
    let mut p3a_max_abs_welch_z_sub_sqrt = 0.0f64;
    let mut p3a_cell_stats = Vec::new();
    for &b in &[12u32, 14, 16, 18] {
        let base_vals: Vec<f64> = p3a_by_bt[&(b, 1)]
            .iter()
            .map(|r| (r.total_ops as f64) / (r.n as f64).sqrt())
            .collect();
        let base_mean_ops = mean(
            &p3a_by_bt[&(b, 1)]
                .iter()
                .map(|r| r.total_ops as f64)
                .collect::<Vec<_>>(),
        );
        let mean_sqrt_n = mean(
            &p3a_by_bt[&(b, 1)]
                .iter()
                .map(|r| (r.n as f64).sqrt())
                .collect::<Vec<_>>(),
        );
        for &t_sh in &cfg.panel3a_shifts {
            let rows = &p3a_by_bt[&(b, t_sh)];
            let vals: Vec<f64> = rows
                .iter()
                .map(|r| (r.total_ops as f64) / (r.n as f64).sqrt())
                .collect();
            let mean_ops = mean(&rows.iter().map(|r| r.total_ops as f64).collect::<Vec<_>>());
            let mean_shift = mean(&rows.iter().map(|r| r.shift_ops as f64).collect::<Vec<_>>());
            let wz = if t_sh == 1 {
                0.0
            } else {
                welch_z(&vals, &base_vals)
            };
            let below_sqrt = (t_sh as f64) <= mean_sqrt_n;
            if below_sqrt && t_sh > 1 && wz.abs() > p3a_max_abs_welch_z_sub_sqrt {
                p3a_max_abs_welch_z_sub_sqrt = wz.abs();
            }
            p3a_cell_stats.push((
                b,
                t_sh,
                mean_ops,
                mean_shift,
                mean_ops / base_mean_ops,
                wz,
                below_sqrt,
            ));
        }
    }

    // Pooled Welch Z for T=4, 16, 64, 256 vs T=1 (excluding T > sqrt(N) for sub-sqrt summary)
    let mut p3a_pooled_by_t = Vec::new();
    for &t_sh in &cfg.panel3a_shifts {
        let rows = &p3a_by_t[&t_sh];
        let norm_vals: Vec<f64> = rows
            .iter()
            .map(|r| (r.total_ops as f64) / (r.n as f64).sqrt())
            .collect();
        let log_n: Vec<f64> = rows.iter().map(|r| (r.n as f64).log2()).collect();
        let log_w: Vec<f64> = rows.iter().map(|r| (r.total_ops as f64).log2()).collect();
        let fit = ols_fit(&log_n, &log_w);
        let wz = if t_sh == 1 {
            0.0
        } else {
            welch_z(&norm_vals, &p3a_t1_norm)
        };
        let ratio = mean(&norm_vals) / mean(&p3a_t1_norm);
        p3a_pooled_by_t.push((t_sh, mean(&norm_vals), ratio, wz, fit.slope, fit.se_slope));
    }

    let p3a_12b_t256_row = p3a_cell_stats
        .iter()
        .find(|&&(b, t_sh, ..)| b == 12 && t_sh == 256)
        .expect("12b T=256 cell");

    // =========================================================================
    // PANEL 3B: Cold E(F_p) Pairwise Difference & Cross-Target Leakage Wall
    // =========================================================================
    let mut rng_p3b = SplitMix64::new(cfg.stream("panel3b_targets"));
    let mut p3b_rows = Vec::new();
    let mut p3b_total_targets = 0usize;
    let mut p3b_total_pairs = 0usize;
    let mut p3b_all_aucs = Vec::new();
    let mut p3b_all_mis = Vec::new();
    let mut p3b_max_abs_z_global = 0.0f64;
    let mut p3b_leaked_curves = 0usize;
    let mut p3b_pos_aucs = Vec::new();
    let mut p3b_pos_zs = Vec::new();
    let mut p3b_pos_mis = Vec::new();

    for (cid, curve) in p3_curves.iter().enumerate() {
        let t_cnt = cfg.panel3b_targets_per_curve;
        let mut ks = Vec::with_capacity(t_cnt);
        let mut qs = Vec::with_capacity(t_cnt);
        let mut xs = Vec::with_capacity(t_cnt);
        for _ in 0..t_cnt {
            let k = rng_p3b.gen_nonzero_mod(curve.n);
            let q = curve.scalar_mul(k, curve.g);
            let x = match q {
                Point::Affine(xv, _) => xv,
                Point::Inf => 0,
            };
            ks.push(k);
            qs.push(q);
            xs.push(x);
        }
        p3b_total_targets += t_cnt;

        let pair_cnt = t_cnt * (t_cnt - 1) / 2;
        p3b_total_pairs += pair_cnt;

        let mut f_diff = Vec::with_capacity(pair_cnt);
        let mut f_ratio = Vec::with_capacity(pair_cnt);
        let mut f_ptdiff = Vec::with_capacity(pair_cnt);
        let mut f_pos_add = Vec::with_capacity(pair_cnt);
        let mut y_dk_half = Vec::with_capacity(pair_cnt);
        let mut y_xor_lsb = Vec::with_capacity(pair_cnt);

        for i in 0..t_cnt {
            for j in (i + 1)..t_cnt {
                f_diff.push(sub_mod(xs[i], xs[j], curve.p));
                let ratio_val = match inv_mod(xs[j], curve.p) {
                    Some(inv_xj) => mul_mod(xs[i], inv_xj, curve.p),
                    None => 0,
                };
                f_ratio.push(ratio_val);
                let pd = curve.sub(qs[i], qs[j]);
                let pdx = match pd {
                    Point::Affine(xv, _) => xv,
                    Point::Inf => 0,
                };
                f_ptdiff.push(pdx);

                let dk = sub_mod(ks[i], ks[j], curve.n);
                // Positive control: additive-group public encoding Q_i = k_i mod N directly
                f_pos_add.push(dk);
                y_dk_half.push(u8::from(dk < curve.n / 2));
                y_xor_lsb.push(((ks[i] ^ ks[j]) & 1) as u8);
            }
        }

        let mut curve_aucs = Vec::with_capacity(6);
        let mut curve_mis = Vec::with_capacity(6);
        let mut curve_max_z = 0.0f64;

        for feat in [&f_diff, &f_ratio, &f_ptdiff] {
            for lab in [&y_dk_half, &y_xor_lsb] {
                let (auc, z) = roc_auc_and_z(feat, lab);
                let mi = mi_bc_bits(feat, lab, curve.p, cfg.panel3b_mi_bins);
                curve_aucs.push(auc);
                curve_mis.push(mi);
                p3b_all_aucs.push(auc);
                p3b_all_mis.push(mi);
                if z.abs() > curve_max_z {
                    curve_max_z = z.abs();
                }
            }
        }
        if curve_max_z > p3b_max_abs_z_global {
            p3b_max_abs_z_global = curve_max_z;
        }
        let leaked = curve_max_z >= 3.5;
        if leaked {
            p3b_leaked_curves += 1;
        }

        // Additive-group positive control on dk_half (y_dk_half == 1 iff dk < N/2, so invert sign for AUC >= 0.99)
        let (pos_auc_raw, pos_z_raw) = roc_auc_and_z(&f_pos_add, &y_dk_half);
        let pos_auc = pos_auc_raw.max(1.0 - pos_auc_raw);
        let pos_z = pos_z_raw.abs();
        let pos_mi = mi_bc_bits(&f_pos_add, &y_dk_half, curve.n, cfg.panel3b_mi_bins);
        p3b_pos_aucs.push(pos_auc);
        p3b_pos_zs.push(pos_z);
        p3b_pos_mis.push(pos_mi);

        p3b_rows.push(Panel3bCurveRow {
            curve_id: cid,
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            pair_count: pair_cnt,
            mean_auc: mean(&curve_aucs),
            max_abs_z: curve_max_z,
            mean_mi_bc: mean(&curve_mis),
            max_mi_bc: curve_mis.iter().copied().fold(0.0f64, f64::max),
            leaked,
            pos_ctrl_auc: pos_auc,
            pos_ctrl_z: pos_z,
            pos_ctrl_mi_bc: pos_mi,
        });
    }

    // =========================================================================
    // PANEL 4: Single-Target W=16 O(1)-RAM Negation Pollard Rho (112/112)
    // =========================================================================
    let mut rng_p4 = SplitMix64::new(cfg.stream("panel4_rho_walks"));
    let mut p4_rows = Vec::new();
    let mut p4_verified = 0usize;
    for (cid, curve) in p3_curves.iter().enumerate() {
        for (tidx, &(_, q)) in p3_targets[cid]
            .iter()
            .take(cfg.panel4_targets_per_curve)
            .enumerate()
        {
            let res = solve_single_target_rho_o1(curve, q, cfg.panel4_rho_width, &mut rng_p4);
            if res.verified {
                p4_verified += 1;
            }
            p4_rows.push(Panel4SingleRow {
                curve_id: cid,
                bits: curve.bits,
                n: curve.n,
                target_idx: tidx,
                ops: res.ops,
                verified: res.verified,
            });
        }
    }

    let p4_log_n: Vec<f64> = p4_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let p4_log_ops: Vec<f64> = p4_rows.iter().map(|r| (r.ops as f64).log2()).collect();
    let p4_rho_ols = ols_fit(&p4_log_n, &p4_log_ops);
    let p4_mean_ops_over_sqrtn = mean(
        &p4_rows
            .iter()
            .map(|r| (r.ops as f64) / (r.n as f64).sqrt())
            .collect::<Vec<_>>(),
    );

    let elapsed_ms = t_start.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // Serialize clean structured JSON
    // =========================================================================
    let mut out = String::with_capacity(131_072);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-MULTI-TARGET-BATCH-ECDLP-KUHN-STRUIK-20261225\",\n");
    out.push_str("  \"experiment_id\": \"EXP-PBAT-001\",\n");
    out.push_str(&format!("  \"wall_ms\": {},\n", fmt_f64(elapsed_ms)));

    // Panel 1 summary
    out.push_str("  \"panel1_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p1_curves.len()));
    out.push_str(&format!("    \"total_targets\": {p1_total_targets},\n"));
    out.push_str(&format!("    \"total_verified\": {p1_total_verified},\n"));
    out.push_str(&format!(
        "    \"ols_tot_vs_log2_t\": {},\n",
        fmt_f64(p1_ols_tot_vs_t.slope)
    ));
    out.push_str(&format!(
        "    \"ols_tot_vs_log2_t_se\": {},\n",
        fmt_f64(p1_ols_tot_vs_t.se_slope)
    ));
    out.push_str(&format!(
        "    \"ols_amort_vs_log2_t\": {},\n",
        fmt_f64(p1_ols_amort_vs_t.slope)
    ));
    out.push_str(&format!(
        "    \"ols_amort_vs_log2_t_se\": {},\n",
        fmt_f64(p1_ols_amort_vs_t.se_slope)
    ));
    out.push_str(&format!(
        "    \"ols_tot_vs_log2_n\": {},\n",
        fmt_f64(p1_ols_tot_vs_n.slope)
    ));
    out.push_str(&format!(
        "    \"ols_tot_vs_log2_n_se\": {},\n",
        fmt_f64(p1_ols_tot_vs_n.se_slope)
    ));
    out.push_str(&format!(
        "    \"ols_t64_vs_log2_n\": {},\n",
        fmt_f64(p1_t64_ols_vs_n.slope)
    ));
    out.push_str(&format!(
        "    \"ols_rfirst_vs_log2_t\": {},\n",
        fmt_f64(p1_ols_rfirst_vs_t.slope)
    ));
    out.push_str(&format!("    \"speedup_t4\": {},\n", fmt_f64(speedup_t4)));
    out.push_str(&format!(
        "    \"speedup_t16\": {},\n",
        fmt_f64(speedup_t16)
    ));
    out.push_str(&format!(
        "    \"speedup_t64\": {},\n",
        fmt_f64(speedup_t64)
    ));
    out.push_str("    \"by_batch_t\": [\n");
    for (idx, (&t_val, rows)) in p1_by_t.iter().enumerate() {
        let mean_w_over_sqn = mean(
            &rows
                .iter()
                .map(|r| (r.total_ops as f64) / (r.n as f64).sqrt())
                .collect::<Vec<_>>(),
        );
        let mean_amort_over_sqn = mean(
            &rows
                .iter()
                .map(|r| r.amortized_ops / (r.n as f64).sqrt())
                .collect::<Vec<_>>(),
        );
        let mean_w_over_sqtn = mean(
            &rows
                .iter()
                .map(|r| (r.total_ops as f64) / ((t_val as f64) * (r.n as f64)).sqrt())
                .collect::<Vec<_>>(),
        );
        let mean_rfirst_over_sqn = mean(
            &rows
                .iter()
                .map(|r| (r.first_solve_rounds as f64) / (r.n as f64).sqrt())
                .collect::<Vec<_>>(),
        );
        let mean_wfirst_over_sqn = mean(
            &rows
                .iter()
                .map(|r| (r.first_solve_total_ops as f64) / (r.n as f64).sqrt())
                .collect::<Vec<_>>(),
        );
        let comma = if idx + 1 < p1_by_t.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"batch_t\": {t_val}, \"mean_w_over_sqrtn\": {}, \"mean_amort_over_sqrtn\": {}, \"mean_w_over_sqrt_tn\": {}, \"speedup_vs_t1\": {}, \"mean_rfirst_over_sqrtn\": {}, \"mean_wfirst_over_sqrtn\": {}}}{comma}\n",
            fmt_f64(mean_w_over_sqn),
            fmt_f64(mean_amort_over_sqn),
            fmt_f64(mean_w_over_sqtn),
            fmt_f64(base_amort_t1 / mean_amort_over_sqn),
            fmt_f64(mean_rfirst_over_sqn),
            fmt_f64(mean_wfirst_over_sqn),
        ));
    }
    out.push_str("    ]\n");
    out.push_str("  },\n");

    // Panel 2 summary
    out.push_str("  \"panel2_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p2_curves.len()));
    out.push_str(&format!("    \"total_targets\": {p2_total_targets},\n"));
    out.push_str(&format!("    \"total_verified\": {p2_total_verified},\n"));
    out.push_str(&format!(
        "    \"ols_tot_vs_log2_t\": {},\n",
        fmt_f64(p2_ols_tot_vs_t.slope)
    ));
    out.push_str(&format!(
        "    \"ols_tot_vs_log2_t_se\": {},\n",
        fmt_f64(p2_ols_tot_vs_t.se_slope)
    ));
    out.push_str(&format!(
        "    \"ols_tot_vs_log2_n\": {},\n",
        fmt_f64(p2_ols_tot_vs_n.slope)
    ));
    out.push_str(&format!(
        "    \"ols_tot_vs_log2_n_se\": {},\n",
        fmt_f64(p2_ols_tot_vs_n.se_slope)
    ));
    out.push_str(&format!(
        "    \"mean_ratio_to_sqrt_tn\": {},\n",
        fmt_f64(p2_mean_ratio)
    ));
    out.push_str(&format!(
        "    \"max_ratio_to_sqrt_tn\": {}\n",
        fmt_f64(p2_max_ratio_to_sqrt_tn)
    ));
    out.push_str("  },\n");

    // Panel 3A summary
    out.push_str("  \"panel3a_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p3_curves.len()));
    out.push_str(&format!("    \"total_solves\": {p3a_total_solves},\n"));
    out.push_str(&format!("    \"total_verified\": {p3a_total_verified},\n"));
    out.push_str(&format!(
        "    \"max_abs_welch_z_sub_sqrt\": {},\n",
        fmt_f64(p3a_max_abs_welch_z_sub_sqrt)
    ));
    out.push_str(&format!(
        "    \"degradation_12b_t256_ratio\": {},\n",
        fmt_f64(p3a_12b_t256_row.4)
    ));
    out.push_str(&format!(
        "    \"degradation_12b_t256_welch_z\": {},\n",
        fmt_f64(p3a_12b_t256_row.5)
    ));
    out.push_str("    \"pooled_by_shift\": [\n");
    for (idx, &(t_sh, mean_norm, ratio, wz, slope, se)) in p3a_pooled_by_t.iter().enumerate() {
        let comma = if idx + 1 < p3a_pooled_by_t.len() {
            ","
        } else {
            ""
        };
        out.push_str(&format!(
            "      {{\"num_shifts\": {t_sh}, \"mean_w_over_sqrtn\": {}, \"ratio_vs_t1\": {}, \"welch_z_vs_t1\": {}, \"ols_vs_log2_n\": {}, \"ols_se\": {}}}{comma}\n",
            fmt_f64(mean_norm),
            fmt_f64(ratio),
            fmt_f64(wz),
            fmt_f64(slope),
            fmt_f64(se),
        ));
    }
    out.push_str("    ],\n");
    out.push_str("    \"by_bits_and_shift\": [\n");
    for (idx, &(b, t_sh, mean_ops, mean_shift, ratio, wz, below_sqrt)) in
        p3a_cell_stats.iter().enumerate()
    {
        let comma = if idx + 1 < p3a_cell_stats.len() {
            ","
        } else {
            ""
        };
        out.push_str(&format!(
            "      {{\"bits\": {b}, \"num_shifts\": {t_sh}, \"mean_total_ops\": {}, \"mean_shift_ops\": {}, \"ratio_vs_t1\": {}, \"welch_z_vs_t1\": {}, \"t_le_sqrtn\": {below_sqrt}}}{comma}\n",
            fmt_f64(mean_ops),
            fmt_f64(mean_shift),
            fmt_f64(ratio),
            fmt_f64(wz),
        ));
    }
    out.push_str("    ]\n");
    out.push_str("  },\n");

    // Panel 3B summary
    out.push_str("  \"panel3b_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p3_curves.len()));
    out.push_str(&format!("    \"total_targets\": {p3b_total_targets},\n"));
    out.push_str(&format!("    \"total_pairs\": {p3b_total_pairs},\n"));
    out.push_str(&format!("    \"leaked_curves\": {p3b_leaked_curves},\n"));
    out.push_str(&format!(
        "    \"mean_auc\": {},\n",
        fmt_f64(mean(&p3b_all_aucs))
    ));
    out.push_str(&format!(
        "    \"mean_mi_bc_bits\": {},\n",
        fmt_f64(mean(&p3b_all_mis))
    ));
    out.push_str(&format!(
        "    \"max_mi_bc_bits\": {},\n",
        fmt_f64(p3b_all_mis.iter().copied().fold(0.0f64, f64::max))
    ));
    out.push_str(&format!(
        "    \"max_abs_z\": {},\n",
        fmt_f64(p3b_max_abs_z_global)
    ));
    out.push_str(&format!(
        "    \"pos_ctrl_mean_auc\": {},\n",
        fmt_f64(mean(&p3b_pos_aucs))
    ));
    out.push_str(&format!(
        "    \"pos_ctrl_min_z\": {},\n",
        fmt_f64(p3b_pos_zs.iter().copied().fold(f64::INFINITY, f64::min))
    ));
    out.push_str(&format!(
        "    \"pos_ctrl_mean_mi_bc_bits\": {}\n",
        fmt_f64(mean(&p3b_pos_mis))
    ));
    out.push_str("  },\n");

    // Panel 4 summary
    out.push_str("  \"panel4_summary\": {\n");
    out.push_str(&format!("    \"single_rho_trials\": {},\n", p4_rows.len()));
    out.push_str(&format!("    \"single_rho_verified\": {p4_verified},\n"));
    out.push_str(&format!(
        "    \"single_rho_ols_vs_log2_n\": {},\n",
        fmt_f64(p4_rho_ols.slope)
    ));
    out.push_str(&format!(
        "    \"single_rho_ols_se\": {},\n",
        fmt_f64(p4_rho_ols.se_slope)
    ));
    out.push_str(&format!(
        "    \"single_rho_mean_ops_over_sqrtn\": {},\n",
        fmt_f64(p4_mean_ops_over_sqrtn)
    ));
    out.push_str(&format!(
        "    \"multi_t64_speedup_vs_t1\": {},\n",
        fmt_f64(speedup_t64)
    ));
    out.push_str(&format!(
        "    \"multi_t64_ols_vs_log2_n\": {},\n",
        fmt_f64(p1_t64_ols_vs_n.slope)
    ));
    out.push_str(&format!(
        "    \"self_shift_max_abs_z_sub_sqrt\": {},\n",
        fmt_f64(p3a_max_abs_welch_z_sub_sqrt)
    ));
    out.push_str(&format!(
        "    \"self_shift_12b_t256_ratio\": {}\n",
        fmt_f64(p3a_12b_t256_row.4)
    ));
    out.push_str("  },\n");

    // Detailed row arrays for visual rendering & auditing
    out.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"curve_id\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"batch_t\": {}, \"total_ops\": {}, \"amortized_ops\": {}, \"first_solve_total_ops\": {}, \"first_solve_rounds\": {}, \"verified\": {}, \"dp_entries\": {}}}{comma}\n",
            r.curve_id, r.bits, r.p, r.n, r.batch_t, r.total_ops, fmt_f64(r.amortized_ops),
            r.first_solve_total_ops, r.first_solve_rounds, r.verified, r.dp_entries
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"curve_id\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"batch_t\": {}, \"baby_size\": {}, \"total_ops\": {}, \"amortized_ops\": {}, \"ratio_to_sqrt_tn\": {}, \"verified\": {}}}{comma}\n",
            r.curve_id, r.bits, r.p, r.n, r.batch_t, r.baby_size, r.total_ops,
            fmt_f64(r.amortized_ops), fmt_f64(r.ratio_to_sqrt_tn), r.verified
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"panel3b_curves\": [\n");
    for (idx, r) in p3b_rows.iter().enumerate() {
        let comma = if idx + 1 < p3b_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"curve_id\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"pair_count\": {}, \"mean_auc\": {}, \"max_abs_z\": {}, \"mean_mi_bc\": {}, \"max_mi_bc\": {}, \"leaked\": {}, \"pos_ctrl_auc\": {}, \"pos_ctrl_z\": {}, \"pos_ctrl_mi_bc\": {}}}{comma}\n",
            r.curve_id, r.bits, r.p, r.n, r.pair_count, fmt_f64(r.mean_auc),
            fmt_f64(r.max_abs_z), fmt_f64(r.mean_mi_bc), fmt_f64(r.max_mi_bc),
            r.leaked, fmt_f64(r.pos_ctrl_auc), fmt_f64(r.pos_ctrl_z), fmt_f64(r.pos_ctrl_mi_bc)
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"panel4_single_rho_rows\": [\n");
    for (idx, r) in p4_rows.iter().enumerate() {
        let comma = if idx + 1 < p4_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"curve_id\": {}, \"bits\": {}, \"n\": {}, \"target_idx\": {}, \"ops\": {}, \"verified\": {}}}{comma}\n",
            r.curve_id, r.bits, r.n, r.target_idx, r.ops, r.verified
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    eprintln!(
        "Wave 104B completed in {:.1} ms | P1 {}/{} (OLS_T={:.3}, OLS_N={:.3}, S64={:.2}x) | P2 {}/{} (max_ratio={:.3}) | P3A {}/{} (max|Z|_sub={:.2}, 12bT256={:.2}x) | P3B {}/{} leaked (max|Z|={:.2}, posAUC={:.4}) | P4 {}/{} (OLS_N={:.3})",
        elapsed_ms,
        p1_total_verified,
        p1_total_targets,
        p1_ols_tot_vs_t.slope,
        p1_ols_tot_vs_n.slope,
        speedup_t64,
        p2_total_verified,
        p2_total_targets,
        p2_max_ratio_to_sqrt_tn,
        p3a_total_verified,
        p3a_total_solves,
        p3a_max_abs_welch_z_sub_sqrt,
        p3a_12b_t256_row.4,
        p3b_leaked_curves,
        p3_curves.len(),
        p3b_max_abs_z_global,
        mean(&p3b_pos_aucs),
        p4_verified,
        p4_rows.len(),
        p4_rho_ols.slope,
    );

    out
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args.get(i).cloned();
            }
            "--out" => {
                i += 1;
                out_path = args.get(i).cloned();
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("usage: --seeds <SEEDS.json> --out <results.json>");
    let out_path = out_path.expect("usage: --seeds <SEEDS.json> --out <results.json>");

    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = SeedsConfig::parse(&seeds_text);
    let json_out = run_experiment(&cfg);

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output directory");
        }
    }
    fs::write(&out_path, json_out).expect("write results.json");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_curve_generation_and_group_law() {
        let mut rng = SplitMix64::new(42);
        for &bits in &[12u32, 14, 16] {
            let c = generate_prime_order_curve(bits, &mut rng);
            assert!(c.is_on_curve(c.g));
            assert_eq!(c.scalar_mul(c.n, c.g), Point::Inf);
            let k1 = rng.gen_nonzero_mod(c.n);
            let k2 = rng.gen_nonzero_mod(c.n);
            let p1 = c.scalar_mul(k1, c.g);
            let p2 = c.scalar_mul(k2, c.g);
            let p12 = c.add(p1, p2);
            let k12 = ec::add_mod(k1, k2, c.n);
            assert_eq!(p12, c.scalar_mul(k12, c.g));
        }
    }

    #[test]
    fn test_multi_target_dp_rho_exact_recovery() {
        let mut rng = SplitMix64::new(1041);
        let c = generate_prime_order_curve(14, &mut rng);
        let mut ks = Vec::new();
        let mut qs = Vec::new();
        for _ in 0..16 {
            let k = rng.gen_nonzero_mod(c.n);
            ks.push(k);
            qs.push(c.scalar_mul(k, c.g));
        }
        let res = solve_multi_target_dp_rho(&c, &qs, 16, &mut rng);
        assert_eq!(res.verified_count, 16);
        assert_eq!(res.solutions, ks);
    }

    #[test]
    fn test_batch_bsgs_exact_recovery_and_bound() {
        let mut rng = SplitMix64::new(1042);
        let c = generate_prime_order_curve(14, &mut rng);
        let mut ks = Vec::new();
        let mut qs = Vec::new();
        for _ in 0..16 {
            let k = rng.gen_nonzero_mod(c.n);
            ks.push(k);
            qs.push(c.scalar_mul(k, c.g));
        }
        let res = solve_batch_bsgs(&c, &qs);
        assert_eq!(res.verified_count, 16);
        assert_eq!(res.solutions, ks);
        let bound = 2.0 * ((16.0 * (c.n as f64)).sqrt()) + 4.0;
        assert!((res.total_ops as f64) <= bound);
    }

    #[test]
    fn test_self_shifted_and_o1_rho_exact_recovery() {
        let mut rng = SplitMix64::new(1043);
        let c = generate_prime_order_curve(14, &mut rng);
        let k = rng.gen_nonzero_mod(c.n);
        let q = c.scalar_mul(k, c.g);

        for &t_sh in &[1usize, 4, 16, 64] {
            let r = solve_self_shifted_single_target(&c, q, t_sh, 16, &mut rng);
            assert!(r.verified);
            assert_eq!(r.recovered_k, k);
            assert_eq!(r.shift_ops, (t_sh - 1) as u64);
        }

        let r_o1 = solve_single_target_rho_o1(&c, q, 16, &mut rng);
        assert!(r_o1.verified);
        assert_eq!(r_o1.recovered_k, k);
    }

    #[test]
    fn test_auc_and_mi_positive_control() {
        let feats: Vec<u64> = (0..1000).collect();
        let labels: Vec<u8> = feats.iter().map(|&x| u8::from(x >= 500)).collect();
        let (auc, z) = roc_auc_and_z(&feats, &labels);
        assert!((auc - 1.0).abs() < 1e-12);
        assert!(z > 25.0);
        let mi = mi_bc_bits(&feats, &labels, 1000, 8);
        assert!(mi > 0.95);
    }
}
