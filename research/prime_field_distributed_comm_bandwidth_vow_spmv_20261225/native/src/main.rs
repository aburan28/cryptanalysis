#![forbid(unsafe_code)]

use prime_dist_vow_spmv::{
    extrapolate_panel3, generate_prime_order_curve, mix64, ols_fit, run_dist_bsgs,
    run_dist_ic_m2_spmv, run_dist_vow_dp, CalibratedPrefactors, Curve, ExtrapRow, OlsFit,
    SimMetrics, SplitMix64,
};
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// Minimal zero-dep JSON extraction helpers for our immutable SEEDS.json
fn extract_u64(json: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + pat.len()..];
    let colon = rest.find(':').expect("colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("parse u64")
}

fn extract_u32_array(json: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + pat.len()..];
    let lb = rest.find('[').expect("[");
    let rb = rest[lb..].find(']').expect("]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("parse u32"))
            }
        })
        .collect()
}

fn extract_usize_array(json: &str, key: &str) -> Vec<usize> {
    extract_u32_array(json, key)
        .into_iter()
        .map(|v| v as usize)
        .collect()
}

fn fmt_ols_json(o: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6}}}",
        o.n, o.slope, o.intercept, o.r2, o.se_slope, o.ci_low, o.ci_high
    )
}

fn mean_f64(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        0.0
    } else {
        xs.iter().sum::<f64>() / (xs.len() as f64)
    }
}

fn mean_metrics(items: &[SimMetrics]) -> AggRow {
    let first = &items[0];
    let n = items.len();
    let verified = items.iter().filter(|m| m.verified).count();
    let mean_t_par = mean_f64(&items.iter().map(|m| m.t_par_ops30 as f64).collect::<Vec<_>>());
    let mean_w_tot = mean_f64(&items.iter().map(|m| m.w_total_ops30 as f64).collect::<Vec<_>>());
    let mean_ops30 = mean_f64(&items.iter().map(|m| m.ops30_total as f64).collect::<Vec<_>>());
    let mean_steps = mean_f64(&items.iter().map(|m| m.t_par_steps as f64).collect::<Vec<_>>());
    let mean_ram = mean_f64(&items.iter().map(|m| m.m_agg_bytes as f64).collect::<Vec<_>>());
    let mean_bnet = mean_f64(&items.iter().map(|m| m.b_net_bytes as f64).collect::<Vec<_>>());
    let mean_bnet_1w = mean_f64(
        &items
            .iter()
            .map(|m| m.b_net_oneway_bytes as f64)
            .collect::<Vec<_>>(),
    );
    let mean_mt = mean_f64(&items.iter().map(|m| m.mt_cost).collect::<Vec<_>>());
    let mean_mw = mean_f64(&items.iter().map(|m| m.mw_cost).collect::<Vec<_>>());
    let mean_rfrac = mean_f64(&items.iter().map(|m| m.remote_frac).collect::<Vec<_>>());
    let mean_spmv_cfrac = mean_f64(&items.iter().map(|m| m.spmv_cross_frac).collect::<Vec<_>>());
    let mean_dp_stored = mean_f64(&items.iter().map(|m| m.dp_stored as f64).collect::<Vec<_>>());
    AggRow {
        solver: first.solver,
        bits: first.bits,
        p_field: first.p_field,
        n_order: first.n_order,
        p_nodes: first.p_nodes,
        trials: n,
        verified,
        dp_bits: first.dp_bits,
        fb_size: first.fb_size,
        active_dim: first.active_dim,
        spmv_iters: first.spmv_iters,
        spmv_nnz: first.spmv_nnz,
        t_par_ops30: mean_t_par,
        w_total_ops30: mean_w_tot,
        ops30_total: mean_ops30,
        t_par_steps: mean_steps,
        m_agg_bytes: mean_ram,
        b_net_bytes: mean_bnet,
        b_net_oneway_bytes: mean_bnet_1w,
        mt_cost: mean_mt,
        mw_cost: mean_mw,
        remote_frac: mean_rfrac,
        spmv_cross_frac: mean_spmv_cfrac,
        dp_stored: mean_dp_stored,
    }
}

#[derive(Clone, Debug)]
struct AggRow {
    solver: &'static str,
    bits: u32,
    p_field: u64,
    n_order: u64,
    p_nodes: usize,
    trials: usize,
    verified: usize,
    dp_bits: u32,
    fb_size: usize,
    active_dim: usize,
    spmv_iters: usize,
    spmv_nnz: usize,
    t_par_ops30: f64,
    w_total_ops30: f64,
    ops30_total: f64,
    t_par_steps: f64,
    m_agg_bytes: f64,
    b_net_bytes: f64,
    b_net_oneway_bytes: f64,
    mt_cost: f64,
    mw_cost: f64,
    remote_frac: f64,
    spmv_cross_frac: f64,
    dp_stored: f64,
}

impl AggRow {
    fn to_json(&self) -> String {
        format!(
            concat!(
                "{{\"solver\":\"{}\",\"bits\":{},\"p_field\":{},\"n_order\":{},\"p_nodes\":{},",
                "\"trials\":{},\"verified\":{},\"dp_bits\":{},\"fb_size\":{},\"active_dim\":{},",
                "\"spmv_iters\":{},\"spmv_nnz\":{},\"t_par_ops30\":{:.3},\"w_total_ops30\":{:.3},",
                "\"ops30_total\":{:.3},\"t_par_steps\":{:.3},\"m_agg_bytes\":{:.3},",
                "\"b_net_bytes\":{:.3},\"b_net_oneway_bytes\":{:.3},\"mt_cost\":{:.3},",
                "\"mw_cost\":{:.3},\"remote_frac\":{:.6},\"spmv_cross_frac\":{:.6},\"dp_stored\":{:.3}}}"
            ),
            self.solver,
            self.bits,
            self.p_field,
            self.n_order,
            self.p_nodes,
            self.trials,
            self.verified,
            self.dp_bits,
            self.fb_size,
            self.active_dim,
            self.spmv_iters,
            self.spmv_nnz,
            self.t_par_ops30,
            self.w_total_ops30,
            self.ops30_total,
            self.t_par_steps,
            self.m_agg_bytes,
            self.b_net_bytes,
            self.b_net_oneway_bytes,
            self.mt_cost,
            self.mw_cost,
            self.remote_frac,
            self.spmv_cross_frac,
            self.dp_stored
        )
    }
}

fn extrap_to_json(r: &ExtrapRow) -> String {
    format!(
        concat!(
            "{{\"bits\":{},\"log2_p_nodes\":{:.1},",
            "\"vow_opt_work_log2\":{:.4},\"vow_opt_ram_log2\":{:.4},\"vow_opt_bnet_log2\":{:.4},\"vow_opt_mt_log2\":{:.4},",
            "\"vow_fixed_d30_bnet_log2\":{:.4},",
            "\"bsgs_work_log2\":{:.4},\"bsgs_ram_log2\":{:.4},\"bsgs_bnet_log2\":{:.4},\"bsgs_mt_log2\":{:.4},",
            "\"ic_n3_work_log2\":{:.4},\"ic_n3_ram_log2\":{:.4},\"ic_n3_bnet_random_log2\":{:.4},\"ic_n3_bnet_2dmesh_log2\":{:.4},\"ic_n3_mt_log2\":{:.4},",
            "\"ic_n2_bnet_2dmesh_log2\":{:.4},",
            "\"fp_star_lhalf_fb_log2\":{:.4},\"fp_star_lhalf_spmv_bnet_log2\":{:.4},\"fp_star_lhalf_below_sqrt_p_bits\":{:.4},",
            "\"gap_ic2d_over_vow_opt_bits\":{:.4},\"gap_ic2d_over_vow_d30_bits\":{:.4},\"gap_bsgs_over_vow_opt_bnet_bits\":{:.4}}}"
        ),
        r.bits,
        r.log2_p_nodes,
        r.vow_opt_work_log2,
        r.vow_opt_ram_log2,
        r.vow_opt_bnet_log2,
        r.vow_opt_mt_log2,
        r.vow_fixed_d30_bnet_log2,
        r.bsgs_work_log2,
        r.bsgs_ram_log2,
        r.bsgs_bnet_log2,
        r.bsgs_mt_log2,
        r.ic_n3_work_log2,
        r.ic_n3_ram_log2,
        r.ic_n3_bnet_random_log2,
        r.ic_n3_bnet_2dmesh_log2,
        r.ic_n3_mt_log2,
        r.ic_n2_bnet_2dmesh_log2,
        r.fp_star_lhalf_fb_log2,
        r.fp_star_lhalf_spmv_bnet_log2,
        r.fp_star_lhalf_below_sqrt_p_bits,
        r.gap_ic2d_over_vow_opt_bits,
        r.gap_ic2d_over_vow_d30_bits,
        r.gap_bsgs_over_vow_opt_bnet_bits
    )
}

struct MetricOlsPack {
    work: OlsFit,
    ram: OlsFit,
    bnet: OlsFit,
    mt: OlsFit,
}

fn fit_four_axes(rows: &[&AggRow]) -> MetricOlsPack {
    let xs: Vec<f64> = rows.iter().map(|r| (r.n_order as f64).log2()).collect();
    let y_work: Vec<f64> = rows.iter().map(|r| r.w_total_ops30.max(1.0).log2()).collect();
    let y_ram: Vec<f64> = rows.iter().map(|r| r.m_agg_bytes.max(1.0).log2()).collect();
    let y_bnet: Vec<f64> = rows.iter().map(|r| r.b_net_bytes.max(1.0).log2()).collect();
    let y_mt: Vec<f64> = rows.iter().map(|r| r.mt_cost.max(1.0).log2()).collect();
    MetricOlsPack {
        work: ols_fit(&xs, &y_work),
        ram: ols_fit(&xs, &y_ram),
        bnet: ols_fit(&xs, &y_bnet),
        mt: ols_fit(&xs, &y_mt),
    }
}

fn pack_to_json(p: &MetricOlsPack) -> String {
    format!(
        "{{\"work\":{},\"ram\":{},\"bnet\":{},\"mt\":{}}}",
        fmt_ols_json(&p.work),
        fmt_ols_json(&p.ram),
        fmt_ols_json(&p.bnet),
        fmt_ols_json(&p.mt)
    )
}

fn main() {
    let t0 = Instant::now();
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown arg: {other}"),
        }
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <path> --out <path>");

    let seeds_txt = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let p1_curve_seed = extract_u64(&seeds_txt, "panel1_curve_gen");
    let p1_ic_curve_seed = extract_u64(&seeds_txt, "panel1_ic_curve_gen");
    let p1_target_seed = extract_u64(&seeds_txt, "panel1_targets");
    let p1_vow_seed = extract_u64(&seeds_txt, "panel1_vow_walks");
    let p1_ic_harv_seed = extract_u64(&seeds_txt, "panel1_ic_harvest");
    let p1_wied_seed = extract_u64(&seeds_txt, "panel1_wiedemann");

    let p2_curve_seed = extract_u64(&seeds_txt, "panel2_curve_gen");
    let p2_target_seed = extract_u64(&seeds_txt, "panel2_targets");
    let p2_vow_seed = extract_u64(&seeds_txt, "panel2_vow_walks");
    let p2_ic_harv_seed = extract_u64(&seeds_txt, "panel2_ic_harvest");
    let p2_wied_seed = extract_u64(&seeds_txt, "panel2_wiedemann");

    let node_counts = extract_usize_array(&seeds_txt, "node_counts");
    let p2_node_counts = extract_usize_array(&seeds_txt, "panel2_node_counts");
    let p1_vb_bits = extract_u32_array(&seeds_txt, "panel1_vow_bsgs_bits");
    let p1_ic_bits = extract_u32_array(&seeds_txt, "panel1_ic_bits");
    let p2_bits = extract_u32_array(&seeds_txt, "panel2_bits_all");
    let p2_ic_max = extract_u64(&seeds_txt, "panel2_ic_max_bits") as u32;
    let p3_bits = extract_u32_array(&seeds_txt, "panel3_extrap_bits");
    let p3_log2_p = extract_u64(&seeds_txt, "panel3_nodes_log2") as f64;
    let vow_targets = extract_u64(&seeds_txt, "vow_targets_per_curve") as usize;

    // =========================================================================
    // PANEL 1: P-Node Distributed Simulator Calibration (P in {1, 4, 16, 64})
    // =========================================================================
    let mut rng_p1_c = SplitMix64::new(p1_curve_seed);
    let p1_vb_curves: Vec<Curve> = p1_vb_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p1_c))
        .collect();

    let mut rng_p1_ic = SplitMix64::new(p1_ic_curve_seed);
    let p1_ic_curves: Vec<Curve> = p1_ic_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p1_ic))
        .collect();

    let mut rng_p1_t = SplitMix64::new(p1_target_seed);
    let mut p1_rows: Vec<AggRow> = Vec::new();
    let mut p1_vow_total = 0usize;
    let mut p1_vow_ver = 0usize;
    let mut p1_bsgs_total = 0usize;
    let mut p1_bsgs_ver = 0usize;
    let mut p1_ic_total = 0usize;
    let mut p1_ic_ver = 0usize;
    let mut p1_work_cons_ok = true;

    for (ci, curve) in p1_vb_curves.iter().enumerate() {
        let ks: Vec<u64> = (0..vow_targets)
            .map(|_| 2 + rng_p1_t.gen_range(curve.n - 3))
            .collect();
        let qs: Vec<_> = ks.iter().map(|&k| curve.scalar_mul(k, curve.g)).collect();

        for &p_nodes in &node_counts {
            let mut vow_runs = Vec::with_capacity(vow_targets);
            for (ti, (&k, &q)) in ks.iter().zip(qs.iter()).enumerate() {
                let seed = p1_vow_seed
                    ^ mix64(((ci as u64) << 16) ^ ((p_nodes as u64) << 8) ^ (ti as u64));
                let m = run_dist_vow_dp(curve, q, k, p_nodes, seed);
                p1_vow_total += 1;
                if m.verified {
                    p1_vow_ver += 1;
                }
                if m.w_total_ops30 < m.ops30_total {
                    p1_work_cons_ok = false;
                }
                vow_runs.push(m);
            }
            p1_rows.push(mean_metrics(&vow_runs));

            let mb = run_dist_bsgs(curve, qs[0], ks[0], p_nodes);
            p1_bsgs_total += 1;
            if mb.verified {
                p1_bsgs_ver += 1;
            }
            if mb.w_total_ops30 < mb.ops30_total {
                p1_work_cons_ok = false;
            }
            p1_rows.push(mean_metrics(&[mb]));
        }
    }

    for (ci, curve) in p1_ic_curves.iter().enumerate() {
        let k = 2 + rng_p1_t.gen_range(curve.n - 3);
        let q = curve.scalar_mul(k, curve.g);
        for &p_nodes in &node_counts {
            let h_seed = p1_ic_harv_seed ^ mix64(((ci as u64) << 8) ^ (p_nodes as u64));
            let w_seed = p1_wied_seed ^ mix64(((ci as u64) << 8) ^ (p_nodes as u64));
            let mic = run_dist_ic_m2_spmv(curve, q, k, p_nodes, h_seed, w_seed);
            p1_ic_total += 1;
            if mic.verified {
                p1_ic_ver += 1;
            }
            if mic.w_total_ops30 < mic.ops30_total {
                p1_work_cons_ok = false;
            }
            p1_rows.push(mean_metrics(&[mic]));
        }
    }

    // Panel 1 OLS P-scaling latency slope for vOW at 18..20b (T_par(P) vs P)
    let mut p1_vow_p_xs = Vec::new();
    let mut p1_vow_p_ys = Vec::new();
    let mut p1_vow_20b_xs = Vec::new();
    let mut p1_vow_20b_ys = Vec::new();
    for r in &p1_rows {
        if r.solver == "dist_vow_dp" && r.bits >= 18 {
            p1_vow_p_xs.push((r.p_nodes as f64).log2());
            // Normalize by sqrt(N) so 18b and 20b align on the same T(P)/sqrt(N) curve
            p1_vow_p_ys.push((r.t_par_ops30 / (r.n_order as f64).sqrt()).log2());
            if r.bits == 20 {
                p1_vow_20b_xs.push((r.p_nodes as f64).log2());
                p1_vow_20b_ys.push(r.t_par_ops30.log2());
            }
        }
    }
    let p1_vow_p_slope_18_20 = ols_fit(&p1_vow_p_xs, &p1_vow_p_ys);
    let p1_vow_p_slope_20 = ols_fit(&p1_vow_20b_xs, &p1_vow_20b_ys);

    // Check max remote-shard fraction deviation from (P-1)/P for BSGS and IC SpMV across all P
    let mut max_bsgs_rfrac_err = 0.0f64;
    let mut max_spmv_cfrac_err = 0.0f64;
    let mut bsgs_rfrac_by_p: HashMap<usize, Vec<f64>> = HashMap::new();
    let mut spmv_cfrac_by_p: HashMap<usize, Vec<f64>> = HashMap::new();
    for r in &p1_rows {
        if r.solver == "dist_bsgs" {
            bsgs_rfrac_by_p.entry(r.p_nodes).or_default().push(r.remote_frac);
        } else if r.solver == "dist_ic_m2_spmv" {
            spmv_cfrac_by_p.entry(r.p_nodes).or_default().push(r.spmv_cross_frac);
        }
    }
    let mut p1_remote_calib_json = Vec::new();
    for &p_nodes in &node_counts {
        let theory = ((p_nodes - 1) as f64) / (p_nodes as f64);
        let b_mean = mean_f64(bsgs_rfrac_by_p.get(&p_nodes).unwrap());
        let s_mean = mean_f64(spmv_cfrac_by_p.get(&p_nodes).unwrap());
        max_bsgs_rfrac_err = max_bsgs_rfrac_err.max((b_mean - theory).abs());
        max_spmv_cfrac_err = max_spmv_cfrac_err.max((s_mean - theory).abs());
        p1_remote_calib_json.push(format!(
            "{{\"p_nodes\":{},\"theory\":{:.6},\"bsgs_remote_frac\":{:.6},\"spmv_cross_frac\":{:.6}}}",
            p_nodes, theory, b_mean, s_mean
        ));
    }

    // =========================================================================
    // PANEL 2: Head-to-Head 4-Metric Dominance Audit (12..20b, P in {16, 64})
    // =========================================================================
    let mut rng_p2_c = SplitMix64::new(p2_curve_seed);
    let p2_curves: Vec<Curve> = p2_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p2_c))
        .collect();
    let mut rng_p2_t = SplitMix64::new(p2_target_seed);

    let mut p2_rows: Vec<AggRow> = Vec::new();
    let mut p2_vow_total = 0usize;
    let mut p2_vow_ver = 0usize;
    let mut p2_bsgs_total = 0usize;
    let mut p2_bsgs_ver = 0usize;
    let mut p2_ic_total = 0usize;
    let mut p2_ic_ver = 0usize;
    let mut p2_work_cons_ok = true;

    for (ci, curve) in p2_curves.iter().enumerate() {
        let ks: Vec<u64> = (0..vow_targets)
            .map(|_| 2 + rng_p2_t.gen_range(curve.n - 3))
            .collect();
        let qs: Vec<_> = ks.iter().map(|&k| curve.scalar_mul(k, curve.g)).collect();

        for &p_nodes in &p2_node_counts {
            let mut vow_runs = Vec::with_capacity(vow_targets);
            for (ti, (&k, &q)) in ks.iter().zip(qs.iter()).enumerate() {
                let seed = p2_vow_seed
                    ^ mix64(((ci as u64) << 16) ^ ((p_nodes as u64) << 8) ^ (ti as u64));
                let m = run_dist_vow_dp(curve, q, k, p_nodes, seed);
                p2_vow_total += 1;
                if m.verified {
                    p2_vow_ver += 1;
                }
                if m.w_total_ops30 < m.ops30_total {
                    p2_work_cons_ok = false;
                }
                vow_runs.push(m);
            }
            p2_rows.push(mean_metrics(&vow_runs));

            let mb = run_dist_bsgs(curve, qs[0], ks[0], p_nodes);
            p2_bsgs_total += 1;
            if mb.verified {
                p2_bsgs_ver += 1;
            }
            if mb.w_total_ops30 < mb.ops30_total {
                p2_work_cons_ok = false;
            }
            p2_rows.push(mean_metrics(&[mb]));

            if curve.bits <= p2_ic_max {
                let h_seed = p2_ic_harv_seed ^ mix64(((ci as u64) << 8) ^ (p_nodes as u64));
                let w_seed = p2_wied_seed ^ mix64(((ci as u64) << 8) ^ (p_nodes as u64));
                let mic = run_dist_ic_m2_spmv(curve, qs[0], ks[0], p_nodes, h_seed, w_seed);
                p2_ic_total += 1;
                if mic.verified {
                    p2_ic_ver += 1;
                }
                if mic.w_total_ops30 < mic.ops30_total {
                    p2_work_cons_ok = false;
                }
                p2_rows.push(mean_metrics(&[mic]));
            }
        }
    }

    // Fit Panel 2 OLS scaling exponents for each (solver, P)
    let filter_p2 = |solver: &str, p_nodes: usize| -> Vec<&AggRow> {
        p2_rows
            .iter()
            .filter(|r| r.solver == solver && r.p_nodes == p_nodes)
            .collect()
    };

    let ols_vow_p16 = fit_four_axes(&filter_p2("dist_vow_dp", 16));
    let ols_bsgs_p16 = fit_four_axes(&filter_p2("dist_bsgs", 16));
    let ols_ic_p16 = fit_four_axes(&filter_p2("dist_ic_m2_spmv", 16));

    let ols_vow_p64 = fit_four_axes(&filter_p2("dist_vow_dp", 64));
    let ols_bsgs_p64 = fit_four_axes(&filter_p2("dist_bsgs", 64));
    let ols_ic_p64 = fit_four_axes(&filter_p2("dist_ic_m2_spmv", 64));

    // Compute head-to-head dominance ratios at 20b (vOW vs BSGS) and 18b (vOW vs IC and BSGS)
    let mean_at = |solver: &str, p_nodes: usize, bits: u32| -> (f64, f64, f64, f64, f64) {
        let sub: Vec<&AggRow> = p2_rows
            .iter()
            .filter(|r| r.solver == solver && r.p_nodes == p_nodes && r.bits == bits)
            .collect();
        (
            mean_f64(&sub.iter().map(|r| r.w_total_ops30).collect::<Vec<_>>()),
            mean_f64(&sub.iter().map(|r| r.m_agg_bytes).collect::<Vec<_>>()),
            mean_f64(&sub.iter().map(|r| r.b_net_bytes).collect::<Vec<_>>()),
            mean_f64(&sub.iter().map(|r| r.mt_cost).collect::<Vec<_>>()),
            mean_f64(&sub.iter().map(|r| r.b_net_oneway_bytes).collect::<Vec<_>>()),
        )
    };

    let (vow_20_16_w, vow_20_16_m, vow_20_16_b, vow_20_16_mt, _) = mean_at("dist_vow_dp", 16, 20);
    let (bsgs_20_16_w, bsgs_20_16_m, bsgs_20_16_b, bsgs_20_16_mt, bsgs_20_16_b1w) =
        mean_at("dist_bsgs", 16, 20);

    let (vow_20_64_w, vow_20_64_m, vow_20_64_b, vow_20_64_mt, _) = mean_at("dist_vow_dp", 64, 20);
    let (bsgs_20_64_w, bsgs_20_64_m, bsgs_20_64_b, bsgs_20_64_mt, _) =
        mean_at("dist_bsgs", 64, 20);

    let (vow_18_16_w, vow_18_16_m, vow_18_16_b, vow_18_16_mt, _) = mean_at("dist_vow_dp", 16, 18);
    let (ic_18_16_w, ic_18_16_m, ic_18_16_b, ic_18_16_mt, _) = mean_at("dist_ic_m2_spmv", 16, 18);

    let (vow_18_64_w, vow_18_64_m, vow_18_64_b, vow_18_64_mt, _) = mean_at("dist_vow_dp", 64, 18);
    let (ic_18_64_w, ic_18_64_m, ic_18_64_b, ic_18_64_mt, _) = mean_at("dist_ic_m2_spmv", 64, 18);

    // =========================================================================
    // PANEL 3: Calibrated Cryptographic-Scale Extrapolation (64..256b, P=2^20)
    // =========================================================================
    let vow_p16_rows = filter_p2("dist_vow_dp", 16);
    let bsgs_p16_rows = filter_p2("dist_bsgs", 16);
    let ic_p16_rows = filter_p2("dist_ic_m2_spmv", 16);

    let cal = CalibratedPrefactors {
        vow_work_c_log2: mean_f64(
            &vow_p16_rows
                .iter()
                .map(|r| r.w_total_ops30.log2() - 0.5 * (r.n_order as f64).log2())
                .collect::<Vec<_>>(),
        ),
        vow_dp_per_p_log2: mean_f64(
            &vow_p16_rows
                .iter()
                .map(|r| (r.dp_stored.max(1.0) / 16.0).log2())
                .collect::<Vec<_>>(),
        ),
        bsgs_work_c_log2: mean_f64(
            &bsgs_p16_rows
                .iter()
                .map(|r| r.w_total_ops30.log2() - 0.5 * (r.n_order as f64).log2())
                .collect::<Vec<_>>(),
        ),
        ic_work_c_log2: mean_f64(
            &ic_p16_rows
                .iter()
                .map(|r| r.w_total_ops30.log2() - (r.n_order as f64).log2())
                .collect::<Vec<_>>(),
        ),
        ic_fb_c_log2: mean_f64(
            &ic_p16_rows
                .iter()
                .map(|r| (r.active_dim as f64).log2() - (r.n_order as f64).log2() / 3.0)
                .collect::<Vec<_>>(),
        ),
    };

    let p3_rows = extrapolate_panel3(&p3_bits, p3_log2_p, cal);
    let p3_256 = p3_rows.last().expect("256b row");

    let wall_s = t0.elapsed().as_secs_f64();

    // Emit clean JSON
    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-DISTRIBUTED-COMMUNICATION-BANDWIDTH-VOW-SPMV-20261225\",\n");
    json.push_str(&format!("  \"wall_s\": {:.6},\n", wall_s));

    json.push_str("  \"panel1_summary\": {\n");
    json.push_str(&format!("    \"vow_solves\": {}, \"vow_verified\": {},\n", p1_vow_total, p1_vow_ver));
    json.push_str(&format!("    \"bsgs_solves\": {}, \"bsgs_verified\": {},\n", p1_bsgs_total, p1_bsgs_ver));
    json.push_str(&format!("    \"ic_solves\": {}, \"ic_verified\": {},\n", p1_ic_total, p1_ic_ver));
    json.push_str(&format!("    \"work_conservation_all_ok\": {},\n", p1_work_cons_ok));
    json.push_str(&format!("    \"vow_p_latency_ols_18_20b\": {},\n", fmt_ols_json(&p1_vow_p_slope_18_20)));
    json.push_str(&format!("    \"vow_p_latency_ols_20b\": {},\n", fmt_ols_json(&p1_vow_p_slope_20)));
    json.push_str(&format!("    \"max_bsgs_remote_frac_err\": {:.6},\n", max_bsgs_rfrac_err));
    json.push_str(&format!("    \"max_spmv_cross_frac_err\": {:.6},\n", max_spmv_cfrac_err));
    json.push_str(&format!("    \"remote_calibration\": [{}]\n", p1_remote_calib_json.join(",")));
    json.push_str("  },\n");

    json.push_str("  \"panel2_summary\": {\n");
    json.push_str(&format!("    \"vow_solves\": {}, \"vow_verified\": {},\n", p2_vow_total, p2_vow_ver));
    json.push_str(&format!("    \"bsgs_solves\": {}, \"bsgs_verified\": {},\n", p2_bsgs_total, p2_bsgs_ver));
    json.push_str(&format!("    \"ic_solves\": {}, \"ic_verified\": {},\n", p2_ic_total, p2_ic_ver));
    json.push_str(&format!("    \"work_conservation_all_ok\": {},\n", p2_work_cons_ok));
    json.push_str("    \"ols_p16\": {\n");
    json.push_str(&format!("      \"dist_vow_dp\": {},\n", pack_to_json(&ols_vow_p16)));
    json.push_str(&format!("      \"dist_bsgs\": {},\n", pack_to_json(&ols_bsgs_p16)));
    json.push_str(&format!("      \"dist_ic_m2_spmv\": {}\n", pack_to_json(&ols_ic_p16)));
    json.push_str("    },\n");
    json.push_str("    \"ols_p64\": {\n");
    json.push_str(&format!("      \"dist_vow_dp\": {},\n", pack_to_json(&ols_vow_p64)));
    json.push_str(&format!("      \"dist_bsgs\": {},\n", pack_to_json(&ols_bsgs_p64)));
    json.push_str(&format!("      \"dist_ic_m2_spmv\": {}\n", pack_to_json(&ols_ic_p64)));
    json.push_str("    },\n");
    json.push_str("    \"dominance_ratios\": {\n");
    json.push_str(&format!(
        "      \"bsgs_over_vow_20b_p16\": {{\"work\":{:.4},\"ram\":{:.4},\"bnet\":{:.4},\"bnet_oneway\":{:.4},\"mt\":{:.4}}},\n",
        bsgs_20_16_w / vow_20_16_w,
        bsgs_20_16_m / vow_20_16_m,
        bsgs_20_16_b / vow_20_16_b,
        bsgs_20_16_b1w / vow_20_16_b,
        bsgs_20_16_mt / vow_20_16_mt
    ));
    json.push_str(&format!(
        "      \"bsgs_over_vow_20b_p64\": {{\"work\":{:.4},\"ram\":{:.4},\"bnet\":{:.4},\"mt\":{:.4}}},\n",
        bsgs_20_64_w / vow_20_64_w,
        bsgs_20_64_m / vow_20_64_m,
        bsgs_20_64_b / vow_20_64_b,
        bsgs_20_64_mt / vow_20_64_mt
    ));
    json.push_str(&format!(
        "      \"ic_over_vow_18b_p16\": {{\"work\":{:.4},\"ram\":{:.4},\"bnet\":{:.4},\"mt\":{:.4}}},\n",
        ic_18_16_w / vow_18_16_w,
        ic_18_16_m / vow_18_16_m,
        ic_18_16_b / vow_18_16_b,
        ic_18_16_mt / vow_18_16_mt
    ));
    json.push_str(&format!(
        "      \"ic_over_vow_18b_p64\": {{\"work\":{:.4},\"ram\":{:.4},\"bnet\":{:.4},\"mt\":{:.4}}}\n",
        ic_18_64_w / vow_18_64_w,
        ic_18_64_m / vow_18_64_m,
        ic_18_64_b / vow_18_64_b,
        ic_18_64_mt / vow_18_64_mt
    ));
    json.push_str("    }\n");
    json.push_str("  },\n");

    json.push_str("  \"panel3_summary\": {\n");
    json.push_str(&format!(
        "    \"calibrated_prefactors\": {{\"vow_work_c_log2\":{:.4},\"vow_dp_per_p_log2\":{:.4},\"bsgs_work_c_log2\":{:.4},\"ic_work_c_log2\":{:.4},\"ic_fb_c_log2\":{:.4}}},\n",
        cal.vow_work_c_log2, cal.vow_dp_per_p_log2, cal.bsgs_work_c_log2, cal.ic_work_c_log2, cal.ic_fb_c_log2
    ));
    json.push_str(&format!("    \"at_256b\": {}\n", extrap_to_json(p3_256)));
    json.push_str("  },\n");

    json.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        json.push_str("    ");
        json.push_str(&r.to_json());
        if idx + 1 < p1_rows.len() {
            json.push(',');
        }
        json.push('\n');
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        json.push_str("    ");
        json.push_str(&r.to_json());
        if idx + 1 < p2_rows.len() {
            json.push(',');
        }
        json.push('\n');
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel3_rows\": [\n");
    for (idx, r) in p3_rows.iter().enumerate() {
        json.push_str("    ");
        json.push_str(&extrap_to_json(r));
        if idx + 1 < p3_rows.len() {
            json.push(',');
        }
        json.push('\n');
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out parent");
    }
    fs::write(&out_path, json).expect("write results.json");

    println!(
        "Wave 72C complete in {:.3}s | P1 verified: vOW {}/{}, BSGS {}/{}, IC {}/{} | vOW P-slope(18..20b)={:.4} (20b={:.4}) | max remote err BSGS={:.4} SpMV={:.4}",
        wall_s,
        p1_vow_ver,
        p1_vow_total,
        p1_bsgs_ver,
        p1_bsgs_total,
        p1_ic_ver,
        p1_ic_total,
        p1_vow_p_slope_18_20.slope,
        p1_vow_p_slope_20.slope,
        max_bsgs_rfrac_err,
        max_spmv_cfrac_err
    );
    println!(
        "P2 verified: vOW {}/{}, BSGS {}/{}, IC {}/{} | 20b P=16 BSGS/vOW: RAM {:.1}x, B_net {:.1}x (1w {:.1}x), MT {:.1}x | 18b P=16 IC/vOW: Work {:.1}x, RAM {:.1}x, B_net {:.1}x, MT {:.1}x",
        p2_vow_ver,
        p2_vow_total,
        p2_bsgs_ver,
        p2_bsgs_total,
        p2_ic_ver,
        p2_ic_total,
        bsgs_20_16_m / vow_20_16_m,
        bsgs_20_16_b / vow_20_16_b,
        bsgs_20_16_b1w / vow_20_16_b,
        bsgs_20_16_mt / vow_20_16_mt,
        ic_18_16_w / vow_18_16_w,
        ic_18_16_m / vow_18_16_m,
        ic_18_16_b / vow_18_16_b,
        ic_18_16_mt / vow_18_16_mt
    );
    println!(
        "P2 P=16 OLS slopes | vOW (W={:.4}, M={:.4}, B={:.4}, MT={:.4}) | BSGS (W={:.4}, M={:.4}, B={:.4}, MT={:.4}) | IC (W={:.4}, M={:.4}, B={:.4}, MT={:.4})",
        ols_vow_p16.work.slope,
        ols_vow_p16.ram.slope,
        ols_vow_p16.bnet.slope,
        ols_vow_p16.mt.slope,
        ols_bsgs_p16.work.slope,
        ols_bsgs_p16.ram.slope,
        ols_bsgs_p16.bnet.slope,
        ols_bsgs_p16.mt.slope,
        ols_ic_p16.work.slope,
        ols_ic_p16.ram.slope,
        ols_ic_p16.bnet.slope,
        ols_ic_p16.mt.slope
    );
    println!(
        "P3 256b P=2^20 | F_p* L[1/2] SpMV below sqrt(p) by {:.2}b | E(F_p) 2D-mesh SpMV exceeds vOW(opt) by {:.2}b and vOW(d=30) by {:.2}b",
        p3_256.fp_star_lhalf_below_sqrt_p_bits,
        p3_256.gap_ic2d_over_vow_opt_bits,
        p3_256.gap_ic2d_over_vow_d30_bits
    );
}
