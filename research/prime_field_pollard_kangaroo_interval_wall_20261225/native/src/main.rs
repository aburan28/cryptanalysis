#![forbid(unsafe_code)]

//! Wave 85A (`PRIME-POLLARD-KANGAROO-GAUDRY-SCHOST-INTERVAL-WALL-20261225`, `EXP-PPKG-001`):
//! Zero-dependency prime-field `E(F_p)` audit of Pollard's Kangaroo, Gaudry-Schost 4-Kangaroo,
//! Galbraith-Pollard-Ruprai `<-1>`-Equivalence Kangaroo, Split-Interval `sqrt(M)` Penalty,
//! Cold Interval Localization, and Cold Full-Range Dominance by `W = 16` `<-1>`-Pollard Rho.

mod ec;
mod solvers;
mod stats;

use ec::{generate_prime_order_curve, legendre, Curve, Point, SplitMix64};
use solvers::{
    solve_gaudry_schost_4_kangaroo, solve_gpr_neg_kangaroo, solve_pollard_rho_w16_neg,
    solve_split_m_bucket_kangaroo, solve_standard_2_kangaroo,
};
use stats::{mean_with_bootstrap, mutual_info_discrete, ols_with_bootstrap, roc_auc};
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

/// Minimal zero-dependency parser for the frozen `SEEDS.json` integer fields & schedules.
struct SeedsConfig {
    streams: HashMap<String, u64>,
    panel1_bits: Vec<u32>,
    panel1_seeds_per_curve: usize,
    panel2_bits: Vec<u32>,
    panel2_seeds_per_curve: usize,
    panel3a_bits: Vec<u32>,
    panel3a_seeds_per_curve: usize,
    panel3a_buckets: Vec<u64>,
    panel3a_budget_mult: f64,
    panel3b_bits: Vec<u32>,
    panel3b_targets_per_curve: usize,
    panel4_seeds_full: usize,
    panel4_split_buckets: u64,
    panel4_bootstrap: usize,
}

fn extract_u64_field(src: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let idx = src
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &src[idx + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("bad u64 for {}", key))
}

fn extract_f64_field(src: &str, key: &str) -> f64 {
    let needle = format!("\"{}\"", key);
    let idx = src
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &src[idx + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(after.len());
    after[..end]
        .parse::<f64>()
        .unwrap_or_else(|_| panic!("bad f64 for {}", key))
}

fn extract_u64_array_in_section(src: &str, section: &str, key: &str) -> Vec<u64> {
    let s_needle = format!("\"{}\"", section);
    let s_idx = src
        .find(&s_needle)
        .unwrap_or_else(|| panic!("missing section {}", section));
    let sub = &src[s_idx..];
    let k_needle = format!("\"{}\"", key);
    let k_idx = sub
        .find(&k_needle)
        .unwrap_or_else(|| panic!("missing key {} in {}", key, section));
    let after_k = &sub[k_idx + k_needle.len()..];
    let lb = after_k.find('[').expect("missing [");
    let rb = after_k[lb + 1..].find(']').expect("missing ]");
    after_k[lb + 1..lb + 1 + rb]
        .split(',')
        .map(|tok| tok.trim().parse::<u64>().expect("bad array int"))
        .collect()
}

fn extract_u64_in_section(src: &str, section: &str, key: &str) -> u64 {
    let s_needle = format!("\"{}\"", section);
    let s_idx = src
        .find(&s_needle)
        .unwrap_or_else(|| panic!("missing section {}", section));
    extract_u64_field(&src[s_idx..], key)
}

fn load_seeds(path: &Path) -> SeedsConfig {
    let src = fs::read_to_string(path).expect("failed to read SEEDS.json");
    let stream_names = [
        "panel1_curves",
        "panel1_targets",
        "panel1_walks",
        "panel2_curves",
        "panel2_targets",
        "panel2_walks",
        "panel3a_curves",
        "panel3a_targets",
        "panel3a_walks",
        "panel3b_curves",
        "panel3b_targets",
        "panel4_targets",
        "panel4_walks",
        "bootstrap_ci",
    ];
    let mut streams = HashMap::new();
    for name in stream_names {
        streams.insert(name.to_string(), extract_u64_field(&src, name));
    }
    let panel1_bits = extract_u64_array_in_section(&src, "panel1_params", "bit_schedule")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let panel2_bits = extract_u64_array_in_section(&src, "panel2_params", "bit_schedule")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let panel3a_bits = extract_u64_array_in_section(&src, "panel3a_params", "bit_schedule")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let panel3b_bits = extract_u64_array_in_section(&src, "panel3b_params", "bit_schedule")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let panel3a_buckets = extract_u64_array_in_section(&src, "panel3a_params", "bucket_counts");

    SeedsConfig {
        streams,
        panel1_bits,
        panel1_seeds_per_curve: extract_u64_in_section(&src, "panel1_params", "seeds_per_curve")
            as usize,
        panel2_bits,
        panel2_seeds_per_curve: extract_u64_in_section(&src, "panel2_params", "seeds_per_curve")
            as usize,
        panel3a_bits,
        panel3a_seeds_per_curve: extract_u64_in_section(&src, "panel3a_params", "seeds_per_curve")
            as usize,
        panel3a_buckets,
        panel3a_budget_mult: extract_f64_field(&src, "bucket_budget_mult"),
        panel3b_bits,
        panel3b_targets_per_curve: extract_u64_in_section(
            &src,
            "panel3b_params",
            "targets_per_curve",
        ) as usize,
        panel4_seeds_full: extract_u64_in_section(&src, "panel4_params", "seeds_per_curve_full")
            as usize,
        panel4_split_buckets: extract_u64_in_section(&src, "panel4_params", "split_buckets"),
        panel4_bootstrap: extract_u64_in_section(&src, "panel4_params", "bootstrap_resamples")
            as usize,
    }
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{:.6}", v)
    } else {
        "0.0".to_string()
    }
}

fn main() {
    let t_start = Instant::now();
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(args[i].clone());
            }
            "--out" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            other => panic!("unknown arg: {}", other),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("missing --seeds");
    let out_path = out_path.expect("missing --out");
    let cfg = load_seeds(Path::new(&seeds_path));
    let n_boot = cfg.panel4_bootstrap;
    let boot_seed = cfg.streams["bootstrap_ci"];

    // =========================================================================
    // PANEL 1: Positive Control A — Short-Interval W = N^{1/2} & W = N^{3/4}
    // 24 Prime-Order Curves (12b..22b)
    // =========================================================================
    let mut rng_p1_c = SplitMix64::new(cfg.streams["panel1_curves"]);
    let mut rng_p1_t = SplitMix64::new(cfg.streams["panel1_targets"]);
    let mut rng_p1_w = SplitMix64::new(cfg.streams["panel1_walks"]);

    let p1_curves: Vec<Curve> = cfg
        .panel1_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p1_c))
        .collect();

    struct P1Row {
        curve_idx: usize,
        bits: u32,
        p: u64,
        n: u64,
        w_half: u64,
        w_3q: u64,
        ops_2k_half: f64,
        ops_gs4_half: f64,
        ops_gpr_half: f64,
        ops_2k_3q: f64,
        ops_gs4_3q: f64,
        ops_gpr_3q: f64,
        ops_rho_cold: f64,
    }

    let mut p1_rows = Vec::with_capacity(p1_curves.len());
    let mut p1_total_trials = 0u64;
    let mut p1_total_verified = 0u64;

    for (ci, curve) in p1_curves.iter().enumerate() {
        let w_half = ((curve.n as f64).powf(0.5).floor() as u64).max(16);
        let w_3q = ((curve.n as f64).powf(0.75).floor() as u64).max(32);

        let mut s_2k_h = 0u64;
        let mut s_gs4_h = 0u64;
        let mut s_gpr_h = 0u64;
        let mut s_2k_3 = 0u64;
        let mut s_gs4_3 = 0u64;
        let mut s_gpr_3 = 0u64;
        let mut s_rho = 0u64;

        for _ in 0..cfg.panel1_seeds_per_curve {
            // Planted W = N^{1/2} target
            let a_h = rng_p1_t.next_range(curve.n - w_half);
            let k_h = a_h + rng_p1_t.next_range(w_half);
            let q_h = curve.mul(k_h, curve.g);

            let r1 = solve_standard_2_kangaroo(curve, q_h, a_h, w_half, rng_p1_w.next_u64());
            let r2 = solve_gaudry_schost_4_kangaroo(curve, q_h, a_h, w_half, rng_p1_w.next_u64());
            let r3 = solve_gpr_neg_kangaroo(curve, q_h, a_h, w_half, rng_p1_w.next_u64());
            for r in [&r1, &r2, &r3] {
                p1_total_trials += 1;
                assert!(r.verified, "Panel 1 W=N^(1/2) verification failed");
                p1_total_verified += 1;
            }
            s_2k_h += r1.group_ops;
            s_gs4_h += r2.group_ops;
            s_gpr_h += r3.group_ops;

            // Planted W = N^{3/4} target
            let a_3 = rng_p1_t.next_range(curve.n - w_3q);
            let k_3 = a_3 + rng_p1_t.next_range(w_3q);
            let q_3 = curve.mul(k_3, curve.g);

            let r4 = solve_standard_2_kangaroo(curve, q_3, a_3, w_3q, rng_p1_w.next_u64());
            let r5 = solve_gaudry_schost_4_kangaroo(curve, q_3, a_3, w_3q, rng_p1_w.next_u64());
            let r6 = solve_gpr_neg_kangaroo(curve, q_3, a_3, w_3q, rng_p1_w.next_u64());
            for r in [&r4, &r5, &r6] {
                p1_total_trials += 1;
                assert!(r.verified, "Panel 1 W=N^(3/4) verification failed");
                p1_total_verified += 1;
            }
            s_2k_3 += r4.group_ops;
            s_gs4_3 += r5.group_ops;
            s_gpr_3 += r6.group_ops;

            // Cold W = 16 <-1>-Pollard rho baseline
            let k_cold = 1 + rng_p1_t.next_range(curve.n - 1);
            let q_cold = curve.mul(k_cold, curve.g);
            let r7 = solve_pollard_rho_w16_neg(curve, q_cold, rng_p1_w.next_u64());
            p1_total_trials += 1;
            assert!(r7.verified, "Panel 1 cold rho verification failed");
            p1_total_verified += 1;
            s_rho += r7.group_ops;
        }

        let d = cfg.panel1_seeds_per_curve as f64;
        p1_rows.push(P1Row {
            curve_idx: ci,
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            w_half,
            w_3q,
            ops_2k_half: (s_2k_h as f64) / d,
            ops_gs4_half: (s_gs4_h as f64) / d,
            ops_gpr_half: (s_gpr_h as f64) / d,
            ops_2k_3q: (s_2k_3 as f64) / d,
            ops_gs4_3q: (s_gs4_3 as f64) / d,
            ops_gpr_3q: (s_gpr_3 as f64) / d,
            ops_rho_cold: (s_rho as f64) / d,
        });
    }

    let p1_logn: Vec<f64> = p1_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let fit_p1_2k_h = ols_with_bootstrap(
        &p1_logn,
        &p1_rows.iter().map(|r| r.ops_2k_half.log2()).collect::<Vec<_>>(),
        n_boot,
        boot_seed + 1,
    );
    let fit_p1_gs4_h = ols_with_bootstrap(
        &p1_logn,
        &p1_rows.iter().map(|r| r.ops_gs4_half.log2()).collect::<Vec<_>>(),
        n_boot,
        boot_seed + 2,
    );
    let fit_p1_gpr_h = ols_with_bootstrap(
        &p1_logn,
        &p1_rows.iter().map(|r| r.ops_gpr_half.log2()).collect::<Vec<_>>(),
        n_boot,
        boot_seed + 3,
    );
    let fit_p1_2k_3 = ols_with_bootstrap(
        &p1_logn,
        &p1_rows.iter().map(|r| r.ops_2k_3q.log2()).collect::<Vec<_>>(),
        n_boot,
        boot_seed + 4,
    );
    let fit_p1_gs4_3 = ols_with_bootstrap(
        &p1_logn,
        &p1_rows.iter().map(|r| r.ops_gs4_3q.log2()).collect::<Vec<_>>(),
        n_boot,
        boot_seed + 5,
    );
    let fit_p1_gpr_3 = ols_with_bootstrap(
        &p1_logn,
        &p1_rows.iter().map(|r| r.ops_gpr_3q.log2()).collect::<Vec<_>>(),
        n_boot,
        boot_seed + 6,
    );
    let fit_p1_rho = ols_with_bootstrap(
        &p1_logn,
        &p1_rows.iter().map(|r| r.ops_rho_cold.log2()).collect::<Vec<_>>(),
        n_boot,
        boot_seed + 7,
    );

    let mean_speedup_20b = {
        let rows20: Vec<&P1Row> = p1_rows.iter().filter(|r| r.bits == 20).collect();
        let sum_rho: f64 = rows20.iter().map(|r| r.ops_rho_cold).sum();
        let sum_gpr: f64 = rows20.iter().map(|r| r.ops_gpr_half).sum();
        sum_rho / sum_gpr
    };
    let mean_speedup_22b = {
        let rows22: Vec<&P1Row> = p1_rows.iter().filter(|r| r.bits == 22).collect();
        let sum_rho: f64 = rows22.iter().map(|r| r.ops_rho_cold).sum();
        let sum_gpr: f64 = rows22.iter().map(|r| r.ops_gpr_half).sum();
        sum_rho / sum_gpr
    };

    // =========================================================================
    // PANEL 2: Positive Control B — Exact Constant-Factor Hierarchy on W = N
    // 24 Prime-Order Curves (12b..16b) x 8 seeds = 192 solves/algorithm
    // =========================================================================
    let mut rng_p2_c = SplitMix64::new(cfg.streams["panel2_curves"]);
    let mut rng_p2_t = SplitMix64::new(cfg.streams["panel2_targets"]);
    let mut rng_p2_w = SplitMix64::new(cfg.streams["panel2_walks"]);

    let p2_curves: Vec<Curve> = cfg
        .panel2_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p2_c))
        .collect();

    let mut c_2k_all = Vec::new();
    let mut c_gs4_all = Vec::new();
    let mut c_gpr_all = Vec::new();
    let mut c_rho_all = Vec::new();
    let mut p2_total_trials = 0u64;
    let mut p2_total_verified = 0u64;

    #[derive(Default)]
    struct BitBucketC {
        c2k: Vec<f64>,
        cgs4: Vec<f64>,
        cgpr: Vec<f64>,
        crho: Vec<f64>,
    }
    let mut p2_by_bits: HashMap<u32, BitBucketC> = HashMap::new();

    for curve in &p2_curves {
        let sq = (curve.n as f64).sqrt();
        let entry = p2_by_bits.entry(curve.bits).or_default();
        for _ in 0..cfg.panel2_seeds_per_curve {
            let k = 1 + rng_p2_t.next_range(curve.n - 1);
            let q = curve.mul(k, curve.g);
            let r_2k = solve_standard_2_kangaroo(curve, q, 0, curve.n, rng_p2_w.next_u64());
            let r_gs4 = solve_gaudry_schost_4_kangaroo(curve, q, 0, curve.n, rng_p2_w.next_u64());
            let r_gpr = solve_gpr_neg_kangaroo(curve, q, 0, curve.n, rng_p2_w.next_u64());
            let r_rho = solve_pollard_rho_w16_neg(curve, q, rng_p2_w.next_u64());
            for r in [&r_2k, &r_gs4, &r_gpr, &r_rho] {
                p2_total_trials += 1;
                assert!(r.verified, "Panel 2 verification failed");
                p2_total_verified += 1;
            }
            let c1 = (r_2k.group_ops as f64) / sq;
            let c2 = (r_gs4.group_ops as f64) / sq;
            let c3 = (r_gpr.group_ops as f64) / sq;
            let c4 = (r_rho.group_ops as f64) / sq;
            c_2k_all.push(c1);
            c_gs4_all.push(c2);
            c_gpr_all.push(c3);
            c_rho_all.push(c4);
            entry.c2k.push(c1);
            entry.cgs4.push(c2);
            entry.cgpr.push(c3);
            entry.crho.push(c4);
        }
    }

    let p2_2k = mean_with_bootstrap(&c_2k_all, n_boot, boot_seed + 11);
    let p2_gs4 = mean_with_bootstrap(&c_gs4_all, n_boot, boot_seed + 12);
    let p2_gpr = mean_with_bootstrap(&c_gpr_all, n_boot, boot_seed + 13);
    let p2_rho = mean_with_bootstrap(&c_rho_all, n_boot, boot_seed + 14);

    // =========================================================================
    // PANEL 3A: Exact Split-Interval M-Bucket sqrt(M) Penalty (M in {1,4,16,64})
    // 20 Cold Prime-Order Curves (12b..16b) x 4 seeds = 80 solves per M
    // =========================================================================
    let mut rng_p3a_c = SplitMix64::new(cfg.streams["panel3a_curves"]);
    let mut rng_p3a_t = SplitMix64::new(cfg.streams["panel3a_targets"]);
    let mut rng_p3a_w = SplitMix64::new(cfg.streams["panel3a_walks"]);

    let p3a_curves: Vec<Curve> = cfg
        .panel3a_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p3a_c))
        .collect();

    let mut p3a_by_m: Vec<(u64, Vec<f64>, Vec<f64>)> = cfg
        .panel3a_buckets
        .iter()
        .map(|&m| (m, Vec::new(), Vec::new()))
        .collect();
    let mut p3a_total_trials = 0u64;
    let mut p3a_total_verified = 0u64;

    for curve in &p3a_curves {
        let sq = (curve.n as f64).sqrt();
        for _ in 0..cfg.panel3a_seeds_per_curve {
            let k = 1 + rng_p3a_t.next_range(curve.n - 1);
            let q = curve.mul(k, curve.g);
            for (m_idx, &m_b) in cfg.panel3a_buckets.iter().enumerate() {
                let res = solve_split_m_bucket_kangaroo(
                    curve,
                    q,
                    m_b,
                    cfg.panel3a_budget_mult,
                    rng_p3a_w.next_u64(),
                );
                p3a_total_trials += 1;
                assert!(res.verified && res.k_rec == k, "Panel 3A M-bucket verification failed");
                p3a_total_verified += 1;
                p3a_by_m[m_idx].1.push((res.total_ops as f64) / sq);
                p3a_by_m[m_idx].2.push(res.buckets_visited as f64);
            }
        }
    }

    let mut p3a_log2_m = Vec::new();
    let mut p3a_log2_c = Vec::new();
    let mut p3a_summary_rows = Vec::new();
    let mut c_m1 = 1.0f64;
    for (idx, (m_b, cs, bvis)) in p3a_by_m.iter().enumerate() {
        let (mc, lo, hi) = mean_with_bootstrap(cs, n_boot, boot_seed + 20 + idx as u64);
        if *m_b == 1 {
            c_m1 = mc;
        }
        let mean_bvis = bvis.iter().sum::<f64>() / (bvis.len() as f64);
        for &c_val in cs {
            p3a_log2_m.push((*m_b as f64).log2());
            p3a_log2_c.push(c_val.log2());
        }
        p3a_summary_rows.push((*m_b, mc, lo, hi, mc / c_m1, mean_bvis));
    }
    let p3a_fit = ols_with_bootstrap(&p3a_log2_m, &p3a_log2_c, n_boot, boot_seed + 30);
    let m64_over_m1 = p3a_summary_rows.last().unwrap().4;

    // =========================================================================
    // PANEL 3B: Zero Cold Interval Localization (28,000 Cold Targets, 28 Curves)
    // =========================================================================
    let mut rng_p3b_c = SplitMix64::new(cfg.streams["panel3b_curves"]);
    let mut rng_p3b_t = SplitMix64::new(cfg.streams["panel3b_targets"]);

    let p3b_curves: Vec<Curve> = cfg
        .panel3b_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p3b_c))
        .collect();

    let total_loc = p3b_curves.len() * cfg.panel3b_targets_per_curve;
    let mut scores_x = Vec::with_capacity(total_loc);
    let mut scores_y = Vec::with_capacity(total_loc);
    let mut scores_leg = Vec::with_capacity(total_loc);
    let mut scores_x2q = Vec::with_capacity(total_loc);

    let mut bins_x = Vec::with_capacity(total_loc);
    let mut bins_y = Vec::with_capacity(total_loc);
    let mut bins_leg = Vec::with_capacity(total_loc);
    let mut bins_x2q = Vec::with_capacity(total_loc);

    let mut half_lbl = Vec::with_capacity(total_loc);
    let mut quart_bin = Vec::with_capacity(total_loc);
    let mut oct_bin = Vec::with_capacity(total_loc);

    for curve in &p3b_curves {
        let pf = curve.p as f64;
        for _ in 0..cfg.panel3b_targets_per_curve {
            let k = 1 + rng_p3b_t.next_range(curve.n - 1);
            let q = curve.mul(k, curve.g);
            let q2 = curve.add(q, q);
            let (qx, qy) = match q {
                Point::Affine(x, y) => (x, y),
                Point::Infinity => (0, 0),
            };
            let q2x = match q2 {
                Point::Affine(x, _) => x,
                Point::Infinity => 0,
            };

            let sx = (qx as f64) / pf;
            let sy = (qy as f64) / pf;
            let leg_bit = if legendre(qx, curve.p) > 0 { 1usize } else { 0usize };
            let sx2 = (q2x as f64) / pf;

            scores_x.push(sx);
            scores_y.push(sy);
            scores_leg.push(leg_bit as f64);
            scores_x2q.push(sx2);

            bins_x.push(((sx * 8.0).floor() as usize).min(7));
            bins_y.push(((sy * 8.0).floor() as usize).min(7));
            bins_leg.push(leg_bit);
            bins_x2q.push(((sx2 * 8.0).floor() as usize).min(7));

            let half = if 2 * k >= curve.n { 1u8 } else { 0u8 };
            let quart = (((4u128 * (k as u128)) / (curve.n as u128)) as usize).min(3);
            let oct = (((8u128 * (k as u128)) / (curve.n as u128)) as usize).min(7);
            half_lbl.push(half);
            quart_bin.push(quart);
            oct_bin.push(oct);
        }
    }

    struct LocRow {
        name: &'static str,
        auc_half: f64,
        mi_raw_quart: f64,
        mi_bc_quart: f64,
        mi_raw_oct: f64,
        mi_bc_oct: f64,
        cond_ent_ratio_oct: f64,
    }

    let obs_specs: [(&str, &[f64], &[usize], usize); 4] = [
        ("x_over_p", &scores_x, &bins_x, 8),
        ("y_over_p", &scores_y, &bins_y, 8),
        ("legendre_x", &scores_leg, &bins_leg, 2),
        ("x_2q_over_p", &scores_x2q, &bins_x2q, 8),
    ];

    let mut loc_rows = Vec::new();
    let mut max_auc_dev = 0.0f64;
    let mut max_mi_bc = 0.0f64;
    for (name, sc, xb, nx) in obs_specs {
        let auc = roc_auc(sc, &half_lbl);
        let (mr_q, mbc_q, _, _) = mutual_info_discrete(xb, &quart_bin, nx, 4);
        let (mr_o, mbc_o, hy_o, hy_given_x_o) = mutual_info_discrete(xb, &oct_bin, nx, 8);
        max_auc_dev = max_auc_dev.max((auc - 0.5).abs());
        max_mi_bc = max_mi_bc.max(mbc_q).max(mbc_o);
        loc_rows.push(LocRow {
            name,
            auc_half: auc,
            mi_raw_quart: mr_q,
            mi_bc_quart: mbc_q,
            mi_raw_oct: mr_o,
            mi_bc_oct: mbc_o,
            cond_ent_ratio_oct: hy_given_x_o / hy_o,
        });
    }

    // =========================================================================
    // PANEL 4: End-to-End Live Benchmarks (28 Cold Prime-Order Curves 12b..18b)
    // =========================================================================
    let mut rng_p4_t = SplitMix64::new(cfg.streams["panel4_targets"]);
    let mut rng_p4_w = SplitMix64::new(cfg.streams["panel4_walks"]);

    struct ArmAccum {
        name: &'static str,
        trials: u64,
        verified: u64,
        logn_all: Vec<f64>,
        logops_all: Vec<f64>,
        c_vals: Vec<f64>,
        wall_ms: f64,
        curve_means: Vec<f64>,
    }

    let arm_names = [
        "planted_sqrt_n_gpr_kangaroo",
        "pollard_rho_w16_neg",
        "gpr_neg_kangaroo_full",
        "gaudry_schost_4k_full",
        "standard_2k_full",
        "split_16bucket_kangaroo",
    ];
    let mut arms: Vec<ArmAccum> = arm_names
        .iter()
        .map(|&name| ArmAccum {
            name,
            trials: 0,
            verified: 0,
            logn_all: Vec::new(),
            logops_all: Vec::new(),
            c_vals: Vec::new(),
            wall_ms: 0.0,
            curve_means: Vec::new(),
        })
        .collect();

    for curve in &p3b_curves {
        let logn = (curve.n as f64).log2();
        let sq = (curve.n as f64).sqrt();
        let w_half = ((curve.n as f64).sqrt().floor() as u64).max(16);

        // Arm 0: planted_sqrt_n_gpr_kangaroo (1 seed/curve -> 28/28)
        {
            let a_lo = rng_p4_t.next_range(curve.n - w_half);
            let k = a_lo + rng_p4_t.next_range(w_half);
            let q = curve.mul(k, curve.g);
            let t0 = Instant::now();
            let res = solve_gpr_neg_kangaroo(curve, q, a_lo, w_half, rng_p4_w.next_u64());
            let dt_ms = t0.elapsed().as_secs_f64() * 1000.0;
            assert!(res.verified, "Panel 4 Arm 0 verification failed");
            arms[0].trials += 1;
            arms[0].verified += 1;
            arms[0].logn_all.push(logn);
            arms[0].logops_all.push((res.group_ops as f64).log2());
            arms[0].c_vals.push((res.group_ops as f64) / sq);
            arms[0].wall_ms += dt_ms;
            arms[0].curve_means.push(res.group_ops as f64);
        }

        // Arms 1..4 on identical 4 seeded cold instances per curve (112/112 each!)
        let mut sum_arm = [0.0f64; 4];
        for _ in 0..cfg.panel4_seeds_full {
            let k = 1 + rng_p4_t.next_range(curve.n - 1);
            let q = curve.mul(k, curve.g);
            let seed_base = rng_p4_w.next_u64();

            // Arm 1: pollard_rho_w16_neg
            let t0 = Instant::now();
            let r1 = solve_pollard_rho_w16_neg(curve, q, seed_base);
            arms[1].wall_ms += t0.elapsed().as_secs_f64() * 1000.0;
            assert!(r1.verified, "Panel 4 rho verification failed");

            // Arm 2: gpr_neg_kangaroo_full
            let t0 = Instant::now();
            let r2 = solve_gpr_neg_kangaroo(curve, q, 0, curve.n, seed_base.wrapping_add(11));
            arms[2].wall_ms += t0.elapsed().as_secs_f64() * 1000.0;
            assert!(r2.verified, "Panel 4 gpr_full verification failed");

            // Arm 3: gaudry_schost_4k_full
            let t0 = Instant::now();
            let r3 =
                solve_gaudry_schost_4_kangaroo(curve, q, 0, curve.n, seed_base.wrapping_add(22));
            arms[3].wall_ms += t0.elapsed().as_secs_f64() * 1000.0;
            assert!(r3.verified, "Panel 4 gs4_full verification failed");

            // Arm 4: standard_2k_full
            let t0 = Instant::now();
            let r4 = solve_standard_2_kangaroo(curve, q, 0, curve.n, seed_base.wrapping_add(33));
            arms[4].wall_ms += t0.elapsed().as_secs_f64() * 1000.0;
            assert!(r4.verified, "Panel 4 2k_full verification failed");

            let res_arr = [r1, r2, r3, r4];
            for (k_i, res) in res_arr.into_iter().enumerate() {
                let a = &mut arms[1 + k_i];
                a.trials += 1;
                a.verified += 1;
                a.logn_all.push(logn);
                a.logops_all.push((res.group_ops as f64).log2());
                a.c_vals.push((res.group_ops as f64) / sq);
                sum_arm[k_i] += res.group_ops as f64;
            }
        }
        for k_i in 0..4 {
            arms[1 + k_i]
                .curve_means
                .push(sum_arm[k_i] / (cfg.panel4_seeds_full as f64));
        }

        // Arm 5: split_16bucket_kangaroo (1 seed/curve -> 28/28)
        {
            let k = 1 + rng_p4_t.next_range(curve.n - 1);
            let q = curve.mul(k, curve.g);
            let t0 = Instant::now();
            let res = solve_split_m_bucket_kangaroo(
                curve,
                q,
                cfg.panel4_split_buckets,
                cfg.panel3a_budget_mult,
                rng_p4_w.next_u64(),
            );
            let dt_ms = t0.elapsed().as_secs_f64() * 1000.0;
            assert!(res.verified, "Panel 4 Arm 5 verification failed");
            arms[5].trials += 1;
            arms[5].verified += 1;
            arms[5].logn_all.push(logn);
            arms[5].logops_all.push((res.total_ops as f64).log2());
            arms[5].c_vals.push((res.total_ops as f64) / sq);
            arms[5].wall_ms += dt_ms;
            arms[5].curve_means.push(res.total_ops as f64);
        }
    }

    // Curve-level win counts of pollard_rho_w16_neg against each cold kangaroo arm
    let n_p4_curves = p3b_curves.len();
    let mut rho_wins_vs_gpr = 0usize;
    let mut rho_wins_vs_gs4 = 0usize;
    let mut rho_wins_vs_2k = 0usize;
    let mut rho_wins_vs_split16 = 0usize;
    for ci in 0..n_p4_curves {
        let r = arms[1].curve_means[ci];
        if r < arms[2].curve_means[ci] {
            rho_wins_vs_gpr += 1;
        }
        if r < arms[3].curve_means[ci] {
            rho_wins_vs_gs4 += 1;
        }
        if r < arms[4].curve_means[ci] {
            rho_wins_vs_2k += 1;
        }
        if r < arms[5].curve_means[ci] {
            rho_wins_vs_split16 += 1;
        }
    }

    let p4_total_trials: u64 = arms.iter().map(|a| a.trials).sum();
    let p4_total_verified: u64 = arms.iter().map(|a| a.verified).sum();

    let arm_fits: Vec<_> = arms
        .iter()
        .enumerate()
        .map(|(idx, a)| {
            let fit = ols_with_bootstrap(
                &a.logn_all,
                &a.logops_all,
                n_boot,
                boot_seed + 40 + idx as u64,
            );
            let c_stat = mean_with_bootstrap(&a.c_vals, n_boot, boot_seed + 60 + idx as u64);
            (fit, c_stat)
        })
        .collect();

    let total_wall_s = t_start.elapsed().as_secs_f64();

    // =========================================================================
    // Emit clean JSON report
    // =========================================================================
    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-POLLARD-KANGAROO-GAUDRY-SCHOST-INTERVAL-WALL-20261225\",\n");
    json.push_str("  \"experiment_id\": \"EXP-PPKG-001\",\n");
    json.push_str(&format!("  \"wall_s\": {},\n", fmt_f64(total_wall_s)));

    // Panel 1 summary & rows
    json.push_str("  \"panel1_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p1_curves.len()));
    json.push_str(&format!("    \"total_trials\": {},\n", p1_total_trials));
    json.push_str(&format!("    \"total_verified\": {},\n", p1_total_verified));
    json.push_str(&format!(
        "    \"ols_2k_half\": {{\"slope\": {}, \"ci_lo\": {}, \"ci_hi\": {}, \"r2\": {}}},\n",
        fmt_f64(fit_p1_2k_h.slope),
        fmt_f64(fit_p1_2k_h.ci_lo),
        fmt_f64(fit_p1_2k_h.ci_hi),
        fmt_f64(fit_p1_2k_h.r2)
    ));
    json.push_str(&format!(
        "    \"ols_gs4_half\": {{\"slope\": {}, \"ci_lo\": {}, \"ci_hi\": {}, \"r2\": {}}},\n",
        fmt_f64(fit_p1_gs4_h.slope),
        fmt_f64(fit_p1_gs4_h.ci_lo),
        fmt_f64(fit_p1_gs4_h.ci_hi),
        fmt_f64(fit_p1_gs4_h.r2)
    ));
    json.push_str(&format!(
        "    \"ols_gpr_half\": {{\"slope\": {}, \"ci_lo\": {}, \"ci_hi\": {}, \"r2\": {}}},\n",
        fmt_f64(fit_p1_gpr_h.slope),
        fmt_f64(fit_p1_gpr_h.ci_lo),
        fmt_f64(fit_p1_gpr_h.ci_hi),
        fmt_f64(fit_p1_gpr_h.r2)
    ));
    json.push_str(&format!(
        "    \"ols_2k_3q\": {{\"slope\": {}, \"ci_lo\": {}, \"ci_hi\": {}, \"r2\": {}}},\n",
        fmt_f64(fit_p1_2k_3.slope),
        fmt_f64(fit_p1_2k_3.ci_lo),
        fmt_f64(fit_p1_2k_3.ci_hi),
        fmt_f64(fit_p1_2k_3.r2)
    ));
    json.push_str(&format!(
        "    \"ols_gs4_3q\": {{\"slope\": {}, \"ci_lo\": {}, \"ci_hi\": {}, \"r2\": {}}},\n",
        fmt_f64(fit_p1_gs4_3.slope),
        fmt_f64(fit_p1_gs4_3.ci_lo),
        fmt_f64(fit_p1_gs4_3.ci_hi),
        fmt_f64(fit_p1_gs4_3.r2)
    ));
    json.push_str(&format!(
        "    \"ols_gpr_3q\": {{\"slope\": {}, \"ci_lo\": {}, \"ci_hi\": {}, \"r2\": {}}},\n",
        fmt_f64(fit_p1_gpr_3.slope),
        fmt_f64(fit_p1_gpr_3.ci_lo),
        fmt_f64(fit_p1_gpr_3.ci_hi),
        fmt_f64(fit_p1_gpr_3.r2)
    ));
    json.push_str(&format!(
        "    \"ols_rho_cold\": {{\"slope\": {}, \"ci_lo\": {}, \"ci_hi\": {}, \"r2\": {}}},\n",
        fmt_f64(fit_p1_rho.slope),
        fmt_f64(fit_p1_rho.ci_lo),
        fmt_f64(fit_p1_rho.ci_hi),
        fmt_f64(fit_p1_rho.r2)
    ));
    json.push_str(&format!(
        "    \"speedup_gpr_half_vs_rho_20b\": {},\n",
        fmt_f64(mean_speedup_20b)
    ));
    json.push_str(&format!(
        "    \"speedup_gpr_half_vs_rho_22b\": {}\n",
        fmt_f64(mean_speedup_22b)
    ));
    json.push_str("  },\n");

    json.push_str("  \"panel1_curves\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"w_half\": {}, \"w_3q\": {}, \"ops_2k_half\": {}, \"ops_gs4_half\": {}, \"ops_gpr_half\": {}, \"ops_2k_3q\": {}, \"ops_gs4_3q\": {}, \"ops_gpr_3q\": {}, \"ops_rho_cold\": {}}}{}\n",
            r.curve_idx, r.bits, r.p, r.n, r.w_half, r.w_3q,
            fmt_f64(r.ops_2k_half), fmt_f64(r.ops_gs4_half), fmt_f64(r.ops_gpr_half),
            fmt_f64(r.ops_2k_3q), fmt_f64(r.ops_gs4_3q), fmt_f64(r.ops_gpr_3q),
            fmt_f64(r.ops_rho_cold), comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 2 summary & breakdown
    json.push_str("  \"panel2_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p2_curves.len()));
    json.push_str(&format!("    \"solves_per_alg\": {},\n", c_2k_all.len()));
    json.push_str(&format!("    \"total_trials\": {},\n", p2_total_trials));
    json.push_str(&format!("    \"total_verified\": {},\n", p2_total_verified));
    json.push_str(&format!(
        "    \"standard_2_kangaroo\": {{\"c_mean\": {}, \"ci_lo\": {}, \"ci_hi\": {}}},\n",
        fmt_f64(p2_2k.0), fmt_f64(p2_2k.1), fmt_f64(p2_2k.2)
    ));
    json.push_str(&format!(
        "    \"gaudry_schost_4_kangaroo\": {{\"c_mean\": {}, \"ci_lo\": {}, \"ci_hi\": {}}},\n",
        fmt_f64(p2_gs4.0), fmt_f64(p2_gs4.1), fmt_f64(p2_gs4.2)
    ));
    json.push_str(&format!(
        "    \"gpr_neg_kangaroo\": {{\"c_mean\": {}, \"ci_lo\": {}, \"ci_hi\": {}}},\n",
        fmt_f64(p2_gpr.0), fmt_f64(p2_gpr.1), fmt_f64(p2_gpr.2)
    ));
    json.push_str(&format!(
        "    \"pollard_rho_w16_neg\": {{\"c_mean\": {}, \"ci_lo\": {}, \"ci_hi\": {}}},\n",
        fmt_f64(p2_rho.0), fmt_f64(p2_rho.1), fmt_f64(p2_rho.2)
    ));
    let strict_order = p2_rho.0 < p2_gpr.0 && p2_gpr.0 < p2_gs4.0 && p2_gs4.0 < p2_2k.0;
    json.push_str(&format!("    \"strict_hierarchy_holds\": {}\n", strict_order));
    json.push_str("  },\n");

    json.push_str("  \"panel2_by_bits\": [\n");
    let mut b_keys: Vec<u32> = p2_by_bits.keys().copied().collect();
    b_keys.sort();
    for (idx, b) in b_keys.iter().enumerate() {
        let b_entry = &p2_by_bits[b];
        let (v2k, vgs4, vgpr, vrho) = (&b_entry.c2k, &b_entry.cgs4, &b_entry.cgpr, &b_entry.crho);
        let m = |v: &[f64]| v.iter().sum::<f64>() / (v.len() as f64);
        let comma = if idx + 1 < b_keys.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"n_solves\": {}, \"c_2k\": {}, \"c_gs4\": {}, \"c_gpr\": {}, \"c_rho\": {}}}{}\n",
            b, v2k.len(), fmt_f64(m(v2k)), fmt_f64(m(vgs4)), fmt_f64(m(vgpr)), fmt_f64(m(vrho)), comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3A summary
    json.push_str("  \"panel3a_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p3a_curves.len()));
    json.push_str(&format!("    \"total_trials\": {},\n", p3a_total_trials));
    json.push_str(&format!("    \"total_verified\": {},\n", p3a_total_verified));
    json.push_str(&format!(
        "    \"ols_log2_m\": {{\"slope\": {}, \"ci_lo\": {}, \"ci_hi\": {}, \"r2\": {}}},\n",
        fmt_f64(p3a_fit.slope),
        fmt_f64(p3a_fit.ci_lo),
        fmt_f64(p3a_fit.ci_hi),
        fmt_f64(p3a_fit.r2)
    ));
    json.push_str(&format!(
        "    \"m64_over_m1_ratio\": {},\n",
        fmt_f64(m64_over_m1)
    ));
    json.push_str("    \"buckets\": [\n");
    for (idx, (m_b, mc, lo, hi, ratio, bvis)) in p3a_summary_rows.iter().enumerate() {
        let comma = if idx + 1 < p3a_summary_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"m_buckets\": {}, \"c_mean\": {}, \"ci_lo\": {}, \"ci_hi\": {}, \"ratio_vs_m1\": {}, \"mean_buckets_visited\": {}}}{}\n",
            m_b, fmt_f64(*mc), fmt_f64(*lo), fmt_f64(*hi), fmt_f64(*ratio), fmt_f64(*bvis), comma
        ));
    }
    json.push_str("    ]\n");
    json.push_str("  },\n");

    // Panel 3B summary
    json.push_str("  \"panel3b_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p3b_curves.len()));
    json.push_str(&format!("    \"total_targets\": {},\n", total_loc));
    json.push_str(&format!(
        "    \"max_abs_auc_dev_from_half\": {},\n",
        fmt_f64(max_auc_dev)
    ));
    json.push_str(&format!("    \"max_mi_bc_bits\": {},\n", fmt_f64(max_mi_bc)));
    json.push_str("    \"observables\": [\n");
    for (idx, r) in loc_rows.iter().enumerate() {
        let comma = if idx + 1 < loc_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"name\": \"{}\", \"auc_half\": {}, \"mi_raw_quart\": {}, \"mi_bc_quart\": {}, \"mi_raw_oct\": {}, \"mi_bc_oct\": {}, \"cond_ent_ratio_oct\": {}}}{}\n",
            r.name, fmt_f64(r.auc_half), fmt_f64(r.mi_raw_quart), fmt_f64(r.mi_bc_quart),
            fmt_f64(r.mi_raw_oct), fmt_f64(r.mi_bc_oct), fmt_f64(r.cond_ent_ratio_oct), comma
        ));
    }
    json.push_str("    ]\n");
    json.push_str("  },\n");

    // Panel 4 summary
    let c_rho_p4 = arm_fits[1].1 .0;
    let c_2k_p4 = arm_fits[4].1 .0;
    let c_split16_p4 = arm_fits[5].1 .0;
    json.push_str("  \"panel4_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", n_p4_curves));
    json.push_str(&format!("    \"total_trials\": {},\n", p4_total_trials));
    json.push_str(&format!("    \"total_verified\": {},\n", p4_total_verified));
    json.push_str(&format!("    \"rho_wins_vs_gpr\": {},\n", rho_wins_vs_gpr));
    json.push_str(&format!("    \"rho_wins_vs_gs4\": {},\n", rho_wins_vs_gs4));
    json.push_str(&format!("    \"rho_wins_vs_2k\": {},\n", rho_wins_vs_2k));
    json.push_str(&format!(
        "    \"rho_wins_vs_split16\": {},\n",
        rho_wins_vs_split16
    ));
    json.push_str(&format!(
        "    \"split16_over_2k_ratio\": {},\n",
        fmt_f64(c_split16_p4 / c_2k_p4)
    ));
    json.push_str(&format!(
        "    \"split16_over_rho_ratio\": {},\n",
        fmt_f64(c_split16_p4 / c_rho_p4)
    ));
    json.push_str("    \"arms\": [\n");
    for (idx, a) in arms.iter().enumerate() {
        let (fit, c_stat) = &arm_fits[idx];
        let comma = if idx + 1 < arms.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"name\": \"{}\", \"trials\": {}, \"verified\": {}, \"ols_slope\": {}, \"ols_ci_lo\": {}, \"ols_ci_hi\": {}, \"ols_r2\": {}, \"c_mean\": {}, \"c_ci_lo\": {}, \"c_ci_hi\": {}, \"wall_ms\": {}}}{}\n",
            a.name, a.trials, a.verified,
            fmt_f64(fit.slope), fmt_f64(fit.ci_lo), fmt_f64(fit.ci_hi), fmt_f64(fit.r2),
            fmt_f64(c_stat.0), fmt_f64(c_stat.1), fmt_f64(c_stat.2), fmt_f64(a.wall_ms), comma
        ));
    }
    json.push_str("    ]\n");
    json.push_str("  }\n");
    json.push_str("}\n");

    let out_p = Path::new(&out_path);
    if let Some(parent) = out_p.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(out_p, json).expect("failed to write results.json");
    eprintln!(
        "Wave 85A complete in {:.3}s | P1 {}/{} | P2 {}/{} (C: rho={:.3} < gpr={:.3} < gs4={:.3} < 2k={:.3}) | P3A {}/{} (slope={:.3}, M64/M1={:.2}x) | P3B {} targets (max|AUC-0.5|={:.4}, max MI_bc={:.6}) | P4 {}/{}",
        total_wall_s,
        p1_total_verified, p1_total_trials,
        p2_total_verified, p2_total_trials,
        p2_rho.0, p2_gpr.0, p2_gs4.0, p2_2k.0,
        p3a_total_verified, p3a_total_trials, p3a_fit.slope, m64_over_m1,
        total_loc, max_auc_dev, max_mi_bc,
        p4_total_verified, p4_total_trials
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_prime_order_curve_and_all_solvers() {
        let mut rng = SplitMix64::new(987654321);
        let curve = generate_prime_order_curve(14, &mut rng);
        assert!(ec::is_prime(curve.p));
        assert!(ec::is_prime(curve.n));
        assert_ne!(curve.p, curve.n);
        assert!(curve.is_on_curve(curve.g));
        assert_eq!(curve.mul(curve.n, curve.g), Point::Infinity);

        let k = 1 + rng.next_range(curve.n - 1);
        let q = curve.mul(k, curve.g);

        let r2k = solve_standard_2_kangaroo(&curve, q, 0, curve.n, 101);
        assert!(r2k.verified && r2k.k_rec == k);

        let rgs4 = solve_gaudry_schost_4_kangaroo(&curve, q, 0, curve.n, 202);
        assert!(rgs4.verified && rgs4.k_rec == k);

        let rgpr = solve_gpr_neg_kangaroo(&curve, q, 0, curve.n, 303);
        assert!(rgpr.verified && rgpr.k_rec == k);

        let rrho = solve_pollard_rho_w16_neg(&curve, q, 404);
        assert!(rrho.verified && rrho.k_rec == k);

        let rsplit = solve_split_m_bucket_kangaroo(&curve, q, 4, 4.0, 505);
        assert!(rsplit.verified && rsplit.k_rec == k);
    }

    #[test]
    fn test_short_interval_recovery_and_stats() {
        let mut rng = SplitMix64::new(135792468);
        let curve = generate_prime_order_curve(16, &mut rng);
        let w = (curve.n as f64).sqrt().floor() as u64;
        let a_lo = rng.next_range(curve.n - w);
        let k = a_lo + rng.next_range(w);
        let q = curve.mul(k, curve.g);

        let r = solve_gpr_neg_kangaroo(&curve, q, a_lo, w, 777);
        assert!(r.verified && r.k_rec == k);

        let xs = [1.0, 2.0, 3.0, 4.0];
        let ys = [2.0, 4.0, 6.0, 8.0];
        let (s, ic, r2) = stats::ols_raw(&xs, &ys);
        assert!((s - 2.0).abs() < 1e-12);
        assert!(ic.abs() < 1e-12);
        assert!((r2 - 1.0).abs() < 1e-12);

        let auc_perf = roc_auc(&[0.1, 0.2, 0.8, 0.9], &[0, 0, 1, 1]);
        assert!((auc_perf - 1.0).abs() < 1e-12);

        let (_, mi_bc, _, _) = mutual_info_discrete(&[0, 0, 1, 1], &[0, 0, 1, 1], 2, 2);
        assert!(mi_bc > 0.5);
    }
}
