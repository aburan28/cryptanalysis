#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_twocore_colg_wiedemann::ec::{
    build_ec_factor_base, generate_prime_order_curves, run_ec_paired_ic, solve_ec_pollard_rho,
    EcPairTable,
};
use prime_twocore_colg_wiedemann::field::{pow_mod, SplitMix64};
use prime_twocore_colg_wiedemann::fp_mul::{
    generate_safe_primes, run_fp_mul_paired_ic, solve_fp_mul_pollard_rho,
};
use prime_twocore_colg_wiedemann::generate_planted_stream;
use prime_twocore_colg_wiedemann::stats::{geomean_f64, mean_f64, ols_fit};
use prime_twocore_colg_wiedemann::wiedemann::{
    solve_full_saturation_streaming, solve_twocore_streaming,
};

#[derive(Debug)]
struct SeedsConfig {
    modulus_n: u64,
    p1_b_sizes: Vec<usize>,
    p1_arities: Vec<usize>,
    p1_replicates: usize,
    p1_base_seed: u64,

    p2_bit_lengths: Vec<u32>,
    p2_curves_per_bit: usize,
    p2_targets_per_curve: usize,
    p2_arities: Vec<usize>,
    p2_curve_seed: u64,
    p2_target_seed: u64,
    p2_rho_steps: usize,

    p3_bit_lengths: Vec<u32>,
    p3_primes_per_bit: usize,
    p3_targets_per_prime: usize,
    p3_fb_sizes: Vec<usize>,
    p3_prime_seed: u64,
    p3_target_seed: u64,
    p3_rho_steps: usize,
}

fn extract_section<'a>(text: &'a str, key: &str) -> &'a str {
    let needle = format!("\"{key}\"");
    let start = text.find(&needle).expect("missing section key in SEEDS.json");
    let brace = text[start..].find('{').expect("missing '{'") + start;
    let mut depth = 0usize;
    for (off, ch) in text[brace..].char_indices() {
        if ch == '{' {
            depth += 1;
        } else if ch == '}' {
            depth -= 1;
            if depth == 0 {
                return &text[brace..=(brace + off)];
            }
        }
    }
    panic!("unclosed section {key}");
}

fn parse_u64_field(sec: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = sec.find(&needle).expect("missing u64 field");
    let colon = sec[pos..].find(':').expect("missing ':'") + pos + 1;
    let rest = sec[colon..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().expect("invalid u64")
}

fn parse_usize_array(sec: &str, key: &str) -> Vec<usize> {
    let needle = format!("\"{key}\"");
    let pos = sec.find(&needle).expect("missing array field");
    let lb = sec[pos..].find('[').expect("missing '['") + pos + 1;
    let rb = sec[lb..].find(']').expect("missing ']'") + lb;
    sec[lb..rb]
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<usize>().expect("invalid usize in array"))
        .collect()
}

fn parse_seeds(path: &str) -> SeedsConfig {
    let txt = fs::read_to_string(path).expect("failed to read SEEDS.json");
    let p1 = extract_section(&txt, "panel1");
    let p2 = extract_section(&txt, "panel2");
    let p3 = extract_section(&txt, "panel3");
    SeedsConfig {
        modulus_n: parse_u64_field(p1, "modulus_n"),
        p1_b_sizes: parse_usize_array(p1, "b_sizes"),
        p1_arities: parse_usize_array(p1, "arities"),
        p1_replicates: parse_u64_field(p1, "replicates") as usize,
        p1_base_seed: parse_u64_field(p1, "base_seed"),

        p2_bit_lengths: parse_usize_array(p2, "bit_lengths")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        p2_curves_per_bit: parse_u64_field(p2, "curves_per_bit") as usize,
        p2_targets_per_curve: parse_u64_field(p2, "targets_per_curve") as usize,
        p2_arities: parse_usize_array(p2, "arities"),
        p2_curve_seed: parse_u64_field(p2, "curve_seed"),
        p2_target_seed: parse_u64_field(p2, "target_seed"),
        p2_rho_steps: parse_u64_field(p2, "rho_r_steps") as usize,

        p3_bit_lengths: parse_usize_array(p3, "bit_lengths")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        p3_primes_per_bit: parse_u64_field(p3, "primes_per_bit") as usize,
        p3_targets_per_prime: parse_u64_field(p3, "targets_per_prime") as usize,
        p3_fb_sizes: parse_usize_array(p3, "fb_sizes"),
        p3_prime_seed: parse_u64_field(p3, "prime_seed"),
        p3_target_seed: parse_u64_field(p3, "target_seed"),
        p3_rho_steps: parse_u64_field(p3, "rho_r_steps") as usize,
    }
}

#[derive(Clone, Debug)]
struct Panel1Replicate {
    b_size: usize,
    arity: usize,
    rep: usize,
    r_full: usize,
    r_2core: usize,
    v_2core: usize,
    rows_2core: usize,
    full_matvecs: u64,
    tw_matvecs: u64,
    full_fn_ops: u64,
    tw_fn_ops: u64,
    tw_peel_ops: u64,
    full_wall_us: u64,
    tw_wall_us: u64,
    full_verified: bool,
    tw_verified: bool,
    left_pivot_verified: bool,
}

#[derive(Clone, Debug)]
struct Panel2Row {
    bits: u32,
    p: u64,
    order: u64,
    target_idx: usize,
    arity: usize,
    fb_size: usize,
    r_full: usize,
    r_2core: usize,
    v_2core: usize,
    full_total_ec_ops: u64,
    tw_total_ec_ops: u64,
    full_collect_ec_ops: u64,
    tw_collect_ec_ops: u64,
    full_fpm_ops: u64,
    tw_fpm_ops: u64,
    rho_ec_ops: u64,
    rho_fpm_ops: u64,
    full_verified: bool,
    tw_verified: bool,
    rho_verified: bool,
}

#[derive(Clone, Debug)]
struct Panel3Row {
    bits: u32,
    p: u64,
    q: u64,
    target_idx: usize,
    fb_size: usize,
    r_full: usize,
    r_2core: usize,
    v_2core: usize,
    full_trials: u64,
    tw_trials: u64,
    full_total_ops: u64,
    tw_total_ops: u64,
    rho_mul_ops: u64,
    full_verified: bool,
    tw_verified: bool,
    rho_verified: bool,
}

fn run_panel1(cfg: &SeedsConfig) -> Vec<Panel1Replicate> {
    let mut jobs: Vec<(usize, usize, usize, u64)> = Vec::new();
    let mut job_id = 0u64;
    for &arity in &cfg.p1_arities {
        for &b_size in &cfg.p1_b_sizes {
            for rep in 0..cfg.p1_replicates {
                let seed = cfg
                    .p1_base_seed
                    .wrapping_add(job_id.wrapping_mul(0x9e37_79b9_7f4a_7c15));
                jobs.push((b_size, arity, rep, seed));
                job_id += 1;
            }
        }
    }

    if jobs.is_empty() {
        return Vec::new();
    }
    // Parallelize independent replicates across up to 32 worker threads (pure std::thread::scope).
    // Sort jobs descending by b_size (round-robin stride assignment) so heavy |B|=16384 solves
    // are evenly balanced across threads!
    jobs.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| b.1.cmp(&a.1)));
    let n_threads = 32usize.min(jobs.len());
    let mut buckets: Vec<Vec<(usize, usize, usize, u64)>> = vec![Vec::new(); n_threads];
    for (idx, job) in jobs.into_iter().enumerate() {
        buckets[idx % n_threads].push(job);
    }
    let modulus = cfg.modulus_n;

    let mut all_results: Vec<Panel1Replicate> = std::thread::scope(|s| {
        let mut handles = Vec::new();
        for bucket in &buckets {
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(bucket.len());
                for &(b_size, arity, rep, seed) in bucket {
                    let ln_b = (b_size as f64).ln();
                    let stream_len =
                        (((b_size as f64) / (arity as f64)) * (ln_b + 12.0)).ceil() as usize + 128;
                    let (stream, _z, true_k) =
                        generate_planted_stream(b_size, arity, stream_len, modulus, seed);
                    let tw = solve_twocore_streaming(
                        &stream,
                        b_size,
                        arity,
                        modulus,
                        true_k,
                        seed ^ 0xA5A5_1234,
                        true,
                    )
                    .expect("Panel 1 twocore solve failed");
                    let fs = solve_full_saturation_streaming(
                        &stream,
                        b_size,
                        modulus,
                        true_k,
                        seed ^ 0x5A5A_4321,
                    )
                    .expect("Panel 1 full-saturation solve failed");

                    local.push(Panel1Replicate {
                        b_size,
                        arity,
                        rep,
                        r_full: fs.stop_relations,
                        r_2core: tw.stop_relations,
                        v_2core: tw.active_fb_cols,
                        rows_2core: tw.active_rows,
                        full_matvecs: fs.matvecs,
                        tw_matvecs: tw.matvecs,
                        full_fn_ops: fs.fn_ops,
                        tw_fn_ops: tw.fn_ops,
                        tw_peel_ops: tw.peel_ops,
                        full_wall_us: fs.wall_us,
                        tw_wall_us: tw.wall_us,
                        full_verified: fs.kernel_verified && fs.dlog_verified,
                        tw_verified: tw.kernel_verified && tw.dlog_verified,
                        left_pivot_verified: tw.left_pivot_verified,
                    });
                }
                local
            }));
        }
        let mut merged = Vec::new();
        for h in handles {
            merged.extend(h.join().expect("panel1 worker panicked"));
        }
        merged
    });

    all_results.sort_by_key(|r| (r.arity, r.b_size, r.rep));
    all_results
}

fn run_panel2(cfg: &SeedsConfig) -> Vec<Panel2Row> {
    let mut rows = Vec::new();
    let mut rng_targets = SplitMix64::new(cfg.p2_target_seed);

    for &bits in &cfg.p2_bit_lengths {
        let curves = generate_prime_order_curves(bits, cfg.p2_curves_per_bit, cfg.p2_curve_seed);
        for (c_idx, curve) in curves.iter().enumerate() {
            let p_cbrt = (curve.p as f64).cbrt();
            let fb_m2 = ((0.90 * p_cbrt).round() as usize).max(24);
            let fb_m3 = ((0.70 * p_cbrt).round() as usize).max(24);

            let table_m2 = EcPairTable::build(curve, build_ec_factor_base(curve, fb_m2));
            let table_m3 = EcPairTable::build(curve, build_ec_factor_base(curve, fb_m3));

            for t_idx in 0..cfg.p2_targets_per_curve {
                let true_k = rng_targets.next_nonzero_mod(curve.order);
                let q_pt = curve.scalar_mul(curve.gen, true_k);
                let base_seed = cfg
                    .p2_target_seed
                    .wrapping_add(((bits as u64) << 24) | ((c_idx as u64) << 12) | (t_idx as u64));

                let rho = solve_ec_pollard_rho(curve, q_pt, cfg.p2_rho_steps, base_seed ^ 0x9999)
                    .expect("Panel 2 Pollard rho failed");

                for &arity in &cfg.p2_arities {
                    let table = if arity == 2 { &table_m2 } else { &table_m3 };
                    let paired = run_ec_paired_ic(
                        curve,
                        table,
                        q_pt,
                        true_k,
                        arity,
                        base_seed ^ ((arity as u64) << 40),
                    )
                    .expect("Panel 2 EC IC failed");

                    rows.push(Panel2Row {
                        bits,
                        p: curve.p,
                        order: curve.order,
                        target_idx: c_idx * cfg.p2_targets_per_curve + t_idx,
                        arity,
                        fb_size: table.fb.len(),
                        r_full: paired.full_sat.stop_relations,
                        r_2core: paired.twocore.stop_relations,
                        v_2core: paired.twocore.active_fb_cols,
                        full_total_ec_ops: paired.full_sat.total_ec_ops,
                        tw_total_ec_ops: paired.twocore.total_ec_ops,
                        full_collect_ec_ops: paired.full_sat.collect_ec_ops,
                        tw_collect_ec_ops: paired.twocore.collect_ec_ops,
                        full_fpm_ops: paired.full_sat.total_fpm_ops,
                        tw_fpm_ops: paired.twocore.total_fpm_ops,
                        rho_ec_ops: rho.ec_ops,
                        rho_fpm_ops: rho.fpm_ops,
                        full_verified: paired.full_sat.verified_on_curve,
                        tw_verified: paired.twocore.verified_on_curve,
                        rho_verified: rho.verified_on_curve,
                    });
                }
            }
        }
    }
    rows
}

fn run_panel3(cfg: &SeedsConfig) -> Vec<Panel3Row> {
    let mut rows = Vec::new();
    let mut rng_targets = SplitMix64::new(cfg.p3_target_seed);

    for (b_idx, &bits) in cfg.p3_bit_lengths.iter().enumerate() {
        let fb_size = cfg.p3_fb_sizes[b_idx];
        let grps = generate_safe_primes(bits, cfg.p3_primes_per_bit, cfg.p3_prime_seed);
        for (g_idx, grp) in grps.iter().enumerate() {
            for t_idx in 0..cfg.p3_targets_per_prime {
                let true_k = rng_targets.next_nonzero_mod(grp.q);
                let h = pow_mod(grp.g, true_k, grp.p);
                let seed = cfg
                    .p3_target_seed
                    .wrapping_add(((bits as u64) << 24) | ((g_idx as u64) << 12) | (t_idx as u64));

                let paired = run_fp_mul_paired_ic(grp, fb_size, h, true_k, seed ^ 0x7777)
                    .expect("Panel 3 F_p* IC failed");
                let rho = solve_fp_mul_pollard_rho(grp, h, cfg.p3_rho_steps, seed ^ 0x8888)
                    .expect("Panel 3 F_p* rho failed");

                rows.push(Panel3Row {
                    bits,
                    p: grp.p,
                    q: grp.q,
                    target_idx: g_idx * cfg.p3_targets_per_prime + t_idx,
                    fb_size,
                    r_full: paired.full_sat.stop_relations,
                    r_2core: paired.twocore.stop_relations,
                    v_2core: paired.twocore.active_fb_cols,
                    full_trials: paired.full_sat.trials,
                    tw_trials: paired.twocore.trials,
                    full_total_ops: paired.full_sat.total_ops,
                    tw_total_ops: paired.twocore.total_ops,
                    rho_mul_ops: rho.mul_ops,
                    full_verified: paired.full_sat.verified,
                    tw_verified: paired.twocore.verified,
                    rho_verified: rho.verified,
                });
            }
        }
    }
    rows
}

fn format_json(
    cfg: &SeedsConfig,
    p1: &[Panel1Replicate],
    p2: &[Panel2Row],
    p3: &[Panel3Row],
    wall_s: f64,
) -> String {
    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"PRIME-TWOCORE-COLG-WIEDEMANN-20261225\",\n");
    s.push_str("  \"experiment_id\": \"EXP-PTCW-001\",\n");
    s.push_str("  \"lead_id\": \"LEAD-ICE-two-core-colg-pivot-extraction\",\n");
    s.push_str(&format!("  \"wall_s\": {wall_s:.4},\n"));

    // --- Panel 1 summaries ---
    let p1_total_solves = p1.len() * 2;
    let p1_verified_solves: usize = p1
        .iter()
        .map(|r| usize::from(r.full_verified) + usize::from(r.tw_verified))
        .sum();
    let p1_left_checked = p1.len();
    let p1_left_verified: usize = p1
        .iter()
        .filter(|r| r.left_pivot_verified)
        .count();

    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"modulus_n\": {},\n", cfg.modulus_n));
    s.push_str(&format!("    \"paired_streams\": {},\n", p1.len()));
    s.push_str(&format!("    \"total_solves\": {p1_total_solves},\n"));
    s.push_str(&format!("    \"verified_solves\": {p1_verified_solves},\n"));
    s.push_str(&format!("    \"left_pivot_checked\": {p1_left_checked},\n"));
    s.push_str(&format!("    \"left_pivot_verified\": {p1_left_verified},\n"));
    s.push_str("    \"cells\": [\n");

    let mut cell_entries = Vec::new();
    for &arity in &cfg.p1_arities {
        for &b_size in &cfg.p1_b_sizes {
            let sub: Vec<&Panel1Replicate> = p1
                .iter()
                .filter(|r| r.arity == arity && r.b_size == b_size)
                .collect();
            let bf = b_size as f64;
            let mean_r_full = mean_f64(&sub.iter().map(|r| r.r_full as f64).collect::<Vec<_>>());
            let mean_r_2core = mean_f64(&sub.iter().map(|r| r.r_2core as f64).collect::<Vec<_>>());
            let mean_ratio = mean_f64(
                &sub.iter()
                    .map(|r| (r.r_full as f64) / (r.r_2core as f64))
                    .collect::<Vec<_>>(),
            );
            let mean_v_frac = mean_f64(
                &sub.iter()
                    .map(|r| (r.v_2core as f64) / bf)
                    .collect::<Vec<_>>(),
            );
            let mean_full_mv = mean_f64(
                &sub.iter()
                    .map(|r| r.full_matvecs as f64)
                    .collect::<Vec<_>>(),
            );
            let mean_tw_mv = mean_f64(
                &sub.iter()
                    .map(|r| r.tw_matvecs as f64)
                    .collect::<Vec<_>>(),
            );
            let mean_full_ops = mean_f64(
                &sub.iter()
                    .map(|r| r.full_fn_ops as f64)
                    .collect::<Vec<_>>(),
            );
            let mean_tw_ops = mean_f64(
                &sub.iter()
                    .map(|r| r.tw_fn_ops as f64)
                    .collect::<Vec<_>>(),
            );
            let mean_full_ms = mean_f64(
                &sub.iter()
                    .map(|r| (r.full_wall_us as f64) / 1000.0)
                    .collect::<Vec<_>>(),
            );
            let mean_tw_ms = mean_f64(
                &sub.iter()
                    .map(|r| (r.tw_wall_us as f64) / 1000.0)
                    .collect::<Vec<_>>(),
            );
            let mv_speedup = if mean_tw_mv > 0.0 {
                mean_full_mv / mean_tw_mv
            } else {
                0.0
            };
            let ops_speedup = if mean_tw_ops > 0.0 {
                mean_full_ops / mean_tw_ops
            } else {
                0.0
            };
            let coupon_pred = (bf.ln() + 0.5772156649) / (arity as f64);

            cell_entries.push(format!(
                "      {{\"arity\": {arity}, \"b_size\": {b_size}, \"replicates\": {}, \
\"mean_r_full\": {mean_r_full:.2}, \"mean_r_2core\": {mean_r_2core:.2}, \
\"r_full_over_b\": {:.4}, \"r_2core_over_b\": {:.4}, \"coupon_pred_over_b\": {coupon_pred:.4}, \
\"mean_rel_reduction\": {mean_ratio:.4}, \"mean_v2core_over_b\": {mean_v_frac:.4}, \
\"mean_full_matvecs\": {mean_full_mv:.1}, \"mean_tw_matvecs\": {mean_tw_mv:.1}, \
\"matvec_reduction\": {mv_speedup:.4}, \"fn_ops_reduction\": {ops_speedup:.4}, \
\"mean_full_wall_ms\": {mean_full_ms:.3}, \"mean_tw_wall_ms\": {mean_tw_ms:.3}}}",
                sub.len(),
                mean_r_full / bf,
                mean_r_2core / bf,
            ));
        }
    }
    s.push_str(&cell_entries.join(",\n"));
    s.push_str("\n    ],\n");

    // Fit R_full/R_2core vs ln(|B|) for m=2 and m=3.
    for &arity in &cfg.p1_arities {
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for &b_size in &cfg.p1_b_sizes {
            let sub: Vec<&Panel1Replicate> = p1
                .iter()
                .filter(|r| r.arity == arity && r.b_size == b_size)
                .collect();
            let mean_ratio = mean_f64(
                &sub.iter()
                    .map(|r| (r.r_full as f64) / (r.r_2core as f64))
                    .collect::<Vec<_>>(),
            );
            xs.push((b_size as f64).ln());
            ys.push(mean_ratio);
        }
        let fit = ols_fit(&xs, &ys);
        let comma = if arity == 2 { "," } else { "" };
        s.push_str(&format!(
            "    \"m{arity}_reduction_vs_ln_b\": {{\"slope\": {:.4}, \"intercept\": {:.4}, \"r2\": {:.4}}}{comma}\n",
            fit.slope, fit.intercept, fit.r2
        ));
    }
    s.push_str("  },\n");

    // --- Panel 2 summaries (Live E(F_p) 14..22b) ---
    let p2_m2: Vec<&Panel2Row> = p2.iter().filter(|r| r.arity == 2).collect();
    let p2_m3: Vec<&Panel2Row> = p2.iter().filter(|r| r.arity == 3).collect();
    let p2_total_solves = p2_m2.len() * 2 + p2_m3.len() * 2 + p2_m2.len();
    let p2_verified_solves: usize = p2_m2
        .iter()
        .map(|r| usize::from(r.full_verified) + usize::from(r.tw_verified) + usize::from(r.rho_verified))
        .sum::<usize>()
        + p2_m3
            .iter()
            .map(|r| usize::from(r.full_verified) + usize::from(r.tw_verified))
            .sum::<usize>();

    let fit_ec = |rows: &[&Panel2Row], f: fn(&Panel2Row) -> u64| {
        let xs: Vec<f64> = rows.iter().map(|r| (r.order as f64).log2()).collect();
        let ys: Vec<f64> = rows.iter().map(|r| (f(r) as f64).log2()).collect();
        ols_fit(&xs, &ys)
    };
    let fit_p2_m2_full = fit_ec(&p2_m2, |r| r.full_total_ec_ops);
    let fit_p2_m2_tw = fit_ec(&p2_m2, |r| r.tw_total_ec_ops);
    let fit_p2_m3_full = fit_ec(&p2_m3, |r| r.full_total_ec_ops);
    let fit_p2_m3_tw = fit_ec(&p2_m3, |r| r.tw_total_ec_ops);
    let fit_p2_rho = fit_ec(&p2_m2, |r| r.rho_ec_ops);

    let p2_m2_rel_red = geomean_f64(
        &p2_m2
            .iter()
            .map(|r| (r.r_full as f64) / (r.r_2core as f64))
            .collect::<Vec<_>>(),
    );
    let p2_m3_rel_red = geomean_f64(
        &p2_m3
            .iter()
            .map(|r| (r.r_full as f64) / (r.r_2core as f64))
            .collect::<Vec<_>>(),
    );
    let p2_m2_collect_red = geomean_f64(
        &p2_m2
            .iter()
            .map(|r| (r.full_collect_ec_ops as f64) / (r.tw_collect_ec_ops as f64))
            .collect::<Vec<_>>(),
    );
    let p2_m3_collect_red = geomean_f64(
        &p2_m3
            .iter()
            .map(|r| (r.full_collect_ec_ops as f64) / (r.tw_collect_ec_ops as f64))
            .collect::<Vec<_>>(),
    );
    let p2_rho_s = mean_f64(
        &p2_m2
            .iter()
            .map(|r| (r.rho_ec_ops as f64) / (r.order as f64).sqrt())
            .collect::<Vec<_>>(),
    );

    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!(
        "    \"total_curves\": {},\n",
        cfg.p2_bit_lengths.len() * cfg.p2_curves_per_bit
    ));
    s.push_str(&format!("    \"targets_total\": {},\n", p2_m2.len()));
    s.push_str(&format!("    \"total_solves\": {p2_total_solves},\n"));
    s.push_str(&format!("    \"verified_solves\": {p2_verified_solves},\n"));
    s.push_str(&format!("    \"m2_geomean_rel_reduction\": {p2_m2_rel_red:.4},\n"));
    s.push_str(&format!("    \"m3_geomean_rel_reduction\": {p2_m3_rel_red:.4},\n"));
    s.push_str(&format!("    \"m2_geomean_collect_ops_reduction\": {p2_m2_collect_red:.4},\n"));
    s.push_str(&format!("    \"m3_geomean_collect_ops_reduction\": {p2_m3_collect_red:.4},\n"));
    s.push_str(&format!(
        "    \"ols_m2_full_total\": {{\"slope\": {:.4}, \"se\": {:.4}, \"r2\": {:.4}}},\n",
        fit_p2_m2_full.slope, fit_p2_m2_full.se_slope, fit_p2_m2_full.r2
    ));
    s.push_str(&format!(
        "    \"ols_m2_twocore_total\": {{\"slope\": {:.4}, \"se\": {:.4}, \"r2\": {:.4}}},\n",
        fit_p2_m2_tw.slope, fit_p2_m2_tw.se_slope, fit_p2_m2_tw.r2
    ));
    s.push_str(&format!(
        "    \"ols_m3_full_total\": {{\"slope\": {:.4}, \"se\": {:.4}, \"r2\": {:.4}}},\n",
        fit_p2_m3_full.slope, fit_p2_m3_full.se_slope, fit_p2_m3_full.r2
    ));
    s.push_str(&format!(
        "    \"ols_m3_twocore_total\": {{\"slope\": {:.4}, \"se\": {:.4}, \"r2\": {:.4}}},\n",
        fit_p2_m3_tw.slope, fit_p2_m3_tw.se_slope, fit_p2_m3_tw.r2
    ));
    s.push_str(&format!(
        "    \"ols_pollard_rho\": {{\"slope\": {:.4}, \"se\": {:.4}, \"r2\": {:.4}, \"mean_S_rho\": {:.4}}},\n",
        fit_p2_rho.slope, fit_p2_rho.se_slope, fit_p2_rho.r2, p2_rho_s
    ));
    s.push_str("    \"by_bits\": [\n");
    let mut p2_bit_lines = Vec::new();
    for &bits in &cfg.p2_bit_lengths {
        let s2: Vec<&Panel2Row> = p2_m2.iter().copied().filter(|r| r.bits == bits).collect();
        let s3: Vec<&Panel2Row> = p2_m3.iter().copied().filter(|r| r.bits == bits).collect();
        p2_bit_lines.push(format!(
            "      {{\"bits\": {bits}, \"fb_m2\": {}, \"fb_m3\": {}, \
\"m2_r_full\": {:.1}, \"m2_r_2core\": {:.1}, \"m2_rel_red\": {:.3}, \
\"m2_full_ops\": {:.1}, \"m2_tw_ops\": {:.1}, \
\"m3_r_full\": {:.1}, \"m3_r_2core\": {:.1}, \"m3_rel_red\": {:.3}, \
\"m3_full_ops\": {:.1}, \"m3_tw_ops\": {:.1}, \"rho_ops\": {:.1}}}",
            s2[0].fb_size,
            s3[0].fb_size,
            mean_f64(&s2.iter().map(|r| r.r_full as f64).collect::<Vec<_>>()),
            mean_f64(&s2.iter().map(|r| r.r_2core as f64).collect::<Vec<_>>()),
            geomean_f64(&s2.iter().map(|r| (r.r_full as f64) / (r.r_2core as f64)).collect::<Vec<_>>()),
            mean_f64(&s2.iter().map(|r| r.full_total_ec_ops as f64).collect::<Vec<_>>()),
            mean_f64(&s2.iter().map(|r| r.tw_total_ec_ops as f64).collect::<Vec<_>>()),
            mean_f64(&s3.iter().map(|r| r.r_full as f64).collect::<Vec<_>>()),
            mean_f64(&s3.iter().map(|r| r.r_2core as f64).collect::<Vec<_>>()),
            geomean_f64(&s3.iter().map(|r| (r.r_full as f64) / (r.r_2core as f64)).collect::<Vec<_>>()),
            mean_f64(&s3.iter().map(|r| r.full_total_ec_ops as f64).collect::<Vec<_>>()),
            mean_f64(&s3.iter().map(|r| r.tw_total_ec_ops as f64).collect::<Vec<_>>()),
            mean_f64(&s2.iter().map(|r| r.rho_ec_ops as f64).collect::<Vec<_>>()),
        ));
    }
    s.push_str(&p2_bit_lines.join(",\n"));
    s.push_str("\n    ]\n  },\n");

    // --- Panel 3 summaries (Matched F_p^* positive control 24..34b) ---
    let p3_total_solves = p3.len() * 3;
    let p3_verified_solves: usize = p3
        .iter()
        .map(|r| usize::from(r.full_verified) + usize::from(r.tw_verified) + usize::from(r.rho_verified))
        .sum();
    let p3_xs: Vec<f64> = p3.iter().map(|r| (r.q as f64).log2()).collect();
    let fit_p3_full = ols_fit(
        &p3_xs,
        &p3.iter().map(|r| (r.full_total_ops as f64).log2()).collect::<Vec<_>>(),
    );
    let fit_p3_tw = ols_fit(
        &p3_xs,
        &p3.iter().map(|r| (r.tw_total_ops as f64).log2()).collect::<Vec<_>>(),
    );
    let fit_p3_tw_trials = ols_fit(
        &p3_xs,
        &p3.iter().map(|r| (r.tw_trials as f64).log2()).collect::<Vec<_>>(),
    );
    let fit_p3_rho = ols_fit(
        &p3_xs,
        &p3.iter().map(|r| (r.rho_mul_ops as f64).log2()).collect::<Vec<_>>(),
    );
    let p3_rel_red = geomean_f64(
        &p3.iter()
            .map(|r| (r.r_full as f64) / (r.r_2core as f64))
            .collect::<Vec<_>>(),
    );
    let p3_ops_red = geomean_f64(
        &p3.iter()
            .map(|r| (r.full_total_ops as f64) / (r.tw_total_ops as f64))
            .collect::<Vec<_>>(),
    );

    s.push_str("  \"panel3_summary\": {\n");
    s.push_str(&format!(
        "    \"total_safe_primes\": {},\n",
        cfg.p3_bit_lengths.len() * cfg.p3_primes_per_bit
    ));
    s.push_str(&format!("    \"targets_total\": {},\n", p3.len()));
    s.push_str(&format!("    \"total_solves\": {p3_total_solves},\n"));
    s.push_str(&format!("    \"verified_solves\": {p3_verified_solves},\n"));
    s.push_str(&format!("    \"geomean_rel_reduction\": {p3_rel_red:.4},\n"));
    s.push_str(&format!("    \"geomean_ops_reduction\": {p3_ops_red:.4},\n"));
    s.push_str(&format!(
        "    \"ols_full_total_ops\": {{\"slope\": {:.4}, \"se\": {:.4}, \"r2\": {:.4}}},\n",
        fit_p3_full.slope, fit_p3_full.se_slope, fit_p3_full.r2
    ));
    s.push_str(&format!(
        "    \"ols_twocore_total_ops\": {{\"slope\": {:.4}, \"se\": {:.4}, \"r2\": {:.4}}},\n",
        fit_p3_tw.slope, fit_p3_tw.se_slope, fit_p3_tw.r2
    ));
    s.push_str(&format!(
        "    \"ols_twocore_trials\": {{\"slope\": {:.4}, \"se\": {:.4}, \"r2\": {:.4}}},\n",
        fit_p3_tw_trials.slope, fit_p3_tw_trials.se_slope, fit_p3_tw_trials.r2
    ));
    s.push_str(&format!(
        "    \"ols_pollard_rho\": {{\"slope\": {:.4}, \"se\": {:.4}, \"r2\": {:.4}}},\n",
        fit_p3_rho.slope, fit_p3_rho.se_slope, fit_p3_rho.r2
    ));
    s.push_str("    \"by_bits\": [\n");
    let mut p3_bit_lines = Vec::new();
    for &bits in &cfg.p3_bit_lengths {
        let sub: Vec<&Panel3Row> = p3.iter().filter(|r| r.bits == bits).collect();
        p3_bit_lines.push(format!(
            "      {{\"bits\": {bits}, \"fb_size\": {}, \
\"mean_r_full\": {:.1}, \"mean_r_2core\": {:.1}, \"rel_red\": {:.3}, \
\"mean_v2core\": {:.1}, \"mean_full_trials\": {:.1}, \"mean_tw_trials\": {:.1}, \
\"mean_full_ops\": {:.1}, \"mean_tw_ops\": {:.1}, \"mean_rho_ops\": {:.1}}}",
            sub[0].fb_size,
            mean_f64(&sub.iter().map(|r| r.r_full as f64).collect::<Vec<_>>()),
            mean_f64(&sub.iter().map(|r| r.r_2core as f64).collect::<Vec<_>>()),
            geomean_f64(&sub.iter().map(|r| (r.r_full as f64) / (r.r_2core as f64)).collect::<Vec<_>>()),
            mean_f64(&sub.iter().map(|r| r.v_2core as f64).collect::<Vec<_>>()),
            mean_f64(&sub.iter().map(|r| r.full_trials as f64).collect::<Vec<_>>()),
            mean_f64(&sub.iter().map(|r| r.tw_trials as f64).collect::<Vec<_>>()),
            mean_f64(&sub.iter().map(|r| r.full_total_ops as f64).collect::<Vec<_>>()),
            mean_f64(&sub.iter().map(|r| r.tw_total_ops as f64).collect::<Vec<_>>()),
            mean_f64(&sub.iter().map(|r| r.rho_mul_ops as f64).collect::<Vec<_>>()),
        ));
    }
    s.push_str(&p3_bit_lines.join(",\n"));
    s.push_str("\n    ]\n  },\n");

    // Raw Panel 1 replicates (compact).
    s.push_str("  \"panel1_replicates\": [\n");
    let p1_lines: Vec<String> = p1
        .iter()
        .map(|r| {
            format!(
                "    {{\"arity\": {}, \"b\": {}, \"rep\": {}, \"r_full\": {}, \"r_2core\": {}, \
\"v_2core\": {}, \"rows_2core\": {}, \"full_mv\": {}, \"tw_mv\": {}, \"full_ops\": {}, \
\"tw_ops\": {}, \"peel_ops\": {}, \"full_us\": {}, \"tw_us\": {}, \"ok\": {}}}",
                r.arity,
                r.b_size,
                r.rep,
                r.r_full,
                r.r_2core,
                r.v_2core,
                r.rows_2core,
                r.full_matvecs,
                r.tw_matvecs,
                r.full_fn_ops,
                r.tw_fn_ops,
                r.tw_peel_ops,
                r.full_wall_us,
                r.tw_wall_us,
                r.full_verified && r.tw_verified
            )
        })
        .collect();
    s.push_str(&p1_lines.join(",\n"));
    s.push_str("\n  ],\n");

    // Raw Panel 2 rows (compact).
    s.push_str("  \"panel2_rows\": [\n");
    let p2_lines: Vec<String> = p2
        .iter()
        .map(|r| {
            format!(
                "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"target\": {}, \"arity\": {}, \
\"fb\": {}, \"r_full\": {}, \"r_2core\": {}, \"v_2core\": {}, \"full_ec\": {}, \"tw_ec\": {}, \
\"full_col_ec\": {}, \"tw_col_ec\": {}, \"full_fpm\": {}, \"tw_fpm\": {}, \"rho_ec\": {}, \
\"rho_fpm\": {}, \"ok\": {}}}",
                r.bits,
                r.p,
                r.order,
                r.target_idx,
                r.arity,
                r.fb_size,
                r.r_full,
                r.r_2core,
                r.v_2core,
                r.full_total_ec_ops,
                r.tw_total_ec_ops,
                r.full_collect_ec_ops,
                r.tw_collect_ec_ops,
                r.full_fpm_ops,
                r.tw_fpm_ops,
                r.rho_ec_ops,
                r.rho_fpm_ops,
                r.full_verified && r.tw_verified && r.rho_verified
            )
        })
        .collect();
    s.push_str(&p2_lines.join(",\n"));
    s.push_str("\n  ],\n");

    // Raw Panel 3 rows (compact).
    s.push_str("  \"panel3_rows\": [\n");
    let p3_lines: Vec<String> = p3
        .iter()
        .map(|r| {
            format!(
                "    {{\"bits\": {}, \"p\": {}, \"q\": {}, \"target\": {}, \"fb\": {}, \
\"r_full\": {}, \"r_2core\": {}, \"v_2core\": {}, \"full_trials\": {}, \"tw_trials\": {}, \
\"full_ops\": {}, \"tw_ops\": {}, \"rho_ops\": {}, \"ok\": {}}}",
                r.bits,
                r.p,
                r.q,
                r.target_idx,
                r.fb_size,
                r.r_full,
                r.r_2core,
                r.v_2core,
                r.full_trials,
                r.tw_trials,
                r.full_total_ops,
                r.tw_total_ops,
                r.rho_mul_ops,
                r.full_verified && r.tw_verified && r.rho_verified
            )
        })
        .collect();
    s.push_str(&p3_lines.join(",\n"));
    s.push_str("\n  ]\n}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    assert!(
        !seeds_path.is_empty() && !out_path.is_empty(),
        "usage: prime_twocore_colg_wiedemann --seeds SEEDS.json --out results.json"
    );

    let t0 = Instant::now();
    let cfg = parse_seeds(&seeds_path);
    let p1 = run_panel1(&cfg);
    let p2 = run_panel2(&cfg);
    let p3 = run_panel3(&cfg);
    let wall_s = t0.elapsed().as_secs_f64();

    let json = format_json(&cfg, &p1, &p2, &p3, wall_s);
    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output dir");
    }
    fs::write(&out_path, json).expect("failed to write results.json");

    eprintln!(
        "Wave 57C complete in {wall_s:.2}s: Panel1={} paired streams, Panel2={} EC rows, Panel3={} F_p* rows",
        p1.len(),
        p2.len(),
        p3.len()
    );
}
