#![forbid(unsafe_code)]

use prime_wiedemann_ec::*;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

struct SeedsConfig {
    panel1_sparse_systems: u64,
    panel1_wiedemann_rng: u64,
    panel2_fp_star_groups: u64,
    panel2_fp_star_targets: u64,
    panel2_fp_star_rho: u64,
    panel3a_ec_curves: u64,
    panel3a_ec_relations: u64,
    panel3a_wiedemann_la: u64,
    panel3b_small_ec_curves: u64,
    panel3b_relations: u64,
    panel4_rho_targets: u64,
    panel4_rho_walks: u64,
    panel1_dims: Vec<usize>,
    panel1_systems_per_dim: usize,
    panel1_row_weight: usize,
    panel1_prime_bits: u32,
    panel2_bit_schedule: Vec<u32>,
    panel2_groups_per_bit: Vec<usize>,
    panel2_fb_sizes: Vec<usize>,
    panel2_rho_targets_per_group: usize,
    panel3a_bit_schedule: Vec<u32>,
    panel3a_curves_per_bit: usize,
    panel3b_prime_min: u64,
    panel3b_prime_max: u64,
    panel3b_curve_count: usize,
    panel4_rho_targets_per_curve: usize,
    panel4_rho_max_steps_factor: u64,
    wiedemann_max_retries: usize,
}

fn parse_u64_field(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let idx = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[idx + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("parse u64")
}

fn parse_u64_array(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let idx = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[idx + needle.len()..];
    let open = rest.find('[').expect("missing [");
    let close = rest[open..].find(']').expect("missing ]");
    let inner = &rest[open + 1..open + close];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("parse array u64"))
        .collect()
}

fn load_seeds(path: &str) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    SeedsConfig {
        panel1_sparse_systems: parse_u64_field(&text, "panel1_sparse_systems"),
        panel1_wiedemann_rng: parse_u64_field(&text, "panel1_wiedemann_rng"),
        panel2_fp_star_groups: parse_u64_field(&text, "panel2_fp_star_groups"),
        panel2_fp_star_targets: parse_u64_field(&text, "panel2_fp_star_targets"),
        panel2_fp_star_rho: parse_u64_field(&text, "panel2_fp_star_rho"),
        panel3a_ec_curves: parse_u64_field(&text, "panel3a_ec_curves"),
        panel3a_ec_relations: parse_u64_field(&text, "panel3a_ec_relations"),
        panel3a_wiedemann_la: parse_u64_field(&text, "panel3a_wiedemann_la"),
        panel3b_small_ec_curves: parse_u64_field(&text, "panel3b_small_ec_curves"),
        panel3b_relations: parse_u64_field(&text, "panel3b_relations"),
        panel4_rho_targets: parse_u64_field(&text, "panel4_rho_targets"),
        panel4_rho_walks: parse_u64_field(&text, "panel4_rho_walks"),
        panel1_dims: parse_u64_array(&text, "panel1_dims")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        panel1_systems_per_dim: parse_u64_field(&text, "panel1_systems_per_dim") as usize,
        panel1_row_weight: parse_u64_field(&text, "panel1_row_weight") as usize,
        panel1_prime_bits: parse_u64_field(&text, "panel1_prime_bits") as u32,
        panel2_bit_schedule: parse_u64_array(&text, "panel2_bit_schedule")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        panel2_groups_per_bit: parse_u64_array(&text, "panel2_groups_per_bit")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        panel2_fb_sizes: parse_u64_array(&text, "panel2_fb_sizes")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        panel2_rho_targets_per_group: parse_u64_field(&text, "panel2_rho_targets_per_group")
            as usize,
        panel3a_bit_schedule: parse_u64_array(&text, "panel3a_bit_schedule")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        panel3a_curves_per_bit: parse_u64_field(&text, "panel3a_curves_per_bit") as usize,
        panel3b_prime_min: parse_u64_field(&text, "panel3b_prime_min"),
        panel3b_prime_max: parse_u64_field(&text, "panel3b_prime_max"),
        panel3b_curve_count: parse_u64_field(&text, "panel3b_curve_count") as usize,
        panel4_rho_targets_per_curve: parse_u64_field(&text, "panel4_rho_targets_per_curve")
            as usize,
        panel4_rho_max_steps_factor: parse_u64_field(&text, "panel4_rho_max_steps_factor"),
        wiedemann_max_retries: parse_u64_field(&text, "wiedemann_max_retries") as usize,
    }
}

struct Panel1Row {
    dim: usize,
    modulus: u64,
    wiedemann_verified: bool,
    dense_verified: bool,
    wiedemann_fmuls: u64,
    dense_fmuls: u64,
    wiedemann_ram_bytes: usize,
    dense_ram_bytes: usize,
    retries: usize,
}

struct Panel3aCurveRecord {
    bits: u32,
    p: u64,
    n: u64,
    b_m4_fifth: usize,
    b_m3_cbrt: usize,
    la_m4_verified: bool,
    la_m4_fmuls: u64,
    la_m4_ec_equiv: f64,
    la_m4_ram_bytes: usize,
    m3_found: usize,
    m3_verified: usize,
    m3_ec_ops: u64,
    m3_fmuls_equiv: u64,
    m3_ram_bytes: usize,
    m4_opt_found: usize,
    m4_opt_verified: usize,
    m4_opt_ec_ops: u64,
    m4_opt_fmuls_equiv: u64,
    m4_opt_ram_bytes: usize,
    m4_forced_found: usize,
    m4_forced_verified: usize,
    m4_forced_ec_ops: u64,
    m4_forced_fmuls_equiv: u64,
    m4_forced_ram_bytes: usize,
    rho_verified: usize,
    rho_targets: usize,
    rho_restarts: usize,
    rho_mean_ec_ops: f64,
    rho_mean_fmuls_equiv: f64,
    rho_s_ratio: f64,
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
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let cfg = load_seeds(&seeds_path);
    let t_start = Instant::now();

    // ========================================================================
    // PANEL 1: Sparse Wiedemann Krylov + BM vs Dense O(B^3) GE (24 systems)
    // ========================================================================
    let mut rng_p1_sys = SplitMix64::new(cfg.panel1_sparse_systems);
    let mut rng_p1_wie = SplitMix64::new(cfg.panel1_wiedemann_rng);
    let mut p1_rows: Vec<Panel1Row> = Vec::new();
    for &dim in &cfg.panel1_dims {
        for _ in 0..cfg.panel1_systems_per_dim {
            let modulus = random_prime_of_bits(cfg.panel1_prime_bits, &mut rng_p1_sys);
            let (csr, _k_true) = generate_sparse_singular_system(
                dim,
                cfg.panel1_row_weight,
                modulus,
                &mut rng_p1_sys,
            );
            let wres = wiedemann_nullspace(&csr, &mut rng_p1_wie, cfg.wiedemann_max_retries);
            let gres = dense_ge_nullspace(&csr);
            p1_rows.push(Panel1Row {
                dim,
                modulus,
                wiedemann_verified: wres.verified,
                dense_verified: gres.verified,
                wiedemann_fmuls: wres.fmuls,
                dense_fmuls: gres.fmuls,
                wiedemann_ram_bytes: wres.ram_bytes,
                dense_ram_bytes: gres.ram_bytes,
                retries: wres.retries,
            });
        }
    }

    let p1_total = p1_rows.len();
    let p1_wie_verified = p1_rows.iter().filter(|r| r.wiedemann_verified).count();
    let p1_dense_verified = p1_rows.iter().filter(|r| r.dense_verified).count();
    let p1_xs: Vec<f64> = p1_rows.iter().map(|r| (r.dim as f64).log2()).collect();
    let p1_wie_ys: Vec<f64> = p1_rows
        .iter()
        .map(|r| (r.wiedemann_fmuls as f64).log2())
        .collect();
    let p1_dense_ys: Vec<f64> = p1_rows
        .iter()
        .map(|r| (r.dense_fmuls as f64).log2())
        .collect();
    let p1_ols_wie = ols_log2_fit(&p1_xs, &p1_wie_ys);
    let p1_ols_dense = ols_log2_fit(&p1_xs, &p1_dense_ys);

    let p1_dim_speedup = |target_dim: usize| -> (f64, f64, f64, f64) {
        let sub: Vec<&Panel1Row> = p1_rows.iter().filter(|r| r.dim == target_dim).collect();
        let cnt = sub.len() as f64;
        let mw = sub.iter().map(|r| r.wiedemann_fmuls as f64).sum::<f64>() / cnt;
        let md = sub.iter().map(|r| r.dense_fmuls as f64).sum::<f64>() / cnt;
        let rw = sub.iter().map(|r| r.wiedemann_ram_bytes as f64).sum::<f64>() / cnt;
        let rd = sub.iter().map(|r| r.dense_ram_bytes as f64).sum::<f64>() / cnt;
        (mw, md, md / mw, rd / rw)
    };
    let (_, _, p1_b96_fmul_speedup, p1_b96_ram_ratio) = p1_dim_speedup(96);
    let (_, _, p1_b128_fmul_speedup, p1_b128_ram_ratio) = p1_dim_speedup(128);

    // ========================================================================
    // PANEL 2: Live End-to-End Sub-Rho F_p^* IC Powered by Sparse Wiedemann
    // ========================================================================
    let mut rng_p2_grp = SplitMix64::new(cfg.panel2_fp_star_groups);
    let mut rng_p2_tgt = SplitMix64::new(cfg.panel2_fp_star_targets);
    let mut rng_p2_rho = SplitMix64::new(cfg.panel2_fp_star_rho);
    let mut p2_rows: Vec<FpStarIcResult> = Vec::new();
    for ((&bits, &cnt), &fb_sz) in cfg
        .panel2_bit_schedule
        .iter()
        .zip(cfg.panel2_groups_per_bit.iter())
        .zip(cfg.panel2_fb_sizes.iter())
    {
        for _ in 0..cnt {
            let (p, q) = random_safe_prime_for_q_bits(bits, &mut rng_p2_grp);
            let res = solve_fp_star_ic_wiedemann(
                FpStarGroupParams {
                    p,
                    q,
                    q_bits: bits,
                    fb_size: fb_sz,
                    rho_targets: cfg.panel2_rho_targets_per_group,
                    max_retries: cfg.wiedemann_max_retries,
                },
                &mut rng_p2_tgt,
                &mut rng_p2_rho,
            );
            p2_rows.push(res);
        }
    }

    let p2_total = p2_rows.len();
    let p2_ic_verified = p2_rows.iter().filter(|r| r.verified).count();
    let p2_rho_total: usize = p2_rows.iter().map(|r| r.rho_targets).sum();
    let p2_rho_verified: usize = p2_rows.iter().map(|r| r.rho_verified).sum();
    let p2_xs: Vec<f64> = p2_rows.iter().map(|r| (r.q as f64).log2()).collect();
    let p2_la_ys: Vec<f64> = p2_rows
        .iter()
        .map(|r| (r.wiedemann_fmuls as f64).log2())
        .collect();
    let p2_ic_mod_ys: Vec<f64> = p2_rows
        .iter()
        .map(|r| (r.ic_total_mod_ops as f64).log2())
        .collect();
    let p2_ic_all_ys: Vec<f64> = p2_rows
        .iter()
        .map(|r| (r.ic_total_all_ops as f64).log2())
        .collect();
    let p2_rho_ys: Vec<f64> = p2_rows.iter().map(|r| r.rho_mean_ops.log2()).collect();
    let p2_ols_la = ols_log2_fit(&p2_xs, &p2_la_ys);
    let p2_ols_ic_mod = ols_log2_fit(&p2_xs, &p2_ic_mod_ys);
    let p2_ols_ic_all = ols_log2_fit(&p2_xs, &p2_ic_all_ys);
    let p2_ols_rho = ols_log2_fit(&p2_xs, &p2_rho_ys);

    let p2_b22_sub: Vec<&FpStarIcResult> = p2_rows.iter().filter(|r| r.q_bits == 22).collect();
    let p2_b22_mean_ic = p2_b22_sub
        .iter()
        .map(|r| r.ic_total_mod_ops as f64)
        .sum::<f64>()
        / p2_b22_sub.len() as f64;
    let p2_b22_mean_la = p2_b22_sub
        .iter()
        .map(|r| r.wiedemann_fmuls as f64)
        .sum::<f64>()
        / p2_b22_sub.len() as f64;
    let p2_b22_mean_rho =
        p2_b22_sub.iter().map(|r| r.rho_mean_ops).sum::<f64>() / p2_b22_sub.len() as f64;

    // ========================================================================
    // PANEL 3A & PANEL 4: 28 Cold Prime-Order E(F_p) Curves (12..18b)
    // ========================================================================
    let mut rng_p3a_c = SplitMix64::new(cfg.panel3a_ec_curves);
    let mut rng_p3a_rel = SplitMix64::new(cfg.panel3a_ec_relations);
    let mut rng_p3a_la = SplitMix64::new(cfg.panel3a_wiedemann_la);
    let mut rng_p4_tgt = SplitMix64::new(cfg.panel4_rho_targets);
    let mut rng_p4_walk = SplitMix64::new(cfg.panel4_rho_walks);

    let mut p3a_rows: Vec<Panel3aCurveRecord> = Vec::new();
    for &bits in &cfg.panel3a_bit_schedule {
        for _ in 0..cfg.panel3a_curves_per_bit {
            let curve = generate_prime_order_curve_bits(bits, &mut rng_p3a_c);
            let b_m4_fifth = ififth_ceil_u64(curve.n).max(5);
            let b_m3_cbrt = icbrt_ceil_u64(curve.n).max(5);

            // Live Wiedemann LA at m=4, B = ceil(N^{1/5}) mod N
            let (csr_la, _) =
                generate_sparse_singular_system(b_m4_fifth, 4, curve.n, &mut rng_p3a_la);
            let la_res = wiedemann_nullspace(&csr_la, &mut rng_p3a_la, cfg.wiedemann_max_retries);

            // Cold target Q = [k]G for relation finding
            let k_cold = rng_p4_tgt.range_u64(2, curve.n - 1);
            let q_cold = curve.mul(k_cold, curve.g);

            // Live cold m=3 MITM relation finding at B = ceil(N^{1/3})
            let m3 = harvest_cold_m3_relations(&curve, b_m3_cbrt, q_cold, &mut rng_p3a_rel);
            // Live cold m=4 2+2 MITM at optimal B = ceil(N^{1/3})
            let m4_opt =
                harvest_cold_m4_mitm_relations(&curve, b_m3_cbrt, q_cold, &mut rng_p3a_rel);
            // Live cold m=4 2+2 MITM forced to B = ceil(N^{1/5})
            let m4_forced =
                harvest_cold_m4_mitm_relations(&curve, b_m4_fifth, q_cold, &mut rng_p3a_rel);

            // Live W=16 negation Pollard rho (4 targets/curve)
            let max_rho_steps = (isqrt_u64(curve.n).max(16)) * cfg.panel4_rho_max_steps_factor;
            let mut rho_verified = 0usize;
            let mut rho_restarts = 0usize;
            let mut rho_ops_sum = 0u64;
            for t_idx in 0..cfg.panel4_rho_targets_per_curve {
                let tk = if t_idx == 0 {
                    k_cold
                } else {
                    rng_p4_tgt.range_u64(2, curve.n - 1)
                };
                let tq = curve.mul(tk, curve.g);
                if let Some((rk, rops, restarts)) =
                    ec_pollard_rho_neg_w16(&curve, tq, &mut rng_p4_walk, max_rho_steps)
                {
                    if curve.mul(rk, curve.g) == tq {
                        rho_verified += 1;
                        rho_restarts += restarts;
                        rho_ops_sum += rops;
                    }
                }
            }
            let rho_mean_ec_ops = rho_ops_sum as f64 / rho_verified.max(1) as f64;
            let rho_mean_fmuls_equiv = rho_mean_ec_ops * (EC_ADD_FMULS as f64);
            let rho_s_ratio = rho_mean_ec_ops / (curve.n as f64).sqrt();

            p3a_rows.push(Panel3aCurveRecord {
                bits,
                p: curve.p,
                n: curve.n,
                b_m4_fifth,
                b_m3_cbrt,
                la_m4_verified: la_res.verified,
                la_m4_fmuls: la_res.fmuls,
                la_m4_ec_equiv: la_res.fmuls as f64 / (EC_ADD_FMULS as f64),
                la_m4_ram_bytes: la_res.ram_bytes,
                m3_found: m3.found_rels,
                m3_verified: m3.verified_rels,
                m3_ec_ops: m3.total_ec_ops,
                m3_fmuls_equiv: m3.total_fmuls_equiv,
                m3_ram_bytes: m3.table_ram_bytes,
                m4_opt_found: m4_opt.found_rels,
                m4_opt_verified: m4_opt.verified_rels,
                m4_opt_ec_ops: m4_opt.total_ec_ops,
                m4_opt_fmuls_equiv: m4_opt.total_fmuls_equiv,
                m4_opt_ram_bytes: m4_opt.table_ram_bytes,
                m4_forced_found: m4_forced.found_rels,
                m4_forced_verified: m4_forced.verified_rels,
                m4_forced_ec_ops: m4_forced.total_ec_ops,
                m4_forced_fmuls_equiv: m4_forced.total_fmuls_equiv,
                m4_forced_ram_bytes: m4_forced.table_ram_bytes,
                rho_verified,
                rho_targets: cfg.panel4_rho_targets_per_curve,
                rho_restarts,
                rho_mean_ec_ops,
                rho_mean_fmuls_equiv,
                rho_s_ratio,
            });
        }
    }

    let p3a_total_curves = p3a_rows.len();
    let p3a_la_verified = p3a_rows.iter().filter(|r| r.la_m4_verified).count();
    let p3a_m3_all_verified = p3a_rows
        .iter()
        .filter(|r| r.m3_found == r.b_m3_cbrt && r.m3_verified == r.b_m3_cbrt)
        .count();
    let p3a_m4_opt_all_verified = p3a_rows
        .iter()
        .filter(|r| r.m4_opt_found == r.b_m3_cbrt && r.m4_opt_verified == r.b_m3_cbrt)
        .count();
    let p3a_m4_forced_all_verified = p3a_rows
        .iter()
        .filter(|r| r.m4_forced_found == r.b_m4_fifth && r.m4_forced_verified == r.b_m4_fifth)
        .count();
    let p3a_m3_loses_rho = p3a_rows
        .iter()
        .filter(|r| (r.m3_ec_ops as f64) > r.rho_mean_ec_ops)
        .count();
    let p3a_m4_opt_loses_rho = p3a_rows
        .iter()
        .filter(|r| (r.m4_opt_ec_ops as f64) > r.rho_mean_ec_ops)
        .count();
    let p3a_m4_forced_loses_rho = p3a_rows
        .iter()
        .filter(|r| (r.m4_forced_ec_ops as f64) > r.rho_mean_ec_ops)
        .count();
    let p3a_rel_exceeds_la = p3a_rows
        .iter()
        .filter(|r| r.m3_fmuls_equiv > r.la_m4_fmuls && r.m4_forced_fmuls_equiv > r.la_m4_fmuls)
        .count();

    let p4_total_rho_targets: usize = p3a_rows.iter().map(|r| r.rho_targets).sum();
    let p4_total_rho_verified: usize = p3a_rows.iter().map(|r| r.rho_verified).sum();
    let p4_total_rho_restarts: usize = p3a_rows.iter().map(|r| r.rho_restarts).sum();
    let p4_mean_s_rho =
        p3a_rows.iter().map(|r| r.rho_s_ratio).sum::<f64>() / p3a_total_curves as f64;

    let p3a_xs: Vec<f64> = p3a_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let p3a_la_ys: Vec<f64> = p3a_rows
        .iter()
        .map(|r| (r.la_m4_fmuls as f64).log2())
        .collect();
    let p3a_m3_ys: Vec<f64> = p3a_rows
        .iter()
        .map(|r| (r.m3_ec_ops as f64).log2())
        .collect();
    let p3a_m4_opt_ys: Vec<f64> = p3a_rows
        .iter()
        .map(|r| (r.m4_opt_ec_ops as f64).log2())
        .collect();
    let p3a_m4_forced_ys: Vec<f64> = p3a_rows
        .iter()
        .map(|r| (r.m4_forced_ec_ops as f64).log2())
        .collect();
    let p4_rho_ys: Vec<f64> = p3a_rows.iter().map(|r| r.rho_mean_ec_ops.log2()).collect();

    let p3a_ols_la = ols_log2_fit(&p3a_xs, &p3a_la_ys);
    let p3a_ols_m3 = ols_log2_fit(&p3a_xs, &p3a_m3_ys);
    let p3a_ols_m4_opt = ols_log2_fit(&p3a_xs, &p3a_m4_opt_ys);
    let p3a_ols_m4_forced = ols_log2_fit(&p3a_xs, &p3a_m4_forced_ys);
    let p4_ols_rho = ols_log2_fit(&p3a_xs, &p4_rho_ys);

    let p3a_b18: Vec<&Panel3aCurveRecord> = p3a_rows.iter().filter(|r| r.bits == 18).collect();
    let b18_cnt = p3a_b18.len() as f64;
    let b18_mean_la_fmuls = p3a_b18.iter().map(|r| r.la_m4_fmuls as f64).sum::<f64>() / b18_cnt;
    let b18_mean_la_ec = p3a_b18.iter().map(|r| r.la_m4_ec_equiv).sum::<f64>() / b18_cnt;
    let b18_mean_m3_ec = p3a_b18.iter().map(|r| r.m3_ec_ops as f64).sum::<f64>() / b18_cnt;
    let b18_mean_m4_opt_ec = p3a_b18
        .iter()
        .map(|r| r.m4_opt_ec_ops as f64)
        .sum::<f64>()
        / b18_cnt;
    let b18_mean_m4_forced_ec = p3a_b18
        .iter()
        .map(|r| r.m4_forced_ec_ops as f64)
        .sum::<f64>()
        / b18_cnt;
    let b18_mean_rho_ec = p3a_b18.iter().map(|r| r.rho_mean_ec_ops).sum::<f64>() / b18_cnt;
    let b18_m3_over_rho = b18_mean_m3_ec / b18_mean_rho_ec;
    let b18_m4_opt_over_rho = b18_mean_m4_opt_ec / b18_mean_rho_ec;
    let b18_m4_forced_over_rho = b18_mean_m4_forced_ec / b18_mean_rho_ec;
    let b18_m4_forced_over_la_fmuls =
        (b18_mean_m4_forced_ec * EC_ADD_FMULS as f64) / b18_mean_la_fmuls;

    // ========================================================================
    // PANEL 3B: Small Prime-Order E(F_p) m=3 Full-Rank Audit (16 curves)
    // ========================================================================
    let mut rng_p3b_c = SplitMix64::new(cfg.panel3b_small_ec_curves);
    let mut rng_p3b_rel = SplitMix64::new(cfg.panel3b_relations);
    let small_curves = generate_small_prime_order_curves(
        cfg.panel3b_prime_min,
        cfg.panel3b_prime_max,
        cfg.panel3b_curve_count,
        &mut rng_p3b_c,
    );
    let mut p3b_rows: Vec<Panel3bCurveResult> = Vec::new();
    for curve in &small_curves {
        p3b_rows.push(audit_small_ec_full_rank_m3(
            curve,
            &mut rng_p3b_rel,
            cfg.wiedemann_max_retries,
        ));
    }
    let p3b_total = p3b_rows.len();
    let p3b_full_rank_count = p3b_rows.iter().filter(|r| r.is_full_rank).count();
    let p3b_wie_verified = p3b_rows.iter().filter(|r| r.wiedemann_verified).count();
    let p3b_fb_logs_verified = p3b_rows.iter().filter(|r| r.all_fb_logs_verified).count();

    let wall_s = t_start.elapsed().as_secs_f64();

    // ========================================================================
    // Emit Structured JSON Output
    // ========================================================================
    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-WIEDEMANN-KRYLOV-SPARSE-LA-VS-RELATION-BOTTLENECK-EC-20261225\",\n");
    json.push_str("  \"experiment_id\": \"EXP-PWIE-001\",\n");
    json.push_str(&format!("  \"wall_s\": {:.6},\n", wall_s));

    // Invariants block
    json.push_str("  \"invariants\": {\n");
    json.push_str(&format!("    \"panel1_wiedemann_verified\": {},\n", p1_wie_verified));
    json.push_str(&format!("    \"panel1_total\": {},\n", p1_total));
    json.push_str(&format!("    \"panel2_ic_verified\": {},\n", p2_ic_verified));
    json.push_str(&format!("    \"panel2_total\": {},\n", p2_total));
    json.push_str(&format!("    \"panel2_rho_verified\": {},\n", p2_rho_verified));
    json.push_str(&format!("    \"panel2_rho_total\": {},\n", p2_rho_total));
    json.push_str(&format!("    \"panel3a_la_verified\": {},\n", p3a_la_verified));
    json.push_str(&format!("    \"panel3a_m3_verified_curves\": {},\n", p3a_m3_all_verified));
    json.push_str(&format!("    \"panel3a_m4_opt_verified_curves\": {},\n", p3a_m4_opt_all_verified));
    json.push_str(&format!("    \"panel3a_m4_forced_verified_curves\": {},\n", p3a_m4_forced_all_verified));
    json.push_str(&format!("    \"panel3a_total_curves\": {},\n", p3a_total_curves));
    json.push_str(&format!("    \"panel3b_full_rank_count\": {},\n", p3b_full_rank_count));
    json.push_str(&format!("    \"panel3b_fb_logs_verified\": {},\n", p3b_fb_logs_verified));
    json.push_str(&format!("    \"panel3b_total\": {},\n", p3b_total));
    json.push_str(&format!("    \"panel4_rho_verified\": {},\n", p4_total_rho_verified));
    json.push_str(&format!("    \"panel4_rho_total\": {},\n", p4_total_rho_targets));
    json.push_str(&format!("    \"panel4_rho_restarts\": {}\n", p4_total_rho_restarts));
    json.push_str("  },\n");

    // Panel 1 summary
    json.push_str("  \"panel1_summary\": {\n");
    json.push_str(&format!("    \"total_systems\": {},\n", p1_total));
    json.push_str(&format!("    \"wiedemann_verified\": {},\n", p1_wie_verified));
    json.push_str(&format!("    \"dense_verified\": {},\n", p1_dense_verified));
    json.push_str(&format!("    \"ols_wiedemann_slope\": {:.6},\n", p1_ols_wie.slope));
    json.push_str(&format!("    \"ols_wiedemann_r2\": {:.6},\n", p1_ols_wie.r2));
    json.push_str(&format!("    \"ols_dense_slope\": {:.6},\n", p1_ols_dense.slope));
    json.push_str(&format!("    \"ols_dense_r2\": {:.6},\n", p1_ols_dense.r2));
    json.push_str(&format!("    \"b96_dense_over_wiedemann_fmuls\": {:.6},\n", p1_b96_fmul_speedup));
    json.push_str(&format!("    \"b96_dense_over_wiedemann_ram\": {:.6},\n", p1_b96_ram_ratio));
    json.push_str(&format!("    \"b128_dense_over_wiedemann_fmuls\": {:.6},\n", p1_b128_fmul_speedup));
    json.push_str(&format!("    \"b128_dense_over_wiedemann_ram\": {:.6}\n", p1_b128_ram_ratio));
    json.push_str("  },\n");

    // Panel 1 per-dim summary
    json.push_str("  \"panel1_by_dim\": [\n");
    for (idx, &dim) in cfg.panel1_dims.iter().enumerate() {
        let (mw, md, fsp, rsp) = p1_dim_speedup(dim);
        let sub: Vec<&Panel1Row> = p1_rows.iter().filter(|r| r.dim == dim).collect();
        let rw = sub.iter().map(|r| r.wiedemann_ram_bytes as f64).sum::<f64>() / sub.len() as f64;
        let rd = sub.iter().map(|r| r.dense_ram_bytes as f64).sum::<f64>() / sub.len() as f64;
        let comma = if idx + 1 < cfg.panel1_dims.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"dim\": {}, \"mean_wiedemann_fmuls\": {:.2}, \"mean_dense_fmuls\": {:.2}, \"fmul_speedup\": {:.4}, \"wiedemann_ram_bytes\": {:.1}, \"dense_ram_bytes\": {:.1}, \"ram_ratio\": {:.4}}}{}\n",
            dim, mw, md, fsp, rw, rd, rsp, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 1 rows
    json.push_str("  \"panel1_systems\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"dim\": {}, \"modulus\": {}, \"wiedemann_verified\": {}, \"dense_verified\": {}, \"wiedemann_fmuls\": {}, \"dense_fmuls\": {}, \"wiedemann_ram_bytes\": {}, \"dense_ram_bytes\": {}, \"retries\": {}}}{}\n",
            r.dim, r.modulus, r.wiedemann_verified, r.dense_verified, r.wiedemann_fmuls, r.dense_fmuls, r.wiedemann_ram_bytes, r.dense_ram_bytes, r.retries, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 2 summary
    json.push_str("  \"panel2_summary\": {\n");
    json.push_str(&format!("    \"total_groups\": {},\n", p2_total));
    json.push_str(&format!("    \"ic_verified\": {},\n", p2_ic_verified));
    json.push_str(&format!("    \"rho_total\": {},\n", p2_rho_total));
    json.push_str(&format!("    \"rho_verified\": {},\n", p2_rho_verified));
    json.push_str(&format!("    \"ols_wiedemann_la_slope\": {:.6},\n", p2_ols_la.slope));
    json.push_str(&format!("    \"ols_ic_total_mod_slope\": {:.6},\n", p2_ols_ic_mod.slope));
    json.push_str(&format!("    \"ols_ic_total_all_slope\": {:.6},\n", p2_ols_ic_all.slope));
    json.push_str(&format!("    \"ols_fp_star_rho_slope\": {:.6},\n", p2_ols_rho.slope));
    json.push_str(&format!("    \"b22_mean_ic_mod_ops\": {:.2},\n", p2_b22_mean_ic));
    json.push_str(&format!("    \"b22_mean_wiedemann_fmuls\": {:.2},\n", p2_b22_mean_la));
    json.push_str(&format!("    \"b22_mean_rho_ops\": {:.2},\n", p2_b22_mean_rho));
    json.push_str(&format!("    \"b22_rho_over_ic_ratio\": {:.6}\n", p2_b22_mean_rho / p2_b22_mean_ic));
    json.push_str("  },\n");

    // Panel 2 rows
    json.push_str("  \"panel2_groups\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"q_bits\": {}, \"p\": {}, \"q\": {}, \"fb_size\": {}, \"verified\": {}, \"rel_trials\": {}, \"rel_mulmods\": {}, \"rel_gcd_steps\": {}, \"rel_div_ops\": {}, \"descent_trials\": {}, \"wiedemann_fmuls\": {}, \"wiedemann_ram_bytes\": {}, \"ic_total_mod_ops\": {}, \"ic_total_all_ops\": {}, \"rho_mean_ops\": {:.2}, \"rho_verified\": {}}}{}\n",
            r.q_bits, r.p, r.q, r.fb_size, r.verified, r.rel_trials, r.rel_mulmods, r.rel_gcd_steps, r.rel_div_ops, r.descent_trials, r.wiedemann_fmuls, r.wiedemann_ram_bytes, r.ic_total_mod_ops, r.ic_total_all_ops, r.rho_mean_ops, r.rho_verified, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3A & 4 summary
    json.push_str("  \"panel3a_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p3a_total_curves));
    json.push_str(&format!("    \"la_m4_verified\": {},\n", p3a_la_verified));
    json.push_str(&format!("    \"m3_loses_rho_curves\": {},\n", p3a_m3_loses_rho));
    json.push_str(&format!("    \"m4_opt_loses_rho_curves\": {},\n", p3a_m4_opt_loses_rho));
    json.push_str(&format!("    \"m4_forced_loses_rho_curves\": {},\n", p3a_m4_forced_loses_rho));
    json.push_str(&format!("    \"rel_exceeds_la_curves\": {},\n", p3a_rel_exceeds_la));
    json.push_str(&format!("    \"ols_la_m4_slope\": {:.6},\n", p3a_ols_la.slope));
    json.push_str(&format!("    \"ols_la_m4_r2\": {:.6},\n", p3a_ols_la.r2));
    json.push_str(&format!("    \"ols_m3_slope\": {:.6},\n", p3a_ols_m3.slope));
    json.push_str(&format!("    \"ols_m3_r2\": {:.6},\n", p3a_ols_m3.r2));
    json.push_str(&format!("    \"ols_m4_opt_slope\": {:.6},\n", p3a_ols_m4_opt.slope));
    json.push_str(&format!("    \"ols_m4_opt_r2\": {:.6},\n", p3a_ols_m4_opt.r2));
    json.push_str(&format!("    \"ols_m4_forced_slope\": {:.6},\n", p3a_ols_m4_forced.slope));
    json.push_str(&format!("    \"ols_m4_forced_r2\": {:.6},\n", p3a_ols_m4_forced.r2));
    json.push_str(&format!("    \"ols_rho_slope\": {:.6},\n", p4_ols_rho.slope));
    json.push_str(&format!("    \"ols_rho_r2\": {:.6},\n", p4_ols_rho.r2));
    json.push_str(&format!("    \"rho_total_targets\": {},\n", p4_total_rho_targets));
    json.push_str(&format!("    \"rho_total_verified\": {},\n", p4_total_rho_verified));
    json.push_str(&format!("    \"rho_total_restarts\": {},\n", p4_total_rho_restarts));
    json.push_str(&format!("    \"rho_mean_s\": {:.6},\n", p4_mean_s_rho));
    json.push_str(&format!("    \"b18_mean_la_fmuls\": {:.2},\n", b18_mean_la_fmuls));
    json.push_str(&format!("    \"b18_mean_la_ec_equiv\": {:.2},\n", b18_mean_la_ec));
    json.push_str(&format!("    \"b18_mean_m3_ec_ops\": {:.2},\n", b18_mean_m3_ec));
    json.push_str(&format!("    \"b18_mean_m4_opt_ec_ops\": {:.2},\n", b18_mean_m4_opt_ec));
    json.push_str(&format!("    \"b18_mean_m4_forced_ec_ops\": {:.2},\n", b18_mean_m4_forced_ec));
    json.push_str(&format!("    \"b18_mean_rho_ec_ops\": {:.2},\n", b18_mean_rho_ec));
    json.push_str(&format!("    \"b18_m3_over_rho\": {:.6},\n", b18_m3_over_rho));
    json.push_str(&format!("    \"b18_m4_opt_over_rho\": {:.6},\n", b18_m4_opt_over_rho));
    json.push_str(&format!("    \"b18_m4_forced_over_rho\": {:.6},\n", b18_m4_forced_over_rho));
    json.push_str(&format!("    \"b18_m4_forced_over_la_fmuls\": {:.6}\n", b18_m4_forced_over_la_fmuls));
    json.push_str("  },\n");

    // Panel 3A per-bit summary
    json.push_str("  \"panel3a_by_bit\": [\n");
    for (idx, &bits) in cfg.panel3a_bit_schedule.iter().enumerate() {
        let sub: Vec<&Panel3aCurveRecord> = p3a_rows.iter().filter(|r| r.bits == bits).collect();
        let c = sub.len() as f64;
        let mean_n = sub.iter().map(|r| r.n as f64).sum::<f64>() / c;
        let mean_b5 = sub.iter().map(|r| r.b_m4_fifth as f64).sum::<f64>() / c;
        let mean_b3 = sub.iter().map(|r| r.b_m3_cbrt as f64).sum::<f64>() / c;
        let mean_la_f = sub.iter().map(|r| r.la_m4_fmuls as f64).sum::<f64>() / c;
        let mean_la_ec = sub.iter().map(|r| r.la_m4_ec_equiv).sum::<f64>() / c;
        let mean_m3 = sub.iter().map(|r| r.m3_ec_ops as f64).sum::<f64>() / c;
        let mean_m4_opt = sub.iter().map(|r| r.m4_opt_ec_ops as f64).sum::<f64>() / c;
        let mean_m4_f = sub.iter().map(|r| r.m4_forced_ec_ops as f64).sum::<f64>() / c;
        let mean_rho = sub.iter().map(|r| r.rho_mean_ec_ops).sum::<f64>() / c;
        let comma = if idx + 1 < cfg.panel3a_bit_schedule.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"mean_n\": {:.1}, \"mean_b_fifth\": {:.2}, \"mean_b_cbrt\": {:.2}, \"mean_la_fmuls\": {:.2}, \"mean_la_ec_equiv\": {:.2}, \"mean_m3_ec_ops\": {:.2}, \"mean_m4_opt_ec_ops\": {:.2}, \"mean_m4_forced_ec_ops\": {:.2}, \"mean_rho_ec_ops\": {:.2}}}{}\n",
            bits, mean_n, mean_b5, mean_b3, mean_la_f, mean_la_ec, mean_m3, mean_m4_opt, mean_m4_f, mean_rho, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3A curves
    json.push_str("  \"panel3a_curves\": [\n");
    for (idx, r) in p3a_rows.iter().enumerate() {
        let comma = if idx + 1 < p3a_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"b_m4_fifth\": {}, \"b_m3_cbrt\": {}, \"la_m4_verified\": {}, \"la_m4_fmuls\": {}, \"la_m4_ec_equiv\": {:.2}, \"la_m4_ram_bytes\": {}, \"m3_ec_ops\": {}, \"m3_fmuls_equiv\": {}, \"m3_ram_bytes\": {}, \"m4_opt_ec_ops\": {}, \"m4_opt_fmuls_equiv\": {}, \"m4_opt_ram_bytes\": {}, \"m4_forced_ec_ops\": {}, \"m4_forced_fmuls_equiv\": {}, \"m4_forced_ram_bytes\": {}, \"rho_verified\": {}, \"rho_mean_ec_ops\": {:.2}, \"rho_mean_fmuls_equiv\": {:.2}, \"rho_s_ratio\": {:.4}}}{}\n",
            r.bits, r.p, r.n, r.b_m4_fifth, r.b_m3_cbrt, r.la_m4_verified, r.la_m4_fmuls, r.la_m4_ec_equiv, r.la_m4_ram_bytes, r.m3_ec_ops, r.m3_fmuls_equiv, r.m3_ram_bytes, r.m4_opt_ec_ops, r.m4_opt_fmuls_equiv, r.m4_opt_ram_bytes, r.m4_forced_ec_ops, r.m4_forced_fmuls_equiv, r.m4_forced_ram_bytes, r.rho_verified, r.rho_mean_ec_ops, r.rho_mean_fmuls_equiv, r.rho_s_ratio, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3B summary & rows
    json.push_str("  \"panel3b_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p3b_total));
    json.push_str(&format!("    \"full_rank_count\": {},\n", p3b_full_rank_count));
    json.push_str(&format!("    \"wiedemann_verified_count\": {},\n", p3b_wie_verified));
    json.push_str(&format!("    \"all_fb_logs_verified_count\": {}\n", p3b_fb_logs_verified));
    json.push_str("  },\n");

    json.push_str("  \"panel3b_curves\": [\n");
    for (idx, r) in p3b_rows.iter().enumerate() {
        let comma = if idx + 1 < p3b_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"p\": {}, \"n\": {}, \"fb_size\": {}, \"total_rels_collected\": {}, \"exact_rank\": {}, \"expected_full_rank\": {}, \"is_full_rank\": {}, \"wiedemann_verified\": {}, \"all_fb_logs_verified\": {}, \"wiedemann_fmuls\": {}}}{}\n",
            r.p, r.n, r.fb_size, r.total_rels_collected, r.exact_rank, r.expected_full_rank, r.is_full_rank, r.wiedemann_verified, r.all_fb_logs_verified, r.wiedemann_fmuls, comma
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, json).expect("write results.json");
    eprintln!(
        "Wave 106A complete in {:.3}s | P1={}/{} (B128 {:.2}x fmuls) | P2={}/{} (OLS {:.3}) | P3A LA OLS={:.3} vs m3={:.3}, m4_opt={:.3}, m4_forced={:.3}, rho={:.3} ({}/{} verified) | P3B={}/{} full-rank",
        wall_s,
        p1_wie_verified,
        p1_total,
        p1_b128_fmul_speedup,
        p2_ic_verified,
        p2_total,
        p2_ols_ic_mod.slope,
        p3a_ols_la.slope,
        p3a_ols_m3.slope,
        p3a_ols_m4_opt.slope,
        p3a_ols_m4_forced.slope,
        p4_ols_rho.slope,
        p4_total_rho_verified,
        p4_total_rho_targets,
        p3b_full_rank_count,
        p3b_total
    );
}
