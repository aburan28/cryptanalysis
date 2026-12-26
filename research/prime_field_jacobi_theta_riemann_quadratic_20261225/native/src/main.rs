#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_jacobi_theta_riemann::{
    binom, generate_h4_jacobi_curves, generate_h8_theta_curves, ols_log2, run_panel1_curve,
    run_panel2_curve, run_panel3a_curve, run_panel3b_audit, solve_theta_jacobi_neg_rho_w16,
    solve_theta_m2_ic, solve_weier_m2_ic, solve_weier_neg_rho_w16, OlsFit, OpCounter, SplitMix64,
};

// Minimal zero-dependency JSON field extractor for SEEDS.json
fn extract_u64(json: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + pat.len()..];
    let colon = after.find(':').expect("missing colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().expect("invalid u64")
}

fn extract_f64(json: &str, key: &str) -> f64 {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + pat.len()..];
    let colon = after.find(':').expect("missing colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit() && c != '.' && c != '-' && c != 'e' && c != 'E')
        .unwrap_or(rest.len());
    rest[..end].parse::<f64>().expect("invalid f64")
}

fn extract_u32_array(json: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + pat.len()..];
    let lb = after.find('[').expect("missing [");
    let rb = after[lb..].find(']').expect("missing ]");
    let inner = &after[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("invalid u32 in array"))
            }
        })
        .collect()
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}}",
        o.n, o.slope, o.intercept, o.r2, o.se_slope, o.ci95_lo, o.ci95_hi
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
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
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <path> --out <path>");

    let t_start = Instant::now();
    let raw = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");

    let seed_h8 = extract_u64(&raw, "curve_gen_h8");
    let seed_h4 = extract_u64(&raw, "curve_gen_h4");
    let seed_p1_pairs = extract_u64(&raw, "panel1_arith_pairs");
    let seed_p1_ladder = extract_u64(&raw, "panel1_ladder_scalars");
    let seed_p2_iso = extract_u64(&raw, "panel2_isogeny_pts");
    let seed_p2_cof = extract_u64(&raw, "panel2_cofactor_trials");
    let seed_p3a_s3 = extract_u64(&raw, "panel3a_s3_triples");
    let seed_p3b_smooth = extract_u64(&raw, "panel3b_smoothness_pts");
    let seed_p3b_energy = extract_u64(&raw, "panel3b_energy_samples");
    let seed_p3c_rho_t = extract_u64(&raw, "panel3c_rho_targets");
    let seed_p3c_rho_w = extract_u64(&raw, "panel3c_rho_walks");
    let seed_p3c_ic_t = extract_u64(&raw, "panel3c_ic_targets");
    let seed_p3c_ic_r = extract_u64(&raw, "panel3c_ic_relations");

    let h8_bits = extract_u32_array(&raw, "h8_curve_bits");
    let h4_bits = extract_u32_array(&raw, "h4_curve_bits");
    let pairs_per_curve = extract_u64(&raw, "pairs_per_curve") as usize;
    let doublings_per_curve = extract_u64(&raw, "doublings_per_curve") as usize;
    let ladder_scalars = extract_u64(&raw, "ladder_scalars_per_curve") as usize;
    let iso_pts = extract_u64(&raw, "isogeny_pts_per_curve") as usize;
    let cofactor_trials = extract_u64(&raw, "cofactor_trials_per_curve") as usize;
    let s3_triples = extract_u64(&raw, "s3_triples_per_curve") as usize;
    let smooth_curves_n = extract_u64(&raw, "smoothness_curves") as usize;
    let smooth_pts_per_curve = extract_u64(&raw, "smoothness_pts_per_curve") as usize;
    let smooth_fb_density = extract_f64(&raw, "smoothness_fb_density");
    let energy_cap = extract_u64(&raw, "energy_sample_cap") as usize;
    let s3_yield_trials = extract_u64(&raw, "s3_yield_trials_per_curve") as usize;
    let ecdlp_max_bits = extract_u64(&raw, "ecdlp_max_bits") as u32;
    let rho_targets_per_curve = extract_u64(&raw, "rho_targets_per_curve") as usize;

    // -----------------------------------------------------------------------
    // Generate deterministic curve families
    // -----------------------------------------------------------------------
    let h8_curves = generate_h8_theta_curves(&h8_bits, seed_h8);
    let h4_curves = generate_h4_jacobi_curves(&h4_bits, seed_h4);

    // -----------------------------------------------------------------------
    // Panel 1: Positive Control A
    // -----------------------------------------------------------------------
    let mut p1_rows = Vec::new();
    for (idx, c) in h8_curves.iter().enumerate() {
        p1_rows.push(run_panel1_curve(
            c,
            pairs_per_curve,
            doublings_per_curve,
            ladder_scalars,
            seed_p1_pairs.wrapping_add(idx as u64 * 1009),
            seed_p1_ladder.wrapping_add(idx as u64 * 1013),
        ));
    }
    for (idx, c) in h4_curves.iter().enumerate() {
        p1_rows.push(run_panel1_curve(
            c,
            pairs_per_curve,
            0,
            0,
            seed_p1_pairs.wrapping_add((idx + 100) as u64 * 1009),
            seed_p1_ladder.wrapping_add((idx + 100) as u64 * 1013),
        ));
    }

    let p1_riemann_ok: u64 = p1_rows.iter().map(|r| r.riemann_p3_ok).sum();
    let p1_riemann_tot: u64 = p1_rows.iter().map(|r| r.riemann_p3_total).sum();
    let p1_l2_diff_ok: u64 = p1_rows.iter().map(|r| r.lvl2_diff_ok).sum();
    let p1_l2_diff_tot: u64 = p1_rows.iter().map(|r| r.lvl2_diff_total).sum();
    let p1_l2_dbl_ok: u64 = p1_rows.iter().map(|r| r.lvl2_dbl_ok).sum();
    let p1_l2_dbl_tot: u64 = p1_rows.iter().map(|r| r.lvl2_dbl_total).sum();
    let p1_h4_ok: u64 = p1_rows.iter().map(|r| r.h4_ok).sum();
    let p1_h4_tot: u64 = p1_rows.iter().map(|r| r.h4_total).sum();
    let p1_iso_ok: u64 = p1_rows.iter().map(|r| r.iso_hom_ok).sum();
    let p1_iso_tot: u64 = p1_rows.iter().map(|r| r.iso_hom_total).sum();
    let p1_ladder_ok: u64 = p1_rows.iter().map(|r| r.ladder_ok).sum();
    let p1_ladder_tot: u64 = p1_rows.iter().map(|r| r.ladder_total).sum();
    let h8_p1 = &p1_rows[..h8_curves.len()];
    let p1_mean_fmul_speedup =
        h8_p1.iter().map(|r| r.fmul_speedup_vs_proj).sum::<f64>() / h8_p1.len() as f64;
    let p1_mean_ops30_speedup =
        h8_p1.iter().map(|r| r.ops30_speedup_vs_aff).sum::<f64>() / h8_p1.len() as f64;
    let p1_mean_ns_speedup_proj = h8_p1
        .iter()
        .map(|r| r.proj_weier_mean_ns / r.theta_ladder_mean_ns.max(1.0))
        .sum::<f64>()
        / h8_p1.len() as f64;

    // -----------------------------------------------------------------------
    // Panel 2: Positive Control B (2-Isogeny & Cofactor Controls)
    // -----------------------------------------------------------------------
    let mut p2_rows = Vec::new();
    for (idx, c) in h8_curves.iter().enumerate() {
        p2_rows.push(run_panel2_curve(
            c,
            iso_pts,
            cofactor_trials,
            seed_p2_iso.wrapping_add(idx as u64 * 2003),
            seed_p2_cof.wrapping_add(idx as u64 * 2011),
        ));
    }
    for (idx, c) in h4_curves.iter().enumerate() {
        p2_rows.push(run_panel2_curve(
            c,
            0,
            cofactor_trials,
            seed_p2_iso.wrapping_add((idx + 100) as u64 * 2003),
            seed_p2_cof.wrapping_add((idx + 100) as u64 * 2011),
        ));
    }

    let p2_phi2_curve_ok: u64 = p2_rows.iter().map(|r| r.phi2_curve_ok).sum();
    let p2_phi2_curve_tot: u64 = p2_rows.iter().map(|r| r.phi2_curve_total).sum();
    let p2_phi2_hom_ok: u64 = p2_rows.iter().map(|r| r.phi2_hom_ok).sum();
    let p2_phi2_hom_tot: u64 = p2_rows.iter().map(|r| r.phi2_hom_total).sum();
    let p2_order_match: usize = p2_rows[..h8_curves.len()]
        .iter()
        .filter(|r| r.codomain_order_match)
        .count();
    let p2_ker2_ok: usize = p2_rows[..h8_curves.len()]
        .iter()
        .filter(|r| r.kernel_size == 2)
        .count();
    let p2_sub_iso_ok: usize = p2_rows[..h8_curves.len()]
        .iter()
        .filter(|r| r.prime_subgroup_iso_ok)
        .count();
    let p2_full_leak_ok: u64 = p2_rows.iter().map(|r| r.full_curve_leak_ok).sum();
    let p2_full_leak_tot: u64 = p2_rows.iter().map(|r| r.full_curve_leak_total).sum();
    let p2_cleared_zero_ok: u64 = p2_rows.iter().map(|r| r.cleared_subgroup_zero_ok).sum();

    // -----------------------------------------------------------------------
    // Panel 3A: Riemann P^3 vs Semaev S_3 Elimination Audit
    // -----------------------------------------------------------------------
    let mut p3a_rows = Vec::new();
    for (idx, c) in h8_curves.iter().enumerate() {
        p3a_rows.push(run_panel3a_curve(
            c,
            s3_triples,
            seed_p3a_s3.wrapping_add(idx as u64 * 3001),
        ));
    }
    let p3a_triples_tot: u64 = p3a_rows.iter().map(|r| r.triples_tested).sum();
    let p3a_quadrics_ok: u64 = p3a_rows.iter().map(|r| r.p3_quadrics_ok).sum();
    let p3a_jac_s3_ok: u64 = p3a_rows.iter().map(|r| r.eliminated_jacobi_s3_ok).sum();
    let p3a_weier_s3_ok: u64 = p3a_rows.iter().map(|r| r.weierstrass_s3_ok).sum();

    // -----------------------------------------------------------------------
    // Panel 3B: Theta & Hadamard-Dual Smoothness, Energy, S_3 Yield (>= 32k pts)
    // -----------------------------------------------------------------------
    let smooth_slice = if h8_curves.len() > smooth_curves_n {
        &h8_curves[h8_curves.len() - smooth_curves_n..]
    } else {
        &h8_curves[..]
    };
    let p3b_stats = run_panel3b_audit(
        smooth_slice,
        smooth_pts_per_curve,
        smooth_fb_density,
        energy_cap,
        s3_yield_trials,
        seed_p3b_smooth,
        seed_p3b_energy,
    );
    let p3b_max_abs_z = p3b_stats
        .iter()
        .map(|s| s.z_score.abs())
        .fold(0.0f64, f64::max);
    let p3b_min_energy = p3b_stats
        .iter()
        .map(|s| s.mean_energy_ratio)
        .fold(f64::INFINITY, f64::min);
    let p3b_max_energy = p3b_stats
        .iter()
        .map(|s| s.mean_energy_ratio)
        .fold(0.0f64, f64::max);
    let p3b_min_yield = p3b_stats
        .iter()
        .map(|s| s.s3_yield_ratio_vs_weier)
        .fold(f64::INFINITY, f64::min);
    let p3b_max_yield = p3b_stats
        .iter()
        .map(|s| s.s3_yield_ratio_vs_weier)
        .fold(0.0f64, f64::max);

    // -----------------------------------------------------------------------
    // Panel 3C: Live ECDLP Benchmarks (12b..18b)
    // -----------------------------------------------------------------------
    let ecdlp_curves: Vec<_> = h8_curves
        .iter()
        .filter(|c| c.bits <= ecdlp_max_bits)
        .collect();
    let mut rng_rt = SplitMix64::new(seed_p3c_rho_t);
    let mut rng_it = SplitMix64::new(seed_p3c_ic_t);
    let mut dummy = OpCounter::default();

    struct P3cCurveAgg {
        id: usize,
        bits: u32,
        p: u64,
        r: u64,
        rho_w_verified: usize,
        rho_t_verified: usize,
        rho_w_mean_gops: f64,
        rho_t_mean_gops: f64,
        rho_w_mean_fmul: f64,
        rho_t_mean_fmul: f64,
        rho_w_mean_ops30: f64,
        rho_t_mean_ops30: f64,
        rho_w_mean_ns: f64,
        rho_t_mean_ns: f64,
        ic_w_verified: bool,
        ic_t_verified: bool,
        ic_w_gops: u64,
        ic_t_gops: u64,
        ic_w_fmul: u64,
        ic_t_fmul: u64,
        ic_w_ops30: u64,
        ic_t_ops30: u64,
        ic_w_ns: u64,
        ic_t_ns: u64,
        ic_w_core_cols: u64,
        ic_t_core_cols: u64,
    }

    let mut p3c_rows: Vec<P3cCurveAgg> = Vec::with_capacity(ecdlp_curves.len());
    for (ci, c) in ecdlp_curves.iter().enumerate() {
        let mut rw_ok = 0usize;
        let mut rt_ok = 0usize;
        let mut rw_gops = 0u64;
        let mut rt_gops = 0u64;
        let mut rw_fmul = 0u64;
        let mut rt_fmul = 0u64;
        let mut rw_ops30 = 0u64;
        let mut rt_ops30 = 0u64;
        let mut rw_ns = 0u64;
        let mut rt_ns = 0u64;

        for ti in 0..rho_targets_per_curve {
            let k_sec = rng_rt.gen_range(2, c.r - 1);
            let qw = c.w_mul_affine(c.gen_prime_w, k_sec, &mut dummy);
            let qj = c.j_mul(c.gen_prime_j, k_sec, &mut dummy);
            let w_seed = seed_p3c_rho_w.wrapping_add((ci * 100 + ti) as u64 * 4001);
            let mw = solve_weier_neg_rho_w16(c, qw, w_seed);
            let mt = solve_theta_jacobi_neg_rho_w16(c, qj, w_seed.wrapping_add(77));
            assert!(
                mw.verified && mw.k_rec == k_sec,
                "weier rho failed on curve {} (r={}, k_sec={}, got={}, restarts={}, gops={})",
                c.id, c.r, k_sec, mw.k_rec, mw.extra_info, mw.group_ops
            );
            assert!(
                mt.verified && mt.k_rec == k_sec,
                "theta rho failed on curve {} (r={}, k_sec={}, got={}, restarts={}, gops={})",
                c.id, c.r, k_sec, mt.k_rec, mt.extra_info, mt.group_ops
            );
            rw_ok += 1;
            rt_ok += 1;
            rw_gops += mw.group_ops;
            rt_gops += mt.group_ops;
            rw_fmul += mw.fmul;
            rt_fmul += mt.fmul;
            rw_ops30 += mw.ops30;
            rt_ops30 += mt.ops30;
            rw_ns += mw.wall_ns;
            rt_ns += mt.wall_ns;
        }

        let k_ic = rng_it.gen_range(2, c.r - 1);
        let qw_ic = c.w_mul_affine(c.gen_prime_w, k_ic, &mut dummy);
        let ic_seed = seed_p3c_ic_r.wrapping_add(ci as u64 * 5003);
        let icw = solve_weier_m2_ic(c, qw_ic, ic_seed);
        let ict = solve_theta_m2_ic(c, qw_ic, ic_seed.wrapping_add(99));
        assert!(icw.verified && icw.k_rec == k_ic, "weier m=2 IC failed on curve {}", c.id);
        assert!(ict.verified && ict.k_rec == k_ic, "theta m=2 IC failed on curve {}", c.id);

        let d = rho_targets_per_curve as f64;
        p3c_rows.push(P3cCurveAgg {
            id: c.id,
            bits: c.bits,
            p: c.p,
            r: c.r,
            rho_w_verified: rw_ok,
            rho_t_verified: rt_ok,
            rho_w_mean_gops: rw_gops as f64 / d,
            rho_t_mean_gops: rt_gops as f64 / d,
            rho_w_mean_fmul: rw_fmul as f64 / d,
            rho_t_mean_fmul: rt_fmul as f64 / d,
            rho_w_mean_ops30: rw_ops30 as f64 / d,
            rho_t_mean_ops30: rt_ops30 as f64 / d,
            rho_w_mean_ns: rw_ns as f64 / d,
            rho_t_mean_ns: rt_ns as f64 / d,
            ic_w_verified: icw.verified,
            ic_t_verified: ict.verified,
            ic_w_gops: icw.group_ops,
            ic_t_gops: ict.group_ops,
            ic_w_fmul: icw.fmul,
            ic_t_fmul: ict.fmul,
            ic_w_ops30: icw.ops30,
            ic_t_ops30: ict.ops30,
            ic_w_ns: icw.wall_ns,
            ic_t_ns: ict.wall_ns,
            ic_w_core_cols: icw.extra_info,
            ic_t_core_cols: ict.extra_info,
        });
    }

    // OLS scaling fits vs log2(r)
    let log2_r: Vec<f64> = p3c_rows.iter().map(|x| (x.r as f64).log2()).collect();
    let ols_rho_w_gops = ols_log2(&log2_r, &p3c_rows.iter().map(|x| x.rho_w_mean_gops.log2()).collect::<Vec<_>>());
    let ols_rho_t_gops = ols_log2(&log2_r, &p3c_rows.iter().map(|x| x.rho_t_mean_gops.log2()).collect::<Vec<_>>());
    let ols_rho_w_fmul = ols_log2(&log2_r, &p3c_rows.iter().map(|x| x.rho_w_mean_fmul.log2()).collect::<Vec<_>>());
    let ols_rho_t_fmul = ols_log2(&log2_r, &p3c_rows.iter().map(|x| x.rho_t_mean_fmul.log2()).collect::<Vec<_>>());
    let ols_rho_w_ops30 = ols_log2(&log2_r, &p3c_rows.iter().map(|x| x.rho_w_mean_ops30.log2()).collect::<Vec<_>>());
    let ols_rho_t_ops30 = ols_log2(&log2_r, &p3c_rows.iter().map(|x| x.rho_t_mean_ops30.log2()).collect::<Vec<_>>());

    let ols_ic_w_gops = ols_log2(&log2_r, &p3c_rows.iter().map(|x| (x.ic_w_gops as f64).log2()).collect::<Vec<_>>());
    let ols_ic_t_gops = ols_log2(&log2_r, &p3c_rows.iter().map(|x| (x.ic_t_gops as f64).log2()).collect::<Vec<_>>());
    let ols_ic_w_fmul = ols_log2(&log2_r, &p3c_rows.iter().map(|x| (x.ic_w_fmul as f64).log2()).collect::<Vec<_>>());
    let ols_ic_t_fmul = ols_log2(&log2_r, &p3c_rows.iter().map(|x| (x.ic_t_fmul as f64).log2()).collect::<Vec<_>>());
    let ols_ic_w_ops30 = ols_log2(&log2_r, &p3c_rows.iter().map(|x| (x.ic_w_ops30 as f64).log2()).collect::<Vec<_>>());
    let ols_ic_t_ops30 = ols_log2(&log2_r, &p3c_rows.iter().map(|x| (x.ic_t_ops30 as f64).log2()).collect::<Vec<_>>());

    let total_rho_w_ok: usize = p3c_rows.iter().map(|x| x.rho_w_verified).sum();
    let total_rho_t_ok: usize = p3c_rows.iter().map(|x| x.rho_t_verified).sum();
    let total_ic_w_ok: usize = p3c_rows.iter().filter(|x| x.ic_w_verified).count();
    let total_ic_t_ok: usize = p3c_rows.iter().filter(|x| x.ic_t_verified).count();

    let mean_rho_gops_ratio = p3c_rows
        .iter()
        .map(|x| x.rho_t_mean_gops / x.rho_w_mean_gops)
        .sum::<f64>()
        / p3c_rows.len() as f64;
    let mean_ic_gops_ratio = p3c_rows
        .iter()
        .map(|x| x.ic_t_gops as f64 / x.ic_w_gops as f64)
        .sum::<f64>()
        / p3c_rows.len() as f64;

    let b18: Vec<_> = p3c_rows.iter().filter(|x| x.bits == 18).collect();
    let b18_ic_t_over_rho_w_ops30 = b18
        .iter()
        .map(|x| x.ic_t_ops30 as f64 / x.rho_w_mean_ops30)
        .sum::<f64>()
        / b18.len().max(1) as f64;
    let b18_ic_w_over_rho_w_ops30 = b18
        .iter()
        .map(|x| x.ic_w_ops30 as f64 / x.rho_w_mean_ops30)
        .sum::<f64>()
        / b18.len().max(1) as f64;

    let wall_s = t_start.elapsed().as_secs_f64();

    // -----------------------------------------------------------------------
    // Emit deterministic JSON
    // -----------------------------------------------------------------------
    let mut out = String::with_capacity(65536);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-JACOBI-THETA-RIEMANN-QUADRATIC-RELATIONS-20261225\",\n");
    out.push_str(&format!("  \"wall_s\": {:.4},\n", wall_s));

    // Panel 1 Summary & Rows
    out.push_str("  \"panel1_summary\": {\n");
    out.push_str(&format!("    \"h8_curves\": {},\n", h8_curves.len()));
    out.push_str(&format!("    \"h4_curves\": {},\n", h4_curves.len()));
    out.push_str(&format!("    \"riemann_p3_ok\": {},\n", p1_riemann_ok));
    out.push_str(&format!("    \"riemann_p3_total\": {},\n", p1_riemann_tot));
    out.push_str(&format!("    \"lvl2_diff_ok\": {},\n", p1_l2_diff_ok));
    out.push_str(&format!("    \"lvl2_diff_total\": {},\n", p1_l2_diff_tot));
    out.push_str(&format!("    \"lvl2_dbl_ok\": {},\n", p1_l2_dbl_ok));
    out.push_str(&format!("    \"lvl2_dbl_total\": {},\n", p1_l2_dbl_tot));
    out.push_str(&format!("    \"h4_ok\": {},\n", p1_h4_ok));
    out.push_str(&format!("    \"h4_total\": {},\n", p1_h4_tot));
    out.push_str(&format!("    \"iso_hom_ok\": {},\n", p1_iso_ok));
    out.push_str(&format!("    \"iso_hom_total\": {},\n", p1_iso_tot));
    out.push_str(&format!("    \"ladder_ok\": {},\n", p1_ladder_ok));
    out.push_str(&format!("    \"ladder_total\": {},\n", p1_ladder_tot));
    out.push_str(&format!("    \"mean_fmul_speedup_vs_proj\": {:.4},\n", p1_mean_fmul_speedup));
    out.push_str(&format!("    \"mean_ops30_speedup_vs_aff\": {:.4},\n", p1_mean_ops30_speedup));
    out.push_str(&format!("    \"mean_wall_speedup_vs_proj\": {:.4}\n", p1_mean_ns_speedup_proj));
    out.push_str("  },\n");

    out.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"id\":{},\"bits\":{},\"p\":{},\"cofactor\":{},\"r\":{},\"riemann_p3_ok\":{},\"riemann_p3_total\":{},\"lvl2_diff_ok\":{},\"lvl2_diff_total\":{},\"lvl2_dbl_ok\":{},\"lvl2_dbl_total\":{},\"h4_ok\":{},\"h4_total\":{},\"iso_hom_ok\":{},\"iso_hom_total\":{},\"ladder_ok\":{},\"ladder_total\":{},\"theta_fmul\":{:.2},\"proj_fmul\":{:.2},\"aff_ops30\":{:.2},\"theta_ns\":{:.1},\"proj_ns\":{:.1},\"aff_ns\":{:.1},\"fmul_speedup_vs_proj\":{:.4},\"ops30_speedup_vs_aff\":{:.4}}}{}\n",
            r.id, r.bits, r.p, r.cofactor, r.r,
            r.riemann_p3_ok, r.riemann_p3_total,
            r.lvl2_diff_ok, r.lvl2_diff_total,
            r.lvl2_dbl_ok, r.lvl2_dbl_total,
            r.h4_ok, r.h4_total,
            r.iso_hom_ok, r.iso_hom_total,
            r.ladder_ok, r.ladder_total,
            r.theta_ladder_mean_fmul, r.proj_weier_mean_fmul, r.aff_weier_mean_ops30,
            r.theta_ladder_mean_ns, r.proj_weier_mean_ns, r.aff_weier_mean_ns,
            r.fmul_speedup_vs_proj, r.ops30_speedup_vs_aff,
            comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 2 Summary & Rows
    out.push_str("  \"panel2_summary\": {\n");
    out.push_str(&format!("    \"h8_curves\": {},\n", h8_curves.len()));
    out.push_str(&format!("    \"total_curves\": {},\n", p2_rows.len()));
    out.push_str(&format!("    \"phi2_curve_ok\": {},\n", p2_phi2_curve_ok));
    out.push_str(&format!("    \"phi2_curve_total\": {},\n", p2_phi2_curve_tot));
    out.push_str(&format!("    \"phi2_hom_ok\": {},\n", p2_phi2_hom_ok));
    out.push_str(&format!("    \"phi2_hom_total\": {},\n", p2_phi2_hom_tot));
    out.push_str(&format!("    \"phi2_fmul_per_pt\": {},\n", p2_rows[0].phi2_fmul_per_pt));
    out.push_str(&format!("    \"phi2_finv_per_pt\": {},\n", p2_rows[0].phi2_finv_per_pt));
    out.push_str(&format!("    \"codomain_order_match_curves\": {},\n", p2_order_match));
    out.push_str(&format!("    \"kernel_size_2_curves\": {},\n", p2_ker2_ok));
    out.push_str(&format!("    \"prime_subgroup_iso_curves\": {},\n", p2_sub_iso_ok));
    out.push_str(&format!("    \"full_curve_leak_ok\": {},\n", p2_full_leak_ok));
    out.push_str(&format!("    \"full_curve_leak_total\": {},\n", p2_full_leak_tot));
    out.push_str(&format!("    \"cleared_subgroup_zero_ok\": {},\n", p2_cleared_zero_ok));
    out.push_str("    \"cleared_subgroup_bits_leaked\": 0.0\n");
    out.push_str("  },\n");

    out.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"id\":{},\"bits\":{},\"p\":{},\"cofactor\":{},\"r\":{},\"phi2_curve_ok\":{},\"phi2_curve_total\":{},\"phi2_hom_ok\":{},\"phi2_hom_total\":{},\"codomain_order_match\":{},\"kernel_size\":{},\"prime_subgroup_iso_ok\":{},\"full_curve_leak_ok\":{},\"full_curve_leak_total\":{},\"full_curve_bits_leaked\":{:.2},\"cleared_subgroup_zero_ok\":{}}}{}\n",
            r.id, r.bits, r.p, r.cofactor, r.r,
            r.phi2_curve_ok, r.phi2_curve_total,
            r.phi2_hom_ok, r.phi2_hom_total,
            r.codomain_order_match, r.kernel_size, r.prime_subgroup_iso_ok,
            r.full_curve_leak_ok, r.full_curve_leak_total, r.full_curve_bits_leaked,
            r.cleared_subgroup_zero_ok,
            comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 3A
    out.push_str("  \"panel3a_s3_elimination\": {\n");
    out.push_str(&format!("    \"curves\": {},\n", p3a_rows.len()));
    out.push_str(&format!("    \"triples_tested\": {},\n", p3a_triples_tot));
    out.push_str(&format!("    \"p3_quadrics_ok\": {},\n", p3a_quadrics_ok));
    out.push_str(&format!("    \"eliminated_jacobi_s3_ok\": {},\n", p3a_jac_s3_ok));
    out.push_str(&format!("    \"weierstrass_s3_ok\": {},\n", p3a_weier_s3_ok));
    out.push_str("    \"p3_affine_vars\": 9,\n");
    out.push_str("    \"p3_curve_quadrics\": 6,\n");
    out.push_str("    \"p3_addition_eqs\": 3,\n");
    out.push_str("    \"p3_bezout_bound\": 512,\n");
    out.push_str("    \"semaev_s3_vars\": 3,\n");
    out.push_str("    \"semaev_s3_total_degree\": 4,\n");
    out.push_str("    \"semaev_s3_bidegree\": [2, 2, 2],\n");
    out.push_str("    \"eliminated_jacobi_bidegree_u\": [2, 2, 2],\n");
    out.push_str("    \"eliminated_jacobi_bidegree_x\": [4, 4, 4],\n");
    out.push_str("    \"macaulay_dims\": [\n");
    for d in 2u64..=6 {
        let m9 = binom(9 + d, d);
        let m3 = binom(3 + d, d);
        let comma = if d < 6 { "," } else { "" };
        out.push_str(&format!(
            "      {{\"deg\":{},\"p3_9vars\":{},\"s3_3vars\":{},\"inflation_ratio\":{:.3}}}{}\n",
            d,
            m9,
            m3,
            m9 as f64 / m3 as f64,
            comma
        ));
    }
    out.push_str("    ]\n");
    out.push_str("  },\n");

    // Panel 3B
    out.push_str("  \"panel3b_smoothness_energy\": {\n");
    out.push_str(&format!("    \"curves\": {},\n", smooth_curves_n.min(h8_curves.len())));
    out.push_str(&format!("    \"points_per_projection\": {},\n", p3b_stats[0].total_pts));
    out.push_str(&format!("    \"fb_density\": {:.4},\n", smooth_fb_density));
    out.push_str(&format!("    \"max_abs_z\": {:.4},\n", p3b_max_abs_z));
    out.push_str(&format!("    \"energy_ratio_range\": [{:.4}, {:.4}],\n", p3b_min_energy, p3b_max_energy));
    out.push_str(&format!("    \"s3_yield_ratio_range\": [{:.4}, {:.4}],\n", p3b_min_yield, p3b_max_yield));
    out.push_str("    \"projections\": [\n");
    for (idx, s) in p3b_stats.iter().enumerate() {
        let comma = if idx + 1 < p3b_stats.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"name\":\"{}\",\"total_pts\":{},\"fb_hits\":{},\"expected_hits\":{:.2},\"z_score\":{:.4},\"mean_energy_ratio\":{:.4},\"s3_yield_rate\":{:.5},\"s3_yield_ratio_vs_weier\":{:.4}}}{}\n",
            s.name, s.total_pts, s.fb_hits, s.expected_hits, s.z_score,
            s.mean_energy_ratio, s.s3_yield_rate, s.s3_yield_ratio_vs_weier,
            comma
        ));
    }
    out.push_str("    ]\n");
    out.push_str("  },\n");

    // Panel 3C
    out.push_str("  \"panel3c_summary\": {\n");
    out.push_str(&format!("    \"curves\": {},\n", p3c_rows.len()));
    out.push_str(&format!("    \"rho_w_verified\": {},\n", total_rho_w_ok));
    out.push_str(&format!("    \"rho_t_verified\": {},\n", total_rho_t_ok));
    out.push_str(&format!("    \"ic_w_verified\": {},\n", total_ic_w_ok));
    out.push_str(&format!("    \"ic_t_verified\": {},\n", total_ic_t_ok));
    out.push_str(&format!("    \"total_verified_solves\": {},\n", total_rho_w_ok + total_rho_t_ok + total_ic_w_ok + total_ic_t_ok));
    out.push_str(&format!("    \"mean_rho_theta_over_weier_gops\": {:.4},\n", mean_rho_gops_ratio));
    out.push_str(&format!("    \"mean_ic_theta_over_weier_gops\": {:.4},\n", mean_ic_gops_ratio));
    out.push_str(&format!("    \"b18_ic_weier_over_rho_ops30\": {:.3},\n", b18_ic_w_over_rho_w_ops30));
    out.push_str(&format!("    \"b18_ic_theta_over_rho_ops30\": {:.3},\n", b18_ic_t_over_rho_w_ops30));
    out.push_str("    \"ols_group_ops\": {\n");
    out.push_str(&format!("      \"weier_neg_rho_w16\": {},\n", fmt_ols(&ols_rho_w_gops)));
    out.push_str(&format!("      \"theta_neg_rho_w16\": {},\n", fmt_ols(&ols_rho_t_gops)));
    out.push_str(&format!("      \"weier_m2_ic\": {},\n", fmt_ols(&ols_ic_w_gops)));
    out.push_str(&format!("      \"theta_m2_ic\": {}\n", fmt_ols(&ols_ic_t_gops)));
    out.push_str("    },\n");
    out.push_str("    \"ols_fmul\": {\n");
    out.push_str(&format!("      \"weier_neg_rho_w16\": {},\n", fmt_ols(&ols_rho_w_fmul)));
    out.push_str(&format!("      \"theta_neg_rho_w16\": {},\n", fmt_ols(&ols_rho_t_fmul)));
    out.push_str(&format!("      \"weier_m2_ic\": {},\n", fmt_ols(&ols_ic_w_fmul)));
    out.push_str(&format!("      \"theta_m2_ic\": {}\n", fmt_ols(&ols_ic_t_fmul)));
    out.push_str("    },\n");
    out.push_str("    \"ols_ops30\": {\n");
    out.push_str(&format!("      \"weier_neg_rho_w16\": {},\n", fmt_ols(&ols_rho_w_ops30)));
    out.push_str(&format!("      \"theta_neg_rho_w16\": {},\n", fmt_ols(&ols_rho_t_ops30)));
    out.push_str(&format!("      \"weier_m2_ic\": {},\n", fmt_ols(&ols_ic_w_ops30)));
    out.push_str(&format!("      \"theta_m2_ic\": {}\n", fmt_ols(&ols_ic_t_ops30)));
    out.push_str("    }\n");
    out.push_str("  },\n");

    out.push_str("  \"panel3c_rows\": [\n");
    for (idx, x) in p3c_rows.iter().enumerate() {
        let comma = if idx + 1 < p3c_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"id\":{},\"bits\":{},\"p\":{},\"r\":{},\"rho_w_gops\":{:.1},\"rho_t_gops\":{:.1},\"rho_w_fmul\":{:.1},\"rho_t_fmul\":{:.1},\"rho_w_ops30\":{:.1},\"rho_t_ops30\":{:.1},\"rho_w_ns\":{:.0},\"rho_t_ns\":{:.0},\"ic_w_gops\":{},\"ic_t_gops\":{},\"ic_w_fmul\":{},\"ic_t_fmul\":{},\"ic_w_ops30\":{},\"ic_t_ops30\":{},\"ic_w_ns\":{},\"ic_t_ns\":{},\"ic_w_core_cols\":{},\"ic_t_core_cols\":{}}}{}\n",
            x.id, x.bits, x.p, x.r,
            x.rho_w_mean_gops, x.rho_t_mean_gops,
            x.rho_w_mean_fmul, x.rho_t_mean_fmul,
            x.rho_w_mean_ops30, x.rho_t_mean_ops30,
            x.rho_w_mean_ns, x.rho_t_mean_ns,
            x.ic_w_gops, x.ic_t_gops,
            x.ic_w_fmul, x.ic_t_fmul,
            x.ic_w_ops30, x.ic_t_ops30,
            x.ic_w_ns, x.ic_t_ns,
            x.ic_w_core_cols, x.ic_t_core_cols,
            comma
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, out).expect("failed to write results.json");

    eprintln!(
        "Wave 75D complete in {:.3}s | P1: riemann={}/{}, lvl2={}/{}, iso={}/{}, ladder={}/{} ({:.2}x fmul vs proj, {:.2}x ops30 vs aff) | P2: phi2={}/{}, ord={}/18, leak={}/{} vs 0 | P3A: S3={}/{} | P3B: max|Z|={:.2}, E=[{:.3},{:.3}] | P3C: {}/{} solves, rho_w={:.3}, rho_t={:.3}, ic_w={:.3}, ic_t={:.3}",
        wall_s,
        p1_riemann_ok, p1_riemann_tot,
        p1_l2_diff_ok, p1_l2_diff_tot,
        p1_iso_ok, p1_iso_tot,
        p1_ladder_ok, p1_ladder_tot,
        p1_mean_fmul_speedup, p1_mean_ops30_speedup,
        p2_phi2_curve_ok, p2_phi2_curve_tot,
        p2_order_match,
        p2_full_leak_ok, p2_full_leak_tot,
        p3a_weier_s3_ok, p3a_triples_tot,
        p3b_max_abs_z, p3b_min_energy, p3b_max_energy,
        total_rho_w_ok + total_rho_t_ok + total_ic_w_ok + total_ic_t_ok,
        ecdlp_curves.len() * (2 * rho_targets_per_curve + 2),
        ols_rho_w_fmul.slope, ols_rho_t_fmul.slope,
        ols_ic_w_fmul.slope, ols_ic_t_fmul.slope
    );
}
