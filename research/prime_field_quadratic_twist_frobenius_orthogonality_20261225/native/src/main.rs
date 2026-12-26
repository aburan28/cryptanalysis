#![forbid(unsafe_code)]

use prime_quadratic_twist_frobenius::{
    active_invalid_curve_attack, active_smooth_twist_x_only_attack, audit_panel2a_curve,
    audit_panel2b_s3_curve, generate_smooth_twist_curve, generate_twist_prime_curve, ols_fit,
    pollard_rho_fp, pollard_rho_fp2_trace_zero, two_prop_z, welch_z, CertifiedCurve, OlsFit,
    SplitMix64,
};
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Minimal zero-dependency SEEDS.json parser (flat nested objects of u64 / arrays)
// ---------------------------------------------------------------------------

#[derive(Debug)]
struct SeedsConfig {
    p1_rungs: Vec<u32>,
    p1_curves_per_rung: Vec<usize>,
    p1_smooth_bounds: Vec<u64>,
    p1_trials_per_curve: usize,
    c1a_curve_seed: u64,
    c1a_trial_seed: u64,
    c1a_rho_seed: u64,
    c1b_curve_seed: u64,
    c1b_trial_seed: u64,
    c1b_rho_seed: u64,
    c1b_invalid_prime_bound: u64,
    p2_rungs: Vec<u32>,
    p2_curves_per_rung: Vec<usize>,
    p2_smooth_bounds: Vec<u64>,
    p2_smooth_seed: u64,
    p2_prime_seed: u64,
    p2_points_per_curve: u64,
    p2_pairs_per_curve: u64,
    p2_iso_seed: u64,
    p2_s3_random_pairs: u64,
    p2_s3_rel_pairs: u64,
    p2_s3_fb_divisor: u64,
    p2_s3_seed: u64,
    p3_targets_per_curve: usize,
    p3_target_seed: u64,
    p3_rho_fp_seed: u64,
    p3_rho_fp2_seed: u64,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for {key}"))
}

fn extract_u64_array(text: &str, section: &str, key: &str) -> Vec<u64> {
    let sec_needle = format!("\"{section}\"");
    let sec_pos = text
        .find(&sec_needle)
        .unwrap_or_else(|| panic!("missing section {section}"));
    let sec_rest = &text[sec_pos..];
    let needle = format!("\"{key}\"");
    let pos = sec_rest
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in {section}"));
    let rest = &sec_rest[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb + 1..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + 1 + rb];
    inner
        .split(',')
        .map(|s| s.trim().parse::<u64>().expect("invalid array element"))
        .collect()
}

fn load_seeds(path: &Path) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedsConfig {
        p1_rungs: extract_u64_array(&text, "panel1_active_controls", "bit_rungs")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        p1_curves_per_rung: extract_u64_array(&text, "panel1_active_controls", "curves_per_rung")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p1_smooth_bounds: extract_u64_array(
            &text,
            "panel1_active_controls",
            "smooth_bounds_per_rung",
        ),
        p1_trials_per_curve: extract_u64(&text, "trials_per_curve") as usize,
        c1a_curve_seed: extract_u64(&text, "control_1a_curve_seed"),
        c1a_trial_seed: extract_u64(&text, "control_1a_trial_seed"),
        c1a_rho_seed: extract_u64(&text, "control_1a_rho_seed"),
        c1b_curve_seed: extract_u64(&text, "control_1b_curve_seed"),
        c1b_trial_seed: extract_u64(&text, "control_1b_trial_seed"),
        c1b_rho_seed: extract_u64(&text, "control_1b_rho_seed"),
        c1b_invalid_prime_bound: extract_u64(&text, "control_1b_invalid_prime_bound"),
        p2_rungs: extract_u64_array(&text, "panel2_isomorphism_and_s3", "bit_rungs")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        p2_curves_per_rung: extract_u64_array(
            &text,
            "panel2_isomorphism_and_s3",
            "curves_per_rung_per_cohort",
        )
        .into_iter()
        .map(|v| v as usize)
        .collect(),
        p2_smooth_bounds: extract_u64_array(
            &text,
            "panel2_isomorphism_and_s3",
            "smooth_bounds_per_rung",
        ),
        p2_smooth_seed: extract_u64(&text, "smooth_cohort_curve_seed"),
        p2_prime_seed: extract_u64(&text, "twist_prime_cohort_curve_seed"),
        p2_points_per_curve: extract_u64(&text, "points_per_curve"),
        p2_pairs_per_curve: extract_u64(&text, "pairs_per_curve"),
        p2_iso_seed: extract_u64(&text, "iso_point_seed"),
        p2_s3_random_pairs: extract_u64(&text, "s3_random_pairs_per_curve"),
        p2_s3_rel_pairs: extract_u64(&text, "s3_relation_pairs_per_curve"),
        p2_s3_fb_divisor: extract_u64(&text, "s3_fb_divisor"),
        p2_s3_seed: extract_u64(&text, "s3_seed"),
        p3_targets_per_curve: extract_u64(&text, "targets_per_curve") as usize,
        p3_target_seed: extract_u64(&text, "target_seed"),
        p3_rho_fp_seed: extract_u64(&text, "rho_fp_seed"),
        p3_rho_fp2_seed: extract_u64(&text, "rho_fp2_seed"),
    }
}

type RungStats = (Vec<f64>, Vec<f64>, Vec<f64>);

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"r2\": {:.6}}}",
        f.slope, f.intercept, f.ci95_low, f.ci95_high, f.r2
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = Some(args[i + 1].clone());
                i += 2;
            }
            "--out" => {
                out_path = Some(args[i + 1].clone());
                i += 2;
            }
            other => panic!("unknown argument: {other}"),
        }
    }
    let seeds_path = seeds_path.expect("--seeds required");
    let out_path = out_path.expect("--out required");
    let cfg = load_seeds(Path::new(&seeds_path));
    let wall_start = Instant::now();

    // =========================================================================
    // PANEL 1: Active Positive Controls (Control 1A & Control 1B, 16..28b)
    // =========================================================================
    let mut c1a_rng = SplitMix64::new(cfg.c1a_curve_seed);
    let mut c1a_trial_rng = SplitMix64::new(cfg.c1a_trial_seed);
    let mut c1a_rows_json: Vec<String> = Vec::new();
    let mut c1a_total_trials = 0u64;
    let mut c1a_verified = 0u64;
    let mut c1a_rho_verified = 0u64;
    let mut c1a_by_rung: HashMap<u32, RungStats> = HashMap::new();
    let mut c1a_logn = Vec::new();
    let mut c1a_log_att = Vec::new();
    let mut c1a_log_rho = Vec::new();

    let mut curve_idx_1a = 0usize;
    for ((&bits, &cnt), &sbound) in cfg
        .p1_rungs
        .iter()
        .zip(cfg.p1_curves_per_rung.iter())
        .zip(cfg.p1_smooth_bounds.iter())
    {
        for _ in 0..cnt {
            let cc = generate_smooth_twist_curve(bits, sbound, &mut c1a_rng);
            let mut sum_q = 0u64;
            let mut sum_att = 0u64;
            let mut sum_rho = 0u64;
            let mut curve_ver = 0u64;
            let mut curve_rho_ver = 0u64;
            for t in 0..cfg.p1_trials_per_curve {
                let k = 2 + c1a_trial_rng.gen_range(cc.n_order - 3);
                let q_pub = cc.curve.scalar_mul(cc.g, k);
                let att = active_smooth_twist_x_only_attack(&cc, k, q_pub);
                let rho = pollard_rho_fp(
                    &cc.curve,
                    cc.n_order,
                    cc.g,
                    q_pub,
                    cfg.c1a_rho_seed + (curve_idx_1a as u64) * 100 + (t as u64),
                );
                assert!(att.verified && att.recovered_k == k);
                assert!(rho.verified && rho.recovered_k == k);
                c1a_total_trials += 1;
                c1a_verified += 1;
                c1a_rho_verified += 1;
                curve_ver += 1;
                curve_rho_ver += 1;
                sum_q += att.oracle_queries;
                sum_att += att.attacker_ops;
                sum_rho += rho.group_ops;
            }
            let mean_q = sum_q as f64 / cfg.p1_trials_per_curve as f64;
            let mean_att = sum_att as f64 / cfg.p1_trials_per_curve as f64;
            let mean_rho = sum_rho as f64 / cfg.p1_trials_per_curve as f64;
            let speedup = mean_rho / mean_att;
            c1a_logn.push((cc.n_order as f64).log2());
            c1a_log_att.push(mean_att.log2());
            c1a_log_rho.push(mean_rho.log2());
            let entry = c1a_by_rung.entry(bits).or_default();
            entry.0.push(mean_q);
            entry.1.push(mean_att);
            entry.2.push(mean_rho);

            c1a_rows_json.push(format!(
                "{{\"bits\": {}, \"p\": {}, \"d\": {}, \"n_order\": {}, \"m_twist\": {}, \"twist_lpf\": {}, \"verified\": {}, \"rho_verified\": {}, \"mean_queries\": {:.3}, \"mean_attacker_ops\": {:.3}, \"mean_rho_ops\": {:.3}, \"speedup_rho_over_active\": {:.3}}}",
                bits, cc.curve.p, cc.d, cc.n_order, cc.m_twist_order, cc.twist_lpf,
                curve_ver, curve_rho_ver, mean_q, mean_att, mean_rho, speedup
            ));
            curve_idx_1a += 1;
        }
    }

    let mut c1b_rng = SplitMix64::new(cfg.c1b_curve_seed);
    let mut c1b_trial_rng = SplitMix64::new(cfg.c1b_trial_seed);
    let mut c1b_rows_json: Vec<String> = Vec::new();
    let mut c1b_total_trials = 0u64;
    let mut c1b_verified = 0u64;
    let mut c1b_rho_verified = 0u64;
    let mut c1b_by_rung: HashMap<u32, RungStats> = HashMap::new();
    let mut c1b_logn = Vec::new();
    let mut c1b_log_att = Vec::new();
    let mut c1b_log_rho = Vec::new();

    let mut curve_idx_1b = 0usize;
    for (&bits, &cnt) in cfg.p1_rungs.iter().zip(cfg.p1_curves_per_rung.iter()) {
        for _ in 0..cnt {
            let cc = generate_twist_prime_curve(bits, &mut c1b_rng);
            let mut sum_q = 0u64;
            let mut sum_att = 0u64;
            let mut sum_rho = 0u64;
            let mut curve_ver = 0u64;
            let mut curve_rho_ver = 0u64;
            for t in 0..cfg.p1_trials_per_curve {
                let k = 2 + c1b_trial_rng.gen_range(cc.n_order - 3);
                let q_pub = cc.curve.scalar_mul(cc.g, k);
                let att = active_invalid_curve_attack(
                    &cc,
                    k,
                    q_pub,
                    cfg.c1b_invalid_prime_bound,
                    cfg.c1b_trial_seed + 10_000 + (curve_idx_1b as u64) * 100 + (t as u64),
                );
                let rho = pollard_rho_fp(
                    &cc.curve,
                    cc.n_order,
                    cc.g,
                    q_pub,
                    cfg.c1b_rho_seed + (curve_idx_1b as u64) * 100 + (t as u64),
                );
                assert!(att.verified && att.recovered_k == k);
                assert!(rho.verified && rho.recovered_k == k);
                c1b_total_trials += 1;
                c1b_verified += 1;
                c1b_rho_verified += 1;
                curve_ver += 1;
                curve_rho_ver += 1;
                sum_q += att.oracle_queries;
                sum_att += att.attacker_ops;
                sum_rho += rho.group_ops;
            }
            let mean_q = sum_q as f64 / cfg.p1_trials_per_curve as f64;
            let mean_att = sum_att as f64 / cfg.p1_trials_per_curve as f64;
            let mean_rho = sum_rho as f64 / cfg.p1_trials_per_curve as f64;
            let speedup = mean_rho / mean_att;
            c1b_logn.push((cc.n_order as f64).log2());
            c1b_log_att.push(mean_att.log2());
            c1b_log_rho.push(mean_rho.log2());
            let entry = c1b_by_rung.entry(bits).or_default();
            entry.0.push(mean_q);
            entry.1.push(mean_att);
            entry.2.push(mean_rho);

            c1b_rows_json.push(format!(
                "{{\"bits\": {}, \"p\": {}, \"d\": {}, \"n_order\": {}, \"m_twist\": {}, \"twist_prime\": true, \"verified\": {}, \"rho_verified\": {}, \"mean_queries\": {:.3}, \"mean_attacker_ops\": {:.3}, \"mean_rho_ops\": {:.3}, \"speedup_rho_over_active\": {:.3}}}",
                bits, cc.curve.p, cc.d, cc.n_order, cc.m_twist_order,
                curve_ver, curve_rho_ver, mean_q, mean_att, mean_rho, speedup
            ));
            curve_idx_1b += 1;
        }
    }

    let c1a_att_ols = ols_fit(&c1a_logn, &c1a_log_att);
    let c1a_rho_ols = ols_fit(&c1a_logn, &c1a_log_rho);
    let c1b_att_ols = ols_fit(&c1b_logn, &c1b_log_att);
    let c1b_rho_ols = ols_fit(&c1b_logn, &c1b_log_rho);

    let mean_vec = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    let c1a_speedup_24 = {
        let e = &c1a_by_rung[&24];
        mean_vec(&e.2) / mean_vec(&e.1)
    };
    let c1a_speedup_28 = {
        let e = &c1a_by_rung[&28];
        mean_vec(&e.2) / mean_vec(&e.1)
    };
    let c1b_speedup_24 = {
        let e = &c1b_by_rung[&24];
        mean_vec(&e.2) / mean_vec(&e.1)
    };
    let c1b_speedup_28 = {
        let e = &c1b_by_rung[&28];
        mean_vec(&e.2) / mean_vec(&e.1)
    };

    // =========================================================================
    // PANEL 2: Exact F_{p^2}-Isomorphism, Frobenius Orthogonality & S_3 Parity
    // =========================================================================
    let mut smooth_curves: Vec<CertifiedCurve> = Vec::new();
    let mut prime_curves: Vec<CertifiedCurve> = Vec::new();
    let mut p2_s_rng = SplitMix64::new(cfg.p2_smooth_seed);
    let mut p2_p_rng = SplitMix64::new(cfg.p2_prime_seed);

    for ((&bits, &cnt), &sbound) in cfg
        .p2_rungs
        .iter()
        .zip(cfg.p2_curves_per_rung.iter())
        .zip(cfg.p2_smooth_bounds.iter())
    {
        for _ in 0..cnt {
            smooth_curves.push(generate_smooth_twist_curve(bits, sbound, &mut p2_s_rng));
            prime_curves.push(generate_twist_prime_curve(bits, &mut p2_p_rng));
        }
    }

    let mut all_p2_curves: Vec<(&'static str, &CertifiedCurve)> = Vec::new();
    for c in &smooth_curves {
        all_p2_curves.push(("smooth_twist", c));
    }
    for c in &prime_curves {
        all_p2_curves.push(("twist_prime", c));
    }

    let mut p2a_order_sum_ok = 0u64;
    let mut p2a_ext_order_ok = 0u64;
    let mut p2a_gcd_one_ok = 0u64;
    let mut p2a_pts_total = 0u64;
    let mut p2a_psi_on_curve = 0u64;
    let mut p2a_psi_inv = 0u64;
    let mut p2a_pairs_total = 0u64;
    let mut p2a_psi_hom = 0u64;
    let mut p2a_frob_neg = 0u64;
    let mut p2a_trace_zero = 0u64;
    let mut p2a_order_n_ok = 0u64;
    let mut p2a_order_m_nonzero = 0u64;
    let mut p2a_twist_pts_total = 0u64;
    let mut p2a_twist_frob_pos = 0u64;
    let mut p2a_twist_order_m = 0u64;

    let mut p2b_smooth_rand = 0u64;
    let mut p2b_smooth_split = 0u64;
    let mut p2b_smooth_e_roots = 0u64;
    let mut p2b_smooth_tw_roots = 0u64;
    let mut p2b_smooth_galois = 0u64;
    let mut p2b_smooth_leg_sum = 0i64;
    let mut p2b_smooth_leg_cnt = 0u64;
    let mut p2b_smooth_rel_probed = 0u64;
    let mut p2b_smooth_rel_hits = 0u64;

    let mut p2b_prime_rand = 0u64;
    let mut p2b_prime_split = 0u64;
    let mut p2b_prime_e_roots = 0u64;
    let mut p2b_prime_tw_roots = 0u64;
    let mut p2b_prime_galois = 0u64;
    let mut p2b_prime_leg_sum = 0i64;
    let mut p2b_prime_leg_cnt = 0u64;
    let mut p2b_prime_rel_probed = 0u64;
    let mut p2b_prime_rel_hits = 0u64;

    for (idx, &(cohort, cc)) in all_p2_curves.iter().enumerate() {
        let s2a = audit_panel2a_curve(
            cc,
            cohort,
            cfg.p2_points_per_curve,
            cfg.p2_pairs_per_curve,
            cfg.p2_iso_seed + idx as u64,
        );
        if s2a.order_sum_ok {
            p2a_order_sum_ok += 1;
        }
        if s2a.ext_order_ok {
            p2a_ext_order_ok += 1;
        }
        if s2a.gcd_one_ok {
            p2a_gcd_one_ok += 1;
        }
        p2a_pts_total += s2a.points_checked;
        p2a_psi_on_curve += s2a.psi_on_curve_ok;
        p2a_psi_inv += s2a.psi_inv_ok;
        p2a_pairs_total += s2a.psi_hom_pairs;
        p2a_psi_hom += s2a.psi_hom_ok;
        p2a_frob_neg += s2a.frob_neg_ok;
        p2a_trace_zero += s2a.trace_zero_ok;
        p2a_order_n_ok += s2a.order_n_annihilates_ok;
        p2a_order_m_nonzero += s2a.order_m_nonvanishing_ok;
        p2a_twist_pts_total += s2a.twist_points_checked;
        p2a_twist_frob_pos += s2a.twist_frob_pos_ok;
        p2a_twist_order_m += s2a.twist_order_m_ok;

        let s2b = audit_panel2b_s3_curve(
            cc,
            cohort,
            cfg.p2_s3_random_pairs,
            cfg.p2_s3_rel_pairs,
            cfg.p2_s3_fb_divisor,
            cfg.p2_s3_seed + idx as u64,
        );
        if cohort == "smooth_twist" {
            p2b_smooth_rand += s2b.random_pairs;
            p2b_smooth_split += s2b.split_pairs;
            p2b_smooth_e_roots += s2b.e_root_pairs;
            p2b_smooth_tw_roots += s2b.twist_root_pairs;
            p2b_smooth_galois += s2b.galois_parity_exact;
            p2b_smooth_leg_sum += s2b.root_legendre_sum;
            p2b_smooth_leg_cnt += s2b.root_legendre_count;
            p2b_smooth_rel_probed += s2b.rel_pairs_probed;
            p2b_smooth_rel_hits += s2b.rel_hits;
        } else {
            p2b_prime_rand += s2b.random_pairs;
            p2b_prime_split += s2b.split_pairs;
            p2b_prime_e_roots += s2b.e_root_pairs;
            p2b_prime_tw_roots += s2b.twist_root_pairs;
            p2b_prime_galois += s2b.galois_parity_exact;
            p2b_prime_leg_sum += s2b.root_legendre_sum;
            p2b_prime_leg_cnt += s2b.root_legendre_count;
            p2b_prime_rel_probed += s2b.rel_pairs_probed;
            p2b_prime_rel_hits += s2b.rel_hits;
        }
    }

    let s3_smooth_e_frac = p2b_smooth_e_roots as f64 / p2b_smooth_split as f64;
    let s3_prime_e_frac = p2b_prime_e_roots as f64 / p2b_prime_split as f64;
    let s3_e_split_z = two_prop_z(
        p2b_smooth_e_roots,
        p2b_smooth_split,
        p2b_prime_e_roots,
        p2b_prime_split,
    );
    let s3_smooth_rel_rate = p2b_smooth_rel_hits as f64 / p2b_smooth_rel_probed as f64;
    let s3_prime_rel_rate = p2b_prime_rel_hits as f64 / p2b_prime_rel_probed as f64;
    let s3_rel_ratio = s3_smooth_rel_rate / s3_prime_rel_rate;
    let s3_rel_z = two_prop_z(
        p2b_smooth_rel_hits,
        p2b_smooth_rel_probed,
        p2b_prime_rel_hits,
        p2b_prime_rel_probed,
    );
    let s3_smooth_leg_mean = p2b_smooth_leg_sum as f64 / p2b_smooth_leg_cnt as f64;
    let s3_prime_leg_mean = p2b_prime_leg_sum as f64 / p2b_prime_leg_cnt as f64;
    // Since each root Legendre symbol is in {-1, +1} with var ~ 1:
    let s3_leg_z = (s3_smooth_leg_mean - s3_prime_leg_mean)
        / (1.0 / (p2b_smooth_leg_cnt as f64) + 1.0 / (p2b_prime_leg_cnt as f64)).sqrt();
    let s3_max_abs_z = s3_e_split_z.abs().max(s3_rel_z.abs()).max(s3_leg_z.abs());

    // =========================================================================
    // PANEL 3: Cold Passive ECDLP Shootout (Smooth-Twist vs Twist-Prime vs T_2)
    // =========================================================================
    let mut p3_target_rng = SplitMix64::new(cfg.p3_target_seed);
    let mut p3_rows_json: Vec<String> = Vec::new();

    let mut smooth_s_vals = Vec::new();
    let mut prime_s_vals = Vec::new();
    let mut t2_s_vals = Vec::new();
    let mut fp_all_s_vals = Vec::new();

    let mut smooth_logn = Vec::new();
    let mut smooth_logops = Vec::new();
    let mut prime_logn = Vec::new();
    let mut prime_logops = Vec::new();
    let mut t2_logn = Vec::new();
    let mut t2_logops = Vec::new();

    let mut fp_total_solves = 0u64;
    let mut fp_verified_solves = 0u64;
    let mut t2_total_solves = 0u64;
    let mut t2_verified_solves = 0u64;

    let mut fp_total_ops = 0u64;
    let mut fp_total_muls = 0u64;
    let mut fp_total_wall_ns = 0u64;
    let mut t2_total_ops = 0u64;
    let mut t2_total_muls = 0u64;
    let mut t2_total_wall_ns = 0u64;

    for (idx, &(cohort, cc)) in all_p2_curves.iter().enumerate() {
        let mut c_fp_ops = 0u64;
        let mut c_fp_muls = 0u64;
        let mut c_fp_ns = 0u64;
        let mut c_t2_ops = 0u64;
        let mut c_t2_muls = 0u64;
        let mut c_t2_ns = 0u64;
        for t in 0..cfg.p3_targets_per_curve {
            let k = 2 + p3_target_rng.gen_range(cc.n_order - 3);
            let q = cc.curve.scalar_mul(cc.g, k);
            let r_fp = pollard_rho_fp(
                &cc.curve,
                cc.n_order,
                cc.g,
                q,
                cfg.p3_rho_fp_seed + (idx as u64) * 100 + (t as u64),
            );
            let r_t2 = pollard_rho_fp2_trace_zero(
                &cc.curve,
                cc.d,
                cc.n_order,
                cc.g,
                q,
                cfg.p3_rho_fp2_seed + (idx as u64) * 100 + (t as u64),
            );
            assert!(r_fp.verified && r_fp.recovered_k == k);
            assert!(r_t2.verified && r_t2.recovered_k == k);

            fp_total_solves += 1;
            fp_verified_solves += 1;
            t2_total_solves += 1;
            t2_verified_solves += 1;

            c_fp_ops += r_fp.group_ops;
            c_fp_muls += r_fp.fp_muls;
            c_fp_ns += r_fp.wall_ns;
            c_t2_ops += r_t2.group_ops;
            c_t2_muls += r_t2.fp_muls;
            c_t2_ns += r_t2.wall_ns;

            fp_total_ops += r_fp.group_ops;
            fp_total_muls += r_fp.fp_muls;
            fp_total_wall_ns += r_fp.wall_ns;
            t2_total_ops += r_t2.group_ops;
            t2_total_muls += r_t2.fp_muls;
            t2_total_wall_ns += r_t2.wall_ns;

            fp_all_s_vals.push(r_fp.s_norm);
            t2_s_vals.push(r_t2.s_norm);
            if cohort == "smooth_twist" {
                smooth_s_vals.push(r_fp.s_norm);
            } else {
                prime_s_vals.push(r_fp.s_norm);
            }
        }
        let mean_fp_ops = c_fp_ops as f64 / cfg.p3_targets_per_curve as f64;
        let mean_t2_ops = c_t2_ops as f64 / cfg.p3_targets_per_curve as f64;
        let ln = (cc.n_order as f64).log2();
        if cohort == "smooth_twist" {
            smooth_logn.push(ln);
            smooth_logops.push(mean_fp_ops.log2());
        } else {
            prime_logn.push(ln);
            prime_logops.push(mean_fp_ops.log2());
        }
        t2_logn.push(ln);
        t2_logops.push(mean_t2_ops.log2());

        let muls_per_op_fp = c_fp_muls as f64 / c_fp_ops as f64;
        let muls_per_op_t2 = c_t2_muls as f64 / c_t2_ops as f64;
        let ns_per_op_fp = c_fp_ns as f64 / c_fp_ops as f64;
        let ns_per_op_t2 = c_t2_ns as f64 / c_t2_ops as f64;
        p3_rows_json.push(format!(
            "{{\"bits\": {}, \"cohort\": \"{}\", \"p\": {}, \"n_order\": {}, \"m_twist\": {}, \"twist_lpf\": {}, \"mean_fp_ops\": {:.3}, \"mean_t2_ops\": {:.3}, \"fp_muls_per_op\": {:.3}, \"t2_muls_per_op\": {:.3}, \"fp_ns_per_op\": {:.2}, \"t2_ns_per_op\": {:.2}}}",
            cc.bits, cohort, cc.curve.p, cc.n_order, cc.m_twist_order, cc.twist_lpf,
            mean_fp_ops, mean_t2_ops, muls_per_op_fp, muls_per_op_t2, ns_per_op_fp, ns_per_op_t2
        ));
    }

    let smooth_s_mean = mean_vec(&smooth_s_vals);
    let prime_s_mean = mean_vec(&prime_s_vals);
    let t2_s_mean = mean_vec(&t2_s_vals);
    let fp_all_s_mean = mean_vec(&fp_all_s_vals);
    let ratio_smooth_over_prime = smooth_s_mean / prime_s_mean;
    let z_smooth_vs_prime = welch_z(&smooth_s_vals, &prime_s_vals);
    let ratio_t2_ops_over_fp = t2_s_mean / fp_all_s_mean;
    let z_t2_vs_fp_ops = welch_z(&t2_s_vals, &fp_all_s_vals);

    let fp_muls_per_op = fp_total_muls as f64 / fp_total_ops as f64;
    let t2_muls_per_op = t2_total_muls as f64 / t2_total_ops as f64;
    let t2_fmul_overhead = t2_muls_per_op / fp_muls_per_op;
    let fp_ns_per_op = fp_total_wall_ns as f64 / fp_total_ops as f64;
    let t2_ns_per_op = t2_total_wall_ns as f64 / t2_total_ops as f64;
    let t2_wall_overhead = t2_ns_per_op / fp_ns_per_op;

    let smooth_ols = ols_fit(&smooth_logn, &smooth_logops);
    let prime_ols = ols_fit(&prime_logn, &prime_logops);
    let t2_ols = ols_fit(&t2_logn, &t2_logops);

    let wall_s = wall_start.elapsed().as_secs_f64();

    // Format Panel 1 rung summaries
    let mut c1a_rung_json = Vec::new();
    let mut c1b_rung_json = Vec::new();
    for &b in &cfg.p1_rungs {
        let e1 = &c1a_by_rung[&b];
        c1a_rung_json.push(format!(
            "{{\"bits\": {}, \"mean_queries\": {:.3}, \"mean_attacker_ops\": {:.3}, \"mean_rho_ops\": {:.3}, \"speedup\": {:.3}}}",
            b, mean_vec(&e1.0), mean_vec(&e1.1), mean_vec(&e1.2), mean_vec(&e1.2) / mean_vec(&e1.1)
        ));
        let e2 = &c1b_by_rung[&b];
        c1b_rung_json.push(format!(
            "{{\"bits\": {}, \"mean_queries\": {:.3}, \"mean_attacker_ops\": {:.3}, \"mean_rho_ops\": {:.3}, \"speedup\": {:.3}}}",
            b, mean_vec(&e2.0), mean_vec(&e2.1), mean_vec(&e2.2), mean_vec(&e2.2) / mean_vec(&e2.1)
        ));
    }

    let json = format!(
        "{{\n  \"study_id\": \"PRIME-QUADRATIC-TWIST-FROBENIUS-ORTHOGONALITY-20261225\",\n  \"experiment_id\": \"EXP-PQTF-001\",\n  \"wall_s\": {:.6},\n  \"panel1_summary\": {{\n    \"c1a_curves\": {},\n    \"c1a_total_trials\": {},\n    \"c1a_verified\": {},\n    \"c1a_rho_verified\": {},\n    \"c1a_attacker_ols\": {},\n    \"c1a_rho_ols\": {},\n    \"c1a_speedup_24b\": {:.3},\n    \"c1a_speedup_28b\": {:.3},\n    \"c1a_rungs\": [{}],\n    \"c1b_curves\": {},\n    \"c1b_total_trials\": {},\n    \"c1b_verified\": {},\n    \"c1b_rho_verified\": {},\n    \"c1b_attacker_ols\": {},\n    \"c1b_rho_ols\": {},\n    \"c1b_speedup_24b\": {:.3},\n    \"c1b_speedup_28b\": {:.3},\n    \"c1b_rungs\": [{}]\n  }},\n  \"panel2_summary\": {{\n    \"total_curves\": {},\n    \"smooth_twist_curves\": {},\n    \"twist_prime_curves\": {},\n    \"order_sum_ok\": {},\n    \"ext_order_ok\": {},\n    \"gcd_one_ok\": {},\n    \"points_checked\": {},\n    \"psi_on_curve_ok\": {},\n    \"psi_inv_ok\": {},\n    \"pairs_checked\": {},\n    \"psi_hom_ok\": {},\n    \"frob_neg_ok\": {},\n    \"trace_zero_ok\": {},\n    \"order_n_annihilates_ok\": {},\n    \"order_m_nonvanishing_ok\": {},\n    \"twist_points_checked\": {},\n    \"twist_frob_pos_ok\": {},\n    \"twist_order_m_ok\": {},\n    \"s3_smooth_random_pairs\": {},\n    \"s3_prime_random_pairs\": {},\n    \"s3_galois_parity_exact\": {},\n    \"s3_galois_parity_total\": {},\n    \"s3_smooth_e_root_frac\": {:.6},\n    \"s3_prime_e_root_frac\": {:.6},\n    \"s3_smooth_twist_root_pairs\": {},\n    \"s3_prime_twist_root_pairs\": {},\n    \"s3_e_split_z\": {:.6},\n    \"s3_smooth_leg_mean\": {:.6},\n    \"s3_prime_leg_mean\": {:.6},\n    \"s3_leg_z\": {:.6},\n    \"s3_smooth_rel_rate\": {:.6},\n    \"s3_prime_rel_rate\": {:.6},\n    \"s3_rel_ratio\": {:.6},\n    \"s3_rel_z\": {:.6},\n    \"s3_max_abs_z\": {:.6}\n  }},\n  \"panel3_summary\": {{\n    \"total_curves\": {},\n    \"fp_total_solves\": {},\n    \"fp_verified_solves\": {},\n    \"t2_total_solves\": {},\n    \"t2_verified_solves\": {},\n    \"smooth_s_mean\": {:.6},\n    \"prime_s_mean\": {:.6},\n    \"fp_all_s_mean\": {:.6},\n    \"t2_s_mean\": {:.6},\n    \"ratio_smooth_over_prime\": {:.6},\n    \"z_smooth_vs_prime\": {:.6},\n    \"ratio_t2_ops_over_fp\": {:.6},\n    \"z_t2_vs_fp_ops\": {:.6},\n    \"smooth_ols\": {},\n    \"prime_ols\": {},\n    \"t2_ols\": {},\n    \"fp_muls_per_op\": {:.6},\n    \"t2_muls_per_op\": {:.6},\n    \"t2_fmul_overhead\": {:.6},\n    \"fp_ns_per_op\": {:.3},\n    \"t2_ns_per_op\": {:.3},\n    \"t2_wall_overhead\": {:.6}\n  }},\n  \"panel1_c1a_rows\": [\n    {}\n  ],\n  \"panel1_c1b_rows\": [\n    {}\n  ],\n  \"panel3_rows\": [\n    {}\n  ]\n}}\n",
        wall_s,
        curve_idx_1a,
        c1a_total_trials,
        c1a_verified,
        c1a_rho_verified,
        fmt_ols(&c1a_att_ols),
        fmt_ols(&c1a_rho_ols),
        c1a_speedup_24,
        c1a_speedup_28,
        c1a_rung_json.join(", "),
        curve_idx_1b,
        c1b_total_trials,
        c1b_verified,
        c1b_rho_verified,
        fmt_ols(&c1b_att_ols),
        fmt_ols(&c1b_rho_ols),
        c1b_speedup_24,
        c1b_speedup_28,
        c1b_rung_json.join(", "),
        all_p2_curves.len(),
        smooth_curves.len(),
        prime_curves.len(),
        p2a_order_sum_ok,
        p2a_ext_order_ok,
        p2a_gcd_one_ok,
        p2a_pts_total,
        p2a_psi_on_curve,
        p2a_psi_inv,
        p2a_pairs_total,
        p2a_psi_hom,
        p2a_frob_neg,
        p2a_trace_zero,
        p2a_order_n_ok,
        p2a_order_m_nonzero,
        p2a_twist_pts_total,
        p2a_twist_frob_pos,
        p2a_twist_order_m,
        p2b_smooth_rand,
        p2b_prime_rand,
        p2b_smooth_galois + p2b_prime_galois,
        p2b_smooth_rand + p2b_prime_rand,
        s3_smooth_e_frac,
        s3_prime_e_frac,
        p2b_smooth_tw_roots,
        p2b_prime_tw_roots,
        s3_e_split_z,
        s3_smooth_leg_mean,
        s3_prime_leg_mean,
        s3_leg_z,
        s3_smooth_rel_rate,
        s3_prime_rel_rate,
        s3_rel_ratio,
        s3_rel_z,
        s3_max_abs_z,
        all_p2_curves.len(),
        fp_total_solves,
        fp_verified_solves,
        t2_total_solves,
        t2_verified_solves,
        smooth_s_mean,
        prime_s_mean,
        fp_all_s_mean,
        t2_s_mean,
        ratio_smooth_over_prime,
        z_smooth_vs_prime,
        ratio_t2_ops_over_fp,
        z_t2_vs_fp_ops,
        fmt_ols(&smooth_ols),
        fmt_ols(&prime_ols),
        fmt_ols(&t2_ols),
        fp_muls_per_op,
        t2_muls_per_op,
        t2_fmul_overhead,
        fp_ns_per_op,
        t2_ns_per_op,
        t2_wall_overhead,
        c1a_rows_json.join(",\n    "),
        c1b_rows_json.join(",\n    "),
        p3_rows_json.join(",\n    "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, &json).expect("failed to write results JSON");
    println!(
        "Wave 69C complete in {:.3}s | C1A {}/{} ({:.1}x @28b) | C1B {}/{} ({:.1}x @28b) | P2A {}/{} Frob=-psi | P2B max|Z|={:.3} | P3 {}/{} Fp ({:.3}x, Z={:+.3}) & {}/{} T2 ({:.2}x fmul, {:.2}x wall)",
        wall_s,
        c1a_verified, c1a_total_trials, c1a_speedup_28,
        c1b_verified, c1b_total_trials, c1b_speedup_28,
        p2a_frob_neg, p2a_pts_total,
        s3_max_abs_z,
        fp_verified_solves, fp_total_solves, ratio_smooth_over_prime, z_smooth_vs_prime,
        t2_verified_solves, t2_total_solves, t2_fmul_overhead, t2_wall_overhead
    );
}
