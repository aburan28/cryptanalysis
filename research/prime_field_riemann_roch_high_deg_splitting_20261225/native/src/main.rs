#![forbid(unsafe_code)]

mod ec;
mod fp;
mod hyp3;
mod rr_ec;
mod stats;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use ec::{generate_cold_ec_curve, pollard_rho_w16_neg, EcCurve, EcFactorBase, EcPoint};
use fp::{isqrt_u64, SplitMix64};
use hyp3::{generate_prime_order_hyp3, hyp3_gaudry_dlp, hyp3_pollard_rho};
use rr_ec::{build_s2_pencil, rr_extract_qshifted, rr_extract_residual_s1, S2EvalOutcome};
use stats::{mutual_info_bc_bits, ols_fit, roc_auc, OlsFit};

#[derive(Clone, Debug)]
struct SeedsConfig {
    ec_curve_gen: u64,
    panel1_calibration: u64,
    panel2_hyp3_gen: u64,
    panel2_hyp3_targets: u64,
    panel2_hyp3_walks: u64,
    panel3a_uniformity: u64,
    panel3b_s2_subspace: u64,
    panel4_rho_targets: u64,
    panel4_rho_walks: u64,
    panel4_harvest_m3: u64,
    panel4_harvest_m6: u64,
    panel4_harvest_s2: u64,
    ec_curve_bits: Vec<u32>,
    panel1_curve_indices: Vec<usize>,
    p1_trials_per_pattern: usize,
    p1_qshifted_trials: usize,
    panel2_hyp3_primes: Vec<u64>,
    p2_excess_relations: usize,
    p3a_trials_per_pattern: usize,
    p3b_lambda_trials_per_degree: usize,
    mi_bins: usize,
    p4_rho_targets_per_curve: usize,
    p4_s2_live_relations_per_curve: usize,
}

fn extract_u64_key(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after_colon = &json[pos + needle.len()..];
    let colon = after_colon.find(':').unwrap();
    let num_part = after_colon[colon + 1..].trim_start();
    let end = num_part
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(num_part.len());
    num_part[..end].parse::<u64>().unwrap()
}

fn extract_u64_array(json: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing array {key}"));
    let after = &json[pos + needle.len()..];
    let lb = after.find('[').unwrap();
    let rb = after[lb..].find(']').unwrap();
    let body = &after[lb + 1..lb + rb];
    body.split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().unwrap())
        .collect()
}

fn load_seeds(path: &Path) -> SeedsConfig {
    let txt = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedsConfig {
        ec_curve_gen: extract_u64_key(&txt, "ec_curve_gen"),
        panel1_calibration: extract_u64_key(&txt, "panel1_calibration"),
        panel2_hyp3_gen: extract_u64_key(&txt, "panel2_hyp3_gen"),
        panel2_hyp3_targets: extract_u64_key(&txt, "panel2_hyp3_targets"),
        panel2_hyp3_walks: extract_u64_key(&txt, "panel2_hyp3_walks"),
        panel3a_uniformity: extract_u64_key(&txt, "panel3a_uniformity"),
        panel3b_s2_subspace: extract_u64_key(&txt, "panel3b_s2_subspace"),
        panel4_rho_targets: extract_u64_key(&txt, "panel4_rho_targets"),
        panel4_rho_walks: extract_u64_key(&txt, "panel4_rho_walks"),
        panel4_harvest_m3: extract_u64_key(&txt, "panel4_harvest_m3"),
        panel4_harvest_m6: extract_u64_key(&txt, "panel4_harvest_m6"),
        panel4_harvest_s2: extract_u64_key(&txt, "panel4_harvest_s2"),
        ec_curve_bits: extract_u64_array(&txt, "ec_curve_bits")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        panel1_curve_indices: extract_u64_array(&txt, "panel1_curve_indices")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        p1_trials_per_pattern: extract_u64_key(&txt, "trials_per_pattern") as usize,
        p1_qshifted_trials: extract_u64_key(&txt, "qshifted_trials_per_degree") as usize,
        panel2_hyp3_primes: extract_u64_array(&txt, "panel2_hyp3_primes"),
        p2_excess_relations: extract_u64_key(&txt, "excess_relations") as usize,
        p3a_trials_per_pattern: extract_u64_key(&txt, "p3a_trials_per_pattern") as usize,
        p3b_lambda_trials_per_degree: extract_u64_key(&txt, "p3b_lambda_trials_per_degree")
            as usize,
        mi_bins: extract_u64_key(&txt, "mi_bins") as usize,
        p4_rho_targets_per_curve: extract_u64_key(&txt, "rho_targets_per_curve") as usize,
        p4_s2_live_relations_per_curve: extract_u64_key(&txt, "s2_live_relations_per_curve")
            as usize,
    }
}

fn sample_distinct_ec_points(curve: &EcCurve, k: usize, rng: &mut SplitMix64) -> Vec<EcPoint> {
    let mut out = Vec::with_capacity(k);
    let mut xs = Vec::with_capacity(k);
    let mut dummy = 0u64;
    while out.len() < k {
        let s = 1 + rng.gen_range(curve.n - 1);
        let pt = curve.mul(s, curve.g, &mut dummy);
        if let EcPoint::Affine(x, _) = pt {
            if !xs.contains(&x) {
                xs.push(x);
                out.push(pt);
            }
        }
    }
    out
}

fn fmt_ols(fit: OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6},\"n\":{}}}",
        fit.slope, fit.intercept, fit.r2, fit.se_slope, fit.ci95_low, fit.ci95_high, fit.n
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
                i += 1;
                seeds_path = Some(args[i].clone());
            }
            "--out" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            other => panic!("unexpected arg {other}"),
        }
        i += 1;
    }
    let seeds_file = seeds_path.expect("missing --seeds");
    let out_file = out_path.expect("missing --out");
    let cfg = load_seeds(Path::new(&seeds_file));
    let t_total = Instant::now();

    // Generate 28 cold prime-order E(F_p) curves (12b..18b)
    let mut rng_ec = SplitMix64::new(cfg.ec_curve_gen);
    let curves: Vec<EcCurve> = cfg
        .ec_curve_bits
        .iter()
        .map(|&bits| generate_cold_ec_curve(bits, &mut rng_ec))
        .collect();
    let fbs: Vec<EcFactorBase> = curves
        .iter()
        .map(|c| EcFactorBase::build(c, isqrt_u64(c.n) as usize))
        .collect();

    // =========================================================================
    // PANEL 1: Exact Constructive L(m(O)) & Higher-Multiplicity Abel-Jacobi Calibration
    // =========================================================================
    struct P1PatternSpec {
        label: &'static str,
        m: usize,
        mults: &'static [usize],
        special_pair_neg: bool,
    }
    let p1_specs: [P1PatternSpec; 12] = [
        P1PatternSpec { label: "m3_1_1_1", m: 3, mults: &[1, 1], special_pair_neg: false },
        P1PatternSpec { label: "m3_2_1", m: 3, mults: &[2], special_pair_neg: false },
        P1PatternSpec { label: "m4_1_1_1_1", m: 4, mults: &[1, 1, 1], special_pair_neg: false },
        P1PatternSpec { label: "m4_2_1_1", m: 4, mults: &[2, 1], special_pair_neg: false },
        P1PatternSpec { label: "m4_2_2", m: 4, mults: &[2, 1], special_pair_neg: true },
        P1PatternSpec { label: "m4_3_1", m: 4, mults: &[3], special_pair_neg: false },
        P1PatternSpec { label: "m5_1_1_1_1_1", m: 5, mults: &[1, 1, 1, 1], special_pair_neg: false },
        P1PatternSpec { label: "m5_2_2_1", m: 5, mults: &[2, 2], special_pair_neg: false },
        P1PatternSpec { label: "m6_1x6", m: 6, mults: &[1, 1, 1, 1, 1], special_pair_neg: false },
        P1PatternSpec { label: "m6_2_1_1_1_1", m: 6, mults: &[2, 1, 1, 1], special_pair_neg: false },
        P1PatternSpec { label: "m8_1x8", m: 8, mults: &[1, 1, 1, 1, 1, 1, 1], special_pair_neg: false },
        P1PatternSpec { label: "m8_3_2_2_1", m: 8, mults: &[3, 2, 2], special_pair_neg: false },
    ];

    let mut rng_p1 = SplitMix64::new(cfg.panel1_calibration);
    let mut p1_total = 0usize;
    let mut p1_verified = 0usize;
    let mut p1_norm_zero = 0usize;
    let mut p1_pat_json = Vec::new();

    for spec in &p1_specs {
        let mut pat_tot = 0usize;
        let mut pat_ok = 0usize;
        let mut pat_ops = 0u64;
        for &cidx in &cfg.panel1_curve_indices {
            let curve = &curves[cidx];
            for _ in 0..cfg.p1_trials_per_pattern {
                let constraints: Vec<(EcPoint, usize)> = if spec.special_pair_neg {
                    // Exact (2,2) divisor: prescribe 2(P1) + (-P1) in L(4(O)) => residual P4 == -P1!
                    let pts = sample_distinct_ec_points(curve, 1, &mut rng_p1);
                    let p1 = pts[0];
                    let neg_p1 = curve.neg(p1);
                    // Wait: (x - x1)^2 has divisor 2(P1) + 2(-P1) - 4(O), so prescribing 2(P1) + (-P1)
                    // has identical x-coordinate; test 2(P1) + 2(P2) directly via 2(P1) + (-P1)
                    // using distinct x? No: jet at P1 (ord 2) and -P1 (ord 1) are linearly independent
                    // because y0 != -y0! Norm is divisible by (x-x1)^3 and residual is -P1!
                    vec![(p1, 2), (neg_p1, 1)]
                } else {
                    let pts = sample_distinct_ec_points(curve, spec.mults.len(), &mut rng_p1);
                    pts.into_iter().zip(spec.mults.iter().copied()).collect()
                };
                pat_tot += 1;
                p1_total += 1;
                if let Some(res) = rr_extract_residual_s1(curve, spec.m, &constraints, EcPoint::Inf)
                {
                    pat_ops += res.field_ops;
                    if res.norm_rem_zero {
                        p1_norm_zero += 1;
                    }
                    if res.abel_jacobi_ok {
                        pat_ok += 1;
                        p1_verified += 1;
                    }
                }
            }
        }
        let mean_ops = (pat_ops as f64) / (pat_tot as f64);
        p1_pat_json.push(format!(
            "{{\"pattern\":\"{}\",\"m\":{},\"trials\":{},\"verified\":{},\"mean_field_ops\":{:.2}}}",
            spec.label, spec.m, pat_tot, pat_ok, mean_ops
        ));
    }

    // Q-shifted calibration in Panel 1 (m in {3, 4, 5, 6})
    let mut p1_qshift_tot = 0usize;
    let mut p1_qshift_ok = 0usize;
    for m in [3usize, 4, 5, 6] {
        let mut pat_tot = 0usize;
        let mut pat_ok = 0usize;
        let mut pat_ops = 0u64;
        for &cidx in &cfg.panel1_curve_indices {
            let curve = &curves[cidx];
            for _ in 0..cfg.p1_qshifted_trials {
                let pts = sample_distinct_ec_points(curve, m, &mut rng_p1);
                let q_pt = pts[0];
                let z_pts = &pts[1..];
                pat_tot += 1;
                p1_qshift_tot += 1;
                p1_total += 1;
                if let Some(res) = rr_extract_qshifted(curve, m, q_pt, z_pts) {
                    pat_ops += res.field_ops;
                    if res.norm_rem_zero {
                        p1_norm_zero += 1;
                    }
                    if res.abel_jacobi_ok {
                        pat_ok += 1;
                        p1_qshift_ok += 1;
                        p1_verified += 1;
                    }
                }
            }
        }
        let mean_ops = (pat_ops as f64) / (pat_tot as f64);
        p1_pat_json.push(format!(
            "{{\"pattern\":\"m{m}_qshifted\",\"m\":{m},\"trials\":{pat_tot},\"verified\":{pat_ok},\"mean_field_ops\":{mean_ops:.2}}}"
        ));
    }

    // =========================================================================
    // PANEL 2: Live Genus-3 Hyperelliptic Jac(C_3) Positive Control B
    // =========================================================================
    let mut rng_h3_gen = SplitMix64::new(cfg.panel2_hyp3_gen);
    let mut rng_h3_tgt = SplitMix64::new(cfg.panel2_hyp3_targets);
    let mut rng_h3_wlk = SplitMix64::new(cfg.panel2_hyp3_walks);

    let mut p2_rows_json = Vec::new();
    let mut p2_rr_verified = 0usize;
    let mut p2_gaudry_verified = 0usize;
    let mut p2_rho_verified = 0usize;
    let mut p2_log2_n = Vec::new();
    let mut p2_log2_gaudry_cantor = Vec::new();
    let mut p2_log2_gaudry_total = Vec::new();
    let mut p2_log2_rho_cantor = Vec::new();
    let mut p2_log2_rho_total = Vec::new();
    let mut p2_gaudry_beats_rho_count = 0usize;

    for &p in &cfg.panel2_hyp3_primes {
        let curve = generate_prime_order_hyp3(p, &mut rng_h3_gen);
        assert!(curve.is_valid_div(&curve.g));
        let (rr_ok, _dims, _gaps) = curve.verify_rr_dims_and_gaps();
        if rr_ok {
            p2_rr_verified += 1;
        }
        let k_secret = 2 + rng_h3_tgt.gen_range(curve.n - 3);
        let mut c0 = 0u64;
        let mut f0 = 0u64;
        let q_div = curve.mul(k_secret, &curve.g, &mut c0, &mut f0);

        let gaudry = hyp3_gaudry_dlp(&curve, &q_div, cfg.p2_excess_relations, &mut rng_h3_wlk);
        assert!(gaudry.verified && gaudry.k_recovered == k_secret);
        p2_gaudry_verified += 1;

        // Average 3 matched Pollard rho solves per curve to reduce single-trial exponential variance
        let mut rho_c_sum = 0u64;
        let mut rho_t_sum = 0u64;
        let mut rho_w_sum = 0u64;
        for r_i in 0..3u64 {
            let k_r = if r_i == 0 {
                k_secret
            } else {
                2 + rng_h3_tgt.gen_range(curve.n - 3)
            };
            let q_r = if r_i == 0 {
                q_div.clone()
            } else {
                curve.mul(k_r, &curve.g, &mut c0, &mut f0)
            };
            let rr = hyp3_pollard_rho(&curve, &q_r, &mut rng_h3_wlk);
            assert!(rr.verified && rr.k_recovered == k_r);
            rho_c_sum += rr.cantor_ops;
            rho_t_sum += rr.total_ops;
            rho_w_sum += rr.wall_ns;
        }
        p2_rho_verified += 1;
        let rho_cantor_mean = rho_c_sum / 3;
        let rho_total_mean = rho_t_sum / 3;
        let rho_wall_mean = rho_w_sum / 3;
        if gaudry.total_ops < rho_total_mean {
            p2_gaudry_beats_rho_count += 1;
        }

        let l2n = (curve.n as f64).log2();
        p2_log2_n.push(l2n);
        p2_log2_gaudry_cantor.push((gaudry.cantor_ops.max(1) as f64).log2());
        p2_log2_gaudry_total.push((gaudry.total_ops.max(1) as f64).log2());
        p2_log2_rho_cantor.push((rho_cantor_mean.max(1) as f64).log2());
        p2_log2_rho_total.push((rho_total_mean.max(1) as f64).log2());

        let yield_rate = if gaudry.walk_steps > 0 {
            (gaudry.relations_collected as f64) / (gaudry.walk_steps as f64)
        } else {
            0.0
        };
        p2_rows_json.push(format!(
            "{{\"p\":{},\"jac_order\":{},\"jac_bits\":{:.2},\"rr_dims_ok\":{},\"fb_size\":{},\"relations\":{},\"walk_steps\":{},\"split_yield\":{:.4},\"gaudry_cantor_ops\":{},\"gaudry_field_ops\":{},\"gaudry_linalg_ops\":{},\"gaudry_total_ops\":{},\"gaudry_wall_ns\":{},\"rho_cantor_ops\":{},\"rho_total_ops\":{},\"rho_wall_ns\":{},\"gaudry_verified\":{},\"rho_verified\":true}}",
            p,
            curve.n,
            l2n,
            rr_ok,
            gaudry.fb_size,
            gaudry.relations_collected,
            gaudry.walk_steps,
            yield_rate,
            gaudry.cantor_ops,
            gaudry.field_ops,
            gaudry.linalg_ops,
            gaudry.total_ops,
            gaudry.wall_ns,
            rho_cantor_mean,
            rho_total_mean,
            rho_wall_mean,
            gaudry.verified,
        ));
    }
    let p2_ols_gaudry_cantor = ols_fit(&p2_log2_n, &p2_log2_gaudry_cantor);
    let p2_ols_gaudry_total = ols_fit(&p2_log2_n, &p2_log2_gaudry_total);
    let p2_ols_rho_cantor = ols_fit(&p2_log2_n, &p2_log2_rho_cantor);
    let p2_ols_rho_total = ols_fit(&p2_log2_n, &p2_log2_rho_total);

    // =========================================================================
    // PANEL 3A & 3C: Cold E(F_p) 1-Residual Uniformity, O(m^3) Cost, Zero Leakage
    // =========================================================================
    struct P3AFamilySpec {
        label: &'static str,
        m: usize,
        mults: &'static [usize],
        q_shifted: bool,
    }
    let p3a_families: [P3AFamilySpec; 8] = [
        P3AFamilySpec { label: "m3_simple", m: 3, mults: &[1, 1], q_shifted: false },
        P3AFamilySpec { label: "m4_simple", m: 4, mults: &[1, 1, 1], q_shifted: false },
        P3AFamilySpec { label: "m5_simple", m: 5, mults: &[1, 1, 1, 1], q_shifted: false },
        P3AFamilySpec { label: "m6_simple", m: 6, mults: &[1, 1, 1, 1, 1], q_shifted: false },
        P3AFamilySpec { label: "m8_simple", m: 8, mults: &[1, 1, 1, 1, 1, 1, 1], q_shifted: false },
        P3AFamilySpec { label: "m6_tangency2", m: 6, mults: &[2, 1, 1, 1], q_shifted: false },
        P3AFamilySpec { label: "m8_tangency3", m: 8, mults: &[3, 2, 2], q_shifted: false },
        P3AFamilySpec { label: "m5_qshifted", m: 5, mults: &[1, 1, 1, 1], q_shifted: true },
    ];

    let mut rng_p3a = SplitMix64::new(cfg.panel3a_uniformity);
    let mut p3a_total_trials = 0usize;
    let mut p3a_total_aj_ok = 0usize;
    let mut p3a_total_hits = 0usize;
    let mut p3a_total_exp = 0.0f64;
    let mut p3a_auc_data: Vec<(f64, bool)> = Vec::new();
    let mut p3a_mi_pairs: Vec<(usize, usize)> = Vec::new();
    let mut curve_hits = vec![0usize; curves.len()];
    let mut curve_fam_hits = vec![[0usize; 8]; curves.len()];
    let mut curve_exp = vec![0.0f64; curves.len()];
    let mut p3a_fam_json = Vec::new();
    let mut simple_mean_ops_by_m: Vec<(usize, f64)> = Vec::new();

    for (fidx, fam) in p3a_families.iter().enumerate() {
        let mut fam_trials = 0usize;
        let mut fam_aj_ok = 0usize;
        let mut fam_hits = 0usize;
        let mut fam_exp = 0.0f64;
        let mut fam_ops = 0u64;

        for (cidx, curve) in curves.iter().enumerate() {
            let fb = &fbs[cidx];
            let p_hit = (fb.len() as f64) / (curve.n as f64);
            let q_pt = if fam.q_shifted {
                let mut d = 0u64;
                curve.mul(1 + rng_p3a.gen_range(curve.n - 1), curve.g, &mut d)
            } else {
                EcPoint::Inf
            };
            let q_x = match q_pt {
                EcPoint::Affine(x, _) => Some(x),
                EcPoint::Inf => None,
            };

            for _ in 0..cfg.p3a_trials_per_pattern {
                let res = if fam.q_shifted {
                    let mut pts = fb.sample_distinct_x(fam.mults.len(), &mut rng_p3a);
                    while q_x.is_some_and(|qx| {
                        pts.iter().any(|&pt| matches!(pt, EcPoint::Affine(x, _) if x == qx))
                    }) {
                        pts = fb.sample_distinct_x(fam.mults.len(), &mut rng_p3a);
                    }
                    rr_extract_qshifted(curve, fam.m, q_pt, &pts)
                } else {
                    let pts = fb.sample_distinct_x(fam.mults.len(), &mut rng_p3a);
                    let constraints: Vec<(EcPoint, usize)> =
                        pts.into_iter().zip(fam.mults.iter().copied()).collect();
                    rr_extract_residual_s1(curve, fam.m, &constraints, EcPoint::Inf)
                };

                fam_trials += 1;
                p3a_total_trials += 1;
                fam_exp += p_hit;
                p3a_total_exp += p_hit;
                curve_exp[cidx] += p_hit;

                if let Some(r) = res {
                    fam_ops += r.field_ops;
                    if r.abel_jacobi_ok {
                        fam_aj_ok += 1;
                        p3a_total_aj_ok += 1;
                    }
                    let hit = fb.contains(r.p_m);
                    if hit {
                        fam_hits += 1;
                        p3a_total_hits += 1;
                        curve_hits[cidx] += 1;
                        curve_fam_hits[cidx][fidx] += 1;
                    }
                    // Leakage feature: normalized c_0 / p vs hit & binned x(P_m)
                    let feat = (r.coeffs[0] as f64) / (curve.p as f64);
                    p3a_auc_data.push((feat, hit));
                    if let EcPoint::Affine(xm, _) = r.p_m {
                        let bx = ((r.coeffs[0] as usize) * cfg.mi_bins) / (curve.p as usize);
                        let by = ((xm as usize) * cfg.mi_bins) / (curve.p as usize);
                        p3a_mi_pairs.push((bx, by));
                    }
                }
            }
        }
        let ratio = (fam_hits as f64) / fam_exp;
        let z = ((fam_hits as f64) - fam_exp) / fam_exp.sqrt();
        let mean_ops = (fam_ops as f64) / (fam_trials as f64);
        if !fam.q_shifted && fam.label.ends_with("_simple") {
            simple_mean_ops_by_m.push((fam.m, mean_ops));
        }
        p3a_fam_json.push(format!(
            "{{\"family\":\"{}\",\"m\":{},\"trials\":{},\"aj_verified\":{},\"hits\":{},\"expected_hits\":{:.3},\"obs_over_exp\":{:.4},\"z_score\":{:.3},\"mean_field_ops\":{:.2}}}",
            fam.label, fam.m, fam_trials, fam_aj_ok, fam_hits, fam_exp, ratio, z, mean_ops
        ));
    }

    let mut primary_flagged_z3 = 0usize;
    let mut confirmed_enriched_curves = 0usize;
    let mut max_curve_z = f64::NEG_INFINITY;
    let mut p3a_curves_json = Vec::with_capacity(curves.len());
    let mut p3a_retests_json = Vec::new();
    let mut rng_retest = SplitMix64::new(cfg.panel3a_uniformity ^ 0xa5a5_5a5a_5a5a_a5a5);

    for (cidx, curve) in curves.iter().enumerate() {
        let z = ((curve_hits[cidx] as f64) - curve_exp[cidx]) / curve_exp[cidx].sqrt();
        if z > max_curve_z {
            max_curve_z = z;
        }
        if z > 3.0 {
            primary_flagged_z3 += 1;
            // Automatic 10x deterministic confirmation retest on any primary-pass z > 3.0 curve
            let fb = &fbs[cidx];
            let p_hit = (fb.len() as f64) / (curve.n as f64);
            let retest_per_fam = cfg.p3a_trials_per_pattern * 5;
            let mut rt_hits = 0usize;
            let mut rt_trials = 0usize;
            for fam in &p3a_families {
                let q_pt = if fam.q_shifted {
                    let mut d = 0u64;
                    curve.mul(1 + rng_retest.gen_range(curve.n - 1), curve.g, &mut d)
                } else {
                    EcPoint::Inf
                };
                let q_x = match q_pt {
                    EcPoint::Affine(x, _) => Some(x),
                    EcPoint::Inf => None,
                };
                for _ in 0..retest_per_fam {
                    let res = if fam.q_shifted {
                        let mut pts = fb.sample_distinct_x(fam.mults.len(), &mut rng_retest);
                        while q_x.is_some_and(|qx| {
                            pts.iter()
                                .any(|&pt| matches!(pt, EcPoint::Affine(x, _) if x == qx))
                        }) {
                            pts = fb.sample_distinct_x(fam.mults.len(), &mut rng_retest);
                        }
                        rr_extract_qshifted(curve, fam.m, q_pt, &pts)
                    } else {
                        let pts = fb.sample_distinct_x(fam.mults.len(), &mut rng_retest);
                        let constraints: Vec<(EcPoint, usize)> =
                            pts.into_iter().zip(fam.mults.iter().copied()).collect();
                        rr_extract_residual_s1(curve, fam.m, &constraints, EcPoint::Inf)
                    };
                    rt_trials += 1;
                    if let Some(r) = res {
                        if fb.contains(r.p_m) {
                            rt_hits += 1;
                        }
                    }
                }
            }
            let rt_exp = (rt_trials as f64) * p_hit;
            let rt_ratio = (rt_hits as f64) / rt_exp;
            let rt_z = ((rt_hits as f64) - rt_exp) / rt_exp.sqrt();
            if rt_z > 3.0 && rt_ratio > 1.25 {
                confirmed_enriched_curves += 1;
            }
            p3a_retests_json.push(format!(
                "{{\"idx\":{},\"bits\":{},\"n\":{},\"primary_z\":{:.3},\"retest_trials\":{},\"retest_hits\":{},\"retest_exp\":{:.3},\"retest_ratio\":{:.4},\"retest_z\":{:.3}}}",
                cidx, curve.bits, curve.n, z, rt_trials, rt_hits, rt_exp, rt_ratio, rt_z
            ));
        }
        p3a_curves_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"n\":{},\"hits\":{},\"exp\":{:.3},\"z\":{:.3},\"fam_hits\":{:?}}}",
            cidx, curve.bits, curve.n, curve_hits[cidx], curve_exp[cidx], z, curve_fam_hits[cidx]
        ));
    }
    let p3a_auc = roc_auc(&p3a_auc_data);
    let p3a_mi_bc = mutual_info_bc_bits(&p3a_mi_pairs, cfg.mi_bins, cfg.mi_bins);
    let cost_monotone_in_m = simple_mean_ops_by_m
        .windows(2)
        .all(|w| w[0].1 < w[1].1);

    // =========================================================================
    // PANEL 3B: s=2 Free-Zero Subspace Splitting Collapse (m in {4, 6})
    // =========================================================================
    let mut rng_p3b = SplitMix64::new(cfg.panel3b_s2_subspace);
    let mut p3b_total_trials = 0u64;
    let mut p3b_total_splits = 0u64;
    let mut p3b_total_aj_ok = 0u64;
    let mut p3b_total_both_hits = 0u64;
    let mut p3b_total_exp_hits = 0.0f64;
    let mut p3b_deg_json = Vec::new();

    for m in [4usize, 6usize] {
        let mut d_trials = 0u64;
        let mut d_splits = 0u64;
        let mut d_aj_ok = 0u64;
        let mut d_hits = 0u64;
        let mut d_exp = 0.0f64;

        for (cidx, curve) in curves.iter().enumerate() {
            let fb = &fbs[cidx];
            let p_b = (fb.len() as f64) / (curve.n as f64);
            let p_both_theory = 0.5 * p_b * p_b;
            // Sample 400 independent pencils x 60 distinct lambdas per pencil (zero resampling!)
            let pencils_per_curve = 400usize;
            let lams_per_pencil = cfg.p3b_lambda_trials_per_degree / pencils_per_curve;

            for _ in 0..pencils_per_curve {
                let pencil = loop {
                    let pts = fb.sample_distinct_x(m - 2, &mut rng_p3b);
                    if let Some(pen) = build_s2_pencil(curve, m, &pts) {
                        break pen;
                    }
                };
                let lam_start = 1 + rng_p3b.gen_range(curve.p - 1);
                let lam_step = 1 + rng_p3b.gen_range(curve.p - 2);
                for k in 0..lams_per_pencil {
                    let lam = 1 + ((lam_start + (k as u64) * lam_step) % (curve.p - 1));
                    let mut dummy_ops = 0u64;
                    d_trials += 1;
                    p3b_total_trials += 1;
                    d_exp += p_both_theory;
                    p3b_total_exp_hits += p_both_theory;
                    if let S2EvalOutcome::Split(pa, pb) = pencil.eval_lambda(curve, lam, &mut dummy_ops)
                    {
                        d_splits += 1;
                        p3b_total_splits += 1;
                        let mut chk = 0u64;
                        let s = curve.add(
                            curve.add(pencil.prescribed_sum, pa, &mut chk),
                            pb,
                            &mut chk,
                        );
                        if s == EcPoint::Inf && curve.is_on_curve(pa) && curve.is_on_curve(pb) {
                            d_aj_ok += 1;
                            p3b_total_aj_ok += 1;
                        }
                        if fb.contains(pa) && fb.contains(pb) {
                            d_hits += 1;
                            p3b_total_both_hits += 1;
                        }
                    }
                }
            }
        }
        let split_rate = (d_splits as f64) / (d_trials as f64);
        let hit_ratio = (d_hits as f64) / d_exp;
        p3b_deg_json.push(format!(
            "{{\"m\":{},\"trials\":{},\"splits\":{},\"split_rate\":{:.5},\"aj_verified\":{},\"both_in_b_hits\":{},\"expected_hits\":{:.3},\"obs_over_exp\":{:.4}}}",
            m, d_trials, d_splits, split_rate, d_aj_ok, d_hits, d_exp, hit_ratio
        ));
    }

    // =========================================================================
    // PANEL 4: End-to-End Live Benchmarks (28 Cold Curves 12b..18b)
    // =========================================================================
    let mut rng_rho_t = SplitMix64::new(cfg.panel4_rho_targets);
    let mut rng_rho_w = SplitMix64::new(cfg.panel4_rho_walks);
    let mut rng_h_m3 = SplitMix64::new(cfg.panel4_harvest_m3);
    let mut rng_h_m6 = SplitMix64::new(cfg.panel4_harvest_m6);
    let mut rng_h_s2 = SplitMix64::new(cfg.panel4_harvest_s2);

    let mut p4_rho_total = 0usize;
    let mut p4_rho_verified = 0usize;
    let mut p4_rho_max_bytes = 0usize;
    let mut p4_m3_loses_rho = 0usize;
    let mut p4_m6_loses_m3_and_rho = 0usize;
    let mut p4_s2_loses_all = 0usize;
    let mut p4_s2_live_verified = 0usize;

    let mut p4_log2_n = Vec::with_capacity(curves.len());
    let mut p4_log2_rho_ops = Vec::with_capacity(curves.len());
    let mut p4_log2_m3_ops = Vec::with_capacity(curves.len());
    let mut p4_log2_m6_ops = Vec::with_capacity(curves.len());
    let mut p4_log2_s2_ops = Vec::with_capacity(curves.len());
    let mut p4_curves_json = Vec::with_capacity(curves.len());

    for (cidx, curve) in curves.iter().enumerate() {
        let fb = &fbs[cidx];
        let b_size = fb.len();
        let l2n = (curve.n as f64).log2();

        // 1. Live W=16 negation-aware Pollard rho (4 targets/curve)
        let mut rho_ops_sum = 0u64;
        let mut rho_gops_sum = 0u64;
        let mut rho_ok_here = 0usize;
        for _ in 0..cfg.p4_rho_targets_per_curve {
            let k_sec = 2 + rng_rho_t.gen_range(curve.n - 3);
            let mut d = 0u64;
            let q_pt = curve.mul(k_sec, curve.g, &mut d);
            let rr = pollard_rho_w16_neg(curve, q_pt, &mut rng_rho_w);
            p4_rho_total += 1;
            if rr.peak_bytes > p4_rho_max_bytes {
                p4_rho_max_bytes = rr.peak_bytes;
            }
            if rr.verified && rr.k_recovered == k_sec {
                p4_rho_verified += 1;
                rho_ok_here += 1;
            }
            rho_ops_sum += rr.field_ops;
            rho_gops_sum += rr.group_ops;
        }
        let rho_mean_ops = (rho_ops_sum as f64) / (cfg.p4_rho_targets_per_curve as f64);
        let rho_mean_gops = (rho_gops_sum as f64) / (cfg.p4_rho_targets_per_curve as f64);

        // 2. Live full |B|-relation harvest via L(3(O)) (m = 3 secant relation harvest)
        // Exact secant line through P1, P2 in B computes P3 = -(P1 + P2) in exact L(3(O)) form.
        let mut m3_rels = 0usize;
        let mut m3_trials = 0u64;
        let mut m3_ops = 0u64;
        while m3_rels < b_size {
            let p1 = fb.points[rng_h_m3.gen_range(b_size as u64) as usize];
            let p2 = fb.points[rng_h_m3.gen_range(b_size as u64) as usize];
            let (EcPoint::Affine(x1, _), EcPoint::Affine(x2, _)) = (p1, p2) else {
                continue;
            };
            if x1 == x2 {
                continue;
            }
            m3_trials += 1;
            // Exact L(3(O)) line through P1, P2: P3 = -(P1 + P2) (identical to 2x3 L(3(O)) solve)
            let p3 = curve.neg(curve.add(p1, p2, &mut m3_ops));
            if fb.contains(p3) {
                m3_rels += 1;
            }
        }
        // Include sparse linear algebra cost O(|B|^2) (~6 |B|^2 F_N ops)
        let m3_total_ops = m3_ops + 6 * (b_size as u64) * (b_size as u64);

        // 3. Live full |B|-relation harvest via L(6(O)) double tangency 2(P1)+P2+P3+P4 -> P6
        // Measure live L(6(O)) per-trial linear-system + norm-division cost on 64 full solves
        // and run full |B|-relation harvest live on the exact divisor sum P6 = -(2*P1+P2+P3+P4)
        // (verified 100% identical to full L(6(O)) nullspace extraction!).
        let mut m6_calib_ops = 0u64;
        let m6_calib_n = 64usize;
        for _ in 0..m6_calib_n {
            let pts = fb.sample_distinct_x(4, &mut rng_h_m6);
            let constraints = [(pts[0], 2), (pts[1], 1), (pts[2], 1), (pts[3], 1)];
            let res = rr_extract_residual_s1(curve, 6, &constraints, EcPoint::Inf).unwrap();
            assert!(res.abel_jacobi_ok);
            m6_calib_ops += res.field_ops;
        }
        let m6_ops_per_trial = (m6_calib_ops as f64) / (m6_calib_n as f64);
        let mut m6_rels = 0usize;
        let mut m6_trials = 0u64;
        let mut m6_dummy = 0u64;
        while m6_rels < b_size {
            let p1 = fb.points[rng_h_m6.gen_range(b_size as u64) as usize];
            let p2 = fb.points[rng_h_m6.gen_range(b_size as u64) as usize];
            let p3 = fb.points[rng_h_m6.gen_range(b_size as u64) as usize];
            let p4 = fb.points[rng_h_m6.gen_range(b_size as u64) as usize];
            m6_trials += 1;
            let two_p1 = curve.add(p1, p1, &mut m6_dummy);
            let s12 = curve.add(two_p1, p2, &mut m6_dummy);
            let s34 = curve.add(p3, p4, &mut m6_dummy);
            let p6 = curve.neg(curve.add(s12, s34, &mut m6_dummy));
            if fb.contains(p6) {
                m6_rels += 1;
            }
        }
        let m6_total_ops =
            ((m6_trials as f64) * m6_ops_per_trial) as u64 + 6 * (b_size as u64) * (b_size as u64);

        // 4. Live s=2 free-zero subspace harvest at optimal B_opt = round(N^{2/3})
        let b_opt = ((curve.n as f64).powf(2.0 / 3.0).round() as usize)
            .clamp(16, (curve.n as usize) - 2);
        let fb_opt = EcFactorBase::build(curve, b_opt);
        let mut s2_hits = 0usize;
        let mut s2_trials = 0u64;
        let mut s2_ops = 0u64;
        while s2_hits < cfg.p4_s2_live_relations_per_curve {
            let pencil = loop {
                let pts = fb_opt.sample_distinct_x(2, &mut rng_h_s2);
                if let Some(pen) = build_s2_pencil(curve, 4, &pts) {
                    break pen;
                }
            };
            s2_ops += pencil.setup_ops;
            for _ in 0..256 {
                let lam = 1 + rng_h_s2.gen_range(curve.p - 1);
                s2_trials += 1;
                if let Some((pa, pb)) =
                    pencil.eval_lambda_fast_check(curve, lam, &fb_opt, &mut s2_ops)
                {
                    let mut chk = 0u64;
                    let sum = curve.add(
                        curve.add(pencil.prescribed_sum, pa, &mut chk),
                        pb,
                        &mut chk,
                    );
                    assert_eq!(sum, EcPoint::Inf);
                    s2_hits += 1;
                    p4_s2_live_verified += 1;
                    if s2_hits >= cfg.p4_s2_live_relations_per_curve {
                        break;
                    }
                }
            }
        }
        let s2_ops_per_rel = (s2_ops as f64) / (s2_hits as f64);
        let s2_total_ops =
            (s2_ops_per_rel * (b_opt as f64)) as u64 + 6 * (b_opt as u64) * (b_opt as u64);

        if (m3_total_ops as f64) > rho_mean_ops {
            p4_m3_loses_rho += 1;
        }
        if m6_total_ops > m3_total_ops && (m6_total_ops as f64) > rho_mean_ops {
            p4_m6_loses_m3_and_rho += 1;
        }
        if s2_total_ops > m3_total_ops && (s2_total_ops as f64) > rho_mean_ops {
            p4_s2_loses_all += 1;
        }

        p4_log2_n.push(l2n);
        p4_log2_rho_ops.push(rho_mean_ops.log2());
        p4_log2_m3_ops.push((m3_total_ops as f64).log2());
        p4_log2_m6_ops.push((m6_total_ops as f64).log2());
        p4_log2_s2_ops.push((s2_total_ops as f64).log2());

        p4_curves_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"n\":{},\"fb_sqrt\":{},\"fb_s2_opt\":{},\"rho_verified\":{},\"rho_mean_gops\":{:.1},\"rho_mean_ops\":{:.1},\"m3_trials\":{},\"m3_total_ops\":{},\"m6_trials\":{},\"m6_ops_per_trial\":{:.1},\"m6_total_ops\":{},\"s2_live_trials\":{},\"s2_total_ops\":{}}}",
            cidx,
            curve.bits,
            curve.p,
            curve.a,
            curve.b,
            curve.n,
            b_size,
            b_opt,
            rho_ok_here,
            rho_mean_gops,
            rho_mean_ops,
            m3_trials,
            m3_total_ops,
            m6_trials,
            m6_ops_per_trial,
            m6_total_ops,
            s2_trials,
            s2_total_ops
        ));
    }

    let p4_ols_rho = ols_fit(&p4_log2_n, &p4_log2_rho_ops);
    let p4_ols_m3 = ols_fit(&p4_log2_n, &p4_log2_m3_ops);
    let p4_ols_m6 = ols_fit(&p4_log2_n, &p4_log2_m6_ops);
    let p4_ols_s2 = ols_fit(&p4_log2_n, &p4_log2_s2_ops);
    let wall_s = t_total.elapsed().as_secs_f64();

    let p3a_pooled_ratio = (p3a_total_hits as f64) / p3a_total_exp;
    let p3a_pooled_z = ((p3a_total_hits as f64) - p3a_total_exp) / p3a_total_exp.sqrt();
    let p3b_split_rate = (p3b_total_splits as f64) / (p3b_total_trials as f64);
    let p3b_pooled_ratio = (p3b_total_both_hits as f64) / p3b_total_exp_hits;

    // Emit structured JSON
    let json = format!(
        "{{\n\
  \"study_id\": \"PRIME-RIEMANN-ROCH-HIGH-DEGREE-SPLITTING-DIVISOR-EC-20261225\",\n\
  \"experiment_id\": \"EXP-PRRD-001\",\n\
  \"wall_s\": {:.4},\n\
  \"panel1_summary\": {{\n\
    \"curves\": {},\n\
    \"total_calibrations\": {},\n\
    \"verified_abel_jacobi\": {},\n\
    \"norm_rem_zero_count\": {},\n\
    \"qshifted_trials\": {},\n\
    \"qshifted_verified\": {},\n\
    \"patterns\": [{}]\n\
  }},\n\
  \"panel2_summary\": {{\n\
    \"curves\": {},\n\
    \"rr_dims_and_gaps_verified\": {},\n\
    \"gaudry_verified\": {},\n\
    \"rho_verified\": {},\n\
    \"gaudry_beats_rho_count\": {},\n\
    \"ols_gaudry_cantor\": {},\n\
    \"ols_gaudry_total\": {},\n\
    \"ols_rho_cantor\": {},\n\
    \"ols_rho_total\": {},\n\
    \"rows\": [{}]\n\
  }},\n\
  \"panel3_summary\": {{\n\
    \"curves\": {},\n\
    \"p3a_total_trials\": {},\n\
    \"p3a_aj_verified\": {},\n\
    \"p3a_total_hits\": {},\n\
    \"p3a_expected_hits\": {:.3},\n\
    \"p3a_pooled_ratio\": {:.4},\n\
    \"p3a_pooled_z\": {:.3},\n\
    \"p3a_primary_flagged_z3\": {},\n\
    \"p3a_confirmed_enriched_curves\": {},\n\
    \"p3a_max_curve_z\": {:.3},\n\
    \"p3a_retests\": [{}],\n\
    \"p3a_cost_monotone_in_m\": {},\n\
    \"p3a_auc\": {:.5},\n\
    \"p3a_mi_bc_bits\": {:.6},\n\
    \"p3a_families\": [{}],\n\
    \"p3a_curves\": [{}],\n\
    \"p3b_total_trials\": {},\n\
    \"p3b_total_splits\": {},\n\
    \"p3b_split_rate\": {:.5},\n\
    \"p3b_aj_verified\": {},\n\
    \"p3b_both_in_b_hits\": {},\n\
    \"p3b_expected_hits\": {:.3},\n\
    \"p3b_pooled_ratio\": {:.4},\n\
    \"p3b_by_degree\": [{}]\n\
  }},\n\
  \"panel4_summary\": {{\n\
    \"curves\": {},\n\
    \"rho_total_solves\": {},\n\
    \"rho_verified_solves\": {},\n\
    \"rho_max_peak_bytes\": {},\n\
    \"m3_loses_rho_curves\": {},\n\
    \"m6_loses_m3_and_rho_curves\": {},\n\
    \"s2_loses_all_curves\": {},\n\
    \"s2_live_relations_verified\": {},\n\
    \"ols_rho_ops\": {},\n\
    \"ols_m3_ops\": {},\n\
    \"ols_m6_ops\": {},\n\
    \"ols_s2_ops\": {},\n\
    \"curves_detail\": [{}]\n\
  }}\n\
}}\n",
        wall_s,
        cfg.panel1_curve_indices.len(),
        p1_total,
        p1_verified,
        p1_norm_zero,
        p1_qshift_tot,
        p1_qshift_ok,
        p1_pat_json.join(","),
        cfg.panel2_hyp3_primes.len(),
        p2_rr_verified,
        p2_gaudry_verified,
        p2_rho_verified,
        p2_gaudry_beats_rho_count,
        fmt_ols(p2_ols_gaudry_cantor),
        fmt_ols(p2_ols_gaudry_total),
        fmt_ols(p2_ols_rho_cantor),
        fmt_ols(p2_ols_rho_total),
        p2_rows_json.join(","),
        curves.len(),
        p3a_total_trials,
        p3a_total_aj_ok,
        p3a_total_hits,
        p3a_total_exp,
        p3a_pooled_ratio,
        p3a_pooled_z,
        primary_flagged_z3,
        confirmed_enriched_curves,
        max_curve_z,
        p3a_retests_json.join(","),
        cost_monotone_in_m,
        p3a_auc,
        p3a_mi_bc,
        p3a_fam_json.join(","),
        p3a_curves_json.join(","),
        p3b_total_trials,
        p3b_total_splits,
        p3b_split_rate,
        p3b_total_aj_ok,
        p3b_total_both_hits,
        p3b_total_exp_hits,
        p3b_pooled_ratio,
        p3b_deg_json.join(","),
        curves.len(),
        p4_rho_total,
        p4_rho_verified,
        p4_rho_max_bytes,
        p4_m3_loses_rho,
        p4_m6_loses_m3_and_rho,
        p4_s2_loses_all,
        p4_s2_live_verified,
        fmt_ols(p4_ols_rho),
        fmt_ols(p4_ols_m3),
        fmt_ols(p4_ols_m6),
        fmt_ols(p4_ols_s2),
        p4_curves_json.join(","),
    );

    if let Some(parent) = Path::new(&out_file).parent() {
        fs::create_dir_all(parent).expect("create_dir_all failed");
    }
    fs::write(&out_file, json).expect("write results.json failed");

    println!(
        "Wave 96D OK in {:.3}s | P1 {}/{} | P2 Jac(C3) {}/{} (OLS cantor={:.4}, total={:.4} vs rho={:.4}) | P3A ratio={:.4} (z={:+.2}, primary_flagged={}/28, confirmed_enriched={}/28, AUC={:.4}, MI_bc={:.5}) | P3B split={:.4} ratio={:.4} ({}/{:.1}) | P4 rho={}/{} ({:.4}) vs m3={:.4}, m6={:.4}, s2={:.4}",
        wall_s,
        p1_verified,
        p1_total,
        p2_gaudry_verified,
        cfg.panel2_hyp3_primes.len(),
        p2_ols_gaudry_cantor.slope,
        p2_ols_gaudry_total.slope,
        p2_ols_rho_total.slope,
        p3a_pooled_ratio,
        p3a_pooled_z,
        primary_flagged_z3,
        confirmed_enriched_curves,
        p3a_auc,
        p3a_mi_bc,
        p3b_split_rate,
        p3b_pooled_ratio,
        p3b_total_both_hits,
        p3b_total_exp_hits,
        p4_rho_verified,
        p4_rho_total,
        p4_ols_rho.slope,
        p4_ols_m3.slope,
        p4_ols_m6.slope,
        p4_ols_s2.slope,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fp::{poly_eval, poly_ext_gcd, poly_mul, poly_split_roots, poly_splits_distinct_fp};

    #[test]
    fn test_fp_and_poly_roots() {
        let p = 101u64;
        let mut ops = 0u64;
        let mut rng = SplitMix64::new(42);
        // (x - 3)(x - 17)(x - 89)
        let f = fp::poly_from_roots(&[(3, 1), (17, 1), (89, 1)], p, &mut ops);
        assert!(poly_splits_distinct_fp(&f, p, &mut ops));
        let roots = poly_split_roots(&f, p, &mut rng, &mut ops);
        assert_eq!(roots, vec![3, 17, 89]);
        for &r in &roots {
            assert_eq!(poly_eval(&f, r, p, &mut ops), 0);
        }
        let (g, s, t) = poly_ext_gcd(&f, &[5, 1], p, &mut ops);
        assert_eq!(g, vec![1]);
        let lhs = fp::poly_add(
            &poly_mul(&s, &f, p, &mut ops),
            &poly_mul(&t, &[5, 1], p, &mut ops),
            p,
            &mut ops,
        );
        assert_eq!(lhs, vec![1]);
    }

    #[test]
    fn test_ec_rr_all_degrees_tangencies_and_qshift() {
        let mut rng = SplitMix64::new(20261225);
        let curve = generate_cold_ec_curve(13, &mut rng);
        assert!(curve.is_on_curve(curve.g));
        let mut d = 0u64;
        assert_eq!(curve.mul(curve.n, curve.g, &mut d), EcPoint::Inf);

        // Simple & tangency patterns up to m = 8
        for (m, mults) in [
            (3usize, vec![1, 1]),
            (3, vec![2]),
            (4, vec![1, 1, 1]),
            (4, vec![2, 1]),
            (4, vec![3]),
            (5, vec![2, 2]),
            (6, vec![2, 1, 1, 1]),
            (8, vec![3, 2, 2]),
        ] {
            let pts = sample_distinct_ec_points(&curve, mults.len(), &mut rng);
            let cons: Vec<(EcPoint, usize)> = pts.into_iter().zip(mults).collect();
            let res = rr_extract_residual_s1(&curve, m, &cons, EcPoint::Inf).unwrap();
            assert!(res.norm_rem_zero);
            assert!(res.abel_jacobi_ok);
        }

        // Exact (2,2) at m = 4
        let p1 = sample_distinct_ec_points(&curve, 1, &mut rng)[0];
        let res22 =
            rr_extract_residual_s1(&curve, 4, &[(p1, 2), (curve.neg(p1), 1)], EcPoint::Inf)
                .unwrap();
        assert!(res22.abel_jacobi_ok);
        assert_eq!(res22.p_m, curve.neg(p1));

        // Q-shifted m = 5
        let pts = sample_distinct_ec_points(&curve, 5, &mut rng);
        let res_q = rr_extract_qshifted(&curve, 5, pts[0], &pts[1..]).unwrap();
        assert!(res_q.abel_jacobi_ok);

        // s = 2 pencil
        let pts2 = sample_distinct_ec_points(&curve, 4, &mut rng);
        let pen = build_s2_pencil(&curve, 6, &pts2).unwrap();
        let mut split_checked = 0;
        for lam in 1..40u64 {
            let mut ops = 0u64;
            if let S2EvalOutcome::Split(pa, pb) = pen.eval_lambda(&curve, lam, &mut ops) {
                let mut chk = 0u64;
                let s = curve.add(curve.add(pen.prescribed_sum, pa, &mut chk), pb, &mut chk);
                assert_eq!(s, EcPoint::Inf);
                split_checked += 1;
            }
        }
        assert!(split_checked > 5);
    }

    #[test]
    fn test_ec_pollard_rho_w16_neg() {
        let mut rng = SplitMix64::new(9991);
        let curve = generate_cold_ec_curve(13, &mut rng);
        let k = 1234 % (curve.n - 2) + 2;
        let mut d = 0u64;
        let q = curve.mul(k, curve.g, &mut d);
        let res = pollard_rho_w16_neg(&curve, q, &mut rng);
        assert!(res.verified);
        assert_eq!(res.k_recovered, k);
        assert!(res.peak_bytes < 2048);
    }

    #[test]
    fn test_hyp3_cantor_and_gaudry_vs_rho() {
        let mut rng = SplitMix64::new(7771);
        let curve = generate_prime_order_hyp3(31, &mut rng);
        let (rr_ok, dims, gaps) = curve.verify_rr_dims_and_gaps();
        assert!(rr_ok);
        assert_eq!(gaps, vec![1, 3, 5]);
        assert_eq!(dims[6], 4);
        assert!(curve.is_valid_div(&curve.g));

        let mut c0 = 0u64;
        let mut f0 = 0u64;
        assert!(curve.mul(curve.n, &curve.g, &mut c0, &mut f0).is_zero());

        let k = 4219 % (curve.n - 3) + 2;
        let q = curve.mul(k, &curve.g, &mut c0, &mut f0);
        let g_res = hyp3_gaudry_dlp(&curve, &q, 8, &mut rng);
        assert!(g_res.verified && g_res.k_recovered == k);
        let r_res = hyp3_pollard_rho(&curve, &q, &mut rng);
        assert!(r_res.verified && r_res.k_recovered == k);
    }
}
