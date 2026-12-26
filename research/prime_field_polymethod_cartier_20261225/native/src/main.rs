#![forbid(unsafe_code)]

use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_polymethod_cartier::{
    binom_f64, build_planted_collinear_bundle, build_qr_table, corr_perm_z, count_zero_sum_subsets,
    fast_horner_mod, generate_curve_generic, generate_curve_j0, generate_curve_j1728,
    generate_curve_supersingular, hasse_witt_coeffs, mi_with_perm_null, mod_add, mod_inv, mod_mul,
    proj_space_size_f64, run_forced_interp_cell, run_guth_katz_cell, sample_proj_splitting_hits,
    solve_pollard_rho_w16, verify_splitting_witness, Curve, Point, SplitMix64, SplittingCell,
};

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("parse u64")
}

fn parse_u32_array(json: &str, section: &str, key: &str) -> Vec<u32> {
    let sec_needle = format!("\"{section}\"");
    let sec_pos = json
        .find(&sec_needle)
        .unwrap_or_else(|| panic!("missing section {section}"));
    let sub = &json[sec_pos..];
    let k_needle = format!("\"{key}\"");
    let k_pos = sub
        .find(&k_needle)
        .unwrap_or_else(|| panic!("missing key {key} in {section}"));
    let rest = &sub[k_pos + k_needle.len()..];
    let open = rest.find('[').expect("[");
    let close = rest[open..].find(']').expect("]");
    let inner = &rest[open + 1..open + close];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().expect("parse u32"))
        .collect()
}

fn esc_json(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.0".to_string()
    }
}

fn fmt_sci(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6e}")
    } else {
        "0.0".to_string()
    }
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

    // Streams
    let mut rng_p1_j0 = SplitMix64::new(parse_u64_field(&seeds_txt, "panel1_curve_gen_j0"));
    let mut rng_p1_gen = SplitMix64::new(parse_u64_field(&seeds_txt, "panel1_curve_gen_generic"));
    let mut rng_p1_fi = SplitMix64::new(parse_u64_field(&seeds_txt, "panel1_forced_interp_fb"));
    let mut rng_p1_sp = SplitMix64::new(parse_u64_field(&seeds_txt, "panel1_splitting_fb"));
    let mut rng_p1_proj = SplitMix64::new(parse_u64_field(&seeds_txt, "panel1_splitting_proj_sample"));
    let mut rng_p1_gk_part = SplitMix64::new(parse_u64_field(&seeds_txt, "panel1_guth_katz_partition"));
    let mut rng_p1_gk_fb = SplitMix64::new(parse_u64_field(&seeds_txt, "panel1_guth_katz_random_fb"));
    let mut rng_p1_gk_curves =
        SplitMix64::new(parse_u64_field(&seeds_txt, "panel1_guth_katz_rand_curves"));

    let mut rng_p2_j0 = SplitMix64::new(parse_u64_field(&seeds_txt, "panel2_curve_gen_j0"));
    let mut rng_p2_j1728 = SplitMix64::new(parse_u64_field(&seeds_txt, "panel2_curve_gen_j1728"));
    let mut rng_p2_gen = SplitMix64::new(parse_u64_field(&seeds_txt, "panel2_curve_gen_generic"));
    let mut rng_p2_ss = SplitMix64::new(parse_u64_field(&seeds_txt, "panel2_curve_gen_supersingular"));
    let mut rng_p2_sc = SplitMix64::new(parse_u64_field(&seeds_txt, "panel2_cartier_scalars"));
    let mut rng_p2_perm = SplitMix64::new(parse_u64_field(&seeds_txt, "panel2_cartier_perm_null"));
    let mut rng_p2_pos = SplitMix64::new(parse_u64_field(&seeds_txt, "panel2_cartier_pos_control"));
    let mut rng_p2_rel3 = SplitMix64::new(parse_u64_field(&seeds_txt, "panel2_rel3_fb"));
    let mut rng_p2_rho_t = SplitMix64::new(parse_u64_field(&seeds_txt, "panel2_rho_targets"));
    let mut rng_p2_rho_w = SplitMix64::new(parse_u64_field(&seeds_txt, "panel2_rho_walks"));
    let mut rng_p2_corr = SplitMix64::new(parse_u64_field(&seeds_txt, "panel2_corr_perm"));

    // Schedules & params
    let p1_j0_bits = parse_u32_array(&seeds_txt, "panel1_bit_schedule", "j0");
    let p1_gen_bits = parse_u32_array(&seeds_txt, "panel1_bit_schedule", "generic");
    let fi_b_sizes: Vec<usize> = parse_u32_array(&seeds_txt, "panel1_params", "forced_interp_b_sizes")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let sp_m_vals: Vec<usize> = parse_u32_array(&seeds_txt, "panel1_params", "splitting_m_values")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let sp_b_m3: Vec<usize> = parse_u32_array(&seeds_txt, "panel1_params", "splitting_b_by_bits_m3")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let sp_b_m4: Vec<usize> = parse_u32_array(&seeds_txt, "panel1_params", "splitting_b_by_bits_m4")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let sp_b_m5: Vec<usize> = parse_u32_array(&seeds_txt, "panel1_params", "splitting_b_by_bits_m5")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let witness_checks = parse_u64_field(&seeds_txt, "splitting_witness_checks_per_cell") as usize;
    let proj_samples = parse_u64_field(&seeds_txt, "splitting_proj_samples_per_cell") as usize;
    let gk_b_size = parse_u64_field(&seeds_txt, "guth_katz_b_size") as usize;
    let gk_degrees: Vec<usize> = parse_u32_array(&seeds_txt, "panel1_params", "guth_katz_degrees")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let gk_n_struct = parse_u64_field(&seeds_txt, "guth_katz_struct_curves") as usize;
    let gk_n_rand = parse_u64_field(&seeds_txt, "guth_katz_rand_curves") as usize;

    let p2_j0_bits = parse_u32_array(&seeds_txt, "panel2_bit_schedule", "j0");
    let p2_j1728_bits = parse_u32_array(&seeds_txt, "panel2_bit_schedule", "j1728");
    let p2_gen_bits = parse_u32_array(&seeds_txt, "panel2_bit_schedule", "generic");
    let p2_ss_bits = parse_u32_array(&seeds_txt, "panel2_bit_schedule", "supersingular");
    let cartier_pts_per_curve = parse_u64_field(&seeds_txt, "cartier_points_per_curve") as usize;
    let cartier_low_r = parse_u64_field(&seeds_txt, "cartier_low_order_r") as usize;
    let cartier_perm_reps = parse_u64_field(&seeds_txt, "cartier_perm_replicates") as usize;
    let cartier_q_bins = parse_u64_field(&seeds_txt, "cartier_quantiles") as usize;
    let rho_targets = parse_u64_field(&seeds_txt, "rho_targets_per_curve") as usize;
    let corr_perm_reps = parse_u64_field(&seeds_txt, "corr_perm_replicates") as usize;

    // ========================================================================
    // PANEL 1: 32 Prime-Order Curves (12..18b)
    // ========================================================================
    let mut p1_used = HashSet::new();
    let mut p1_curves: Vec<Curve> = Vec::new();
    for &b in &p1_j0_bits {
        p1_curves.push(generate_curve_j0(b, &mut rng_p1_j0, &mut p1_used));
    }
    for &b in &p1_gen_bits {
        p1_curves.push(generate_curve_generic(b, None, &mut rng_p1_gen, &mut p1_used));
    }
    assert_eq!(p1_curves.len(), 32);

    // 1(a) Forced Interpolation (m = B + 1) + Planted Zero-Sum Controls
    let mut fi_cells = Vec::new();
    let mut planted_zerosum_verified = 0usize;
    let mut planted_zerosum_total = 0usize;
    for (ci, curve) in p1_curves.iter().enumerate() {
        for &b_size in &fi_b_sizes {
            let pts = curve.sample_b_canonical_points(b_size, &mut rng_p1_fi);
            fi_cells.push(run_forced_interp_cell(ci, curve, &pts));
        }
        // Planted zero-sum B=16 check
        loop {
            let mut pts15 = curve.sample_b_canonical_points(15, &mut rng_p1_fi);
            let mut s = Point::Inf;
            for &(x, y) in &pts15 {
                s = curve.add(s, Point::Aff(x, y));
            }
            if let Point::Aff(rx, ry) = curve.neg(s) {
                if !pts15.iter().any(|&(x, _)| x == rx) {
                    pts15.push((rx, ry));
                    let c_z = run_forced_interp_cell(ci, curve, &pts15);
                    planted_zerosum_total += 1;
                    if c_z.sum_is_inf && c_z.m_eq_b_nullity == 1 && c_z.residual_is_inf && c_z.group_law_verified {
                        planted_zerosum_verified += 1;
                    }
                    break;
                }
            }
        }
    }

    // 1(b) Small-m Complete-Splitting Locus (m in {3, 4, 5})
    let mut sp_cells: Vec<SplittingCell> = Vec::new();
    for (ci, curve) in p1_curves.iter().enumerate() {
        let b_idx = (curve.bits - 12) as usize;
        for &m in &sp_m_vals {
            let b_size = match m {
                3 => sp_b_m3[b_idx],
                4 => sp_b_m4[b_idx],
                5 => sp_b_m5[b_idx],
                _ => unreachable!(),
            };
            let nat_pts = curve.sample_b_canonical_points(b_size, &mut rng_p1_sp);
            let (n_nat, nat_wits) = count_zero_sum_subsets(curve, &nat_pts, m, witness_checks);
            let mut nat_w_ver = 0usize;
            for w in &nat_wits {
                if verify_splitting_witness(curve, &nat_pts, w) {
                    nat_w_ver += 1;
                }
            }
            let proj_hits =
                sample_proj_splitting_hits(curve, &nat_pts, m, proj_samples, &mut rng_p1_proj);

            let binom = binom_f64(b_size, m);
            let exp_n = binom / (curve.subgroup_order as f64);
            let exp_p = binom / (curve.p as f64);
            let proj_sz = proj_space_size_f64(curve.p, m);
            let emp_dens = (n_nat as f64) / proj_sz;
            let heur_dens = binom / (curve.p as f64).powi(m as i32);
            let z_nat = ((n_nat as f64) - exp_n) / exp_n.sqrt().max(1e-12);

            let planted_pts = build_planted_collinear_bundle(curve, b_size);
            let (n_pl, pl_wits) = count_zero_sum_subsets(curve, &planted_pts, m, witness_checks);
            let mut pl_w_ver = 0usize;
            for w in &pl_wits {
                if verify_splitting_witness(curve, &planted_pts, w) {
                    pl_w_ver += 1;
                }
            }
            let pl_excess = (n_pl as f64) / exp_n.max(1e-12);

            sp_cells.push(SplittingCell {
                curve_idx: ci,
                bits: curve.bits,
                family: curve.family.clone(),
                p: curve.p,
                n_order: curve.subgroup_order,
                m_deg: m,
                b_size,
                n_split_natural: n_nat,
                expected_n_order: exp_n,
                expected_p_heuristic: exp_p,
                proj_space_size: proj_sz,
                empirical_density: emp_dens,
                heuristic_density_pm: heur_dens,
                z_score_natural: z_nat,
                witnesses_checked: nat_wits.len(),
                witnesses_verified: nat_w_ver,
                proj_sample_hits: proj_hits,
                n_split_planted: n_pl,
                planted_excess_ratio: pl_excess,
                planted_witnesses_verified: pl_w_ver,
            });
        }
    }

    // 1(c) Guth-Katz / Szemeredi-Trotter Incidence Partitioning
    let mut gk_cells = Vec::new();
    for (ci, curve) in p1_curves.iter().enumerate() {
        let qr = build_qr_table(curve.p);
        let interval_pts = curve.first_b_canonical_points(gk_b_size);
        let random_pts = curve.sample_b_canonical_points(gk_b_size, &mut rng_p1_gk_fb);
        for &deg in &gk_degrees {
            gk_cells.push(run_guth_katz_cell(
                ci,
                curve,
                &qr,
                &interval_pts,
                &random_pts,
                deg,
                gk_n_struct,
                gk_n_rand,
                &mut rng_p1_gk_part,
                &mut rng_p1_gk_curves,
            ));
        }
    }

    // ========================================================================
    // PANEL 2: 48 Ordinary + 16 Supersingular Curves (12..18b)
    // ========================================================================
    let mut p2_used = HashSet::new();
    let mut p2_curves: Vec<Curve> = Vec::new();
    for &b in &p2_j0_bits {
        p2_curves.push(generate_curve_j0(b, &mut rng_p2_j0, &mut p2_used));
    }
    for &b in &p2_j1728_bits {
        p2_curves.push(generate_curve_j1728(b, &mut rng_p2_j1728, &mut p2_used));
    }
    for (idx, &b) in p2_gen_bits.iter().enumerate() {
        let stratum = (idx % 3) as u8;
        p2_curves.push(generate_curve_generic(b, Some(stratum), &mut rng_p2_gen, &mut p2_used));
    }
    assert_eq!(p2_curves.len(), 48);

    let mut ss_used = HashSet::new();
    let mut ss_curves: Vec<Curve> = Vec::new();
    for &b in &p2_ss_bits {
        ss_curves.push(generate_curve_supersingular(b, &mut rng_p2_ss, &mut ss_used));
    }
    assert_eq!(ss_curves.len(), 16);

    let mut ss_verified = 0usize;
    for sc in &ss_curves {
        let coeffs = hasse_witt_coeffs(sc.p, sc.a, sc.b);
        let ap = coeffs[(sc.p - 1) as usize];
        if ap == 0 {
            ss_verified += 1;
        }
    }

    // Per-curve & pooled Panel 2 accumulators
    struct P2Row {
        curve_idx: usize,
        bits: u32,
        family: String,
        p: u64,
        order: u64,
        subgroup_order: u64,
        cofactor: u64,
        trace: i64,
        ap_mod_p: u64,
        trace_mod_p: u64,
        ap_matches_trace: bool,
        deuring_dist: f64,
        psi_lsb_k2_mi: f64,
        psi_lsb_k2_z: f64,
        psi_chi2_k3_mi: f64,
        psi_chi2_k3_z: f64,
        psi_q8_kn_mi: f64,
        psi_q8_kn_z: f64,
        phi_q8_kn_mi: f64,
        phi_q8_kn_z: f64,
        lam_q8_kn_mi: f64,
        lam_q8_kn_z: f64,
        pos_ctrl_mi: f64,
        pos_ctrl_z: f64,
        rel3_b: usize,
        rel3_count: u64,
        rel3_expected: f64,
        rel3_yield_ratio: f64,
        rho_mean_steps: f64,
        rho_s_norm: f64,
        rho_verified_count: usize,
        rho_restarts: u32,
    }

    let mut p2_rows: Vec<P2Row> = Vec::with_capacity(48);
    let total_pts = 48 * cartier_pts_per_curve;
    let mut pool_psi_lsb = Vec::with_capacity(total_pts);
    let mut pool_psi_chi2 = Vec::with_capacity(total_pts);
    let mut pool_psi_q8 = Vec::with_capacity(total_pts);
    let mut pool_phi_q8 = Vec::with_capacity(total_pts);
    let mut pool_lam_q8 = Vec::with_capacity(total_pts);
    let mut pool_k2 = Vec::with_capacity(total_pts);
    let mut pool_k3 = Vec::with_capacity(total_pts);
    let mut pool_kn = Vec::with_capacity(total_pts);
    let mut pool_pos = Vec::with_capacity(total_pts);

    for (ci, curve) in p2_curves.iter().enumerate() {
        let p = curve.p;
        let n = curve.subgroup_order;
        let qr = build_qr_table(p);
        let coeffs = hasse_witt_coeffs(p, curve.a, curve.b);
        let ap_mod_p = coeffs[(p - 1) as usize];
        let trace_mod_p = curve.trace.rem_euclid(p as i64) as u64;
        let ap_matches_trace = ap_mod_p == trace_mod_p;
        let deuring_dist = (curve.trace.unsigned_abs() as f64) / (2.0 * (p as f64).sqrt());

        // Low-order Cartier coefficients c_{p-1}, c_{p-2}, ..., c_{p-R}
        let low_coeffs: Vec<u64> = (0..cartier_low_r)
            .map(|r| coeffs[(p as usize) - 1 - r])
            .collect();

        let mut psi_lsb = Vec::with_capacity(cartier_pts_per_curve);
        let mut psi_chi2 = Vec::with_capacity(cartier_pts_per_curve);
        let mut psi_q8 = Vec::with_capacity(cartier_pts_per_curve);
        let mut phi_q8 = Vec::with_capacity(cartier_pts_per_curve);
        let mut lam_q8 = Vec::with_capacity(cartier_pts_per_curve);
        let mut k2 = Vec::with_capacity(cartier_pts_per_curve);
        let mut k3 = Vec::with_capacity(cartier_pts_per_curve);
        let mut kn = Vec::with_capacity(cartier_pts_per_curve);
        let mut pos_f = Vec::with_capacity(cartier_pts_per_curve);

        for _ in 0..cartier_pts_per_curve {
            let k = 1 + rng_p2_sc.gen_range(n - 1);
            let pt = curve.mul(k, curve.gen);
            let Point::Aff(xq, yq) = pt else {
                panic!("nonzero scalar gave Inf");
            };
            // 1. Exact full point-localized Cartier residue sum Psi_C(Q) = sum_{j=0}^{p-1} c_j x_Q^j mod p
            let psi = fast_horner_mod(&coeffs, xq, p);
            // 2. Low-order Cartier-Manin pullback Phi_C(Q) = sum_{r=0}^{R-1} c_{p-1-r} x_Q^r mod p
            let phi = fast_horner_mod(&low_coeffs, xq, p);
            // 3. Frobenius-Cartier tangent-slope ratio Lambda_C(Q) = A_p * (3 x_Q^2 + A) / (2 y_Q) mod p
            let fprime = mod_add(mod_mul(3, mod_mul(xq, xq, p), p), curve.a, p);
            let two_y = mod_add(yq, yq, p);
            let lam = if two_y != 0 {
                mod_mul(
                    mod_mul(ap_mod_p, fprime, p),
                    mod_inv(two_y, p).unwrap(),
                    p,
                )
            } else {
                0
            };

            let p_lsb = (psi & 1) as usize;
            let p_chi2 = usize::from(qr[psi as usize] == 1);
            let p_q8 = ((psi * (cartier_q_bins as u64)) / p) as usize;
            let ph_q8 = ((phi * (cartier_q_bins as u64)) / p) as usize;
            let lm_q8 = ((lam * (cartier_q_bins as u64)) / p) as usize;

            let tk2 = (k % 2) as usize;
            let tk3 = (k % 3) as usize;
            let tkn = (((k - 1) * (cartier_q_bins as u64)) / (n - 1).max(1))
                .min((cartier_q_bins - 1) as u64) as usize;

            // Positive control: planted parity leak with 25% flip noise
            let flip = usize::from(rng_p2_pos.gen_range(4) == 0);
            let p_ctrl = tk2 ^ flip;

            psi_lsb.push(p_lsb);
            psi_chi2.push(p_chi2);
            psi_q8.push(p_q8);
            phi_q8.push(ph_q8);
            lam_q8.push(lm_q8);
            k2.push(tk2);
            k3.push(tk3);
            kn.push(tkn);
            pos_f.push(p_ctrl);
        }

        let (psi_lsb_k2_mi, _, _, psi_lsb_k2_z) =
            mi_with_perm_null(&psi_lsb, 2, &k2, 2, cartier_perm_reps, &mut rng_p2_perm);
        let (psi_chi2_k3_mi, _, _, psi_chi2_k3_z) =
            mi_with_perm_null(&psi_chi2, 2, &k3, 3, cartier_perm_reps, &mut rng_p2_perm);
        let (psi_q8_kn_mi, _, _, psi_q8_kn_z) = mi_with_perm_null(
            &psi_q8,
            cartier_q_bins,
            &kn,
            cartier_q_bins,
            cartier_perm_reps,
            &mut rng_p2_perm,
        );
        let (phi_q8_kn_mi, _, _, phi_q8_kn_z) = mi_with_perm_null(
            &phi_q8,
            cartier_q_bins,
            &kn,
            cartier_q_bins,
            cartier_perm_reps,
            &mut rng_p2_perm,
        );
        let (lam_q8_kn_mi, _, _, lam_q8_kn_z) = mi_with_perm_null(
            &lam_q8,
            cartier_q_bins,
            &kn,
            cartier_q_bins,
            cartier_perm_reps,
            &mut rng_p2_perm,
        );
        let (pos_ctrl_mi, _, _, pos_ctrl_z) =
            mi_with_perm_null(&pos_f, 2, &k2, 2, cartier_perm_reps, &mut rng_p2_perm);

        pool_psi_lsb.extend_from_slice(&psi_lsb);
        pool_psi_chi2.extend_from_slice(&psi_chi2);
        pool_psi_q8.extend_from_slice(&psi_q8);
        pool_phi_q8.extend_from_slice(&phi_q8);
        pool_lam_q8.extend_from_slice(&lam_q8);
        pool_k2.extend_from_slice(&k2);
        pool_k3.extend_from_slice(&k3);
        pool_kn.extend_from_slice(&kn);
        pool_pos.extend_from_slice(&pos_f);

        // 3-point relation yield on prime-order subgroup <P>
        let rel3_b = ((3.2 * (n as f64).cbrt()).round() as usize).clamp(24, 240);
        let mut rel3_seen = HashSet::with_capacity(rel3_b * 2);
        let mut rel3_pts = Vec::with_capacity(rel3_b);
        while rel3_pts.len() < rel3_b {
            let k = 1 + rng_p2_rel3.gen_range(n - 1);
            if let Point::Aff(x, y) = curve.mul(k, curve.gen) {
                if rel3_seen.insert(x) {
                    let half = (p - 1) / 2;
                    let yc = if y <= half { y } else { p - y };
                    // Verify canonical point lies in subgroup <P> (always true since -P in <P>)
                    rel3_pts.push((x, yc));
                }
            }
        }
        let (rel3_count, _) = count_zero_sum_subsets(curve, &rel3_pts, 3, 0);
        let rel3_expected = binom_f64(rel3_b, 3) / (n as f64);
        let rel3_yield_ratio = (rel3_count as f64) / rel3_expected.max(1e-12);

        // Matched W = 16 cycle-free Pollard rho (4 targets per curve -> 192 total)
        let mut rho_steps_sum = 0u64;
        let mut rho_ver = 0usize;
        let mut rho_rst = 0u32;
        for _ in 0..rho_targets {
            let k_t = 1 + rng_p2_rho_t.gen_range(n - 1);
            let q_t = curve.mul(k_t, curve.gen);
            let res = solve_pollard_rho_w16(curve, q_t, &mut rng_p2_rho_w);
            rho_steps_sum += res.steps;
            if res.verified {
                rho_ver += 1;
            }
            rho_rst += res.restarts;
        }
        let rho_mean_steps = (rho_steps_sum as f64) / (rho_targets as f64);
        let rho_s_norm = rho_mean_steps / (n as f64).sqrt();

        p2_rows.push(P2Row {
            curve_idx: ci,
            bits: curve.bits,
            family: curve.family.clone(),
            p,
            order: curve.order,
            subgroup_order: n,
            cofactor: curve.cofactor,
            trace: curve.trace,
            ap_mod_p,
            trace_mod_p,
            ap_matches_trace,
            deuring_dist,
            psi_lsb_k2_mi,
            psi_lsb_k2_z,
            psi_chi2_k3_mi,
            psi_chi2_k3_z,
            psi_q8_kn_mi,
            psi_q8_kn_z,
            phi_q8_kn_mi,
            phi_q8_kn_z,
            lam_q8_kn_mi,
            lam_q8_kn_z,
            pos_ctrl_mi,
            pos_ctrl_z,
            rel3_b,
            rel3_count,
            rel3_expected,
            rel3_yield_ratio,
            rho_mean_steps,
            rho_s_norm,
            rho_verified_count: rho_ver,
            rho_restarts: rho_rst,
        });
    }

    // Pooled Cartier MI across all 24,576 points
    let (pool_psi_k2_mi, _, _, pool_psi_k2_z) =
        mi_with_perm_null(&pool_psi_lsb, 2, &pool_k2, 2, cartier_perm_reps, &mut rng_p2_perm);
    let (pool_psi_k3_mi, _, _, pool_psi_k3_z) =
        mi_with_perm_null(&pool_psi_chi2, 2, &pool_k3, 3, cartier_perm_reps, &mut rng_p2_perm);
    let (pool_psi_kn_mi, _, _, pool_psi_kn_z) = mi_with_perm_null(
        &pool_psi_q8,
        cartier_q_bins,
        &pool_kn,
        cartier_q_bins,
        cartier_perm_reps,
        &mut rng_p2_perm,
    );
    let (pool_phi_kn_mi, _, _, pool_phi_kn_z) = mi_with_perm_null(
        &pool_phi_q8,
        cartier_q_bins,
        &pool_kn,
        cartier_q_bins,
        cartier_perm_reps,
        &mut rng_p2_perm,
    );
    let (pool_lam_kn_mi, _, _, pool_lam_kn_z) = mi_with_perm_null(
        &pool_lam_q8,
        cartier_q_bins,
        &pool_kn,
        cartier_q_bins,
        cartier_perm_reps,
        &mut rng_p2_perm,
    );
    let (pool_pos_mi, _, _, pool_pos_z) =
        mi_with_perm_null(&pool_pos, 2, &pool_k2, 2, cartier_perm_reps, &mut rng_p2_perm);

    // Deuring supersingular distance correlations across all 48 ordinary curves
    let ds_vec: Vec<f64> = p2_rows.iter().map(|r| r.deuring_dist).collect();
    let y3_vec: Vec<f64> = p2_rows.iter().map(|r| r.rel3_yield_ratio).collect();
    let rho_vec: Vec<f64> = p2_rows.iter().map(|r| r.rho_s_norm).collect();
    let (corr_ds_rel3_r, corr_ds_rel3_sp, corr_ds_rel3_z) =
        corr_perm_z(&ds_vec, &y3_vec, corr_perm_reps, &mut rng_p2_corr);
    let (corr_ds_rho_r, corr_ds_rho_sp, corr_ds_rho_z) =
        corr_perm_z(&ds_vec, &rho_vec, corr_perm_reps, &mut rng_p2_corr);

    // ========================================================================
    // Aggregate Summaries
    // ========================================================================
    let fi_total = fi_cells.len();
    let fi_rank_ok = fi_cells.iter().filter(|c| c.rank_forced == c.b_size && c.nullity_forced == 1).count();
    let fi_div_ok = fi_cells.iter().filter(|c| c.div_rem_zero).count();
    let fi_grp_ok = fi_cells.iter().filter(|c| c.group_law_verified && c.residual_on_curve && c.residual_vanishes).count();
    let fi_m_eq_b_generic_zero = fi_cells
        .iter()
        .filter(|c| !c.sum_is_inf && c.m_eq_b_nullity == 0)
        .count();
    let fi_m_eq_b_generic_total = fi_cells.iter().filter(|c| !c.sum_is_inf).count();

    // Splitting summaries by m in {3, 4, 5}
    let mut sp_summary_by_m = Vec::new();
    let mut sp_total_wit_checked = 0usize;
    let mut sp_total_wit_verified = 0usize;
    let mut sp_min_planted_excess = f64::INFINITY;
    let mut sp_max_abs_pooled_z = 0.0f64;
    for &m in &sp_m_vals {
        let sub: Vec<&SplittingCell> = sp_cells.iter().filter(|c| c.m_deg == m).collect();
        let sum_obs: u64 = sub.iter().map(|c| c.n_split_natural).sum();
        let sum_exp_n: f64 = sub.iter().map(|c| c.expected_n_order).sum();
        let sum_exp_p: f64 = sub.iter().map(|c| c.expected_p_heuristic).sum();
        let pooled_z_n = ((sum_obs as f64) - sum_exp_n) / sum_exp_n.sqrt().max(1e-12);
        let pooled_z_p = ((sum_obs as f64) - sum_exp_p) / sum_exp_p.sqrt().max(1e-12);
        let pooled_ratio_p = (sum_obs as f64) / sum_exp_p.max(1e-12);
        let min_pl = sub.iter().map(|c| c.planted_excess_ratio).fold(f64::INFINITY, f64::min);
        let med_pl = {
            let mut v: Vec<f64> = sub.iter().map(|c| c.planted_excess_ratio).collect();
            v.sort_by(|a, b| a.total_cmp(b));
            0.5 * (v[v.len() / 2 - 1] + v[v.len() / 2])
        };
        let proj_hits_sum: u64 = sub.iter().map(|c| c.proj_sample_hits).sum();
        let w_chk: usize = sub.iter().map(|c| c.witnesses_checked).sum();
        let w_ver: usize = sub.iter().map(|c| c.witnesses_verified).sum();
        sp_total_wit_checked += w_chk;
        sp_total_wit_verified += w_ver;
        sp_min_planted_excess = sp_min_planted_excess.min(min_pl);
        sp_max_abs_pooled_z = sp_max_abs_pooled_z.max(pooled_z_n.abs()).max(pooled_z_p.abs());
        sp_summary_by_m.push((m, sum_obs, sum_exp_n, sum_exp_p, pooled_z_n, pooled_z_p, pooled_ratio_p, min_pl, med_pl, proj_hits_sum));
    }

    // Guth-Katz summaries by degree d in {2, 3, 4}
    let mut gk_summary_by_d = Vec::new();
    let mut gk_min_pos_excess = f64::INFINITY;
    let mut gk_max_abs_pooled_z = 0.0f64;
    for &deg in &gk_degrees {
        let sub: Vec<_> = gk_cells.iter().filter(|c| c.degree == deg).collect();
        let int_inc: u64 = sub.iter().map(|c| c.interval_inc_struct + c.interval_inc_rand).sum();
        let int_exp: f64 = sub.iter().map(|c| c.expected_inc_interval).sum();
        let rnd_inc: u64 = sub.iter().map(|c| c.random_inc_struct + c.random_inc_rand).sum();
        let rnd_exp: f64 = sub.iter().map(|c| c.expected_inc_random).sum();
        let int_z = ((int_inc as f64) - int_exp) / int_exp.sqrt().max(1e-12);
        let rnd_z = ((rnd_inc as f64) - rnd_exp) / rnd_exp.sqrt().max(1e-12);
        let int_coll: u64 = sub.iter().map(|c| c.interval_collisions).sum();
        let rnd_coll: u64 = sub.iter().map(|c| c.random_collisions).sum();
        let pos_min = sub.iter().map(|c| c.pos_ctrl_excess_ratio).fold(f64::INFINITY, f64::min);
        let pos_mean = sub.iter().map(|c| c.pos_ctrl_excess_ratio).sum::<f64>() / (sub.len() as f64);
        gk_min_pos_excess = gk_min_pos_excess.min(pos_min);
        gk_max_abs_pooled_z = gk_max_abs_pooled_z.max(int_z.abs()).max(rnd_z.abs());
        gk_summary_by_d.push((deg, int_inc, int_exp, int_z, rnd_inc, rnd_exp, rnd_z, int_coll, rnd_coll, pos_min, pos_mean));
    }

    let p2_ap_verified = p2_rows.iter().filter(|r| r.ap_matches_trace).count();
    let p2_min_pos_z = p2_rows.iter().map(|r| r.pos_ctrl_z).fold(f64::INFINITY, f64::min);
    let p2_total_rho_solves = p2_rows.len() * rho_targets;
    let p2_total_rho_verified: usize = p2_rows.iter().map(|r| r.rho_verified_count).sum();
    let p2_total_rho_restarts: u32 = p2_rows.iter().map(|r| r.rho_restarts).sum();
    let p2_mean_rho_s = p2_rows.iter().map(|r| r.rho_s_norm).sum::<f64>() / (p2_rows.len() as f64);
    let p2_max_pooled_mi_z = [
        pool_psi_k2_z.abs(),
        pool_psi_k3_z.abs(),
        pool_psi_kn_z.abs(),
        pool_phi_kn_z.abs(),
        pool_lam_kn_z.abs(),
    ]
    .into_iter()
    .fold(0.0f64, f64::max);

    let wall_s = t0.elapsed().as_secs_f64();

    // ========================================================================
    // Emit Exact JSON Output
    // ========================================================================
    let mut j = String::with_capacity(256 * 1024);
    j.push_str("{\n");
    j.push_str("  \"study_id\": \"PRIME-POLYMETHOD-CARTIER-20261225\",\n");
    j.push_str(&format!("  \"wall_s\": {},\n", fmt_f64(wall_s)));

    // Panel 1 Summary
    j.push_str("  \"panel1_summary\": {\n");
    j.push_str(&format!("    \"total_curves\": {},\n", p1_curves.len()));
    j.push_str(&format!("    \"forced_interp_cells\": {fi_total},\n"));
    j.push_str(&format!("    \"forced_interp_rank_and_nullity_ok\": {fi_rank_ok},\n"));
    j.push_str(&format!("    \"forced_interp_div_rem_zero\": {fi_div_ok},\n"));
    j.push_str(&format!("    \"forced_interp_group_law_verified\": {fi_grp_ok},\n"));
    j.push_str(&format!("    \"forced_interp_m_eq_b_generic_zero\": {fi_m_eq_b_generic_zero},\n"));
    j.push_str(&format!("    \"forced_interp_m_eq_b_generic_total\": {fi_m_eq_b_generic_total},\n"));
    j.push_str(&format!("    \"planted_zerosum_verified\": {planted_zerosum_verified},\n"));
    j.push_str(&format!("    \"planted_zerosum_total\": {planted_zerosum_total},\n"));
    j.push_str(&format!("    \"splitting_cells\": {},\n", sp_cells.len()));
    j.push_str(&format!("    \"splitting_witnesses_checked\": {sp_total_wit_checked},\n"));
    j.push_str(&format!("    \"splitting_witnesses_verified\": {sp_total_wit_verified},\n"));
    j.push_str(&format!("    \"splitting_max_abs_pooled_z\": {},\n", fmt_f64(sp_max_abs_pooled_z)));
    j.push_str(&format!("    \"splitting_min_planted_excess\": {},\n", fmt_f64(sp_min_planted_excess)));
    j.push_str(&format!("    \"guth_katz_cells\": {},\n", gk_cells.len()));
    j.push_str(&format!("    \"guth_katz_max_abs_pooled_z\": {},\n", fmt_f64(gk_max_abs_pooled_z)));
    j.push_str(&format!("    \"guth_katz_min_pos_excess\": {},\n", fmt_f64(gk_min_pos_excess)));

    j.push_str("    \"splitting_by_m\": [\n");
    for (idx, row) in sp_summary_by_m.iter().enumerate() {
        let comma = if idx + 1 < sp_summary_by_m.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"m\": {}, \"obs_total\": {}, \"exp_n_total\": {}, \"exp_p_total\": {}, \"pooled_z_n\": {}, \"pooled_z_p\": {}, \"pooled_ratio_p\": {}, \"min_planted_excess\": {}, \"median_planted_excess\": {}, \"proj_sample_hits\": {}}}{comma}\n",
            row.0, row.1, fmt_f64(row.2), fmt_f64(row.3), fmt_f64(row.4), fmt_f64(row.5), fmt_f64(row.6), fmt_f64(row.7), fmt_f64(row.8), row.9
        ));
    }
    j.push_str("    ],\n");

    j.push_str("    \"guth_katz_by_degree\": [\n");
    for (idx, row) in gk_summary_by_d.iter().enumerate() {
        let comma = if idx + 1 < gk_summary_by_d.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"degree\": {}, \"interval_inc\": {}, \"interval_exp\": {}, \"interval_z\": {}, \"random_inc\": {}, \"random_exp\": {}, \"random_z\": {}, \"interval_collisions\": {}, \"random_collisions\": {}, \"pos_min_excess\": {}, \"pos_mean_excess\": {}}}{comma}\n",
            row.0, row.1, fmt_f64(row.2), fmt_f64(row.3), row.4, fmt_f64(row.5), fmt_f64(row.6), row.7, row.8, fmt_f64(row.9), fmt_f64(row.10)
        ));
    }
    j.push_str("    ]\n");
    j.push_str("  },\n");

    // Panel 2 Summary
    j.push_str("  \"panel2_summary\": {\n");
    j.push_str(&format!("    \"total_ordinary_curves\": {},\n", p2_rows.len()));
    j.push_str(&format!("    \"ap_matches_trace_verified\": {p2_ap_verified},\n"));
    j.push_str(&format!("    \"total_supersingular_curves\": {},\n", ss_curves.len()));
    j.push_str(&format!("    \"supersingular_ap_zero_verified\": {ss_verified},\n"));
    j.push_str(&format!("    \"total_cartier_points\": {total_pts},\n"));
    j.push_str(&format!("    \"pooled_psi_lsb_k2_mi\": {},\n", fmt_sci(pool_psi_k2_mi)));
    j.push_str(&format!("    \"pooled_psi_lsb_k2_z\": {},\n", fmt_f64(pool_psi_k2_z)));
    j.push_str(&format!("    \"pooled_psi_chi2_k3_mi\": {},\n", fmt_sci(pool_psi_k3_mi)));
    j.push_str(&format!("    \"pooled_psi_chi2_k3_z\": {},\n", fmt_f64(pool_psi_k3_z)));
    j.push_str(&format!("    \"pooled_psi_q8_kn_mi\": {},\n", fmt_sci(pool_psi_kn_mi)));
    j.push_str(&format!("    \"pooled_psi_q8_kn_z\": {},\n", fmt_f64(pool_psi_kn_z)));
    j.push_str(&format!("    \"pooled_phi_q8_kn_mi\": {},\n", fmt_sci(pool_phi_kn_mi)));
    j.push_str(&format!("    \"pooled_phi_q8_kn_z\": {},\n", fmt_f64(pool_phi_kn_z)));
    j.push_str(&format!("    \"pooled_lam_q8_kn_mi\": {},\n", fmt_sci(pool_lam_kn_mi)));
    j.push_str(&format!("    \"pooled_lam_q8_kn_z\": {},\n", fmt_f64(pool_lam_kn_z)));
    j.push_str(&format!("    \"max_abs_pooled_mi_z\": {},\n", fmt_f64(p2_max_pooled_mi_z)));
    j.push_str(&format!("    \"pooled_pos_ctrl_mi\": {},\n", fmt_f64(pool_pos_mi)));
    j.push_str(&format!("    \"pooled_pos_ctrl_z\": {},\n", fmt_f64(pool_pos_z)));
    j.push_str(&format!("    \"min_curve_pos_ctrl_z\": {},\n", fmt_f64(p2_min_pos_z)));
    j.push_str(&format!("    \"corr_deuring_rel3_pearson\": {},\n", fmt_f64(corr_ds_rel3_r)));
    j.push_str(&format!("    \"corr_deuring_rel3_spearman\": {},\n", fmt_f64(corr_ds_rel3_sp)));
    j.push_str(&format!("    \"corr_deuring_rel3_z\": {},\n", fmt_f64(corr_ds_rel3_z)));
    j.push_str(&format!("    \"corr_deuring_rho_pearson\": {},\n", fmt_f64(corr_ds_rho_r)));
    j.push_str(&format!("    \"corr_deuring_rho_spearman\": {},\n", fmt_f64(corr_ds_rho_sp)));
    j.push_str(&format!("    \"corr_deuring_rho_z\": {},\n", fmt_f64(corr_ds_rho_z)));
    j.push_str(&format!("    \"total_rho_solves\": {p2_total_rho_solves},\n"));
    j.push_str(&format!("    \"total_rho_verified\": {p2_total_rho_verified},\n"));
    j.push_str(&format!("    \"total_rho_restarts\": {p2_total_rho_restarts},\n"));
    j.push_str(&format!("    \"mean_rho_s\": {}\n", fmt_f64(p2_mean_rho_s)));
    j.push_str("  },\n");

    // Detailed arrays
    j.push_str("  \"forced_interp_cells\": [\n");
    for (idx, c) in fi_cells.iter().enumerate() {
        let comma = if idx + 1 < fi_cells.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"family\": \"{}\", \"p\": {}, \"n_order\": {}, \"b_size\": {}, \"m_forced\": {}, \"rank_forced\": {}, \"nullity_forced\": {}, \"norm_degree\": {}, \"div_rem_zero\": {}, \"residual_is_inf\": {}, \"residual_on_curve\": {}, \"residual_vanishes\": {}, \"group_law_verified\": {}, \"m_eq_b_nullity\": {}, \"sum_is_inf\": {}}}{comma}\n",
            c.curve_idx, c.bits, esc_json(&c.family), c.p, c.n_order, c.b_size, c.m_forced, c.rank_forced, c.nullity_forced, c.norm_degree, c.div_rem_zero, c.residual_is_inf, c.residual_on_curve, c.residual_vanishes, c.group_law_verified, c.m_eq_b_nullity, c.sum_is_inf
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"splitting_cells\": [\n");
    for (idx, c) in sp_cells.iter().enumerate() {
        let comma = if idx + 1 < sp_cells.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"family\": \"{}\", \"p\": {}, \"n_order\": {}, \"m_deg\": {}, \"b_size\": {}, \"n_split_natural\": {}, \"expected_n_order\": {}, \"expected_p_heuristic\": {}, \"proj_space_size\": {}, \"empirical_density\": {}, \"heuristic_density_pm\": {}, \"z_score_natural\": {}, \"witnesses_checked\": {}, \"witnesses_verified\": {}, \"proj_sample_hits\": {}, \"n_split_planted\": {}, \"planted_excess_ratio\": {}, \"planted_witnesses_verified\": {}}}{comma}\n",
            c.curve_idx, c.bits, esc_json(&c.family), c.p, c.n_order, c.m_deg, c.b_size, c.n_split_natural, fmt_f64(c.expected_n_order), fmt_f64(c.expected_p_heuristic), fmt_sci(c.proj_space_size), fmt_sci(c.empirical_density), fmt_sci(c.heuristic_density_pm), fmt_f64(c.z_score_natural), c.witnesses_checked, c.witnesses_verified, c.proj_sample_hits, c.n_split_planted, fmt_f64(c.planted_excess_ratio), c.planted_witnesses_verified
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"guth_katz_cells\": [\n");
    for (idx, c) in gk_cells.iter().enumerate() {
        let comma = if idx + 1 < gk_cells.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"family\": \"{}\", \"p\": {}, \"degree\": {}, \"interval_sum_count\": {}, \"interval_inc_struct\": {}, \"interval_inc_rand\": {}, \"interval_collisions\": {}, \"random_sum_count\": {}, \"random_inc_struct\": {}, \"random_inc_rand\": {}, \"random_collisions\": {}, \"expected_inc_interval\": {}, \"expected_inc_random\": {}, \"pos_ctrl_sum_count\": {}, \"pos_ctrl_inc_struct\": {}, \"pos_ctrl_expected\": {}, \"pos_ctrl_excess_ratio\": {}}}{comma}\n",
            c.curve_idx, c.bits, esc_json(&c.family), c.p, c.degree, c.interval_sum_count, c.interval_inc_struct, c.interval_inc_rand, c.interval_collisions, c.random_sum_count, c.random_inc_struct, c.random_inc_rand, c.random_collisions, fmt_f64(c.expected_inc_interval), fmt_f64(c.expected_inc_random), c.pos_ctrl_sum_count, c.pos_ctrl_inc_struct, fmt_f64(c.pos_ctrl_expected), fmt_f64(c.pos_ctrl_excess_ratio)
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"family\": \"{}\", \"p\": {}, \"order\": {}, \"subgroup_order\": {}, \"cofactor\": {}, \"trace\": {}, \"ap_mod_p\": {}, \"trace_mod_p\": {}, \"ap_matches_trace\": {}, \"deuring_dist\": {}, \"psi_lsb_k2_mi\": {}, \"psi_lsb_k2_z\": {}, \"psi_chi2_k3_mi\": {}, \"psi_chi2_k3_z\": {}, \"psi_q8_kn_mi\": {}, \"psi_q8_kn_z\": {}, \"phi_q8_kn_mi\": {}, \"phi_q8_kn_z\": {}, \"lam_q8_kn_mi\": {}, \"lam_q8_kn_z\": {}, \"pos_ctrl_mi\": {}, \"pos_ctrl_z\": {}, \"rel3_b\": {}, \"rel3_count\": {}, \"rel3_expected\": {}, \"rel3_yield_ratio\": {}, \"rho_mean_steps\": {}, \"rho_s_norm\": {}, \"rho_verified_count\": {}, \"rho_restarts\": {}}}{comma}\n",
            r.curve_idx, r.bits, esc_json(&r.family), r.p, r.order, r.subgroup_order, r.cofactor, r.trace, r.ap_mod_p, r.trace_mod_p, r.ap_matches_trace, fmt_f64(r.deuring_dist), fmt_sci(r.psi_lsb_k2_mi), fmt_f64(r.psi_lsb_k2_z), fmt_sci(r.psi_chi2_k3_mi), fmt_f64(r.psi_chi2_k3_z), fmt_sci(r.psi_q8_kn_mi), fmt_f64(r.psi_q8_kn_z), fmt_sci(r.phi_q8_kn_mi), fmt_f64(r.phi_q8_kn_z), fmt_sci(r.lam_q8_kn_mi), fmt_f64(r.lam_q8_kn_z), fmt_f64(r.pos_ctrl_mi), fmt_f64(r.pos_ctrl_z), r.rel3_b, r.rel3_count, fmt_f64(r.rel3_expected), fmt_f64(r.rel3_yield_ratio), fmt_f64(r.rho_mean_steps), fmt_f64(r.rho_s_norm), r.rho_verified_count, r.rho_restarts
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, j).expect("write results.json");

    eprintln!(
        "Wave 52B complete in {wall_s:.2}s | FI={fi_grp_ok}/{fi_total} | Split max|Z|={sp_max_abs_pooled_z:.2}, planted_min={sp_min_planted_excess:.1}x | GK max|Z|={gk_max_abs_pooled_z:.2}, pos_min={gk_min_pos_excess:.1}x | HW={p2_ap_verified}/48, SS={ss_verified}/16 | Cartier max|Z|={p2_max_pooled_mi_z:.2}, pos_minZ={p2_min_pos_z:.1} | Rho={p2_total_rho_verified}/{p2_total_rho_solves} (S={p2_mean_rho_s:.3})"
    );
}
